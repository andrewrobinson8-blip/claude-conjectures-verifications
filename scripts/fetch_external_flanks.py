#!/usr/bin/env python3
"""
Step 1: Liftover external open-access human DNM cohorts to GRCh38 (hg38) and fetch
+-30 bp GRCh38 flanking sequences via Ensembl REST API (cached locally).

Cohorts:
  1. Sasani et al. (2019) eLife — 33 Utah CEPH 3-gen families (hg19 -> hg38, phased)
  2. Noyes et al. (2026) Nat Commun — 73 SSC children long-read HiFi+ONT+Illumina (hs1 -> hg38, 100% phased)
  3. Porubsky et al. (2025) Nature — CEPH 1463 4-gen 5-tech long-read pedigree (hs1 -> hg38, phased)
  4. Turner et al. (2017) + Werling et al. (2018) — SSC WGS quartets via denovo-db (hg19 -> hg38, unphased)
  5. Yuen et al. (2017) — MSSNG WGS via denovo-db (hg19 -> hg38, unphased)
"""

import bisect
import csv
import gzip
import json
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import openpyxl

AUTOS = {f"chr{i}" for i in range(1, 23)}
FLANK = 30
BATCH_SIZE = 50
ENSEMBL_URL = "https://rest.ensembl.org/sequence/region/human"
OUT_FLANKS = Path("data/external/hg38_flanks_external_ins34.json")
OUT_LIFTED = Path("data/external/lifted_external_cohorts.json.gz")

COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def revcomp(s):
    return s.translate(COMP)[::-1]


class ChainLiftover:
    def __init__(self, chain_gz):
        self.chains = {}
        with gzip.open(chain_gz, "rt") as f:
            cur = None
            t_pos = q_pos = 0
            for line in f:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                if line.startswith("chain "):
                    p = line.split()
                    score = int(p[1])
                    t_name, t_size, t_strand, t_start, t_end = p[2], int(p[3]), p[4], int(p[5]), int(p[6])
                    q_name, q_size, q_strand, q_start, q_end = p[7], int(p[8]), p[9], int(p[10]), int(p[11])
                    cur = (score, t_name, t_size, t_strand, q_name, q_size, q_strand)
                    t_pos, q_pos = t_start, q_start
                else:
                    p = [int(x) for x in line.split()]
                    size = p[0]
                    score, t_name, t_size, t_strand, q_name, q_size, q_strand = cur
                    self.chains.setdefault(t_name, []).append(
                        (t_pos, t_pos + size, q_name, q_pos, q_strand, q_size, score)
                    )
                    if len(p) == 3:
                        t_pos += size + p[1]
                        q_pos += size + p[2]
        self.starts = {}
        self.max_ends = {}
        for ch, blocks in self.chains.items():
            blocks.sort(key=lambda x: (x[0], -x[6]))
            self.starts[ch] = [b[0] for b in blocks]
            me = []
            m = 0
            for b in blocks:
                if b[1] > m:
                    m = b[1]
                me.append(m)
            self.max_ends[ch] = me

    def convert_0based(self, chrom, pos0):
        blocks = self.chains.get(chrom)
        if not blocks:
            return None
        starts = self.starts[chrom]
        max_ends = self.max_ends[chrom]
        idx = bisect.bisect_right(starts, pos0) - 1
        best = None
        while idx >= 0 and max_ends[idx] > pos0:
            ts, te, qn, qs, qst, qsz, sc = blocks[idx]
            if ts <= pos0 < te:
                off = pos0 - ts
                if qst == "+":
                    q0 = qs + off
                else:
                    q0 = qsz - (qs + off) - 1
                if best is None or sc > best[3]:
                    best = (qn, q0, qst, sc)
            idx -= 1
        return best[:3] if best else None

    def convert_1based(self, chrom, pos1):
        res = self.convert_0based(chrom, pos1 - 1)
        if res is None:
            return None
        return (res[0], res[1] + 1, res[2])

    def convert_interval_0based(self, chrom, s0, e0):
        """Lift a BED interval by lifting start and end-1."""
        r1 = self.convert_0based(chrom, s0)
        r2 = self.convert_0based(chrom, max(s0, e0 - 1))
        if r1 is None or r2 is None:
            return None
        if r1[0] != r2[0]:
            return None
        lo = min(r1[1], r2[1])
        hi = max(r1[1], r2[1]) + 1
        if hi - lo > 50000:  # discard split/rearranged artifacts
            return None
        return (r1[0], lo, hi)


def lift_ins34(lo, chrom, pos1, ref, alt):
    """Lift a 1-based VCF 3-4 bp insertion (len(ref)==1, alt[0]==ref) to hg38."""
    res = lo.convert_1based(chrom, pos1)
    if res is None:
        return None
    qch, qpos, qst = res
    if qch not in AUTOS:
        return None
    ins = alt[1:]
    if qst == "+":
        return (qch, qpos, ref, alt, "+")
    else:
        # On minus strand, insertion after pos1 on source is immediately BEFORE qpos on target.
        # Anchor becomes qpos - 1; ref base at qpos-1 will be filled from fetched hg38 flank.
        return (qch, qpos - 1, "N", "N" + revcomp(ins), "-")


def norm_chr(c):
    c = str(c).strip()
    return c if c.startswith("chr") else f"chr{c}"


def load_sasani(lo_hg19):
    snvs = []
    ins34 = []
    unmapped = {"snv": 0, "ins34": 0}
    for fn, src in [
        ("second_gen.dnms.txt", "G2"),
        ("third_gen.dnms.txt", "G3"),
        ("gonosomal.dnms.txt", "gonosomal"),
    ]:
        with open(f"data/external/sasani2019/{fn}") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                ch = norm_chr(r["chrom"])
                if ch not in AUTOS:
                    continue
                pos1 = int(r["end"])  # 0-based start, 1-based end in BED-like format
                ref, alt = r["ref"].upper(), r["alt"].upper()
                ph = r.get("phase", "na")
                orig = "father" if ph == "paternal" else ("mother" if ph == "maternal" else "unknown")
                samp = r.get("new_sample_id", "")
                fam = r.get("new_family_id", "")
                if len(ref) == 1 and len(alt) == 1 and ref in "ACGT" and alt in "ACGT":
                    res = lo_hg19.convert_1based(ch, pos1)
                    if res and res[0] in AUTOS:
                        snvs.append([res[0], res[1], orig, src, samp])
                    else:
                        unmapped["snv"] += 1
                elif len(ref) == 1 and len(alt) in (4, 5) and alt[0] == ref[0]:
                    res = lift_ins34(lo_hg19, ch, pos1, ref, alt)
                    if res:
                        qch, qpos, qref, qalt, qst = res
                        ins34.append({
                            "chrom": qch, "pos": qpos, "ref": qref, "alt": qalt,
                            "strand": qst, "orig": orig, "src": src, "sample": samp, "family": fam,
                            "orig_coord": f"{ch}:{pos1}:{ref}:{alt}",
                        })
                    else:
                        unmapped["ins34"] += 1
    print(f"Sasani 2019: SNVs={len(snvs):,} (unmapped={unmapped['snv']}), ins34={len(ins34)} (unmapped={unmapped['ins34']})")
    return {"snvs": snvs, "ins34": ins34, "unmapped": unmapped}


def load_noyes(lo_hs1):
    snvs = []
    ins34 = []
    unmapped = {"snv": 0, "ins34": 0}
    wb = openpyxl.load_workbook("data/external/noyes2026/MOESM3_ESM.xlsx", read_only=True)
    ws = wb["Supplementary Data 1"]
    it = ws.iter_rows(values_only=True)
    next(it); next(it)
    for r in it:
        if not r[0]:
            continue
        samp, ch_raw, pos_raw, ref_raw, alt_raw, vc, vorig, inh = r[:8]
        ch = norm_chr(ch_raw)
        if ch not in AUTOS:
            continue
        pos1 = int(pos_raw)
        ref, alt = str(ref_raw).upper(), str(alt_raw).upper()
        orig = "father" if inh == "paternal" else ("mother" if inh == "maternal" else "unknown")
        src = str(vorig)  # germline / postzygotic / cannot_determine
        if len(ref) == 1 and len(alt) == 1 and ref in "ACGT" and alt in "ACGT":
            res = lo_hs1.convert_1based(ch, pos1)
            if res and res[0] in AUTOS:
                snvs.append([res[0], res[1], orig, src, str(samp)])
            else:
                unmapped["snv"] += 1
        elif len(ref) == 1 and len(alt) in (4, 5) and alt[0] == ref[0]:
            res = lift_ins34(lo_hs1, ch, pos1, ref, alt)
            if res:
                qch, qpos, qref, qalt, qst = res
                ins34.append({
                    "chrom": qch, "pos": qpos, "ref": qref, "alt": qalt,
                    "strand": qst, "orig": orig, "src": src, "sample": str(samp),
                    "orig_coord": f"{ch}:{pos1}:{ref}:{alt}",
                })
            else:
                unmapped["ins34"] += 1
    print(f"Noyes 2026: SNVs={len(snvs):,} (unmapped={unmapped['snv']}), ins34={len(ins34)} (unmapped={unmapped['ins34']})")
    return {"snvs": snvs, "ins34": ins34, "unmapped": unmapped}


def load_porubsky(lo_hs1):
    snvs = []
    ins34 = []
    unmapped = {"snv": 0, "ins34": 0}
    wb = openpyxl.load_workbook("data/external/porubsky2025/MOESM12_ESM.xlsx", read_only=True)
    # SNVs
    ws = wb["SNVs"]
    it = ws.iter_rows(values_only=True)
    next(it); next(it)
    for r in it:
        if not r[0]:
            continue
        samp, ch_raw, pos_raw, ref_raw, alt_raw, vorig, inh = r[:7]
        ch = norm_chr(ch_raw)
        if ch not in AUTOS:
            continue
        pos1 = int(pos_raw)
        orig = "father" if inh == "paternal" else ("mother" if inh == "maternal" else "unknown")
        res = lo_hs1.convert_1based(ch, pos1)
        if res and res[0] in AUTOS:
            snvs.append([res[0], res[1], orig, str(vorig), str(samp)])
        else:
            unmapped["snv"] += 1
    # indels (non-TR)
    ws2 = wb["indels (non-TR)"]
    it2 = ws2.iter_rows(values_only=True)
    next(it2); next(it2)
    for r in it2:
        if not r[0]:
            continue
        samp, ch_raw, pos_raw, ref_raw, alt_raw, isz, vorig, inh = r[:8]
        ch = norm_chr(ch_raw)
        if ch not in AUTOS:
            continue
        pos1 = int(pos_raw)
        ref, alt = str(ref_raw).upper(), str(alt_raw).upper()
        orig = "father" if inh == "paternal" else ("mother" if inh == "maternal" else "unknown")
        if len(ref) == 1 and len(alt) in (4, 5) and alt[0] == ref[0]:
            res = lift_ins34(lo_hs1, ch, pos1, ref, alt)
            if res:
                qch, qpos, qref, qalt, qst = res
                ins34.append({
                    "chrom": qch, "pos": qpos, "ref": qref, "alt": qalt,
                    "strand": qst, "orig": orig, "src": str(vorig), "sample": str(samp),
                    "orig_coord": f"{ch}:{pos1}:{ref}:{alt}",
                })
            else:
                unmapped["ins34"] += 1
    print(f"Porubsky 2025: SNVs={len(snvs):,} (unmapped={unmapped['snv']}), ins34={len(ins34)} (unmapped={unmapped['ins34']})")
    return {"snvs": snvs, "ins34": ins34, "unmapped": unmapped}


def load_denovodb(lo_hg19, gz_path, study_set, label):
    snv_seen = set()
    ins_seen = set()
    snvs = []
    ins34 = []
    unmapped = {"snv": 0, "ins34": 0}
    with gzip.open(gz_path, "rt") as f:
        for line in f:
            if line.startswith("##"):
                continue
            hdr = [h.lstrip("#") for h in line.rstrip("\n").split("\t")]
            break
        r = csv.DictReader(f, fieldnames=hdr, delimiter="\t")
        for row in r:
            if row["SequenceType"] != "genome" or row["StudyName"] not in study_set:
                continue
            ch = norm_chr(row["Chr"])
            if ch not in AUTOS:
                continue
            va = row["Variant"]
            if ">" not in va:
                continue
            ref, alt = va.split(">", 1)
            ref, alt = ref.upper(), alt.upper()
            pos1 = int(row["Position"])
            samp = row["SampleID"]
            st = row["StudyName"]
            if len(ref) == 1 and len(alt) == 1 and ref in "ACGT" and alt in "ACGT":
                k = (samp, ch, pos1, ref, alt)
                if k in snv_seen:
                    continue
                snv_seen.add(k)
                res = lo_hg19.convert_1based(ch, pos1)
                if res and res[0] in AUTOS:
                    snvs.append([res[0], res[1], "unknown", st, samp])
                else:
                    unmapped["snv"] += 1
            elif len(ref) == 1 and len(alt) in (4, 5) and alt[0] == ref[0]:
                k = (samp, ch, pos1, ref, alt)
                if k in ins_seen:
                    continue
                ins_seen.add(k)
                res = lift_ins34(lo_hg19, ch, pos1, ref, alt)
                if res:
                    qch, qpos, qref, qalt, qst = res
                    ins34.append({
                        "chrom": qch, "pos": qpos, "ref": qref, "alt": qalt,
                        "strand": qst, "orig": "unknown", "src": st, "sample": samp,
                        "orig_coord": f"{ch}:{pos1}:{ref}:{alt}",
                    })
                else:
                    unmapped["ins34"] += 1
    print(f"{label}: SNVs={len(snvs):,} (unmapped={unmapped['snv']}), ins34={len(ins34)} (unmapped={unmapped['ins34']})")
    return {"snvs": snvs, "ins34": ins34, "unmapped": unmapped}


def fetch_batch(batch_idx, batch):
    regions = []
    for chrom, pos in batch:
        c = chrom.replace("chr", "")
        start = max(1, pos - FLANK)
        end = pos + FLANK
        regions.append(f"{c}:{start}..{end}:1")

    last_err = None
    for attempt in range(6):
        try:
            req = urllib.request.Request(
                ENSEMBL_URL,
                data=json.dumps({"regions": regions}).encode("utf-8"),
                headers={"Content-Type": "application/json", "Accept": "application/json"},
            )
            with urllib.request.urlopen(req, timeout=45) as resp:
                data = json.loads(resp.read().decode("utf-8"))
            assert len(data) == len(batch), f"Length mismatch: {len(data)} vs {len(batch)}"
            res = {}
            for (chrom, pos), item in zip(batch, data):
                key = f"{chrom}:{pos}"
                seq = item["seq"].upper()
                offset = pos - max(1, pos - FLANK)
                res[key] = {
                    "chrom": chrom,
                    "pos": pos,
                    "flank_start": max(1, pos - FLANK),
                    "flank_end": pos + FLANK,
                    "anchor_idx": offset,
                    "seq": seq,
                }
            return batch_idx, res
        except Exception as e:
            time.sleep(2 * (attempt + 1))
            last_err = e
    raise RuntimeError(f"Batch {batch_idx} failed: {last_err}")


def main():
    print("Loading UCSC liftover chains...", flush=True)
    lo_hg19 = ChainLiftover("data/hotspots/hg19ToHg38.over.chain.gz")
    lo_hs1 = ChainLiftover("data/hotspots/hs1ToHg38.over.chain.gz")

    cohorts = {
        "sasani2019": load_sasani(lo_hg19),
        "noyes2026": load_noyes(lo_hs1),
        "porubsky2025": load_porubsky(lo_hs1),
        "ssc_turner_werling": load_denovodb(
            lo_hg19, "data/external/denovodb/ssc.variants.tsv.gz",
            {"Turner_2017", "Werling_2018"}, "SSC (Turner 2017 + Werling 2018)"
        ),
        "mssng_yuen2017": load_denovodb(
            lo_hg19, "data/external/denovodb/non-ssc.variants.tsv.gz",
            {"Yuen2017"}, "MSSNG (Yuen 2017)"
        ),
    }

    with gzip.open(OUT_LIFTED, "wt") as f:
        json.dump(cohorts, f)
    print(f"Saved lifted cohorts to {OUT_LIFTED}", flush=True)

    # Collect all unique (chrom, pos) for ins34 across all cohorts
    pos_set = set()
    for cname, cdata in cohorts.items():
        for rec in cdata["ins34"]:
            pos_set.add((rec["chrom"], rec["pos"]))

    cache = {}
    if OUT_FLANKS.exists():
        cache = json.loads(OUT_FLANKS.read_text())

    todo = sorted(p for p in pos_set if f"{p[0]}:{p[1]}" not in cache)
    print(f"Unique ins34 positions across 5 cohorts: {len(pos_set)} (already cached: {len(pos_set)-len(todo)}, to fetch: {len(todo)})", flush=True)

    if todo:
        batches = [(i // BATCH_SIZE, todo[i : i + BATCH_SIZE]) for i in range(0, len(todo), BATCH_SIZE)]
        done = 0
        with ThreadPoolExecutor(max_workers=6) as ex:
            futs = [ex.submit(fetch_batch, idx, b) for idx, b in batches]
            for fut in as_completed(futs):
                idx, res = fut.result()
                cache.update(res)
                done += 1
                if done % 5 == 0 or done == len(batches):
                    OUT_FLANKS.write_text(json.dumps(cache))
                    print(f"  Fetched {done}/{len(batches)} batches (cached: {len(cache)})", flush=True)

    # Verify ref anchor matches
    for cname, cdata in cohorts.items():
        ok = mm = minus = 0
        for rec in cdata["ins34"]:
            info = cache[f"{rec['chrom']}:{rec['pos']}"]
            ref_base = info["seq"][info["anchor_idx"]]
            if rec["strand"] == "-":
                minus += 1
            elif ref_base == rec["ref"]:
                ok += 1
            else:
                mm += 1
                if mm <= 3:
                    print(f"  MISMATCH in {cname}: {rec} vs hg38={ref_base}")
        print(f"Anchor check {cname:20s}: ok={ok}, minus_strand={minus}, mismatch={mm}")


if __name__ == "__main__":
    main()

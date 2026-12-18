#!/usr/bin/env python3
"""Fetch and cache compact GRCh38 sequence features for Conjecture #152 follow-up:
  1. +-30 bp flanks for all 2,708 unique autosomal Palsson ins34 sites
  2. Exact GC%, CpG O/E, AT>=85% micro-window density, and simulated left-aligned
     3-bp / 4-bp dup nulls across all 3,096 GENCODE v46 convergent 3' pairs (-50kb<=sep<=20kb)
  3. Exact 21-bp GC% for a stratified sample of 7,500 Palsson autosomal SNVs
     (2,500 inside conv3p sep<=20kb+-2kb + 5,000 outside) for GC-stratified enrichment tests.
All cached in data/c152_followup/."""

import bisect
import csv
import gzip
import json
import random
import time
import urllib.request
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

OUT = Path("data/c152_followup")
DNM_PATH = OUT / "palsson/DecodeGenetics-PalssonEtAl_Nature_2024-8e49794/data/DNMs/dnms.tsv"
GENCODE_BASIC = OUT / "wgEncodeGencodeBasicV46.txt.gz"
GENCODE_ATTRS = OUT / "wgEncodeGencodeAttrsV46.txt.gz"
AUTOS = {f"chr{i}" for i in range(1, 23)}
ENSEMBL_URL = "https://rest.ensembl.org/sequence/region/human"

INS34_CACHE = OUT / "iceland_ins34_flanks.json"
PAIR_GC_CACHE = OUT / "conv3p_pair_seqstats.json"
SNV_GC_CACHE = OUT / "snv_gc21_sample.json"
SIM_NULL_CACHE = OUT / "sim_conv3p_dup_null.json"


def post_ensembl(regions, retries=6):
    last_err = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(
                ENSEMBL_URL,
                data=json.dumps({"regions": regions}).encode("utf-8"),
                headers={
                    "Content-Type": "application/json",
                    "Accept": "application/json",
                    "User-Agent": "c152-followup-verifier/1.0",
                },
            )
            with urllib.request.urlopen(req, timeout=60) as resp:
                data = json.loads(resp.read().decode("utf-8"))
            if len(data) != len(regions):
                raise RuntimeError(f"Len mismatch {len(data)} vs {len(regions)}")
            return [d["seq"].upper() for d in data]
        except Exception as e:
            last_err = e
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Ensembl POST failed after {retries} retries: {last_err}")


def load_gencode_pairs():
    tx_to_gene = {}
    with gzip.open(GENCODE_ATTRS, "rt") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if p[2] == "protein_coding":
                tx_to_gene[p[4]] = (p[0], p[1])
    genes = {}
    with gzip.open(GENCODE_BASIC, "rt") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            txid, ch, st, s, e, n_ex = p[1], p[2], p[3], int(p[4]), int(p[5]), int(p[8])
            if ch not in AUTOS or txid not in tx_to_gene:
                continue
            gid, gname = tx_to_gene[txid]
            if gid not in genes:
                genes[gid] = {
                    "id": gid, "name": gname, "chrom": ch, "strand": st,
                    "start": s, "end": e, "n_tx": 1, "max_exons": n_ex, "sum_exons": n_ex,
                }
            else:
                g = genes[gid]
                if s < g["start"]:
                    g["start"] = s
                if e > g["end"]:
                    g["end"] = e
                g["n_tx"] += 1
                if n_ex > g["max_exons"]:
                    g["max_exons"] = n_ex
                g["sum_exons"] += n_ex
    by_chr = defaultdict(list)
    for g in genes.values():
        by_chr[g["chrom"]].append(g)
    pairs = []
    for ch, gl in by_chr.items():
        gl.sort(key=lambda g: (g["start"], g["end"]))
        for i in range(len(gl) - 1):
            g1, g2 = gl[i], gl[i + 1]
            if g1["strand"] == "+" and g2["strand"] == "-":
                sep = g2["start"] - g1["end"]
                if -50000 <= sep <= 20000:
                    w_start = max(1, min(g1["end"], g2["start"]) - 2000)
                    w_end = max(g1["end"], g2["start"]) + 2000
                    pairs.append((f"{g1['id']}|{g2['id']}", ch, w_start, w_end, sep))
    return pairs


def merge_intervals(ivs_by_chr):
    merged = {}
    for ch, ivs in ivs_by_chr.items():
        m = []
        for s, e in sorted(ivs):
            if not m or s > m[-1][1]:
                m.append([s, e])
            elif e > m[-1][1]:
                m[-1][1] = e
        merged[ch] = [(s, e) for s, e in m]
    return merged


def in_intervals(merged, ch, pos):
    ivs = merged.get(ch)
    if not ivs:
        return False
    idx = bisect.bisect_right(ivs, (pos, 10**12)) - 1
    return idx >= 0 and ivs[idx][0] <= pos <= ivs[idx][1]


def is_primitive(s):
    n = len(s)
    for d in range(1, n):
        if n % d == 0 and s[:d] * (n // d) == s:
            return False
    return True


def left_align_pos(seq, a, k):
    """Simulate inserting a tandem copy of seq[a+1:a+1+k] immediately after index a,
    then VCF left-align it."""
    ins = seq[a + 1 : a + 1 + k]
    cur = ins
    pos = a
    while pos > 10 and cur[-1] == seq[pos]:
        cur = seq[pos] + cur[:-1]
        pos -= 1
    return pos, cur


def fetch_ins34_flanks():
    if INS34_CACHE.exists():
        d = json.loads(INS34_CACHE.read_text())
        if len(d) >= 2708:
            print(f"[1/3] INS34 flanks already cached ({len(d)} sites)", flush=True)
            return
    sites = set()
    with open(DNM_PATH) as f:
        for r in csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t"):
            ref, alt = r["Ref"], r["Alt"]
            if len(ref) == 1 and len(alt) in (4, 5) and alt[0] == ref[0]:
                sites.add((r["Chr"], int(r["pos"]), ref, alt))
    sites = sorted(sites)
    print(f"[1/3] Fetching +-30 bp flanks for {len(sites)} Palsson ins34 sites...", flush=True)
    cache = json.loads(INS34_CACHE.read_text()) if INS34_CACHE.exists() else {}
    todo = [s for s in sites if f"{s[0]}:{s[1]}:{s[2]}:{s[3]}" not in cache]
    batches = [todo[i : i + 50] for i in range(0, len(todo), 50)]

    def worker(batch):
        regs = [f"{c.replace('chr','')}:{max(1, p-30)}..{p+30}:1" for c, p, _, _ in batch]
        seqs = post_ensembl(regs)
        out = {}
        for (c, p, ref, alt), seq in zip(batch, seqs):
            fs = max(1, p - 30)
            out[f"{c}:{p}:{ref}:{alt}"] = {
                "chrom": c, "pos": p, "ref": ref, "alt": alt,
                "flank_start": fs, "flank_end": p + 30, "anchor_idx": p - fs, "seq": seq,
            }
        return out

    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(worker, b) for b in batches]
        for idx, fut in enumerate(as_completed(futs), 1):
            cache.update(fut.result())
            if idx % 15 == 0 or idx == len(batches):
                INS34_CACHE.write_text(json.dumps(cache))
                print(f"  ins34 batches: {idx}/{len(batches)} (cached {len(cache)})", flush=True)
    mm = sum(1 for v in cache.values() if v["seq"][v["anchor_idx"]] != v["ref"])
    print(f"[1/3] Done! {len(cache)} ins34 sites, ref mismatches={mm}", flush=True)


def fetch_pair_seqstats_and_null(pairs):
    if PAIR_GC_CACHE.exists() and SIM_NULL_CACHE.exists():
        d = json.loads(PAIR_GC_CACHE.read_text())
        if len(d) >= len(pairs):
            print(f"[2/3] Pair seqstats ({len(d)}) & sim null already cached", flush=True)
            return
    print(f"[2/3] Fetching GRCh38 sequences for {len(pairs)} conv3p pairs (computing GC, CpG, AT>=85% density, & sim null)...", flush=True)
    cache = json.loads(PAIR_GC_CACHE.read_text()) if PAIR_GC_CACHE.exists() else {}
    todo = [p for p in pairs if p[0] not in cache]
    # Pack batches with <= 35 regions and <= 400 kb total bp
    batches = []
    cur_b, cur_bp = [], 0
    for item in todo:
        bp = item[3] - item[2] + 1
        if cur_b and (len(cur_b) >= 35 or cur_bp + bp > 400000):
            batches.append(cur_b)
            cur_b, cur_bp = [], 0
        cur_b.append(item)
        cur_bp += bp
    if cur_b:
        batches.append(cur_b)
    print(f"  {len(todo)} pairs packed into {len(batches)} Ensembl batches", flush=True)

    sim_dups = {"3": [], "4": []}
    rng = random.Random(2026)

    def worker(b_idx, batch):
        regs = [f"{ch.replace('chr','')}:{ws}..{we}:1" for _, ch, ws, we, _ in batch]
        seqs = post_ensembl(regs)
        stats_out = {}
        sim_local = {"3": [], "4": []}
        lrng = random.Random(10000 + b_idx)
        for (pid, ch, ws, we, sep), seq in zip(batch, seqs):
            n_tot = len(seq)
            n_a = seq.count("A")
            n_t = seq.count("T")
            n_g = seq.count("G")
            n_c = seq.count("C")
            n_acgt = n_a + n_t + n_g + n_c
            gc_frac = (n_g + n_c) / n_acgt if n_acgt else 0.0
            cpg = seq.count("CG")
            exp_cpg = (n_c * n_g / n_acgt) if n_acgt else 1.0
            cpg_oe = cpg / exp_cpg if exp_cpg > 0 else 0.0
            # Non-overlapping 20-bp window AT>=85% fraction
            n_w = n_tot // 20
            at85 = 0
            for j in range(0, n_w * 20, 20):
                w = seq[j : j + 20]
                if w.count("A") + w.count("T") >= 17:
                    at85 += 1
            at85_frac = at85 / n_w if n_w else 0.0
            stats_out[pid] = {
                "bp": n_tot,
                "gc": round(gc_frac, 5),
                "cpg_oe": round(cpg_oe, 5),
                "at85_frac": round(at85_frac, 5),
            }
            # Sample 3 random 4-bp and 3 random 3-bp valid unrepeated left-aligned duplications per pair
            if n_tot > 100:
                for k in (3, 4):
                    got = 0
                    for _ in range(15):
                        if got >= 2:
                            break
                        a0 = lrng.randint(25, n_tot - 30)
                        a_la, ins = left_align_pos(seq, a0, k)
                        if a_la < 15 or a_la + 20 >= n_tot:
                            continue
                        if any(b not in "ACGT" for b in seq[a_la - 10 : a_la + 11]):
                            continue
                        L = seq[: a_la + 1]
                        R = seq[a_la + 1 :]
                        if R[:k] != ins or R[k : 2 * k] == ins or L[-k:] == ins or not is_primitive(ins):
                            continue
                        s21 = seq[a_la - 10 : a_la + 11]
                        gc21 = (s21.count("G") + s21.count("C")) / 21.0
                        # Store -4..-1 | dup(k) | +1..+4 immediately around the duplicated unit
                        # dup starts at a_la + 1, ends at a_la + k
                        ctx = seq[a_la - 3 : a_la + 1 + k + 4]  # len = 4 + k + 4
                        sim_local[str(k)].append((round(gc21, 4), ctx))
                        got += 1
        return stats_out, sim_local

    with ThreadPoolExecutor(max_workers=5) as ex:
        futs = [ex.submit(worker, i, b) for i, b in enumerate(batches)]
        for idx, fut in enumerate(as_completed(futs), 1):
            st_out, sl = fut.result()
            cache.update(st_out)
            sim_dups["3"].extend(sl["3"])
            sim_dups["4"].extend(sl["4"])
            if idx % 20 == 0 or idx == len(batches):
                PAIR_GC_CACHE.write_text(json.dumps(cache))
                print(f"  pair batches: {idx}/{len(batches)} (cached {len(cache)})", flush=True)
    SIM_NULL_CACHE.write_text(json.dumps(sim_dups))
    print(f"[2/3] Done! Pair seqstats={len(cache)}, sim_null 3bp={len(sim_dups['3'])}, 4bp={len(sim_dups['4'])}", flush=True)


def fetch_snv_gc21_sample(pairs):
    if SNV_GC_CACHE.exists():
        d = json.loads(SNV_GC_CACHE.read_text())
        if len(d.get("in_conv3p", [])) >= 2000 and len(d.get("out_conv3p", [])) >= 4500:
            print(f"[3/3] SNV gc21 sample already cached (in={len(d['in_conv3p'])}, out={len(d['out_conv3p'])})", flush=True)
            return
    ivs = defaultdict(list)
    for _, ch, ws, we, _ in pairs:
        ivs[ch].append((ws, we))
    m_conv = merge_intervals(ivs)

    snv_in, snv_out = set(), set()
    with open(DNM_PATH) as f:
        for r in csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t"):
            if len(r["Ref"]) == 1 and len(r["Alt"]) == 1:
                ch, pos = r["Chr"], int(r["pos"])
                if in_intervals(m_conv, ch, pos):
                    snv_in.add((ch, pos))
                else:
                    snv_out.add((ch, pos))
    rng = random.Random(42)
    samp_in = rng.sample(sorted(snv_in), min(2500, len(snv_in)))
    samp_out = rng.sample(sorted(snv_out), min(5000, len(snv_out)))
    print(
        f"[3/3] Fetching 21-bp GC for stratified SNV sample: {len(samp_in)}/{len(snv_in)} in conv3p, "
        f"{len(samp_out)}/{len(snv_out)} outside conv3p...",
        flush=True,
    )

    def fetch_gc_list(coords):
        batches = [coords[i : i + 50] for i in range(0, len(coords), 50)]
        res = []

        def worker(batch):
            regs = [f"{c.replace('chr','')}:{max(1, p-10)}..{p+10}:1" for c, p in batch]
            seqs = post_ensembl(regs)
            out = []
            for (c, p), s in zip(batch, seqs):
                gc21 = (s.count("G") + s.count("C")) / len(s)
                out.append([c, p, round(gc21, 5)])
            return out

        with ThreadPoolExecutor(max_workers=6) as ex:
            futs = [ex.submit(worker, b) for b in batches]
            for idx, fut in enumerate(as_completed(futs), 1):
                res.extend(fut.result())
                if idx % 30 == 0 or idx == len(batches):
                    print(f"  SNV gc21 batches: {idx}/{len(batches)}", flush=True)
        return res

    in_res = fetch_gc_list(samp_in)
    out_res = fetch_gc_list(samp_out)
    payload = {
        "n_pop_in": len(snv_in),
        "n_pop_out": len(snv_out),
        "in_conv3p": in_res,
        "out_conv3p": out_res,
    }
    SNV_GC_CACHE.write_text(json.dumps(payload))
    print(f"[3/3] Done! Saved SNV gc21 sample: in={len(in_res)} (pop={len(snv_in)}), out={len(out_res)} (pop={len(snv_out)})", flush=True)


if __name__ == "__main__":
    pairs = load_gencode_pairs()
    fetch_ins34_flanks()
    fetch_pair_seqstats_and_null(pairs)
    fetch_snv_gc21_sample(pairs)

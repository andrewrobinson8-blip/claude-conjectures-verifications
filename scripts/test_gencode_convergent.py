#!/usr/bin/env python3
"""Test convergent 3' protein-coding gene-end enrichment and maternal bias DIRECTLY on
Iceland (Palsson 2024) and Korea (Kim 2024) DNMs using GENCODE v46 — ZERO gnomAD!"""

import bisect
import csv
import gzip
import json
import math
import zipfile
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path

BASE = Path("data/palsson2024/DecodeGenetics-PalssonEtAl_Nature_2024-8e49794/data")
DNM_PATH = BASE / "DNMs/dnms.tsv"
PROBAND_PATH = BASE / "cohort/proband.info.tsv"
KOREA_PATH = Path("data/korean_moesm3.xlsx")
FLANK_PATH = Path("data/hg38_flanks_ins34.json")
GENCODE_BASIC = Path("data/gencode_basic_v46.txt.gz")
GENCODE_ATTRS = Path("data/gencode_attrs_v46.txt.gz")
AUTOS = {f"chr{i}" for i in range(1, 23)}

def is_primitive(s):
    return not any(len(s) % d == 0 and s[:d] * (len(s)//d) == s for d in range(1, len(s)))

def classify_ins34(info):
    seq, a, ins = info["seq"], info["anchor_idx"], info["alt"][1:]
    k = len(ins)
    L, R = seq[:a + 1], seq[a + 1:]
    if R[:k] != ins:
        return "non_dup_ins34"
    if R[k:2*k] == ins or L[-k:] == ins:
        return "tandem_repeat_dup34"
    if not is_primitive(ins):
        return "periodic_unit_dup34"
    return "unrepeated_dup34"

def fisher_exact_two_sided(a, b, c, d):
    r1, r2 = a + b, c + d
    c1, c2 = a + c, b + d
    n = r1 + r2
    def log_p(x):
        y = r1 - x; z = c1 - x; w = r2 - z
        return (math.lgamma(r1+1) + math.lgamma(r2+1) + math.lgamma(c1+1) + math.lgamma(c2+1)
                - math.lgamma(n+1) - math.lgamma(x+1) - math.lgamma(y+1) - math.lgamma(z+1) - math.lgamma(w+1))
    p_obs = math.exp(log_p(a))
    p_sum = 0.0
    for x in range(max(0, r1 - c2), min(r1, c1) + 1):
        px = math.exp(log_p(x))
        if px <= p_obs * (1.0 + 1e-12):
            p_sum += px
    return min(1.0, p_sum)

def load_gencode_pc_genes():
    # Map transcript_id -> (gene_id, gene_name, gene_type)
    tx_to_gene = {}
    with gzip.open(GENCODE_ATTRS, "rt") as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            gid, gname, gtype, txid = parts[0], parts[1], parts[2], parts[4]
            if gtype == "protein_coding":
                tx_to_gene[txid] = (gid, gname)

    genes = {}  # gid -> {chrom, strand, start, end, name}
    with gzip.open(GENCODE_BASIC, "rt") as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            txid, chrom, strand, txStart, txEnd = parts[1], parts[2], parts[3], int(parts[4]), int(parts[5])
            if chrom not in AUTOS or txid not in tx_to_gene:
                continue
            gid, gname = tx_to_gene[txid]
            if gid not in genes:
                genes[gid] = {"id": gid, "name": gname, "chrom": chrom, "strand": strand, "start": txStart, "end": txEnd}
            else:
                g = genes[gid]
                if txStart < g["start"]: g["start"] = txStart
                if txEnd > g["end"]: g["end"] = txEnd
    return list(genes.values())

def merge_intervals(intervals_by_chr):
    merged = {}
    total_bp = 0
    for ch, ivs in intervals_by_chr.items():
        ivs_s = sorted(ivs)
        m = []
        for s, e in ivs_s:
            if not m or s > m[-1][1]:
                m.append([s, e])
            else:
                if e > m[-1][1]:
                    m[-1][1] = e
        merged[ch] = [(s, e) for s, e in m]
        total_bp += sum(e - s for s, e in m)
    return merged, total_bp

def in_intervals(merged, ch, pos):
    ivs = merged.get(ch)
    if not ivs:
        return False
    # binary search on starts
    idx = bisect.bisect_right(ivs, (pos, 10**12)) - 1
    return idx >= 0 and ivs[idx][0] <= pos <= ivs[idx][1]

def build_convergent_pairs(genes, max_sep=50000, min_overlap=-50000):
    """Find adjacent convergent protein-coding gene pairs (+ gene followed by - gene)."""
    by_chr = defaultdict(list)
    for g in genes:
        by_chr[g["chrom"]].append(g)

    # Standard definition: sort genes by midpoint or start; consecutive non-contained + then - pairs
    adj_pairs = []
    all_nearby_pairs = []
    for ch, glist in by_chr.items():
        # Sort by start
        glist.sort(key=lambda g: (g["start"], g["end"]))
        for i in range(len(glist) - 1):
            g1, g2 = glist[i], glist[i + 1]
            if g1["strand"] == "+" and g2["strand"] == "-":
                sep = g2["start"] - g1["end"]  # positive = intergenic gap between 3' ends, negative = 3' overlap
                adj_pairs.append((ch, g1, g2, sep))
        # Also all (+, -) pairs whose 3' ends meet within [min_overlap, max_sep]
        plus_g = [g for g in glist if g["strand"] == "+"]
        minus_g = [g for g in glist if g["strand"] == "-"]
        for g1 in plus_g:
            for g2 in minus_g:
                if g1["start"] < g2["start"] and g1["end"] < g2["end"]:
                    sep = g2["start"] - g1["end"]
                    if min_overlap <= sep <= max_sep:
                        all_nearby_pairs.append((ch, g1, g2, sep))
    return adj_pairs, all_nearby_pairs

def main():
    genes = load_gencode_pc_genes()
    print(f"Loaded {len(genes)} autosomal protein-coding genes from GENCODE v46.")
    adj_pairs, nearby_pairs = build_convergent_pairs(genes, max_sep=50000, min_overlap=-25000)
    print(f"Adjacent (+ then -) protein-coding pairs: {len(adj_pairs)}")
    for thr in [5000, 10000, 20000, 50000, 100000]:
        n_adj = sum(1 for _, _, _, sep in adj_pairs if sep <= thr)
        print(f"  Adjacent convergent pairs with 3'-to-3' gap <= {thr:6d} bp: {n_adj}")
    print(f"All tail-to-tail (+,-) pairs (-25kb <= sep <= 50kb): {len(nearby_pairs)}")

    # Build genomic masks:
    # 1. Convergent 3' zones: for adjacent convergent pairs with sep <= 50 kb (and sep >= -50 kb),
    #    interval = [min(g1.end, g2.start) - pad, max(g1.end, g2.start) + pad]
    # 2. All protein-coding 3' ends +- pad
    # 3. All protein-coding 5' TSS +- pad (control!)
    # 4. Convergent 3' zones shifted +1 Mb (control!)
    def make_conv_mask(pairs, sep_lo, sep_hi, pad, shift=0):
        ivs = defaultdict(list)
        cnt = 0
        for ch, g1, g2, sep in pairs:
            if sep_lo <= sep <= sep_hi:
                cnt += 1
                lo = min(g1["end"], g2["start"]) - pad + shift
                hi = max(g1["end"], g2["start"]) + pad + shift
                ivs[ch].append((max(1, lo), max(1, hi)))
        m, bp = merge_intervals(ivs)
        return m, bp, cnt

    def make_end_mask(genes, which, pad):
        ivs = defaultdict(list)
        for g in genes:
            pt = (g["end"] if g["strand"] == "+" else g["start"]) if which == "3p" else (g["start"] if g["strand"] == "+" else g["end"])
            ivs[g["chrom"]].append((max(1, pt - pad), pt + pad))
        return merge_intervals(ivs)

    masks = {}
    for sep_hi, pad in [(10000, 5000), (20000, 5000), (50000, 5000), (20000, 2000)]:
        m, bp, cnt = make_conv_mask(adj_pairs, -50000, sep_hi, pad)
        masks[f"conv3p_sep<={sep_hi//1000}kb_pad{pad//1000}kb"] = (m, bp, cnt)
    m_sh, bp_sh, cnt_sh = make_conv_mask(adj_pairs, -50000, 20000, 5000, shift=1000000)
    masks["conv3p_sep<=20kb_SHIFT+1Mb"] = (m_sh, bp_sh, cnt_sh)
    m3, bp3 = make_end_mask(genes, "3p", 5000)
    masks["any_PC_3p_end_+-5kb"] = (m3, bp3, len(genes))
    m5, bp5 = make_end_mask(genes, "5p", 5000)
    masks["any_PC_5p_TSS_+-5kb"] = (m5, bp5, len(genes))

    # Load Iceland DNMs
    flanks = json.loads(FLANK_PATH.read_text())
    pid_tot = Counter()
    pid_ph = Counter()
    snv_sites = {}  # (ch, pos, ref, alt) -> orig
    ins34_sites = defaultdict(list)
    del34_sites = {}

    with open(DNM_PATH) as f:
        for r in csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t"):
            p, orig = r["pid"], r["mut_orig"]
            pid_tot[p] += 1
            if orig in ("father", "mother"):
                pid_ph[p] += 1
            ch, pos, ref, alt = r["Chr"], int(r["pos"]), r["Ref"], r["Alt"]
            lr, la = len(ref), len(alt)
            if lr == 1 and la == 1:
                k = (ch, pos, ref, alt)
                prev = snv_sites.get(k)
                if prev is None or (prev == "unknown" and orig != "unknown"):
                    snv_sites[k] = orig
            elif lr == 1 and la in (4, 5) and alt[0] == ref[0]:
                ins34_sites[f"{ch}:{pos}:{ref}:{alt}"].append(r)
            elif lr in (4, 5) and la == 1 and ref[0] == alt[0]:
                k = (ch, pos, ref, alt)
                prev = del34_sites.get(k)
                if prev is None or (prev == "unknown" and orig != "unknown"):
                    del34_sites[k] = orig

    gt80_pids = {p for p, t in pid_tot.items() if pid_ph[p] / t > 0.80}

    # Build site lists: (ch, pos, orig, in_gt80_orig)
    dup818 = []
    tr_dup34 = []
    nondup_ins34 = []
    for key, rows in ins34_sites.items():
        cat = classify_ins34(flanks[key])
        ch, pos_s, _, _ = key.split(":")
        pos = int(pos_s)
        oset = {r["mut_orig"] for r in rows}
        orig = "mother" if "mother" in oset else ("father" if "father" in oset else "unknown")
        rows80 = [r for r in rows if r["pid"] in gt80_pids]
        o80 = None
        if rows80:
            os80 = {r["mut_orig"] for r in rows80}
            o80 = "mother" if "mother" in os80 else ("father" if "father" in os80 else "unknown")
        item = (ch, pos, orig, o80, key, rows)
        if cat == "unrepeated_dup34": dup818.append(item)
        elif cat == "tandem_repeat_dup34": tr_dup34.append(item)
        elif cat == "non_dup_ins34": nondup_ins34.append(item)

    snv_list = [(ch, pos, orig) for (ch, pos, _, _), orig in snv_sites.items()]
    del34_list = [(ch, pos, orig) for (ch, pos, _, _), orig in del34_sites.items()]

    # Load Korean 81 dups & 56,837 HIGH SNVs
    NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    kor_dup81 = []
    kor_snv = set()
    with zipfile.ZipFile(KOREA_PATH) as z:
        ss = []
        with z.open("xl/sharedStrings.xml") as f:
            for ev, el in ET.iterparse(f, events=("end",)):
                if el.tag == NS + "si":
                    ss.append("".join(t.text or "" for t in el.iter(NS + "t")))
                    el.clear()
        hdr = None; col = {}
        kor_seen = set()
        with z.open("xl/worksheets/sheet2.xml") as f:
            for ev, el in ET.iterparse(f, events=("end",)):
                if el.tag == NS + "row":
                    vals = {}
                    for c in el:
                        k = "".join(ch for ch in c.attrib.get("r", "") if ch.isalpha())
                        v = c.find(NS + "v")
                        vals[k] = "" if v is None else (ss[int(v.text)] if c.attrib.get("t") == "s" else v.text)
                    if hdr is None:
                        hdr = vals; col = {v: k for k, v in vals.items()}
                    else:
                        ch = vals.get(col["chr"], "")
                        if ch in AUTOS:
                            pos = int(vals[col["pos"]])
                            ref, alt = vals[col["ref"]], vals[col["alt"]]
                            cf = vals.get(col["confidence"], "")
                            if len(ref) == 1 and len(alt) == 1 and cf == "HIGH":
                                kor_snv.add((ch, pos, ref, alt))
                            elif len(ref) == 1 and len(alt) in (4, 5) and alt[0] == ref[0]:
                                key = f"{ch}:{pos}:{ref}:{alt}"
                                if key not in kor_seen and classify_ins34(flanks[key]) == "unrepeated_dup34":
                                    kor_seen.add(key)
                                    kor_dup81.append((ch, pos, key, vals.get(col["gnomAD_AF"], "")))
                    el.clear()

    print(f"\n=== ENRICHMENT & PARENT-OF-ORIGIN AT CONVERGENT 3' GENE ENDS (ZERO gnomAD!) ===")
    for mname, (mask, bp, cnt) in masks.items():
        print(f"\n--- Mask: {mname} (n_features={cnt}, span={bp/1e6:.2f} Mb) ---")
        # SNV baseline rate
        snv_in = sum(1 for ch, pos, _ in snv_list if in_intervals(mask, ch, pos))
        snv_f_in = sum(1 for ch, pos, o in snv_list if o == "father" and in_intervals(mask, ch, pos))
        snv_m_in = sum(1 for ch, pos, o in snv_list if o == "mother" and in_intervals(mask, ch, pos))
        snv_frac = snv_in / len(snv_list)
        print(f"  Iceland SNVs (n={len(snv_list):6d}): IN={snv_in:5d} ({100*snv_frac:5.2f}%) | IN pat%={100*snv_f_in/(snv_f_in+snv_m_in):.2f}% (F={snv_f_in}, M={snv_m_in})")

        for cname, clist in [
            ("Iceland dup818", dup818),
            ("Iceland tr_dup34", tr_dup34),
            ("Iceland nondup34", nondup_ins34),
        ]:
            in_items = [x for x in clist if in_intervals(mask, x[0], x[1])]
            out_items = [x for x in clist if not in_intervals(mask, x[0], x[1])]
            n_in = len(in_items); n_tot = len(clist)
            enrich = (n_in / n_tot) / snv_frac if snv_frac > 0 else 0
            p_enr = fisher_exact_two_sided(n_in, n_tot - n_in, snv_in, len(snv_list) - snv_in)
            fi = sum(1 for x in in_items if x[2] == "father")
            mi = sum(1 for x in in_items if x[2] == "mother")
            fo = sum(1 for x in out_items if x[2] == "father")
            mo = sum(1 for x in out_items if x[2] == "mother")
            p_ori = fisher_exact_two_sided(fi, mi, fo, mo)
            pfi = 100 * fi / (fi + mi) if (fi + mi) else 0
            pfo = 100 * fo / (fo + mo) if (fo + mo) else 0
            # Also >80% phased children
            fi80 = sum(1 for x in in_items if x[3] == "father")
            mi80 = sum(1 for x in in_items if x[3] == "mother")
            fo80 = sum(1 for x in out_items if x[3] == "father")
            mo80 = sum(1 for x in out_items if x[3] == "mother")
            p_ori80 = fisher_exact_two_sided(fi80, mi80, fo80, mo80)
            pfi80 = 100 * fi80 / (fi80 + mi80) if (fi80 + mi80) else 0
            print(f"  {cname:16s} (n={n_tot:4d}): IN={n_in:3d} ({100*n_in/n_tot:5.2f}%, {enrich:4.2f}x vs SNV, P={p_enr:.2e}) | "
                  f"IN F={fi:2d} M={mi:2d} (pat={pfi:5.1f}%) vs OUT pat={pfo:5.1f}% (P={p_ori:.2e}) | "
                  f">80%: IN F={fi80:2d} M={mi80:2d} (pat={pfi80:5.1f}%, P={p_ori80:.2e})")

        # del_3_4bp
        d_in = [x for x in del34_list if in_intervals(mask, x[0], x[1])]
        d_out = [x for x in del34_list if not in_intervals(mask, x[0], x[1])]
        dfi = sum(1 for x in d_in if x[2] == "father"); dmi = sum(1 for x in d_in if x[2] == "mother")
        dfo = sum(1 for x in d_out if x[2] == "father"); dmo = sum(1 for x in d_out if x[2] == "mother")
        p_denr = fisher_exact_two_sided(len(d_in), len(del34_list)-len(d_in), snv_in, len(snv_list)-snv_in)
        p_dori = fisher_exact_two_sided(dfi, dmi, dfo, dmo)
        print(f"  Iceland del34    (n={len(del34_list):4d}): IN={len(d_in):3d} ({100*len(d_in)/len(del34_list):5.2f}%, {(len(d_in)/len(del34_list))/snv_frac:4.2f}x vs SNV, P={p_denr:.2e}) | "
              f"IN F={dfi:2d} M={dmi:2d} (pat={100*dfi/(dfi+dmi) if dfi+dmi else 0:5.1f}%) vs OUT pat={100*dfo/(dfo+dmo):5.1f}% (P={p_dori:.2e})")

        # Korea dup81 vs Korea SNVs
        ksnv_in = sum(1 for ch, pos, _, _ in kor_snv if in_intervals(mask, ch, pos))
        kdup_in = sum(1 for ch, pos, _, _ in kor_dup81 if in_intervals(mask, ch, pos))
        kfrac = ksnv_in / len(kor_snv)
        kenr = (kdup_in / len(kor_dup81)) / kfrac if kfrac > 0 else 0
        kp = fisher_exact_two_sided(kdup_in, len(kor_dup81) - kdup_in, ksnv_in, len(kor_snv) - ksnv_in)
        print(f"  Korea dup81      (n={len(kor_dup81):4d}): IN={kdup_in:3d} ({100*kdup_in/len(kor_dup81):5.2f}%, {kenr:4.2f}x vs K-SNV {100*kfrac:.2f}%, P={kp:.2e})")

    # Maternal age specifically inside vs outside conv3p_sep<=20kb_pad5kb!
    print("\n=== MATERNAL AGE INSIDE vs OUTSIDE CONVERGENT 3' ZONES (sep<=20kb, +-5kb) ===")
    proband_age = {}
    with open(PROBAND_PATH) as f:
        for r in csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t"):
            proband_age[(r["pid"], r["ptype"])] = float(r["paab"])
    mask_c20 = masks["conv3p_sep<=20kb_pad5kb"][0]
    for lbl, cond in [("Maternal dup818 IN conv3'", True), ("Maternal dup818 OUT conv3'", False)]:
        ages = [proband_age[(r["pid"], "M")] for ch, pos, orig, _, _, rows in dup818
                if in_intervals(mask_c20, ch, pos) == cond
                for r in rows if r["mut_orig"] == "mother" and (r["pid"], "M") in proband_age]
        if ages:
            m = sum(ages) / len(ages)
            sd = math.sqrt(sum((x - m)**2 for x in ages) / (len(ages) - 1)) if len(ages) > 1 else 0
            print(f"  {lbl:30s}: mean={m:.2f} yr (SD={sd:.2f}, SE={sd/math.sqrt(len(ages)):.2f}, n={len(ages)})")

if __name__ == "__main__":
    main()

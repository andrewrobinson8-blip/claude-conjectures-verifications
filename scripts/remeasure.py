#!/usr/bin/env python3
"""Independent re-measurement of Claude Conjecture #152 from raw Icelandic (Palsson et al.,
Zenodo 14025565) and Korean (Kim et al., PMC11429951 Additional file 3) DNM datasets,
GRCh38 flanking sequences, and GENCODE v46 gene annotations — without using gnomAD.

Prerequisites (created by scripts/fetch_hg38_flanks.py and UCSC GENCODE v46 download):
  - data/palsson2024/DecodeGenetics-PalssonEtAl_Nature_2024-8e49794/data/DNMs/dnms.tsv
  - data/palsson2024/DecodeGenetics-PalssonEtAl_Nature_2024-8e49794/data/cohort/proband.info.tsv
  - data/palsson2024/DecodeGenetics-PalssonEtAl_Nature_2024-8e49794/data/oNCOs/oNCOs.tsv
  - data/korean_moesm3.xlsx
  - data/hg38_flanks_ins34.json
  - data/gencode_basic_v46.txt.gz
  - data/gencode_attrs_v46.txt.gz
"""

import bisect
import csv
import gzip
import json
import math
import random
import zipfile
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path

BASE = Path("data/palsson2024/DecodeGenetics-PalssonEtAl_Nature_2024-8e49794/data")
DNM_PATH = BASE / "DNMs/dnms.tsv"
PROBAND_PATH = BASE / "cohort/proband.info.tsv"
ONCO_PATH = BASE / "oNCOs/oNCOs.tsv"
KOREA_PATH = Path("data/korean_moesm3.xlsx")
FLANK_PATH = Path("data/hg38_flanks_ins34.json")
GENCODE_BASIC = Path("data/gencode_basic_v46.txt.gz")
GENCODE_ATTRS = Path("data/gencode_attrs_v46.txt.gz")
AUTOS = {f"chr{i}" for i in range(1, 23)}


# ---------- Exact statistical helpers ----------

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


def wilson_ci(k, n, z=1.959963984540054):
    if n == 0:
        return (0.0, 0.0)
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / denom
    return (max(0.0, center - half), min(1.0, center + half))


def rate_ratio_ci(k1, n1, k2, n2, z=1.959963984540054):
    """Relative risk (k1/n1) / (k2/n2) with Katz log-normal 95% CI."""
    if k1 == 0 or k2 == 0:
        return (0.0, 0.0, 0.0)
    rr = (k1 / n1) / (k2 / n2)
    se = math.sqrt((1.0 / k1) - (1.0 / n1) + (1.0 / k2) - (1.0 / n2))
    return (rr, rr * math.exp(-z * se), rr * math.exp(z * se))


# ---------- Sequence classification ----------

def is_primitive(s):
    """True iff s is not a tandem repeat of a shorter substring (excludes AAA, AAAA, ACAC)."""
    n = len(s)
    for d in range(1, n):
        if n % d == 0 and s[:d] * (n // d) == s:
            return False
    return True


def classify_ins34(info):
    """Classify a left-aligned 3-4 bp insertion against +-30 bp hg38 reference flank."""
    seq = info["seq"]
    a = info["anchor_idx"]
    ins = info["alt"][1:]
    k = len(ins)
    L = seq[:a + 1]
    R = seq[a + 1:]
    if R[:k] != ins:
        return "non_dup_ins34"
    if R[k:2*k] == ins or L[-k:] == ins:
        return "tandem_repeat_dup34"
    if not is_primitive(ins):
        return "periodic_unit_dup34"
    return "unrepeated_dup34"


# ---------- Interval & GENCODE helpers ----------

def load_gencode_pc_genes():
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
            txid, ch, st, s, e = p[1], p[2], p[3], int(p[4]), int(p[5])
            if ch not in AUTOS or txid not in tx_to_gene:
                continue
            gid, gname = tx_to_gene[txid]
            if gid not in genes:
                genes[gid] = {"id": gid, "name": gname, "chrom": ch, "strand": st, "start": s, "end": e}
            else:
                g = genes[gid]
                if s < g["start"]: g["start"] = s
                if e > g["end"]: g["end"] = e
    return list(genes.values())


def merge_intervals(ivs_by_chr):
    merged = {}
    bp = 0
    for ch, ivs in ivs_by_chr.items():
        m = []
        for s, e in sorted(ivs):
            if not m or s > m[-1][1]:
                m.append([s, e])
            elif e > m[-1][1]:
                m[-1][1] = e
        merged[ch] = [(s, e) for s, e in m]
        bp += sum(e - s for s, e in m)
    return merged, bp


def in_intervals(merged, ch, pos):
    ivs = merged.get(ch)
    if not ivs:
        return False
    idx = bisect.bisect_right(ivs, (pos, 10**12)) - 1
    return idx >= 0 and ivs[idx][0] <= pos <= ivs[idx][1]


def load_korean_sheet2a(flanks):
    NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    auto_rows = 0
    blank_rows = 0
    iids = set()
    conf_vclass = Counter()
    high_snvs = set()
    ins34_sites = defaultdict(list)
    with zipfile.ZipFile(KOREA_PATH) as z:
        ss = []
        with z.open("xl/sharedStrings.xml") as f:
            for ev, el in ET.iterparse(f, events=("end",)):
                if el.tag == NS + "si":
                    ss.append("".join(t.text or "" for t in el.iter(NS + "t")))
                    el.clear()
        hdr = None; col = {}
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
                        if ch == "":
                            blank_rows += 1
                        elif ch in AUTOS:
                            auto_rows += 1
                            iids.add(vals.get(col["vcf_iid"], ""))
                            cf = vals.get(col["confidence"], "")
                            vc = vals.get(col["variant_class"], "")
                            conf_vclass[(cf, vc)] += 1
                            pos = int(vals[col["pos"]])
                            ref, alt = vals[col["ref"]], vals[col["alt"]]
                            if len(ref) == 1 and len(alt) == 1 and cf == "HIGH":
                                high_snvs.add((ch, pos, ref, alt))
                            elif len(ref) == 1 and len(alt) in (4, 5) and alt[0] == ref[0]:
                                ins34_sites[f"{ch}:{pos}:{ref}:{alt}"].append(vals)
                    el.clear()
    dup81 = {k: v for k, v in ins34_sites.items() if classify_ins34(flanks[k]) == "unrepeated_dup34"}
    return {
        "auto_rows": auto_rows,
        "blank_rows": blank_rows,
        "n_children": len(iids),
        "conf_vclass": conf_vclass,
        "high_snvs": high_snvs,
        "ins34_sites": ins34_sites,
        "dup81": dup81,
    }


def main():
    flanks = json.loads(FLANK_PATH.read_text())

    # ================================================================
    # 1. AUDIT BASIC COUNTS OF dnms.tsv & proband.info.tsv
    # ================================================================
    proband_pids = set()
    proband_age = {}
    with open(PROBAND_PATH) as f:
        for r in csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t"):
            proband_pids.add(r["pid"])
            proband_age[(r["pid"], r["ptype"])] = float(r["paab"])

    total_rows = 0
    chrs = Counter()
    mut_origs = Counter()
    mut_classes = Counter()
    pid_tot = Counter()
    pid_ph = Counter()
    snv_calls = 0
    snv_sites = {}
    ins34_rows = defaultdict(list)
    by_len_calls = defaultdict(Counter)
    by_len_sites = defaultdict(dict)
    snv_ages = {"mother": [], "father": []}

    with open(DNM_PATH) as f:
        for r in csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t"):
            total_rows += 1
            ch, pos, ref, alt = r["Chr"], int(r["pos"]), r["Ref"], r["Alt"]
            pid, orig, mclass = r["pid"], r["mut_orig"], r["mut_class"]
            chrs[ch] += 1
            mut_origs[orig] += 1
            mut_classes[mclass] += 1
            pid_tot[pid] += 1
            if orig in ("father", "mother"):
                pid_ph[pid] += 1

            lr, la = len(ref), len(alt)
            site_k = (ch, pos, ref, alt)
            if lr == 1 and la == 1:
                snv_calls += 1
                prev = snv_sites.get(site_k)
                if prev is None or (prev == "unknown" and orig != "unknown"):
                    snv_sites[site_k] = orig
                by_len_calls["SNV"][orig] += 1
                if orig == "mother" and (pid, "M") in proband_age:
                    snv_ages["mother"].append(proband_age[(pid, "M")])
                elif orig == "father" and (pid, "P") in proband_age:
                    snv_ages["father"].append(proband_age[(pid, "P")])
            elif lr == 1 and la > 1 and alt[0] == ref[0]:
                d = la - 1
                cat = f"ins_{d}" if d <= 6 else "ins_7+"
                by_len_calls[cat][orig] += 1
                prev = by_len_sites[cat].get(site_k)
                if prev is None or (prev == "unknown" and orig != "unknown"):
                    by_len_sites[cat][site_k] = orig
                if d in (3, 4):
                    ins34_rows[f"{ch}:{pos}:{ref}:{alt}"].append(r)
            elif lr > 1 and la == 1 and ref[0] == alt[0]:
                d = lr - 1
                cat = f"del_{d}" if d <= 6 else "del_7+"
                by_len_calls[cat][orig] += 1
                prev = by_len_sites[cat].get(site_k)
                if prev is None or (prev == "unknown" and orig != "unknown"):
                    by_len_sites[cat][site_k] = orig
            else:
                by_len_calls["complex"][orig] += 1
                prev = by_len_sites["complex"].get(site_k)
                if prev is None or (prev == "unknown" and orig != "unknown"):
                    by_len_sites["complex"][site_k] = orig

    gt80_pids = {p for p, t in pid_tot.items() if pid_ph[p] / t > 0.80}

    print("=" * 78)
    print("1. ICELANDIC DATASET (Palsson et al., Zenodo 14025565) BASIC COUNTS")
    print("=" * 78)
    print(f"Total DNM rows: {total_rows:,} across {len(chrs)} autosomes (chr1-chr22)")
    print(f"Unique probands in dnms.tsv: {len(pid_tot):,} (header comment says 9652; proband.info.tsv has {len(proband_pids):,}, {len(proband_pids - set(pid_tot))} absent from dnms.tsv)")
    print(f"Children with >80% DNMs phased: {len(gt80_pids):,} / {len(pid_tot):,} ({100*len(gt80_pids)/len(pid_tot):.2f}%)")
    print(f"SNV calls: {snv_calls:,} | unique SNV alleles: {len(snv_sites):,} | unique SNV positions: {len({(c,p) for c,p,_,_ in snv_sites}):,}")
    print(f"Indel calls (mut_class=='Indel'): {mut_classes['Indel']:,}")
    print(f"Overall mut_orig: father={mut_origs['father']:,}, mother={mut_origs['mother']:,}, unknown={mut_origs['unknown']:,}")

    # ================================================================
    # 2. 3-4 BP INSERTION CLASSIFICATION & 818 SITE VERIFICATION
    # ================================================================
    print("\n" + "=" * 78)
    print("2. 3-4 BP INSERTION CLASSIFICATION (hg38 +-30 bp FLANKS)")
    print("=" * 78)
    cats = defaultdict(list)
    for k, rows in ins34_rows.items():
        cats[classify_ins34(flanks[k])].append((k, rows))

    for cat in ["unrepeated_dup34", "periodic_unit_dup34", "tandem_repeat_dup34", "non_dup_ins34"]:
        items = cats[cat]
        n_sites = len(items)
        n_calls = sum(len(rows) for _, rows in items)
        sc = Counter()
        for _, rows in items:
            oset = {r["mut_orig"] for r in rows}
            sc["mother" if "mother" in oset else ("father" if "father" in oset else "unknown")] += 1
        ph = sc["father"] + sc["mother"]
        lo, hi = wilson_ci(sc["father"], ph)
        n3 = sum(1 for k, _ in items if len(k.split(":")[3]) - 1 == 3)
        n4 = n_sites - n3
        print(f"  {cat:22s}: {n_sites:4d} sites (3bp={n3:3d}, 4bp={n4:4d}; {n_calls:4d} calls) | "
              f"site F={sc['father']:3d}, M={sc['mother']:3d}, U={sc['unknown']:3d} | "
              f"pat={100*sc['father']/ph:5.2f}% (95% CI {100*lo:.1f}-{100*hi:.1f}%)")

    # Exact reconciliation with Conjecture #152
    dup818 = dict(cats["unrepeated_dup34"])
    site_orig_818 = {}
    site_orig_818_gt80 = {}
    for k, rows in dup818.items():
        oset = {r["mut_orig"] for r in rows}
        site_orig_818[k] = "mother" if "mother" in oset else ("father" if "father" in oset else "unknown")
        sub80 = [r for r in rows if r["pid"] in gt80_pids]
        if sub80:
            os80 = {r["mut_orig"] for r in sub80}
            site_orig_818_gt80[k] = "mother" if "mother" in os80 else ("father" if "father" in os80 else "unknown")

    sc818 = Counter(site_orig_818.values())
    sc818_80 = Counter(site_orig_818_gt80.values())
    print(f"\n818 sites total (site-level): F={sc818['father']}, M={sc818['mother']}, U={sc818['unknown']}")
    print(f"Conjecture #152 outside (740 sites): F=244, M=107, U=389 -> implied inside (78 sites): "
          f"F={sc818['father']-244}, M={sc818['mother']-107}, U={sc818['unknown']-389}")
    print(f"Exact Fisher P (1 F, 41 M vs 244 F, 107 M): {fisher_exact_two_sided(1, 41, 244, 107):.3e}")
    print(f"Exact Fisher P (4 F, 41 M vs 244 F, 107 M): {fisher_exact_two_sided(4, 41, 244, 107):.3e} (matches Conjecture #152's P <= 2.04e-15)")
    print(f"818 sites in 2,037 >80%-phased children (site-level): total={len(site_orig_818_gt80)}, "
          f"F={sc818_80['father']}, M={sc818_80['mother']}, U={sc818_80['unknown']}")

    # ================================================================
    # 3. DE NOVO CLUSTERING OF THE 818 SITES (ZERO gnomAD)
    # ================================================================
    print("\n" + "=" * 78)
    print("3. PURELY DE NOVO CLUSTERING OF THE 818 SITES (NO gnomAD)")
    print("=" * 78)
    dup_by_chr = defaultdict(list)
    for k in dup818:
        ch, pos_s, _, _ = k.split(":")
        dup_by_chr[ch].append((int(pos_s), k, site_orig_818[k], site_orig_818_gt80.get(k)))
    for ch in dup_by_chr:
        dup_by_chr[ch].sort()

    snv_pos_all = [(ch, pos) for ch, pos, _, _ in snv_sites]
    rng = random.Random(42)

    for gap in [1000, 2000, 5000, 10000, 20000]:
        clusts = []
        in_s, out_s = [], []
        for ch, lst in dup_by_chr.items():
            cur = []
            for it in lst:
                if not cur or it[0] - cur[-1][0] <= gap:
                    cur.append(it)
                else:
                    if len(cur) >= 2:
                        clusts.append((ch, cur)); in_s.extend(cur)
                    else:
                        out_s.extend(cur)
                    cur = [it]
            if len(cur) >= 2:
                clusts.append((ch, cur)); in_s.extend(cur)
            else:
                out_s.extend(cur)

        ci = Counter(x[2] for x in in_s)
        co = Counter(x[2] for x in out_s)
        ci80 = Counter(x[3] for x in in_s if x[3] is not None)
        co80 = Counter(x[3] for x in out_s if x[3] is not None)
        p_all = fisher_exact_two_sided(ci["father"], ci["mother"], co["father"], co["mother"])
        p_80 = fisher_exact_two_sided(ci80["father"], ci80["mother"], co80["father"], co80["mother"])
        phi = ci["father"] + ci["mother"]
        lo, hi = wilson_ci(ci["father"], phi)

        # 500 permutations of 818 random SNV sites
        n_perm = 500
        null_c, null_s = [], []
        for _ in range(n_perm):
            samp = rng.sample(snv_pos_all, 818)
            bc = defaultdict(list)
            for c, p in samp: bc[c].append(p)
            nc, ns = 0, 0
            for c, ps in bc.items():
                ps.sort()
                cur = []
                for p in ps:
                    if not cur or p - cur[-1] <= gap: cur.append(p)
                    else:
                        if len(cur) >= 2: nc += 1; ns += len(cur)
                        cur = [p]
                if len(cur) >= 2: nc += 1; ns += len(cur)
            null_c.append(nc); null_s.append(ns)
        emp_p = (sum(1 for x in null_s if x >= len(in_s)) + 1) / (n_perm + 1)
        print(f"  gap<={gap:5d}bp: {len(clusts):2d} clust ({len(in_s):2d} sites) vs SNV null {sum(null_s)/n_perm:4.2f} sites "
              f"(emp P={emp_p:.4f}) | IN F={ci['father']:2d} M={ci['mother']:2d} U={ci['unknown']:2d} "
              f"(pat={100*ci['father']/phi if phi else 0:4.1f}%, CI {100*lo:.1f}-{100*hi:.1f}%, P={p_all:.2e}) | "
              f">80%: F={ci80['father']} M={ci80['mother']} (P={p_80:.2e})")

    # ================================================================
    # 4. GENCODE v46 CONVERGENT 3' GENE ENDS (ZERO gnomAD, ICELAND + KOREA)
    # ================================================================
    print("\n" + "=" * 78)
    print("4. GENCODE v46 CONVERGENT 3' GENE-END TEST (NO gnomAD; ICELAND + KOREA)")
    print("=" * 78)
    genes = load_gencode_pc_genes()
    by_chr_g = defaultdict(list)
    for g in genes:
        by_chr_g[g["chrom"]].append(g)
    adj_conv = []
    for ch, gl in by_chr_g.items():
        gl.sort(key=lambda g: (g["start"], g["end"]))
        for i in range(len(gl) - 1):
            g1, g2 = gl[i], gl[i + 1]
            if g1["strand"] == "+" and g2["strand"] == "-":
                adj_conv.append((ch, g1, g2, g2["start"] - g1["end"]))
    print(f"Autosomal protein-coding genes: {len(genes):,}; adjacent convergent pairs (sep<=10kb): "
          f"{sum(1 for _,_,_,s in adj_conv if s <= 10000):,} (Conjecture #152: 2,709)")

    def make_conv_mask(sep_hi, pad, shift=0):
        ivs = defaultdict(list)
        cnt = 0
        for ch, g1, g2, sep in adj_conv:
            if -50000 <= sep <= sep_hi:
                cnt += 1
                ivs[ch].append((max(1, min(g1["end"], g2["start"]) - pad + shift),
                                max(1, max(g1["end"], g2["start"]) + pad + shift)))
        m, bp = merge_intervals(ivs)
        return m, bp, cnt

    kor = load_korean_sheet2a(flanks)
    print(f"\nKorean dataset (Kim et al., sheet 2A): {kor['auto_rows']:,} autosomal calls (+{kor['blank_rows']:,} blank rows), "
          f"{kor['n_children']} children | HIGH SNP={kor['conf_vclass'][('HIGH','SNP')]:,}, "
          f"MED INDEL={kor['conf_vclass'][('MEDIUM','INDEL')]:,}, MED SNP={kor['conf_vclass'][('MEDIUM','SNP')]} | "
          f"unrepeated dup34={len(kor['dup81'])} sites")

    # Build masks for reporting
    m_end3, bp_e3 = merge_intervals({ch: [(max(1, (g["end"] if g["strand"]=="+" else g["start"])-5000),
                                           (g["end"] if g["strand"]=="+" else g["start"])+5000) for g in gl]
                                     for ch, gl in by_chr_g.items()})
    m_end5, bp_e5 = merge_intervals({ch: [(max(1, (g["start"] if g["strand"]=="+" else g["end"])-5000),
                                           (g["start"] if g["strand"]=="+" else g["end"])+5000) for g in gl]
                                     for ch, gl in by_chr_g.items()})
    masks = [
        ("conv3p_sep<=10kb_pad5kb", *make_conv_mask(10000, 5000)),
        ("conv3p_sep<=20kb_pad2kb", *make_conv_mask(20000, 2000)),
        ("conv3p_sep<=20kb_pad5kb", *make_conv_mask(20000, 5000)),
        ("conv3p_sep<=20kb_SHIFT+1Mb", *make_conv_mask(20000, 5000, shift=1000000)),
        ("any_PC_3p_end_+-5kb", m_end3, bp_e3, len(genes)),
        ("any_PC_5p_TSS_+-5kb", m_end5, bp_e5, len(genes)),
    ]

    snv_keys = list(snv_sites.keys())
    kor_snv_keys = list(kor["high_snvs"])
    kor_dup_coords = [(k.split(":")[0], int(k.split(":")[1])) for k in kor["dup81"]]

    for mname, mask, bp, cnt in masks:
        snv_in = sum(1 for ch, pos, _, _ in snv_keys if in_intervals(mask, ch, pos))
        snv_f = sum(1 for (ch, pos, _, _), o in snv_sites.items() if o == "father" and in_intervals(mask, ch, pos))
        snv_m = sum(1 for (ch, pos, _, _), o in snv_sites.items() if o == "mother" and in_intervals(mask, ch, pos))

        d_in = [k for k in dup818 if in_intervals(mask, k.split(":")[0], int(k.split(":")[1]))]
        d_out = [k for k in dup818 if not in_intervals(mask, k.split(":")[0], int(k.split(":")[1]))]
        rr, rlo, rhi = rate_ratio_ci(len(d_in), len(dup818), snv_in, len(snv_keys))
        p_enr = fisher_exact_two_sided(len(d_in), len(dup818) - len(d_in), snv_in, len(snv_keys) - snv_in)
        fi = sum(1 for k in d_in if site_orig_818[k] == "father")
        mi = sum(1 for k in d_in if site_orig_818[k] == "mother")
        fo = sum(1 for k in d_out if site_orig_818[k] == "father")
        mo = sum(1 for k in d_out if site_orig_818[k] == "mother")
        p_ori = fisher_exact_two_sided(fi, mi, fo, mo)
        fi80 = sum(1 for k in d_in if site_orig_818_gt80.get(k) == "father")
        mi80 = sum(1 for k in d_in if site_orig_818_gt80.get(k) == "mother")
        fo80 = sum(1 for k in d_out if site_orig_818_gt80.get(k) == "father")
        mo80 = sum(1 for k in d_out if site_orig_818_gt80.get(k) == "mother")
        p_ori80 = fisher_exact_two_sided(fi80, mi80, fo80, mo80)

        # Korea
        ksnv_in = sum(1 for ch, pos, _, _ in kor_snv_keys if in_intervals(mask, ch, pos))
        kdup_in = sum(1 for ch, pos in kor_dup_coords if in_intervals(mask, ch, pos))
        krr, klo, khi = rate_ratio_ci(kdup_in, len(kor_dup_coords), ksnv_in, len(kor_snv_keys))
        kp = fisher_exact_two_sided(kdup_in, len(kor_dup_coords) - kdup_in, ksnv_in, len(kor_snv_keys) - ksnv_in)

        print(f"\n  [{mname}] ({bp/1e6:.2f} Mb, {cnt} features)")
        print(f"    Iceland SNVs  : {snv_in:5d}/{len(snv_keys)} ({100*snv_in/len(snv_keys):.2f}%) | pat={100*snv_f/(snv_f+snv_m):.1f}%")
        print(f"    Iceland dup818: {len(d_in):5d}/818 ({100*len(d_in)/818:.2f}%) | RR={rr:.2f}x (95% CI {rlo:.2f}-{rhi:.2f}, P={p_enr:.2e}) | "
              f"IN F={fi} M={mi} (pat={100*fi/(fi+mi) if fi+mi else 0:.1f}%) vs OUT pat={100*fo/(fo+mo):.1f}% (P={p_ori:.2e}) | "
              f">80%: F={fi80} M={mi80} (P={p_ori80:.2e})")
        print(f"    Korea dup81   : {kdup_in:5d}/81  ({100*kdup_in/81:.2f}%) | RR={krr:.2f}x (95% CI {klo:.2f}-{khi:.2f}, P={kp:.2e}) vs K-SNV {100*ksnv_in/len(kor_snv_keys):.2f}%")

    # ================================================================
    # 5. oNCO OVERLAP & PARENTAL AGE
    # ================================================================
    print("\n" + "=" * 78)
    print("5. oNCO OVERLAP & PARENTAL AGE")
    print("=" * 78)
    oncos = defaultdict(list)
    with open(ONCO_PATH) as f:
        for r in csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t"):
            oncos[(r["pid"], r["Chr"])].append((int(r["Begin"]), int(r["End"]), r["ptype"]))
    hits = Counter()
    for k, rows in dup818.items():
        ch, pos_s, _, _ = k.split(":"); pos = int(pos_s)
        for r in rows:
            for b, e, pt in oncos.get((r["pid"], ch), []):
                if b - 10000 <= pos <= e + 10000:
                    hits[(r["mut_orig"], pt)] += 1
    print(f"dup818 calls within +-10 kb of same-proband oNCO: {dict(hits)} (total={sum(hits.values())}/833)")
    for orig, pt in [("mother", "M"), ("father", "P")]:
        ad = [proband_age[(r["pid"], pt)] for rows in dup818.values() for r in rows
              if r["mut_orig"] == orig and (r["pid"], pt) in proband_age]
        asnv = snv_ages[orig]
        md = sum(ad)/len(ad); sd = math.sqrt(sum((x-md)**2 for x in ad)/(len(ad)-1))
        print(f"  Mean {orig} age: dup818={md:.2f} yr (SE={sd/math.sqrt(len(ad)):.2f}, n={len(ad)}) vs SNVs={sum(asnv)/len(asnv):.2f} yr (n={len(asnv)})")

if __name__ == "__main__":
    main()

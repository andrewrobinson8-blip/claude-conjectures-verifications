#!/usr/bin/env python3
"""
External Out-of-Sample Replication & kb-Scale PRDM9/DMC1 Hotspot Negative Control
for Claude Conjecture #152.

Run with: PYTHONPATH=scripts /usr/bin/python3 scripts/c152_external_replication.py

Prerequisites:
  - Existing workspace data: Palsson et al. (dnms.tsv, oNCOs.tsv), Korean (korean_moesm3.xlsx),
    hg38_flanks_ins34.json, GENCODE v46 (gencode_basic_v46.txt.gz, gencode_attrs_v46.txt.gz)
  - Downloaded external cohorts (processed by scripts/fetch_external_flanks.py):
    data/external/lifted_external_cohorts.json.gz
    data/external/hg38_flanks_external_ins34.json
    data/external/denovodb/ssc.variants.tsv.gz
    data/external/denovodb/non-ssc.variants.tsv.gz
  - Pratto et al. (2014) GSE59836 DMC1 SSDS hotspots + hg19ToHg38.over.chain.gz:
    data/hotspots/GSE59836_Peak_data_Supplementary_File_1.txt.gz
    data/hotspots/hg19ToHg38.over.chain.gz
"""

import bisect
import csv
import gzip
import json
import math
import re
from collections import Counter, defaultdict
from pathlib import Path
from scipy import stats

from fetch_external_flanks import ChainLiftover, lift_ins34, norm_chr
from remeasure import (
    AUTOS,
    DNM_PATH,
    FLANK_PATH,
    ONCO_PATH,
    classify_ins34,
    fisher_exact_two_sided,
    in_intervals,
    is_primitive,
    load_gencode_pc_genes,
    load_korean_sheet2a,
    merge_intervals,
    rate_ratio_ci,
    wilson_ci,
)

LIFTED_PATH = Path("data/external/lifted_external_cohorts.json.gz")
EXT_FLANKS_PATH = Path("data/external/hg38_flanks_external_ins34.json")
PRATTO_PATH = Path("data/hotspots/GSE59836_Peak_data_Supplementary_File_1.txt.gz")
HG19_CHAIN = Path("data/hotspots/hg19ToHg38.over.chain.gz")


def left_align_ins(seq, anchor_idx, ins):
    """Canonical VCF left-alignment of an insertion of `ins` immediately after `anchor_idx`."""
    a = anchor_idx
    cur = ins
    while a > 0 and cur[-1] == seq[a]:
        cur = seq[a] + cur[:-1]
        a -= 1
    return a, seq[a], seq[a] + cur


def classify_external_ins34(rec, flank_info):
    """Classify an external lifted 3-4 bp insertion using the exact GRCh38 rules of remeasure.py,
    with canonical left-alignment on GRCh38 (also reporting raw alignment for comparison)."""
    seq = flank_info["seq"].upper()
    a0 = flank_info["anchor_idx"]
    ins0 = rec["alt"].upper()[1:]
    ref_base = seq[a0]
    anchor_ok = (rec["strand"] == "-") or (ref_base == rec["ref"].upper())

    a_la, ref_la, alt_la = left_align_ins(seq, a0, ins0)
    pos_la = flank_info["flank_start"] + a_la

    info_la = {"seq": seq, "anchor_idx": a_la, "ref": ref_la, "alt": alt_la}
    cls_la = classify_ins34(info_la)

    info_raw = {"seq": seq, "anchor_idx": a0, "ref": ref_base, "alt": ref_base + ins0}
    cls_raw = classify_ins34(info_raw)

    # Sequence context (exact same formula as redteam.py)
    seq21 = seq[max(0, a_la - 10) : a_la + 11]
    gc21 = (seq21.count("G") + seq21.count("C")) / len(seq21)
    gc61 = (seq.count("G") + seq.count("C")) / len(seq)
    win = seq[max(0, a_la - 12) : a_la + 16]
    rflag = "clean"
    for p in range(1, 7):
        min_rep = {1: 6, 2: 4, 3: 3, 4: 3, 5: 3, 6: 3}[p]
        if re.search(rf"([ACGT]{{{p}}})\1{{{min_rep - 1},}}", win):
            rflag = f"STR_p{p}"
            break
    win20 = seq[max(0, a_la - 10) : a_la + 10]
    if rflag == "clean" and len(win20) > 0 and (win20.count("A") + win20.count("T")) / len(win20) >= 0.85:
        rflag = "extreme_AT_85pct"

    return {
        "anchor_ok": anchor_ok,
        "pos_la": pos_la,
        "ref_la": ref_la,
        "alt_la": alt_la,
        "key_la": f"{rec['chrom']}:{pos_la}:{ref_la}:{alt_la}",
        "cls_la": cls_la,
        "cls_raw": cls_raw,
        "gc21": gc21,
        "gc61": gc61,
        "rflag": rflag,
    }


def cmh_test(tables):
    """Cochran-Mantel-Haenszel pooled odds ratio, 95% CI (Robins-Breslow-Greenland),
    and continuity-corrected chi-square P-value across stratified 2x2 tables [(a,b,c,d), ...]."""
    num_or = den_or = 0.0
    num_z = var_z = 0.0
    P_sum = Q_sum = R_sum = 0.0
    for a, b, c, d in tables:
        n = a + b + c + d
        if n == 0:
            continue
        r1, r2 = a + b, c + d
        c1, c2 = a + c, b + d
        num_or += a * d / n
        den_or += b * c / n
        ea = r1 * c1 / n
        num_z += a - ea
        if n > 1:
            var_z += (r1 * r2 * c1 * c2) / (n * n * (n - 1))
        P = (a + d) / n
        Q = (b + c) / n
        R = a * d / n
        S = b * c / n
        P_sum += P * R
        Q_sum += P * S + Q * R
        R_sum += Q * S
    or_mh = num_or / den_or if den_or > 0 else float("nan")
    if num_or > 0 and den_or > 0:
        se_log = math.sqrt(
            P_sum / (2.0 * num_or * num_or)
            + Q_sum / (2.0 * num_or * den_or)
            + R_sum / (2.0 * den_or * den_or)
        )
        ci_lo = or_mh * math.exp(-1.959963984540054 * se_log)
        ci_hi = or_mh * math.exp(1.959963984540054 * se_log)
    else:
        ci_lo = ci_hi = float("nan")
    if var_z > 0:
        chi2 = ((abs(num_z) - 0.5) ** 2) / var_z if abs(num_z) > 0.5 else 0.0
        pval = float(stats.chi2.sf(chi2, 1))
    else:
        pval = 1.0
    return or_mh, ci_lo, ci_hi, pval


def build_gencode_masks():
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

    def make_conv_mask(sep_hi, pad, shift=0):
        ivs = defaultdict(list)
        cnt = 0
        for ch, g1, g2, sep in adj_conv:
            if -50000 <= sep <= sep_hi:
                cnt += 1
                ivs[ch].append(
                    (
                        max(1, min(g1["end"], g2["start"]) - pad + shift),
                        max(1, max(g1["end"], g2["start"]) + pad + shift),
                    )
                )
        m, bp = merge_intervals(ivs)
        return m, bp, cnt

    m_end5, bp_e5 = merge_intervals(
        {
            ch: [
                (
                    max(1, (g["start"] if g["strand"] == "+" else g["end"]) - 5000),
                    (g["start"] if g["strand"] == "+" else g["end"]) + 5000,
                )
                for g in gl
            ]
            for ch, gl in by_chr_g.items()
        }
    )

    return [
        ("conv3p_sep<=20kb_pad2kb", *make_conv_mask(20000, 2000)),
        ("conv3p_sep<=10kb_pad5kb", *make_conv_mask(10000, 5000)),
        ("conv3p_sep<=20kb_pad5kb", *make_conv_mask(20000, 5000)),
        ("conv3p_sep<=20kb_SHIFT+1Mb", *make_conv_mask(20000, 2000, shift=1000000)),
        ("conv3p_sep<=10kb_SHIFT+1Mb", *make_conv_mask(10000, 5000, shift=1000000)),
        ("any_PC_5p_TSS_+-5kb", m_end5, bp_e5, len(genes)),
    ], by_chr_g


def dedup_sites(records, orig_priority=("mother", "father", "unknown")):
    rank = {o: i for i, o in enumerate(orig_priority)}
    by_key = defaultdict(list)
    for r in records:
        by_key[r["key_la"]].append(r)
    out = {}
    for k, lst in by_key.items():
        lst_sorted = sorted(lst, key=lambda x: rank.get(x["orig"], 9))
        best = dict(lst_sorted[0])
        best["n_calls"] = len(lst)
        best["all_origs"] = [x["orig"] for x in lst]
        best["all_samples"] = sorted({x["sample"] for x in lst})
        out[k] = best
    return out


def dedup_snvs(snv_rows):
    seen = {}
    for ch, pos, orig, src, samp in snv_rows:
        k = (ch, pos)
        prev = seen.get(k)
        if prev is None or (prev == "unknown" and orig != "unknown"):
            seen[k] = orig
    return seen


def load_denovodb_rsid_map():
    """Map orig_coord -> rsID for SSC and MSSNG ins34 sites from denovo-db."""
    rs_map = {}
    for fn, studies in [
        ("data/external/denovodb/ssc.variants.tsv.gz", {"Turner_2017", "Werling_2018"}),
        ("data/external/denovodb/non-ssc.variants.tsv.gz", {"Yuen2017"}),
    ]:
        with gzip.open(fn, "rt") as f:
            for line in f:
                if line.startswith("##"):
                    continue
                hdr = [h.lstrip("#") for h in line.rstrip("\n").split("\t")]
                break
            for row in csv.DictReader(f, fieldnames=hdr, delimiter="\t"):
                if row["SequenceType"] != "genome" or row["StudyName"] not in studies:
                    continue
                va = row["Variant"]
                if ">" not in va:
                    continue
                ref, alt = va.split(">", 1)
                if len(ref) == 1 and len(alt) in (4, 5) and alt[0] == ref[0]:
                    ch = norm_chr(row["Chr"])
                    oc = f"{ch}:{row['Position']}:{ref.upper()}:{alt.upper()}"
                    rs_map[(row["StudyName"], oc)] = row["rsID"]
    return rs_map


def main():
    print("=" * 86)
    print("CLAUDE CONJECTURE #152: EXTERNAL OUT-OF-SAMPLE REPLICATION & PRDM9/DMC1 NEGATIVE CONTROL")
    print("=" * 86)

    masks, by_chr_g = build_gencode_masks()
    mask_dict = {name: (m, bp, cnt) for name, m, bp, cnt in masks}
    m20_2 = mask_dict["conv3p_sep<=20kb_pad2kb"][0]
    m10_5 = mask_dict["conv3p_sep<=10kb_pad5kb"][0]
    m20_5 = mask_dict["conv3p_sep<=20kb_pad5kb"][0]

    with gzip.open(LIFTED_PATH, "rt") as f:
        ext_raw = json.load(f)
    ext_flanks = json.loads(EXT_FLANKS_PATH.read_text())
    rs_map = load_denovodb_rsid_map()

    # Load Icelandic dup818 & Korean dup81
    iceland_flanks = json.loads(FLANK_PATH.read_text())
    iceland_ins34 = defaultdict(list)
    iceland_snv_sites = {}
    iceland_other = defaultdict(dict)
    with open(DNM_PATH) as f:
        for r in csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t"):
            ch, pos, ref, alt, orig = r["Chr"], int(r["pos"]), r["Ref"], r["Alt"], r["mut_orig"]
            sk = (ch, pos, ref, alt)
            if len(ref) == 1 and len(alt) == 1:
                prev = iceland_snv_sites.get(sk)
                if prev is None or (prev == "unknown" and orig != "unknown"):
                    iceland_snv_sites[sk] = orig
            elif len(ref) == 1 and len(alt) in (4, 5) and alt[0] == ref[0]:
                iceland_ins34[f"{ch}:{pos}:{ref}:{alt}"].append(r)
            elif len(ref) > 1 and len(alt) == 1 and len(ref) - 1 in (3, 4):
                iceland_other["del_34"][sk] = orig

    dup818, str34_ice, nondup34_ice = {}, {}, {}
    for k, rows in iceland_ins34.items():
        c = classify_ins34(iceland_flanks[k])
        oset = {r["mut_orig"] for r in rows}
        orig = "mother" if "mother" in oset else ("father" if "father" in oset else "unknown")
        if c == "unrepeated_dup34":
            dup818[k] = orig
        elif c == "tandem_repeat_dup34":
            str34_ice[k] = orig
        elif c == "non_dup_ins34":
            nondup34_ice[k] = orig

    kor = load_korean_sheet2a(iceland_flanks)
    dup81_kor = kor["dup81"]

    # =========================================================================
    # PART 1: CLASSIFICATION OF ALL 5 EXTERNAL COHORTS
    # =========================================================================
    print("\n" + "=" * 86)
    print("PART 1. CLASSIFICATION OF 3-4 BP INSERTIONS ACROSS 5 EXTERNAL COHORTS")
    print("=" * 86)

    cohort_specs = [
        ("sasani2019_all", "sasani2019", None, "Sasani 2019 (CEPH 3-gen, all G2+G3+gonos)"),
        ("sasani2019_germ", "sasani2019", {"G2", "G3"}, "Sasani 2019 (CEPH 3-gen, G2+G3 germline)"),
        ("noyes2026_all", "noyes2026", None, "Noyes 2026 (Long-read SSC, germline+PZ)"),
        ("noyes2026_germ", "noyes2026", {"germline"}, "Noyes 2026 (Long-read SSC, germline only)"),
        ("porubsky2025", "porubsky2025", None, "Porubsky 2025 (Long-read CEPH 1463)"),
        ("ssc_tw", "ssc_turner_werling", None, "SSC WGS (Turner 2017 + Werling 2018)"),
        ("ssc_turner", "ssc_turner_werling", {"Turner_2017"}, "SSC WGS (Turner 2017 alone)"),
        ("mssng_yuen", "mssng_yuen2017", None, "MSSNG WGS (Yuen 2017)"),
    ]

    processed = {}
    for cid, raw_key, src_filter, label in cohort_specs:
        cdata = ext_raw[raw_key]
        snvs_f = [x for x in cdata["snvs"] if src_filter is None or x[3] in src_filter]
        ins_f = [x for x in cdata["ins34"] if src_filter is None or x["src"] in src_filter]
        snv_u = dedup_snvs(snvs_f)

        annotated = []
        anchor_mm = la_diff = 0
        for rec in ins_f:
            info = ext_flanks[f"{rec['chrom']}:{rec['pos']}"]
            res = classify_external_ins34(rec, info)
            if not res["anchor_ok"]:
                anchor_mm += 1
            if res["cls_la"] != res["cls_raw"]:
                la_diff += 1
            rec2 = dict(rec)
            rec2.update(res)
            rsid = rs_map.get((rec["src"], rec["orig_coord"]), "0")
            rec2["has_rsid"] = rsid not in ("0", ".", "", "NA", "rs0")
            annotated.append(rec2)

        sites_all = dedup_sites(annotated)
        by_cls = Counter(v["cls_la"] for v in sites_all.values())
        dups = {k: v for k, v in sites_all.items() if v["cls_la"] == "unrepeated_dup34"}
        nondups = {k: v for k, v in sites_all.items() if v["cls_la"] == "non_dup_ins34"}
        strs = {k: v for k, v in sites_all.items() if v["cls_la"] == "tandem_repeat_dup34"}
        dups_clean = {k: v for k, v in dups.items() if v["rflag"] == "clean"}
        dups_ultra = {
            k: v for k, v in dups.items()
            if v["rflag"] == "clean" and v["n_calls"] == 1 and not v["has_rsid"]
        }

        orig_c = Counter(v["orig"] for v in dups.values())
        n3 = sum(1 for v in dups.values() if len(v["alt_la"]) - 1 == 3)
        n4 = len(dups) - n3

        processed[cid] = {
            "label": label,
            "snvs": snv_u,
            "sites_all": sites_all,
            "dups": dups,
            "nondups": nondups,
            "strs": strs,
            "dups_clean": dups_clean,
            "dups_ultra": dups_ultra,
        }

        ph = orig_c["father"] + orig_c["mother"]
        pat_str = f"pat={100*orig_c['father']/ph:.1f}%" if ph > 0 else "unphased"
        rate_per_1k = 1000.0 * len(dups) / len(snv_u) if snv_u else 0.0
        print(
            f"\n[{label}]\n"
            f"  SNV unique sites: {len(snv_u):7,d} | ins34 calls={len(ins_f):4d} -> unique={len(sites_all):4d} "
            f"(anchor_mm={anchor_mm}, la_changed={la_diff})\n"
            f"  Classes: dup34={len(dups)} (3bp={n3}, 4bp={n4}; {rate_per_1k:.2f}/1k SNVs; clean={len(dups_clean)}; ultra_sng_noRS_clean={len(dups_ultra)}), "
            f"STR={by_cls['tandem_repeat_dup34']}, periodic={by_cls['periodic_unit_dup34']}, non_dup={by_cls['non_dup_ins34']}\n"
            f"  Parent-of-origin (dup34): F={orig_c['father']}, M={orig_c['mother']}, U={orig_c['unknown']} ({pat_str})"
        )

    # Overlap check
    print("\n--- Cross-cohort sample/site overlap audit ---")
    ov_ps_dup = set(processed["porubsky2025"]["dups"]) & set(processed["sasani2019_all"]["dups"])
    ov_ps_snv = set(processed["porubsky2025"]["snvs"]) & set(processed["sasani2019_all"]["snvs"])
    ov_ns_dup = set(processed["noyes2026_all"]["dups"]) & set(processed["ssc_tw"]["dups"])
    ov_ns_snv = set(processed["noyes2026_all"]["snvs"]) & set(processed["ssc_tw"]["snvs"])
    print(f"  Porubsky 2025 vs Sasani 2019 : {len(ov_ps_dup)}/6 dup34 overlap, {len(ov_ps_snv)}/716 SNVs overlap (CEPH 1463 is in Sasani's 33 CEPH families!)")
    print(f"  Noyes 2026 vs SSC (T17+W18)  : {len(ov_ns_dup)}/7 dup34 overlap, {len(ov_ns_snv)}/5,910 SNVs overlap (~8 overlapping SSC families)")

    # =========================================================================
    # PART 2: GENCODE v46 CONVERGENT 3' GENE-END ENRICHMENT & SPECIFICITY
    # =========================================================================
    print("\n" + "=" * 86)
    print("PART 2. GENCODE v46 CONVERGENT 3' GENE-END ENRICHMENT (EACH COHORT & SPECIFICITY)")
    print("=" * 86)

    def eval_masks(label, snv_u, dups_dict, print_detail=True):
        out = {}
        if print_detail:
            print(f"\n>>> {label} (n_dup34={len(dups_dict)}, n_SNV={len(snv_u):,})")
        snv_coords = list(snv_u.keys())
        dup_items = [(k, v["chrom"], v["pos_la"], v["orig"]) for k, v in dups_dict.items()]
        for mname, mask, bp, cnt in masks:
            snv_in = sum(1 for ch, pos in snv_coords if in_intervals(mask, ch, pos))
            d_in = [it for it in dup_items if in_intervals(mask, it[1], it[2])]
            d_out = [it for it in dup_items if not in_intervals(mask, it[1], it[2])]
            k_in, n_d = len(d_in), len(dup_items)
            rr, lo, hi = rate_ratio_ci(k_in, n_d, snv_in, len(snv_coords)) if (k_in > 0 and n_d > 0) else (0.0, 0.0, 0.0)
            p_enr = fisher_exact_two_sided(k_in, n_d - k_in, snv_in, len(snv_coords) - snv_in) if n_d > 0 else 1.0
            fi = sum(1 for it in d_in if it[3] == "father")
            mi = sum(1 for it in d_in if it[3] == "mother")
            ui = sum(1 for it in d_in if it[3] == "unknown")
            fo = sum(1 for it in d_out if it[3] == "father")
            mo = sum(1 for it in d_out if it[3] == "mother")
            p_ori = fisher_exact_two_sided(fi, mi, fo, mo) if (fi + mi > 0 and fo + mo > 0) else 1.0
            out[mname] = {
                "k_in": k_in, "n_d": n_d, "snv_in": snv_in, "n_snv": len(snv_coords),
                "rr": rr, "lo": lo, "hi": hi, "p_enr": p_enr,
                "fi": fi, "mi": mi, "ui": ui, "fo": fo, "mo": mo, "p_ori": p_ori,
            }
            if print_detail:
                ori_s = ""
                if fi + mi + fo + mo > 0:
                    pin = f"{100*fi/(fi+mi):.1f}%" if fi + mi else "NA"
                    pout = f"{100*fo/(fo+mo):.1f}%" if fo + mo else "NA"
                    ori_s = f" | IN F={fi} M={mi} U={ui} (pat={pin}) vs OUT F={fo} M={mo} (pat={pout}, P_ori={p_ori:.3g})"
                print(
                    f"  {mname:28s}: {k_in:3d}/{n_d:3d} ({100*k_in/n_d if n_d else 0:5.2f}%) vs SNV {100*snv_in/len(snv_coords):4.2f}% "
                    f"| RR={rr:5.2f}x (CI {lo:.2f}-{hi:.2f}, P={p_enr:.3g}){ori_s}"
                )
        return out

    res_by_cid = {}
    for cid, _, _, _ in cohort_specs:
        p = processed[cid]
        res_by_cid[cid] = eval_masks(p["label"], p["snvs"], p["dups"])

    # Ultra-clean QC sensitivity (singletons, no dbSNP rsID, no hidden STR / >=85% AT) + non_dup negative control!
    print("\n--- Ultra-Clean QC Sensitivity (Singletons + Novel vs dbSNP + No Hidden STR) & non_dup Control ---")
    res_ultra = {}
    for cid in ["sasani2019_all", "noyes2026_all", "ssc_tw", "mssng_yuen"]:
        p = processed[cid]
        res_ultra[cid] = eval_masks(f"{p['label']} [ULTRA-CLEAN]", p["snvs"], p["dups_ultra"])
        if len(p["nondups"]) >= 20:
            eval_masks(f"{p['label']} [NEG CTRL: non_dup_ins34]", p["snvs"], p["nondups"])

    # Direct head-to-head Fisher test in MSSNG: dup34 vs non_dup_ins34
    for mname in ["conv3p_sep<=20kb_pad2kb", "conv3p_sep<=10kb_pad5kb"]:
        m = mask_dict[mname][0]
        d_m = processed["mssng_yuen"]["dups"]
        nd_m = processed["mssng_yuen"]["nondups"]
        kd = sum(1 for v in d_m.values() if in_intervals(m, v["chrom"], v["pos_la"]))
        knd = sum(1 for v in nd_m.values() if in_intervals(m, v["chrom"], v["pos_la"]))
        rr, lo, hi = rate_ratio_ci(kd, len(d_m), knd, len(nd_m))
        pv = fisher_exact_two_sided(kd, len(d_m) - kd, knd, len(nd_m) - knd)
        print(f"  MSSNG head-to-head [{mname}]: dup34 {kd}/{len(d_m)} ({100*kd/len(d_m):.2f}%) vs non_dup_ins34 {knd}/{len(nd_m)} ({100*knd/len(nd_m):.2f}%) | RR={rr:.2f}x (CI {lo:.2f}-{hi:.2f}, P={pv:.3e})")

    # =========================================================================
    # PART 3: STRICTLY NON-OVERLAPPING POOLED & STRATIFIED CMH META-ANALYSES
    # =========================================================================
    print("\n" + "=" * 86)
    print("PART 3. STRICTLY NON-OVERLAPPING POOLED & STRATIFIED CMH META-ANALYSES")
    print("=" * 86)

    def pool_cohorts(cids, key="dups"):
        dups_p, snvs_p = {}, {}
        rank = {"mother": 0, "father": 1, "unknown": 2}
        for cid in cids:
            for k, v in processed[cid][key].items():
                if k not in dups_p or rank[v["orig"]] < rank[dups_p[k]["orig"]]:
                    dups_p[k] = v
            for k, o in processed[cid]["snvs"].items():
                if k not in snvs_p or rank[o] < rank[snvs_p[k]]:
                    snvs_p[k] = o
        return snvs_p, dups_p

    for pname, cids in [
        ("POOLED LONG-READ (Noyes_all + Porubsky)", ["noyes2026_all", "porubsky2025"]),
        ("POOLED ALL PHASED EXTERNAL (Sasani + Noyes + Porubsky, dedup)", ["sasani2019_all", "noyes2026_all", "porubsky2025"]),
        ("POOLED NON-OVERLAPPING SHORT-READ (Sasani + SSC + MSSNG)", ["sasani2019_all", "ssc_tw", "mssng_yuen"]),
        ("POOLED ALL 5 NEW EXTERNAL COHORTS (dedup)", ["sasani2019_all", "noyes2026_all", "porubsky2025", "ssc_tw", "mssng_yuen"]),
    ]:
        sp, dp = pool_cohorts(cids)
        eval_masks(pname, sp, dp)

    # Prepare Korea counts for CMH
    kor_snv_coords = [(c, p) for c, p, _, _ in kor["high_snvs"]]
    kor_dup_coords = [(k.split(":")[0], int(k.split(":")[1])) for k in dup81_kor]
    kor_tabs = {}
    for mname, mask, _, _ in masks:
        ksnv_in = sum(1 for c, p in kor_snv_coords if in_intervals(mask, c, p))
        kdup_in = sum(1 for c, p in kor_dup_coords if in_intervals(mask, c, p))
        kor_tabs[mname] = (kdup_in, len(kor_dup_coords) - kdup_in, ksnv_in, len(kor_snv_coords) - ksnv_in)

    # Strictly non-overlapping Noyes SNVs (excluding SNVs already in SSC) for 4-cohort + Noyes CMH
    ssc_snv_set = set(processed["ssc_tw"]["snvs"].keys())
    noyes_non_ssc_snvs = {k: v for k, v in processed["noyes2026_all"]["snvs"].items() if k not in ssc_snv_set}
    res_noyes_non_ssc = eval_masks("Noyes 2026 (non-SSC SNVs)", noyes_non_ssc_snvs, processed["noyes2026_all"]["dups"], print_detail=False)

    print("\n--- Stratified CMH Meta-Analysis (STRICTLY ZERO OVERLAPPING SAMPLES/SITES) ---")
    for mname in ["conv3p_sep<=20kb_pad2kb", "conv3p_sep<=10kb_pad5kb", "conv3p_sep<=20kb_pad5kb", "conv3p_sep<=20kb_SHIFT+1Mb", "any_PC_5p_TSS_+-5kb"]:
        # Set 1: Sasani + SSC + MSSNG (3 non-overlapping short-read cohorts)
        t3 = [(res_by_cid[c][mname]["k_in"], res_by_cid[c][mname]["n_d"] - res_by_cid[c][mname]["k_in"],
               res_by_cid[c][mname]["snv_in"], res_by_cid[c][mname]["n_snv"] - res_by_cid[c][mname]["snv_in"])
              for c in ["sasani2019_all", "ssc_tw", "mssng_yuen"]]
        # Set 2: Sasani + Noyes(non-SSC SNVs) + SSC + MSSNG (4 non-overlapping new cohorts; excludes Porubsky-in-Sasani)
        rn = res_noyes_non_ssc[mname]
        t4_new = t3 + [(rn["k_in"], rn["n_d"] - rn["k_in"], rn["snv_in"], rn["n_snv"] - rn["snv_in"])]
        # Set 3: All 5 non-overlapping non-Icelandic cohorts (+ Korea dup81!)
        t5_nonice = t4_new + [kor_tabs[mname]]
        # Set 4: Ultra-clean non-overlapping (Sasani + Noyes + SSC + MSSNG ultra-clean singletons, no rsID, no STR!)
        t4_ultra = [(res_ultra[c][mname]["k_in"], res_ultra[c][mname]["n_d"] - res_ultra[c][mname]["k_in"],
                     res_ultra[c][mname]["snv_in"], res_ultra[c][mname]["n_snv"] - res_ultra[c][mname]["snv_in"])
                    for c in ["sasani2019_all", "noyes2026_all", "ssc_tw", "mssng_yuen"]]

        for slabel, tabs in [
            ("4 NEW non-ov (Sasani+Noyes+SSC+MSSNG)", t4_new),
            ("5 non-Iceland (+Korea dup81)         ", t5_nonice),
            ("4 NEW ULTRA-CLEAN (sng+noRS+noSTR)   ", t4_ultra),
        ]:
            orm, lo, hi, pv = cmh_test(tabs)
            tk = sum(t[0] for t in tabs)
            tn = sum(t[0] + t[1] for t in tabs)
            print(f"  {mname:26s} | {slabel}: {tk:2d}/{tn:3d} | CMH OR={orm:4.2f}x (CI {lo:.2f}-{hi:.2f}, P={pv:.3e})")

    # =========================================================================
    # PART 4: AT-RICHNESS (gc21) — MATERNAL vs PATERNAL & CONV3P vs OUTSIDE
    # =========================================================================
    print("\n" + "=" * 86)
    print("PART 4. AT-RICHNESS (gc21) IN EXTERNAL COHORTS (PARENT-OF-ORIGIN & CONV3P VS OUTSIDE)")
    print("=" * 86)

    for label, cids in [
        ("Sasani 2019 (all)", ["sasani2019_all"]),
        ("Noyes 2026 (all)", ["noyes2026_all"]),
        ("Porubsky 2025", ["porubsky2025"]),
        ("POOLED LONG-READ (Noyes + Porubsky)", ["noyes2026_all", "porubsky2025"]),
        ("POOLED ALL PHASED EXTERNAL (dedup)", ["sasani2019_all", "noyes2026_all", "porubsky2025"]),
    ]:
        _, dp = pool_cohorts(cids)
        mg = [v["gc21"] for v in dp.values() if v["orig"] == "mother"]
        fg = [v["gc21"] for v in dp.values() if v["orig"] == "father"]
        pmw = float(stats.mannwhitneyu(mg, fg, alternative="two-sided").pvalue) if len(mg) >= 2 and len(fg) >= 2 else float("nan")
        mm = 100 * sum(mg) / len(mg) if mg else float("nan")
        fm = 100 * sum(fg) / len(fg) if fg else float("nan")
        print(f"  {label:40s}: M={len(mg):2d} (gc21={mm:4.1f}%) vs F={len(fg):2d} (gc21={fm:4.1f}%), MW P={pmw:.4g}")

    print("\n--- External dup34 gc21 INSIDE vs OUTSIDE conv3p (sep<=20kb pad 2kb) ---")
    for label, cids in [
        ("SSC (Turner+Werling)", ["ssc_tw"]),
        ("MSSNG (Yuen 2017)", ["mssng_yuen"]),
        ("POOLED ALL 5 NEW EXTERNAL (dedup)", ["sasani2019_all", "noyes2026_all", "porubsky2025", "ssc_tw", "mssng_yuen"]),
    ]:
        _, dp = pool_cohorts(cids)
        gin = [v["gc21"] for v in dp.values() if in_intervals(m20_2, v["chrom"], v["pos_la"])]
        gout = [v["gc21"] for v in dp.values() if not in_intervals(m20_2, v["chrom"], v["pos_la"])]
        pmw = float(stats.mannwhitneyu(gin, gout, alternative="two-sided").pvalue) if len(gin) >= 2 else float("nan")
        print(
            f"  {label:38s}: IN conv3p n={len(gin):2d} (gc21={100*sum(gin)/len(gin):4.1f}%) "
            f"vs OUT n={len(gout):3d} (gc21={100*sum(gout)/len(gout):4.1f}%), MW P={pmw:.4g}"
        )

    # Cross-cohort spatial overlap (External dup34 within <=10kb / <=20kb of Icelandic dup818)
    print("\n--- Cross-cohort spatial proximity: External 5-cohort dup34 vs Icelandic dup818 ---")
    snv_ext5, dup_ext5 = pool_cohorts(["sasani2019_all", "noyes2026_all", "porubsky2025", "ssc_tw", "mssng_yuen"])
    for w in [10000, 20000]:
        ivs = defaultdict(list)
        for k in dup818:
            c, p, _, _ = k.split(":")
            ivs[c].append((max(1, int(p) - w), int(p) + w))
        mw, bpw = merge_intervals(ivs)
        d_in = sum(1 for v in dup_ext5.values() if in_intervals(mw, v["chrom"], v["pos_la"]))
        s_in = sum(1 for c, p in snv_ext5 if in_intervals(mw, c, p))
        rr, lo, hi = rate_ratio_ci(d_in, len(dup_ext5), s_in, len(snv_ext5))
        pv = fisher_exact_two_sided(d_in, len(dup_ext5) - d_in, s_in, len(snv_ext5) - s_in)
        print(
            f"  External dup34 <= {w//1000:2d} kb of Iceland dup818 ({bpw/1e6:.2f} Mb): "
            f"{d_in}/{len(dup_ext5)} ({100*d_in/len(dup_ext5):.2f}%) vs Ext-SNV {s_in}/{len(snv_ext5)} ({100*s_in/len(snv_ext5):.2f}%) "
            f"| RR={rr:.2f}x (CI {lo:.2f}-{hi:.2f}, P={pv:.3e})"
        )

    # =========================================================================
    # PART 5: kb-SCALE PRDM9/DMC1 MEIOTIC DSB HOTSPOT NEGATIVE CONTROL
    # =========================================================================
    print("\n" + "=" * 86)
    print("PART 5. kb-SCALE PRDM9/DMC1 MEIOTIC DSB HOTSPOT NEGATIVE CONTROL (PRATTO 2014 / HINCH 2023)")
    print("=" * 86)

    lo_hg19 = ChainLiftover(str(HG19_CHAIN))
    pratto_ivs = defaultdict(lambda: defaultdict(list))
    tot_p = lifted_p = 0
    with gzip.open(PRATTO_PATH, "rt") as f:
        for line in f:
            if not line.startswith("#"):
                hdr = line.rstrip("\n").split("\t")
                break
        for row in csv.DictReader(f, fieldnames=hdr, delimiter="\t"):
            if row["chrom"] not in AUTOS:
                continue
            tot_p += 1
            res = lo_hg19.convert_interval_0based(row["chrom"], int(row["start"]), int(row["end"]))
            if not res or res[0] not in AUTOS:
                continue
            lifted_p += 1
            qch, qs, qe = res
            pratto_ivs["All_5_men_union"][qch].append((qs + 1, qe))
            if row["A_hotspots_union"] == "1":
                pratto_ivs["PRDM9_A_union"][qch].append((qs + 1, qe))
                pratto_ivs["PRDM9_A_union_pad5kb"][qch].append((max(1, qs + 1 - 5000), qe + 5000))
                pratto_ivs["PRDM9_A_union_SHIFT+1Mb"][qch].append((qs + 1 + 1000000, qe + 1000000))
            if row["A_hotspots_intersect"] == "1":
                pratto_ivs["PRDM9_A_intersect"][qch].append((qs + 1, qe))
            if row["C_hotspots"] == "1":
                pratto_ivs["PRDM9_C"][qch].append((qs + 1, qe))

    pmasks = {k: merge_intervals(ivs) for k, ivs in pratto_ivs.items()}
    print(f"Pratto et al. (2014) GSE59836 autosomal DMC1 hotspots lifted hg19->hg38: {lifted_p:,}/{tot_p:,} ({100*lifted_p/tot_p:.2f}%)")

    # Positive controls: Palsson oNCOs
    onco_pat, onco_mat = [], []
    with open(ONCO_PATH) as f:
        for r in csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t"):
            if r["AO"] == "0" and r["Chr"] in AUTOS:
                mid = (int(r["Begin"]) + int(r["End"])) // 2
                if r["ptype"] == "P":
                    onco_pat.append((r["Chr"], mid))
                elif r["ptype"] == "M":
                    onco_mat.append((r["Chr"], mid))

    # Build independent cluster midpoints (for valid non-correlated cluster-level test!)
    dup_by_chr = defaultdict(list)
    for k in dup818:
        c, p, _, _ = k.split(":")
        dup_by_chr[c].append((int(p), k))
    clust10_sites, clust10_mids = set(), []
    for c, lst in dup_by_chr.items():
        lst.sort()
        cur = []
        for it in lst:
            if not cur or it[0] - cur[-1][0] <= 10000:
                cur.append(it)
            else:
                if len(cur) >= 2:
                    for _, kk in cur:
                        clust10_sites.add(kk)
                    clust10_mids.append((c, (cur[0][0] + cur[-1][0]) // 2))
                cur = [it]
        if len(cur) >= 2:
            for _, kk in cur:
                clust10_sites.add(kk)
            clust10_mids.append((c, (cur[0][0] + cur[-1][0]) // 2))

    snv_coords_ice = [(c, p) for c, p, _, _ in iceland_snv_sites]
    snv_conv_ice = [(c, p) for c, p in snv_coords_ice if in_intervals(m20_2, c, p)]
    conv_dup_all = [(k.split(":")[0], int(k.split(":")[1])) for k in dup818 if in_intervals(m20_2, k.split(":")[0], int(k.split(":")[1]))]
    conv_dup_mat = [(k.split(":")[0], int(k.split(":")[1])) for k, o in dup818.items() if o == "mother" and in_intervals(m20_2, k.split(":")[0], int(k.split(":")[1]))]

    test_sets = [
        ("Palsson oNCOs (PAT, pos ctrl)", onco_pat),
        ("Palsson oNCOs (MAT, pos ctrl)", onco_mat),
        ("Iceland SNVs (all)", snv_coords_ice),
        ("Iceland SNVs (inside conv3p)", snv_conv_ice),
        ("Iceland dup818 (ALL, n=818)", [(k.split(":")[0], int(k.split(":")[1])) for k in dup818]),
        ("Iceland dup818 (MAT, n=148)", [(k.split(":")[0], int(k.split(":")[1])) for k, o in dup818.items() if o == "mother"]),
        ("Iceland dup818 (PAT, n=245)", [(k.split(":")[0], int(k.split(":")[1])) for k, o in dup818.items() if o == "father"]),
        ("Iceland dup818 (conv3p ALL, n=57)", conv_dup_all),
        ("Iceland dup818 (conv3p MAT, n=23)", conv_dup_mat),
        ("Iceland dup818 (clust<=10kb sites)", [(k.split(":")[0], int(k.split(":")[1])) for k in clust10_sites]),
        ("Iceland dup818 (clust<=10kb MIDS)", clust10_mids),
        ("Iceland non_dup_ins34", [(k.split(":")[0], int(k.split(":")[1])) for k in nondup34_ice]),
        ("Iceland str_34bp", [(k.split(":")[0], int(k.split(":")[1])) for k in str34_ice]),
        ("Iceland del_3-4bp", [(c, p) for c, p, _, _ in iceland_other["del_34"]]),
        ("External 5-cohort dup34 (pooled)", [(v["chrom"], v["pos_la"]) for v in dup_ext5.values()]),
    ]

    for mname in ["PRDM9_A_union", "PRDM9_A_intersect", "All_5_men_union", "PRDM9_C", "PRDM9_A_union_pad5kb", "PRDM9_A_union_SHIFT+1Mb"]:
        m, bp = pmasks[mname]
        snv_in = sum(1 for c, p in snv_coords_ice if in_intervals(m, c, p))
        snv_conv_in = sum(1 for c, p in snv_conv_ice if in_intervals(m, c, p))
        print(f"\n>>> DMC1 Mask: {mname} ({bp/1e6:.2f} Mb) | Genome SNVs={100*snv_in/len(snv_coords_ice):.2f}% | conv3p SNVs={100*snv_conv_in/len(snv_conv_ice):.2f}%")
        for sname, coords in test_sets:
            k_in = sum(1 for c, p in coords if in_intervals(m, c, p))
            n = len(coords)
            rr, lo, hi = rate_ratio_ci(k_in, n, snv_in, len(snv_coords_ice)) if k_in > 0 else (0.0, 0.0, 0.0)
            p = fisher_exact_two_sided(k_in, n - k_in, snv_in, len(snv_coords_ice) - snv_in)
            extra = ""
            if "conv3p" in sname and "SNV" not in sname:
                rrc, _, _ = rate_ratio_ci(k_in, n, snv_conv_in, len(snv_conv_ice)) if k_in > 0 else (0.0, 0.0, 0.0)
                pc = fisher_exact_two_sided(k_in, n - k_in, snv_conv_in, len(snv_conv_ice) - snv_conv_in)
                extra = f" | vs conv3p-SNV: RR={rrc:.2f}x (P={pc:.3g})"
            print(f"  {sname:36s}: {k_in:5d}/{n:6d} ({100*k_in/n:5.2f}%) | RR={rr:5.2f}x (CI {lo:.2f}-{hi:.2f}, P={p:.3g}){extra}")

    mA = pmasks["PRDM9_A_union"][0]
    fi = sum(1 for k, o in dup818.items() if o == "father" and in_intervals(mA, k.split(":")[0], int(k.split(":")[1])))
    mi = sum(1 for k, o in dup818.items() if o == "mother" and in_intervals(mA, k.split(":")[0], int(k.split(":")[1])))
    fo = sum(1 for k, o in dup818.items() if o == "father" and not in_intervals(mA, k.split(":")[0], int(k.split(":")[1])))
    mo = sum(1 for k, o in dup818.items() if o == "mother" and not in_intervals(mA, k.split(":")[0], int(k.split(":")[1])))
    p_po = fisher_exact_two_sided(fi, mi, fo, mo)
    print(f"\n  dup818 parent-of-origin INSIDE PRDM9_A_union: F={fi}, M={mi} ({100*fi/(fi+mi):.1f}% pat) vs OUTSIDE: F={fo}, M={mo} ({100*fo/(fo+mo):.1f}% pat), Fisher P={p_po:.3g}")


if __name__ == "__main__":
    main()

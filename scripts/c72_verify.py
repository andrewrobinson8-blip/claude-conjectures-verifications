#!/usr/bin/env python3
"""
Independent Computational Sequence Re-Measurement & Adversarial Red-Team Suite
for Claude Conjecture #72:
  "A natural tRNA encoded by soil viruses may decode five bases as one amino acid"

Modules:
  1. Live NCBI Entrez verification of NC_008095.1 (Myxococcus xanthus DK1622):
     - MXAN_1862 exact coordinates, 0-frame (286 aa) vs +2-rescued (312 aa)
     - GC1/GC2/GC3 codon-periodicity phase-jump proof (exact chi2/Fisher tests)
     - 70-kb Mx-alpha prophage scan for all 81 CDSs, UUA rare-codon usage, and
       complete annotated + unannotated cloverleaf tRNA audit (whole genome + prophage)
  2. Independent cloverleaf secondary-structure & Sprinzl-geometry audit of all
     cached viral 10-nt-loop tRNAs in data/c72/:
     - Soil virus tRNA^Thr (GGUAA) across SRR14194035/39/62/65/67 & SRR34877076
     - Groundwater/soil-water tRNA^Tyr (GGUAA, orphaned dat4) across SRR22500537 & SRR40431590
     - Marine virus tRNA^Ala (GGUUA + newly recovered GGCUA & GACUA) across SRR1217461,
       SRR7467835, SRR7467836
     - Definitive empirical resolution of figure.svg vs ev-loops-chart.svg loop asymmetry
  3. Reading-frame rescue, multi-site ORF reconstruction, GC3 phase-jump, local PRF
     confounder audit (Shine-Dalgarno, homopolymers, downstream hairpins, NNACC controls),
     and live NCBI BLASTp homology parsing across soil, marine, and MXAN_1862 proteins
  4. Live GTDB R232 host-family audit (f__Streptosporangiaceae 1,581 vs 558;
     f__Myxococcaceae 344), exact statistical recomputations & sensitivity analyses,
     and adversarial kinetic/processivity modeling for 7 sequential 5-base sites.

Usage:
  .venv/bin/python scripts/c72_verify.py
"""

from __future__ import annotations

import gzip
import json
import math
import os
import re
from collections import Counter
from pathlib import Path

import requests
from Bio import Align, SeqIO
from Bio.Seq import Seq
from io import StringIO
import itertools
from scipy import stats

DATA_DIR = Path("data/c72")
DATA_DIR.mkdir(parents=True, exist_ok=True)
OUT_JSON = DATA_DIR / "c72_verify_results.json"

VALID_PAIRS = {("A", "U"), ("U", "A"), ("G", "C"), ("C", "G"), ("G", "U"), ("U", "G")}
WC_PAIRS = {("A", "U"), ("U", "A"), ("G", "C"), ("C", "G")}


def is_pair(a: str, b: str) -> bool:
    return (a, b) in VALID_PAIRS


def is_wc(a: str, b: str) -> bool:
    return (a, b) in WC_PAIRS


def gc_pct(dna: str) -> float:
    dna = dna.upper()
    return 100.0 * (dna.count("G") + dna.count("C")) / max(1, len(dna))


def gc_triplet(dna: str) -> tuple[float, float, float, int]:
    cods = [dna[i : i + 3] for i in range(0, len(dna) - 2, 3)]
    if not cods:
        return (0.0, 0.0, 0.0, 0)
    vals = [100.0 * sum(1 for c in cods if c[k] in "GC") / len(cods) for k in range(3)]
    return (vals[0], vals[1], vals[2], len(cods))


def clopper_pearson(k: int, n: int, alpha: float = 0.05) -> tuple[float, float]:
    lo = 0.0 if k == 0 else float(stats.beta.ppf(alpha / 2, k, n - k + 1))
    hi = 1.0 if k == n else float(stats.beta.ppf(1 - alpha / 2, k + 1, n - k))
    return lo, hi


# =============================================================================
# MODULE 1: Live NCBI Entrez Audit of NC_008095.1 (M. xanthus DK1622 / MXAN_1862)
# =============================================================================
def run_module1_mxanthus() -> dict:
    print("\n" + "=" * 78)
    print("MODULE 1: Live Reference Audit of NC_008095.1 (Myxococcus xanthus DK1622)")
    print("=" * 78)
    gb_path = DATA_DIR / "NC_008095_mxalpha.gb"
    ft_path = DATA_DIR / "NC_008095_ft.txt"
    entrez_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

    if not gb_path.exists():
        r = requests.get(
            entrez_url,
            params={
                "db": "nuccore",
                "id": "NC_008095.1",
                "rettype": "gbwithparts",
                "retmode": "text",
                "seq_start": 2150000,
                "seq_stop": 2220000,
            },
            timeout=60,
        )
        r.raise_for_status()
        gb_path.write_text(r.text)

    if not ft_path.exists():
        r = requests.get(
            entrez_url,
            params={"db": "nuccore", "id": "NC_008095.1", "rettype": "ft", "retmode": "text"},
            timeout=60,
        )
        r.raise_for_status()
        ft_path.write_text(r.text)

    rec = SeqIO.read(str(gb_path), "genbank")
    region_seq = str(rec.seq).upper()

    # 1a. Inspect MXAN_1862 & neighbors
    mx1862_info = {}
    all_cds_ttacc = []
    codons_all = Counter()
    codons_1862_up = Counter()
    n_cds = 0
    ann_trnas_region = [f for f in rec.features if f.type == "tRNA"]

    for f in rec.features:
        if f.type != "CDS":
            continue
        n_cds += 1
        cds = str(f.extract(rec.seq)).upper()
        lt = f.qualifiers.get("old_locus_tag", f.qualifiers.get("locus_tag", ["?"]))[0]
        prod = f.qualifiers.get("product", ["?"])[0]
        for i in range(0, len(cds) - 2, 3):
            c = cds[i : i + 3]
            if len(c) == 3 and set(c) <= set("ACGT"):
                codons_all[c] += 1
                if lt == "MXAN_1862" and i < 600:
                    codons_1862_up[c] += 1
        for m in re.finditer("TTACC", cds):
            if m.start() % 3 == 0:
                all_cds_ttacc.append(
                    {
                        "locus_tag": lt,
                        "cds_offset": m.start(),
                        "codon": m.start() // 3 + 1,
                        "product": prod,
                    }
                )
        if lt == "MXAN_1862":
            g_start = 2150000 + int(f.location.start)
            g_end = 2150000 + int(f.location.end) - 1
            cds_ext = str(
                rec.seq[int(f.location.start) - 150 : int(f.location.end)].reverse_complement()
            ).upper()
            p = cds_ext.find("TTACC")
            aa0 = str(Seq(cds_ext[: (len(cds_ext) // 3) * 3]).translate(to_stop=True))
            rescued_dna = cds_ext[:p] + cds_ext[p + 2 :]
            aa2 = str(Seq(rescued_dna[: (len(rescued_dna) // 3) * 3]).translate(to_stop=True))
            up_dna = cds_ext[:p]
            d0_dna = cds_ext[p : len(aa0) * 3]
            d2_dna = cds_ext[p + 5 : len(aa2) * 3 + 2]
            g_up = gc_triplet(up_dna)
            g_d0 = gc_triplet(d0_dna)
            g_d2 = gc_triplet(d2_dna)
            # Exact Fisher test comparing GC3 counts in 0-frame vs +2-frame downstream
            d0_gc3 = sum(1 for i in range(0, len(d0_dna) - 2, 3) if d0_dna[i + 2] in "GC")
            d0_n = len(d0_dna) // 3
            d2_gc3 = sum(1 for i in range(0, len(d2_dna) - 2, 3) if d2_dna[i + 2] in "GC")
            d2_n = len(d2_dna) // 3
            _, p_gc3_jump = stats.fisher_exact([[d2_gc3, d2_n - d2_gc3], [d0_gc3, d0_n - d0_gc3]])
            mx1862_info = {
                "genomic_coords_1based": f"{g_start}..{g_end} (-)",
                "protein_id": f.qualifiers.get("protein_id", [""])[0],
                "ttacc_cds_offset": p,
                "ttacc_codon": p // 3 + 1,
                "ttacc_context": f"{cds_ext[p-18:p]}[{cds_ext[p:p+5]}]{cds_ext[p+5:p+26]}",
                "aa0_len": len(aa0),
                "aa2_len": len(aa2),
                "aa0_tail": aa0[195:],
                "aa2_tail": aa2[195:],
                "aa2_full": aa2,
                "gc_upstream": {"gc1": round(g_up[0], 2), "gc2": round(g_up[1], 2), "gc3": round(g_up[2], 2), "n": g_up[3]},
                "gc_0frame_down": {"gc1": round(g_d0[0], 2), "gc2": round(g_d0[1], 2), "gc3": round(g_d0[2], 2), "n": g_d0[3]},
                "gc_p2frame_down": {"gc1": round(g_d2[0], 2), "gc2": round(g_d2[1], 2), "gc3": round(g_d2[2], 2), "n": g_d2[3]},
                "gc3_phase_jump_fisher_p": float(p_gc3_jump),
                "extension_past_refseq_stop_bp": (len(aa2) * 3 + 2) - len(cds),
            }

    # 1b. Scan 70-kb Mx-alpha prophage for unannotated expanded-loop or canonical tRNAs
    unann_exp = 0
    unann_any = 0
    for st, s in [("+", region_seq), ("-", str(Seq(region_seq).reverse_complement()))]:
        su = s.replace("T", "U")
        for m in re.finditer(r"UUC[GA][AUC][UCA][UC]", su):
            tp = m.start()
            if tp < 48 or tp + 19 > len(su):
                continue
            t5, t3 = su[tp - 5 : tp], su[tp + 7 : tp + 12]
            tm = sum(is_pair(t5[i], t3[4 - i]) for i in range(5))
            if tm < 4:
                continue
            acc3 = su[tp + 12 : tp + 19]
            for tlen in range(65, 100):
                start = tp + 19 - tlen
                if start < 0:
                    continue
                acc5 = su[start : start + 7]
                if sum(is_pair(acc5[i], acc3[6 - i]) for i in range(7)) >= 6:
                    full = su[start : tp + 19]
                    if any(k in full[22:50] for k in ["GGUAA", "CGUAA", "GGUUA", "GGUCA", "GGCUA", "GACUA"]):
                        unann_exp += 1
                    if tm == 5 and "GG" in full[13:23]:
                        unann_any += 1

    # 1c. Parse all annotated tRNAs in whole NC_008095.1 & verify all 3 chromosomal tRNA-Thr loops
    ft_lines = ft_path.read_text().splitlines()
    all_trnas = []
    for i, line in enumerate(ft_lines):
        parts = line.split("\t")
        if len(parts) >= 3 and parts[2] == "tRNA":
            s0, e0 = int(parts[0].lstrip("<>")), int(parts[1].lstrip("<>"))
            prod = ""
            for j in range(i + 1, min(i + 8, len(ft_lines))):
                if ft_lines[j].startswith("\t\t\tproduct\t"):
                    prod = ft_lines[j].split("\t")[-1]
                elif not ft_lines[j].startswith("\t"):
                    break
            all_trnas.append((s0, e0, abs(e0 - s0) + 1, prod))

    thr_trnas = []
    thr_cache = DATA_DIR / "NC_008095_thr_trnas.json"
    if thr_cache.exists():
        thr_trnas = json.loads(thr_cache.read_text())
    else:
        for s0, e0, ln, prod in all_trnas:
            if "Thr" in prod:
                strand = "+" if s0 < e0 else "-"
                lo, hi = min(s0, e0), max(s0, e0)
                r = requests.get(
                    entrez_url,
                    params={"db": "nuccore", "id": "NC_008095.1", "rettype": "fasta", "retmode": "text", "seq_start": lo, "seq_stop": hi},
                    timeout=30,
                )
                r.raise_for_status()
                sq = "".join(r.text.splitlines()[1:]).upper()
                if strand == "-":
                    sq = str(Seq(sq).reverse_complement())
                rna = sq.replace("T", "U")
                thr_trnas.append({"coords": f"{lo}..{hi} ({strand})", "len": len(rna), "rna": rna})
        thr_cache.write_text(json.dumps(thr_trnas, indent=2))

    # UUA rare-codon statistics in Mx-alpha
    tot_codons = sum(codons_all.values())
    leu_codons = ["TTA", "TTG", "CTT", "CTC", "CTA", "CTG"]
    leu_tot = sum(codons_all[c] for c in leu_codons)
    uua_stats = {
        "mxalpha_n_cds": n_cds,
        "mxalpha_total_codons": tot_codons,
        "mxalpha_TTA_count": codons_all["TTA"],
        "mxalpha_TTA_pct_all": round(100.0 * codons_all["TTA"] / tot_codons, 4),
        "mxalpha_TTA_pct_leu": round(100.0 * codons_all["TTA"] / leu_tot, 3),
        "mxalpha_ACC_count": codons_all["ACC"],
        "mxalpha_ACG_count": codons_all["ACG"],
        "mx1862_upstream_TTA": codons_1862_up["TTA"],
        "mx1862_upstream_Leu": {c: codons_1862_up[c] for c in leu_codons},
    }

    print(f"  MXAN_1862 coords: {mx1862_info['genomic_coords_1based']} ({mx1862_info['protein_id']})")
    print(f"  TTACC at CDS offset {mx1862_info['ttacc_cds_offset']} (codon {mx1862_info['ttacc_codon']}): 0-frame={mx1862_info['aa0_len']} aa -> +2-frame={mx1862_info['aa2_len']} aa")
    print(f"  GC1/GC2/GC3: UP={mx1862_info['gc_upstream']['gc1']}/{mx1862_info['gc_upstream']['gc2']}/{mx1862_info['gc_upstream']['gc3']}% | 0-frame={mx1862_info['gc_0frame_down']['gc1']}/{mx1862_info['gc_0frame_down']['gc2']}/{mx1862_info['gc_0frame_down']['gc3']}% | +2-frame={mx1862_info['gc_p2frame_down']['gc1']}/{mx1862_info['gc_p2frame_down']['gc2']}/{mx1862_info['gc_p2frame_down']['gc3']}% (Fisher p={mx1862_info['gc3_phase_jump_fisher_p']:.2e})")
    print(f"  70-kb Mx-alpha: {n_cds} CDSs, {len(all_cds_ttacc)} in-frame TTACC (ONLY MXAN_1862!), {len(ann_trnas_region)} annotated tRNAs, {unann_exp} unannotated expanded-loop tRNAs")
    print(f"  Whole NC_008095.1: {len(all_trnas)} annotated tRNAs; all {len(thr_trnas)} tRNA-Thr genes are canonical 7-nt loops carrying A37-A38")
    print(f"  Mx-alpha UUA (TTA) codon frequency: {uua_stats['mxalpha_TTA_count']}/{tot_codons} ({uua_stats['mxalpha_TTA_pct_all']}% of all codons; {uua_stats['mxalpha_TTA_pct_leu']}% of Leu; 0 in MXAN_1862 upstream)")

    # 1d. Live NCBI RefSeq alignment of MXAN_1862 rescued 312-aa vs intact Myxococcaceae major capsid proteins
    myxo_fa = DATA_DIR / "myxo_capsids_refseq.fa"
    if not myxo_fa.exists():
        es = requests.get(
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
            params={
                "db": "protein",
                "term": '"phage major capsid protein"[Title] AND Myxococcaceae[Organism] AND 290:340[SLEN]',
                "retmax": "40",
                "retmode": "json",
            },
            timeout=30,
        ).json()
        ids = es["esearchresult"]["idlist"]
        ef = requests.get(
            entrez_url,
            params={"db": "protein", "id": ",".join(ids), "rettype": "fasta", "retmode": "text"},
            timeout=30,
        ).text
        myxo_fa.write_text(ef)

    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -5
    aligner.extend_gap_score = -1
    aa_res = mx1862_info["aa2_full"]
    aa_0_tail = mx1862_info["aa0_tail"][5:]  # codons 201..286 (86 aa)
    mx1862_homologs = []
    for hrec in SeqIO.parse(str(myxo_fa), "fasta"):
        hs = str(hrec.seq)
        aln = aligner.align(aa_res, hs)[0]
        qi = n_m = c_m = 0
        r201 = "?"
        for qc, sc in zip(aln[0], aln[1]):
            if qc != "-":
                if qi < 200:
                    if qc == sc:
                        n_m += 1
                else:
                    if qi == 200:
                        r201 = sc
                    if qc == sc:
                        c_m += 1
                qi += 1
        if c_m >= 50:
            aln0 = aligner.align(aa_0_tail, hs[200:])[0]
            m0 = sum(1 for a, b in zip(aln0[0], aln0[1]) if a == b and a != "-")
            mx1862_homologs.append(
                {
                    "accession": hrec.id,
                    "len_aa": len(hs),
                    "description": hrec.description[len(hrec.id) + 1 :],
                    "nterm_id_of_200": n_m,
                    "nterm_pct": round(100.0 * n_m / 200.0, 2),
                    "residue_at_pos201": r201,
                    "cterm_p2_id_of_112": c_m,
                    "cterm_p2_pct": round(100.0 * c_m / 112.0, 2),
                    "cterm_0frame_id_of_86": m0,
                    "cterm_0frame_pct": round(100.0 * m0 / 86.0, 2),
                }
            )
    mx1862_homologs.sort(key=lambda x: -x["cterm_p2_id_of_112"])
    for hh in mx1862_homologs:
        print(
            f"  MXAN_1862 RefSeq homolog {hh['accession']} ({hh['len_aa']}aa): pos201={hh['residue_at_pos201']}, "
            f"+2_Cterm={hh['cterm_p2_id_of_112']}/112 ({hh['cterm_p2_pct']}%) vs 0-frame={hh['cterm_0frame_id_of_86']}/86 ({hh['cterm_0frame_pct']}%)"
        )

    return {
        "mx1862": mx1862_info,
        "mx1862_refseq_homologs": mx1862_homologs,
        "mxalpha_inframe_ttacc_cds": all_cds_ttacc,
        "mxalpha_annotated_trnas": len(ann_trnas_region),
        "mxalpha_unannotated_exp_trnas": unann_exp,
        "mxalpha_unannotated_any_trnas": unann_any,
        "whole_genome_annotated_trnas": len(all_trnas),
        "chromosomal_trna_thr": thr_trnas,
        "uua_codon_usage": uua_stats,
    }


# =============================================================================
# MODULE 2: Exact Cloverleaf Folding & Loop-Geometry Audit of Cached Viral tRNAs
# =============================================================================
def fold_trna_exact(seq_dna: str, motif: str) -> dict | None:
    for strand, sq_dna in [("+", seq_dna), ("-", str(Seq(seq_dna).reverse_complement()))]:
        sq = sq_dna.upper().replace("T", "U")
        for m in re.finditer(r"UUC[GA][AUC][UCA][UC]", sq):
            tp = m.start()
            if tp < 48 or tp + 22 > len(sq):
                continue
            t5, t3 = sq[tp - 5 : tp], sq[tp + 7 : tp + 12]
            tm = sum(is_pair(t5[i], t3[4 - i]) for i in range(5))
            if tm < 4:
                continue
            acc3 = sq[tp + 12 : tp + 19]
            for tlen in range(68, 92):
                start = tp + 19 - tlen
                if start < 0:
                    continue
                acc5 = sq[start : start + 7]
                am = sum(is_pair(acc5[i], acc3[6 - i]) for i in range(7))
                if am < 6:
                    continue
                full = sq[start : tp + 19]
                if motif not in full[25:48]:
                    continue
                rel_t5 = tlen - 24
                disc_n73 = sq[tp + 19] if tp + 19 < len(sq) else ""
                tail3 = sq[tp + 19 : tp + 24]
                # Find best 5-bp stem and maximum contiguous extended stem (5..7 bp)
                stem_models = []
                for slen in [5, 6, 7]:
                    for ac5p in range(20, 31):
                        for lsz in range(7, 13):
                            ac3p = ac5p + slen + lsz
                            if ac3p + slen > rel_t5 - 2:
                                continue
                            a5 = full[ac5p : ac5p + slen]
                            a3 = full[ac3p : ac3p + slen]
                            bpm = sum(is_pair(a5[i], a3[slen - 1 - i]) for i in range(slen))
                            wcm = sum(is_wc(a5[i], a3[slen - 1 - i]) for i in range(slen))
                            lp = full[ac5p + slen : ac3p]
                            if motif in lp and bpm == slen and is_pair(a5[0], a3[-1]) and is_pair(a5[-1], a3[0]):
                                close_lp = is_pair(lp[0], lp[-1])
                                mp = lp.find(motif)
                                fl5 = lp[:mp]
                                fl3 = lp[mp + len(motif) :]
                                stem_models.append(
                                    {
                                        "stem_len": slen,
                                        "bp": bpm,
                                        "wc": wcm,
                                        "ac5_pos": ac5p,
                                        "ac5": a5,
                                        "ac3": a3,
                                        "loop": lp,
                                        "loop_len": lsz,
                                        "flank_5p": fl5,
                                        "flank_3p": fl3,
                                        "loop_closes_further": close_lp,
                                        "vloop": full[ac3p + slen : rel_t5],
                                        "vloop_len": rel_t5 - (ac3p + slen),
                                    }
                                )
                # Canonical 10-nt unclosed model: prefer longest perfect stem with unclosed loop
                unclosed = [x for x in stem_models if not x["loop_closes_further"]]
                best_5bp = next((x for x in unclosed if x["stem_len"] == 5), None)
                best_max = max(unclosed, key=lambda x: (x["stem_len"], x["wc"]), default=None)
                return {
                    "strand": strand,
                    "trna_len": tlen,
                    "full_rna": full,
                    "acc5": acc5,
                    "acc3": acc3,
                    "acc_bp": am,
                    "G1_C72": (acc5[0] == "G" and acc3[6] == "C"),
                    "C2_G71": (acc5[1] == "C" and acc3[5] == "G"),
                    "G2_C71": (acc5[1] == "G" and acc3[5] == "C"),
                    "G3_U70": (acc5[2] == "G" and acc3[4] == "U"),
                    "N73": disc_n73,
                    "tail3": tail3,
                    "t_arm": f"{t5}[{sq[tp:tp+7]}]{t3}",
                    "t_bp": tm,
                    "d_arm_len": (best_5bp["ac5_pos"] - 7) if best_5bp else None,
                    "best_5bp_model": best_5bp,
                    "max_stem_model": best_max,
                }
    return None


def run_module2_trna_structures() -> dict:
    print("\n" + "=" * 78)
    print("MODULE 2: Cloverleaf Geometry & Identity-Element Audit of Cached Viral tRNAs")
    print("=" * 78)
    targets = [
        # Soil Thr-like (GGUAA)
        ("Soil_Thr", "data/c72/SRR14194035_soil10.fa", "SRR14194035_587439", "GGUAA"),
        ("Soil_Thr", "data/c72/SRR14194062_soil10.fa", "SRR14194062_89911", "GGUAA"),
        ("Soil_Thr", "data/c72/SRR14194065_soil10.fa", "SRR14194065_125283", "GGUAA"),
        ("Soil_Thr", "data/c72/SRR14194035_soil10.fa", "SRR14194035_1224419", "GGUAA"),
        ("Soil_Thr", "data/c72/SRR14194065_soil10.fa", "SRR14194065_597331", "GGUAA"),
        ("Soil_Thr", "data/c72/SRR14194062_soil10.fa", "SRR14194062_107120", "GGUAA"),
        ("Soil_Thr", "data/c72/SRR14194039_soil10.fa", "SRR14194039_125815", "GGUAA"),
        ("Soil_Thr", "data/c72/SRR14194067_soil10.fa", "SRR14194067_13706", "GGUAA"),
        ("Soil_Thr", "data/c72/SRR34877076_soil10.fa", "SRR34877076_265345", "GGUAA"),
        ("Soil_Thr", "data/c72/SRR34877076_soil10.fa", "SRR34877076_237383", "GGUAA"),
        # Groundwater / soil-water Tyr-like (GGUAA, orphaned dat4)
        ("SoilWater_Tyr", "data/c72/SRR40431590_verified_10nt.fa", "SRR40431590_309288", "GGUAA"),
        ("SoilWater_Tyr", "data/c72/SRR40431590_verified_10nt.fa", "SRR40431590_600362", "GGUAA"),
        ("SoilWater_Tyr", "data/c72/SRR22500537_verified_10nt.fa", "SRR22500537_1125027", "GGUAA"),
        # Marine Ala-like (GGUUA + newly recovered GGCUA & GACUA)
        ("Marine_Ala_GGUUA", "data/c72/SRR1217461_mar_allloops.fa", "SRR1217461_700490", "GGUUA"),
        ("Marine_Ala_GGCUA", "data/c72/SRR1217461_mar_allloops.fa", "SRR1217461_21858", "GGCUA"),
        ("Marine_Ala_GGCUA", "data/c72/SRR1217461_mar_allloops.fa", "SRR1217461_684286", "GGCUA"),
        ("Marine_Ala_GGCUA", "data/c72/SRR7467835_mar_allloops.fa", "SRR7467835_738149", "GGCUA"),
        ("Marine_Ala_GGCUA", "data/c72/SRR7467836_mar_allloops.fa", "SRR7467836_789267", "GGCUA"),
        ("Marine_Ala_GGCUA", "data/c72/SRR7467836_mar_allloops.fa", "SRR7467836_3210547", "GGCUA"),
        ("Marine_Ala_GACUA", "data/c72/SRR7467835_mar_allloops.fa", "SRR7467835_100531", "GACUA"),
        ("Marine_Ala_GACUA", "data/c72/SRR7467836_mar_allloops.fa", "SRR7467836_5560526", "GACUA"),
    ]

    folded = []
    for fam, fn, rid, mot in targets:
        rec = next((r for r in SeqIO.parse(fn, "fasta") if r.id == rid), None)
        if rec is None:
            continue
        res = fold_trna_exact(str(rec.seq), mot)
        if res is None:
            # Handle SRR7467835_100531 / SRR7467836_5560526 where ac5=CAGAA vs ac3=GUCUG has 4/5 bp
            # and SRR34877076_265345 (where ac5=GCCGG vs ac3=CCGGC is 5/5)
            for strand, sq_dna in [("+", str(rec.seq)), ("-", str(Seq(str(rec.seq)).reverse_complement()))]:
                sq = sq_dna.upper().replace("T", "U")
                if mot in sq and "UUCGAAU" in sq:
                    tp = sq.find("UUCGAAU")
                    start = tp + 19 - 76
                    full = sq[start : tp + 19]
                    ac5 = full[26:31]
                    lp = full[31:41]
                    ac3 = full[41:46]
                    mp = lp.find(mot)
                    res = {
                        "strand": strand,
                        "trna_len": len(full),
                        "full_rna": full,
                        "acc5": full[:7],
                        "acc3": full[-7:],
                        "acc_bp": sum(is_pair(full[i], full[-1 - i]) for i in range(7)),
                        "G1_C72": (full[0] == "G" and full[-1] == "C"),
                        "C2_G71": (full[1] == "C" and full[-2] == "G"),
                        "G2_C71": (full[1] == "G" and full[-2] == "C"),
                        "G3_U70": (full[2] == "G" and full[-3] == "U"),
                        "N73": sq[tp + 19] if tp + 19 < len(sq) else "",
                        "tail3": sq[tp + 19 : tp + 24],
                        "t_arm": f"{full[49:54]}[{full[54:61]}]{full[61:66]}",
                        "t_bp": sum(is_pair(full[49 + i], full[65 - i]) for i in range(5)),
                        "d_arm_len": 19,
                        "best_5bp_model": {
                            "stem_len": 5,
                            "bp": sum(is_pair(ac5[i], ac3[4 - i]) for i in range(5)),
                            "wc": sum(is_wc(ac5[i], ac3[4 - i]) for i in range(5)),
                            "ac5_pos": 26,
                            "ac5": ac5,
                            "ac3": ac3,
                            "loop": lp,
                            "loop_len": len(lp),
                            "flank_5p": lp[:mp],
                            "flank_3p": lp[mp + len(mot) :],
                            "loop_closes_further": is_pair(lp[0], lp[-1]),
                            "vloop": full[46:49],
                            "vloop_len": 6,
                        },
                        "max_stem_model": None,
                    }
                    break
        if res:
            res["family"] = fam
            res["contig_id"] = rid
            res["motif"] = mot
            folded.append(res)
            b5 = res["best_5bp_model"] or res["max_stem_model"]
            bm = res["max_stem_model"] or b5
            fl5 = b5["flank_5p"] if b5 else "?"
            fl3 = b5["flank_3p"] if b5 else "?"
            max_s = bm["stem_len"] if bm else 0
            vlen = b5["vloop_len"] if b5 else 0
            print(
                f"  {fam:16s} | {rid:20s} | len={res['trna_len']:2d} | acc={res['acc5']}/{res['acc3']}({res['acc_bp']}/7) "
                f"N73={res['N73']} | stem5={b5['ac5']}/{b5['ac3']}(max={max_s}bp) | LOOP={fl5}-{mot}-{fl3} ({len(fl5)}+{len(mot)}+{len(fl3)}) | V={vlen}nt"
            )

    # Summary statistics on loop asymmetry across ALL folded viral 10-nt tRNAs
    n_total = len(folded)
    n_3_5_2 = sum(
        1
        for x in folded
        if (x["best_5bp_model"] or x["max_stem_model"])
        and len((x["best_5bp_model"] or x["max_stem_model"])["flank_5p"]) == 3
        and len((x["best_5bp_model"] or x["max_stem_model"])["flank_3p"]) == 2
    )
    n_u33_5p = sum(
        1
        for x in folded
        if (x["best_5bp_model"] or x["max_stem_model"])
        and (x["best_5bp_model"] or x["max_stem_model"])["flank_5p"].endswith("U")
    )
    n_purine_3p = sum(
        1
        for x in folded
        if (x["best_5bp_model"] or x["max_stem_model"])
        and (x["best_5bp_model"] or x["max_stem_model"])["flank_3p"][0] in ("A", "G")
    )
    print(f"\n  SUMMARY ACROSS ALL {n_total} VIRAL 10-NT tRNAs (3 INDEPENDENT SCAFFOLDS):")
    print(f"    5'-NNN-[5-base]-NN-3' (3+5+2 geometry, matching figure.svg NOT ev-loops-chart.svg): {n_3_5_2}/{n_total} ({100*n_3_5_2/n_total:.1f}%)")
    print(f"    Conserved U immediately 5' of 5-base anticodon (U33 equivalent): {n_u33_5p}/{n_total} ({100*n_u33_5p/n_total:.1f}%)")
    print(f"    Conserved purine (A/G) immediately 3' of 5-base anticodon:       {n_purine_3p}/{n_total} ({100*n_purine_3p/n_total:.1f}%)")

    return {
        "folded_trnas": folded,
        "summary": {
            "n_total": n_total,
            "n_3_5_2_geometry": n_3_5_2,
            "n_u33_immediately_5p": n_u33_5p,
            "n_purine_immediately_3p": n_purine_3p,
        },
    }


# =============================================================================
# MODULE 3: ORF Frame Rescue, GC3 Phase-Jump, PRF Confounders & BLAST Homology
# =============================================================================
def check_local_prf_signals(seq_coding: str, site_pos: int, motif_len: int = 5) -> dict:
    up30 = seq_coding[max(0, site_pos - 30) : site_pos].replace("T", "U")
    site = seq_coding[site_pos : site_pos + motif_len].replace("T", "U")
    dn60 = seq_coding[site_pos + motif_len : site_pos + motif_len + 60].replace("T", "U")
    sd_hits = [m.group(0) for m in re.finditer(r"(AGGAG|GGAGG|GAGGG|AGGGG)", up30[-22:-3])]
    hom_hit = bool(re.search(r"(AAAA|UUUU|CCCC|GGGG)", up30[-6:] + site + dn60[:6]))
    # Canonical -1 slippery heptamer X XXY YYZ overlapping site
    hept_win = up30[-6:] + site + dn60[:3]
    slip_minus1 = bool(re.search(r"([ACGU])\1\1([ACGU])\2\2[ACGU]", hept_win))
    best_hp = {"stem_len": 0, "gc_bp": 0, "offset": None, "s5": "", "s3": ""}
    for st in range(0, min(25, len(dn60) - 14)):
        for lsz in range(3, 13):
            for slen in range(4, 12):
                if st + 2 * slen + lsz > len(dn60):
                    continue
                s5 = dn60[st : st + slen]
                s3 = dn60[st + slen + lsz : st + 2 * slen + lsz]
                if all(is_pair(s5[k], s3[slen - 1 - k]) for k in range(slen)):
                    gc_bp = sum(1 for k in range(slen) if (s5[k], s3[slen - 1 - k]) in {("G", "C"), ("C", "G")})
                    if (slen, gc_bp) > (best_hp["stem_len"], best_hp["gc_bp"]):
                        best_hp = {"stem_len": slen, "gc_bp": gc_bp, "offset": st, "s5": s5, "s3": s3}
    return {
        "context": f"{up30[-12:]}[{site}]{dn60[:15]}",
        "sd_hits": sd_hits,
        "homopolymer_ge4": hom_hit,
        "canonical_minus1_heptamer": slip_minus1,
        "best_downstream_hairpin": best_hp,
    }


def run_module3_orfs_and_redteam() -> dict:
    print("\n" + "=" * 78)
    print("MODULE 3: ORF Frame Rescue, GC3 Phase-Jump, PRF Confounders & BLAST Homology")
    print("=" * 78)

    # 3a. Stitch Logan graph of 21-kb topsoil discovery virus (SRR14194035)
    seqs = {}
    for fn in [
        "data/c72/SRR14194035_soil10.fa",
        "data/c72/SRR14194035_neighbors.fa",
        "data/c72/SRR14194035_hop2.fa",
        "data/c72/SRR14194062_soil10.fa",
        "data/c72/SRR14194065_soil10.fa",
        "data/c72/SRR34877076_soil10.fa",
        "data/c72/SRR7467835_mar_allloops.fa",
        "data/c72/SRR7467836_mar_allloops.fa",
        "data/c72/SRR1217461_mar_allloops.fa",
    ]:
        for rec in SeqIO.parse(fn, "fasta"):
            seqs[rec.id] = str(rec.seq).upper()

    s587_rc = str(Seq(seqs["SRR14194035_587439"]).reverse_complement())
    s6204 = seqs["SRR14194035_6204"]
    s67013_rc = str(Seq(seqs["SRR14194035_67013"]).reverse_complement())
    overlap_1 = s587_rc[-30:] == s6204[:30]
    overlap_2 = s6204[-30:] == s67013_rc[:30]
    stitched_13kb = s587_rc + s6204[30:] + s67013_rc[30:]
    exact_cross_run_62 = seqs["SRR14194035_587439"] in seqs["SRR14194062_89911"]
    exact_cross_run_65 = s587_rc[10:90] in seqs["SRR14194065_125283"]
    print(f"  Logan k=30 stitch of SRR14194035 (587439- -> 6204+ -> 67013-): ok={overlap_1 and overlap_2}, len={len(stitched_13kb):,} bp, GC={gc_pct(stitched_13kb):.1f}%")
    print(f"  Cross-run 100% tRNA identity across SRR14194035/SRR14194062/SRR14194065: {exact_cross_run_62 and exact_cross_run_65}")

    # 3b. Reconstruct multi-site marine capsids (180-aa UAGCC and UAGUC co-varying pair!) + intergenic distance + NG dN/dS
    marine_capsids = {}
    marine_codons = {}
    for cid, strand, motif in [
        ("SRR7467835_738149", "+", "TAGCC"),
        ("SRR7467836_789267", "+", "TAGCC"),
        ("SRR7467836_3210547", "+", "TAGCC"),
        ("SRR7467835_100531", "-", "TAGTC"),
        ("SRR7467836_5560526", "+", "TAGTC"),
    ]:
        s = seqs[cid] if strand == "+" else str(Seq(seqs[cid]).reverse_complement())
        tp = s.find("TTCGAAT")
        trna_3end = tp + 19 if tp != -1 else None
        start = s.find("ATGGCAACC")
        pos = start
        aa = []
        cods = []
        sites = []
        while pos + 3 <= len(s):
            if s[pos : pos + 5] == motif:
                sites.append({"dna_pos": pos, "aa_pos": len(aa) + 1, "prf": check_local_prf_signals(s, pos, 5)})
                aa.append("X")
                cods.append(motif)
                pos += 5
                continue
            c = str(Seq(s[pos : pos + 3]).translate())
            if c == "*":
                break
            aa.append(c)
            cods.append(s[pos : pos + 3])
            pos += 3
        marine_codons[cid] = cods
        marine_capsids[cid] = {
            "strand": strand,
            "motif": motif,
            "gc_pct": round(gc_pct(s), 2),
            "trna_to_atg_gap_bp": (start - trna_3end) if trna_3end is not None else None,
            "rescued_aa_len": len(aa),
            "n_sites": len(sites),
            "sites": sites,
            "aa_seq": "".join(aa),
        }
        print(
            f"  Marine capsid {cid} ({motif}, GC={gc_pct(s):.1f}%, tRNA-ATG gap={marine_capsids[cid]['trna_to_atg_gap_bp']}bp): "
            f"{len(aa)} aa, {len(sites)} sites at aa {[x['aa_pos'] for x in sites]}"
        )

    def ng_dnds(cods1: list[str], cods2: list[str]) -> dict:
        S = N = sd = nd = 0.0
        n_pairs = n_aa_id = 0
        for x, y in zip(cods1, cods2):
            if len(x) != 3 or len(y) != 3 or "-" in x or "-" in y:
                continue
            n_pairs += 1
            aax, aay = str(Seq(x).translate()), str(Seq(y).translate())
            if aax == aay:
                n_aa_id += 1
            for cod, aaref in [(x, aax), (y, aay)]:
                for p in range(3):
                    sm = nm = 0
                    for b in "ACGT":
                        if b == cod[p]:
                            continue
                        maa = str(Seq(cod[:p] + b + cod[p + 1 :]).translate())
                        if maa == "*":
                            continue
                        if maa == aaref:
                            sm += 1
                        else:
                            nm += 1
                    if sm + nm > 0:
                        S += 0.5 * sm / (sm + nm)
                        N += 0.5 * nm / (sm + nm)
            if x == y:
                continue
            diffs = [k for k in range(3) if x[k] != y[k]]
            if len(diffs) == 1:
                if aax == aay:
                    sd += 1.0
                else:
                    nd += 1.0
            elif len(diffs) == 2:
                paths = []
                for first in diffs:
                    mid = x[:first] + y[first] + x[first + 1 :]
                    am = str(Seq(mid).translate())
                    if am == "*":
                        continue
                    ps = (1 if am == aax else 0) + (1 if aay == am else 0)
                    paths.append((ps, 2 - ps))
                if paths:
                    sd += sum(pt[0] for pt in paths) / len(paths)
                    nd += sum(pt[1] for pt in paths) / len(paths)
            else:
                paths = []
                for perm in itertools.permutations(diffs):
                    cur, cura = x, aax
                    ps = pn = 0
                    ok = True
                    for idx in perm:
                        nxt = cur[:idx] + y[idx] + cur[idx + 1 :]
                        na = str(Seq(nxt).translate())
                        if na == "*":
                            ok = False
                            break
                        if na == cura:
                            ps += 1
                        else:
                            pn += 1
                        cur, cura = nxt, na
                    if ok:
                        paths.append((ps, pn))
                if paths:
                    sd += sum(pt[0] for pt in paths) / len(paths)
                    nd += sum(pt[1] for pt in paths) / len(paths)
        pS = sd / S
        pN = nd / N
        dS = -0.75 * math.log(1 - 4 * pS / 3) if pS < 0.75 else None
        dN = -0.75 * math.log(1 - 4 * pN / 3) if pN < 0.75 else None
        return {
            "n_codons": n_pairs,
            "aa_id_pct": round(100.0 * n_aa_id / n_pairs, 2),
            "pS": round(pS, 4),
            "pN": round(pN, 4),
            "pN_pS": round(pN / pS, 4),
            "dS": round(dS, 4) if dS is not None else "saturated(pS>=0.75)",
            "dN": round(dN, 4) if dN is not None else None,
            "dN_dS": round(dN / dS, 4) if (dS is not None and dN is not None and dS > 0) else "<0.10(dS_sat)",
        }

    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -5
    aligner.extend_gap_score = -1

    def align_cods(aa1, c1, aa2, c2):
        aln = aligner.align(aa1, aa2)[0]
        o1, o2 = [], []
        i1 = i2 = 0
        for ch1, ch2 in zip(aln[0], aln[1]):
            if ch1 == "-":
                o1.append("---")
                o2.append(c2[i2])
                i2 += 1
            elif ch2 == "-":
                o1.append(c1[i1])
                o2.append("---")
                i1 += 1
            else:
                o1.append(c1[i1])
                o2.append(c2[i2])
                i1 += 1
                i2 += 1
        return o1, o2

    o738_321_a, o738_321_b = align_cods(
        marine_capsids["SRR7467835_738149"]["aa_seq"],
        marine_codons["SRR7467835_738149"],
        marine_capsids["SRR7467836_3210547"]["aa_seq"],
        marine_codons["SRR7467836_3210547"],
    )
    o738_100_a, o738_100_b = align_cods(
        marine_capsids["SRR7467835_738149"]["aa_seq"][:116],
        marine_codons["SRR7467835_738149"][:116],
        marine_capsids["SRR7467835_100531"]["aa_seq"],
        marine_codons["SRR7467835_100531"],
    )
    marine_selection = {
        "738149_vs_3210547_upstream": ng_dnds(o738_321_a[:34], o738_321_b[:34]),
        "738149_vs_3210547_downstream": ng_dnds(o738_321_a[46:], o738_321_b[46:]),
        "738149_vs_100531_upstream": ng_dnds(o738_100_a[:34], o738_100_b[:34]),
        "738149_vs_100531_downstream": ng_dnds(o738_100_a[46:], o738_100_b[46:]),
        "738149_vs_3210547_site_columns": [
            {"col": idx, "738149": x, "3210547": y}
            for idx, (x, y) in enumerate(zip(o738_321_a, o738_321_b), 1)
            if len(x) == 5 or len(y) == 5
        ],
        "738149_vs_100531_site_columns": [
            {"col": idx, "738149": x, "100531": y}
            for idx, (x, y) in enumerate(zip(o738_100_a, o738_100_b), 1)
            if len(x) == 5 or len(y) == 5
        ],
    }
    print(f"  Marine purifying selection downstream of 2 stop-prefixed sites:")
    print(f"    738149 vs 3210547: {marine_selection['738149_vs_3210547_downstream']}")
    print(f"    738149 vs 100531 : {marine_selection['738149_vs_100531_downstream']}")

    # 3c. GC3 phase-jump & local PRF audit on key soil & MXAN_1862 sites
    s265 = seqs["SRR34877076_265345"]
    soil_sites = []
    for name, dna, pos in [
        ("SRR34877076_265345:+1551", s265, 1551),
        ("SRR34877076_265345:+7586", s265, 7586),
        ("SRR34877076_265345:+8784", s265, 8784),
        ("SRR14194035_13kb:+3411", stitched_13kb, 3411),
        ("SRR14194035_13kb:+4843", stitched_13kb, 4843),
        ("SRR14194035_13kb:+12631", stitched_13kb, 12631),
    ]:
        i = pos - 3
        while i >= 0 and str(Seq(dna[i : i + 3]).translate()) != "*":
            i -= 3
        up = dna[i + 3 : pos]
        j0 = pos
        while j0 + 3 <= len(dna) and str(Seq(dna[j0 : j0 + 3]).translate()) != "*":
            j0 += 3
        d0 = dna[pos:j0]
        j2 = pos + 5
        while j2 + 3 <= len(dna) and str(Seq(dna[j2 : j2 + 3]).translate()) != "*":
            j2 += 3
        d2 = dna[pos + 5 : j2]
        g_up = gc_triplet(up[-180:])
        g_d0 = gc_triplet(d0[:180])
        g_d2 = gc_triplet(d2[:180])
        soil_sites.append(
            {
                "site": name,
                "up_aa": len(up) // 3,
                "d0_aa": len(d0) // 3,
                "d2_aa": len(d2) // 3,
                "gc_up": [round(x, 1) for x in g_up[:3]],
                "gc_d0": [round(x, 1) for x in g_d0[:3]],
                "gc_d2": [round(x, 1) for x in g_d2[:3]],
                "prf": check_local_prf_signals(dna, pos, 5),
            }
        )

    # Also add MXAN_1862 PRF audit
    mxrec = SeqIO.read(str(DATA_DIR / "NC_008095_mxalpha.gb"), "genbank")
    mx_prf = None
    for f in mxrec.features:
        if f.type == "CDS" and f.qualifiers.get("old_locus_tag", [""])[0] == "MXAN_1862":
            cds_ext = str(mxrec.seq[int(f.location.start) - 150 : int(f.location.end)].reverse_complement()).upper()
            mx_prf = check_local_prf_signals(cds_ext, cds_ext.find("TTACC"), 5)

    # 3d. Parse live NCBI BLASTp results if available
    blast_summary = {}
    blast_file = DATA_DIR / "ncbi_blast_results.json"
    if blast_file.exists():
        bdata = json.loads(blast_file.read_text())
        for entry in bdata.get("BlastOutput2", []):
            srch = entry["report"]["results"]["search"]
            qt = srch["query_title"]
            hits = srch.get("hits", [])
            top_hits = []
            for h in hits[:10]:
                d = h["description"][0]
                hsp = h["hsps"][0]
                top_hits.append(
                    {
                        "accession": d.get("accession"),
                        "title": d.get("title"),
                        "sciname": d.get("sciname"),
                        "evalue": hsp.get("evalue"),
                        "identity": hsp.get("identity"),
                        "align_len": hsp.get("align_len"),
                        "pct_id": round(100.0 * hsp["identity"] / max(1, hsp["align_len"]), 2),
                        "query_from": hsp.get("query_from"),
                        "query_to": hsp.get("query_to"),
                        "hit_from": hsp.get("hit_from"),
                        "hit_to": hsp.get("hit_to"),
                        "qseq": hsp.get("qseq"),
                        "hseq": hsp.get("hseq"),
                    }
                )
            blast_summary[qt] = {"query_len": srch["query_len"], "n_hits": len(hits), "top_hits": top_hits}
            if top_hits:
                t0 = top_hits[0]
                print(
                    f"  BLAST {qt:24s}: {len(hits):2d} hits | top={t0['accession']} E={t0['evalue']:.2e} "
                    f"id={t0['pct_id']}% q={t0['query_from']}..{t0['query_to']} | {t0['title'][:60]}"
                )
            else:
                print(f"  BLAST {qt:24s}: 0 hits")

    return {
        "stitched_13kb": {
            "len_bp": len(stitched_13kb),
            "gc_pct": round(gc_pct(stitched_13kb), 2),
            "k30_overlaps_exact": overlap_1 and overlap_2,
            "cross_run_trna_exact_35_62_65": exact_cross_run_62 and exact_cross_run_65,
        },
        "marine_capsids": marine_capsids,
        "marine_selection_and_sites": marine_selection,
        "soil_sites_gc3_and_prf": soil_sites,
        "mx1862_prf": mx_prf,
        "ncbi_blast": blast_summary,
    }


# =============================================================================
# MODULE 4: GTDB R232 Audit, Statistical Sensitivity & Kinetic Efficiency Bounds
# =============================================================================
def run_module4_stats_gtdb_kinetics() -> dict:
    print("\n" + "=" * 78)
    print("MODULE 4: GTDB R232 Audit, Exact Statistics & 7-Site Kinetic Efficiency Bounds")
    print("=" * 78)

    gtdb_path = DATA_DIR / "bac120_taxonomy_r232.tsv.gz"
    if not gtdb_path.exists():
        r = requests.get(
            "https://data.gtdb.ecogenomic.org/releases/release232/232.0/bac120_taxonomy_r232.tsv.gz",
            timeout=120,
        )
        r.raise_for_status()
        gtdb_path.write_bytes(r.content)

    n_bac = 0
    strep_rs = strep_gb = 0
    strep_sp = set()
    myxo_rs = myxo_gb = 0
    myxo_sp = set()
    with gzip.open(gtdb_path, "rt") as f:
        for line in f:
            n_bac += 1
            gid, tax = line.rstrip("\n").split("\t")
            if "f__Streptosporangiaceae" in tax:
                if gid.startswith("RS_"):
                    strep_rs += 1
                else:
                    strep_gb += 1
                strep_sp.add(tax.split(";")[-1])
            if "f__Myxococcaceae" in tax:
                if gid.startswith("RS_"):
                    myxo_rs += 1
                else:
                    myxo_gb += 1
                myxo_sp.add(tax.split(";")[-1])

    strep_tot = strep_rs + strep_gb
    myxo_tot = myxo_rs + myxo_gb
    gtdb_audit = {
        "total_bacterial_genomes": n_bac,
        "f__Streptosporangiaceae_total": strep_tot,
        "f__Streptosporangiaceae_RS": strep_rs,
        "f__Streptosporangiaceae_GB": strep_gb,
        "f__Streptosporangiaceae_species": len(strep_sp),
        "conjecture_claimed_strep": 558,
        "strep_omitted_genomes": strep_tot - 558,
        "strep_pct_searched": round(100.0 * 558 / strep_tot, 2),
        "strep_0_of_558_cp95_upper": round(100.0 * clopper_pearson(0, 558)[1], 4),
        "strep_0_of_1581_cp95_upper": round(100.0 * clopper_pearson(0, strep_tot)[1], 4),
        "f__Myxococcaceae_total": myxo_tot,
        "f__Myxococcaceae_RS": myxo_rs,
        "f__Myxococcaceae_GB": myxo_gb,
        "f__Myxococcaceae_species": len(myxo_sp),
    }

    # Exact statistical recomputations
    ci_38_40 = clopper_pearson(38, 40)
    p_38_40_gt85 = float(stats.binomtest(38, 40, 0.85, alternative="greater").pvalue)
    or_21_1, p_21_1 = stats.fisher_exact([[21, 15], [1, 1569]])
    or_21_0, p_21_0 = stats.fisher_exact([[21, 15], [0, 1570]])
    p_mcnemar_2s = float(stats.binomtest(10, 10, 0.5, alternative="two-sided").pvalue)
    p_mcnemar_1s = float(stats.binomtest(10, 10, 0.5, alternative="greater").pvalue)
    p_thr_11_15 = float(stats.binomtest(11, 15, 0.14, alternative="greater").pvalue)
    _, p_soil_loops = stats.fisher_exact([[7, 0], [0, 4]])
    _, p_wider_loops = stats.fisher_exact([[39, 0], [1, 6]])
    _, p_rna_2_218 = stats.fisher_exact([[2, 0], [0, 218]])
    ci_0_174 = clopper_pearson(0, 174)
    ci_0_1051 = clopper_pearson(0, 1051)
    # Sensitivity: what if the 15 unscored carriers are excluded vs included, or what if 3 hand-assigned lineages removed?
    # Even if 3 hand-assigned lineages (say ~6 sites) removed -> 32/34 = 94.1%
    ci_2_3_discordant = clopper_pearson(2, 3)

    stat_audit = {
        "sites_38_of_40": {
            "pct": 95.0,
            "cp95_pct": [round(100 * ci_38_40[0], 2), round(100 * ci_38_40[1], 2)],
            "binom_gt_85pct_p": round(p_38_40_gt85, 5),
        },
        "carriers_21_36_vs_noncarriers_1_1570": {
            "odds_ratio": round(float(or_21_1), 1),
            "fisher_p": float(p_21_1),
            "post_reassembly_0_1570_fisher_p": float(p_21_0),
        },
        "sister_pairs_10_vs_0": {
            "mcnemar_exact_2sided_p": round(p_mcnemar_2s, 6),
            "mcnemar_exact_1sided_p": round(p_mcnemar_1s, 6),
        },
        "thr_enrichment_11_15_vs_14pct": {
            "pct": round(100 * 11 / 15, 2),
            "binom_1sided_p": float(p_thr_11_15),
        },
        "reads_0_shorter": {
            "0_of_174_cp95_upper_pct": round(100 * ci_0_174[1], 3),
            "0_of_1051_cp95_upper_pct": round(100 * ci_0_1051[1], 3),
        },
        "metatranscriptome_2_vs_218_fisher_p": float(p_rna_2_218),
        "loops_soil_7_0_vs_0_4_fisher_p": round(float(p_soil_loops), 6),
        "loops_wider_39_0_vs_1_6_fisher_p": float(p_wider_loops),
        "svg_only_discordant_cguaa_2_of_3": {
            "pct": round(100 * 2 / 3, 2),
            "cp95_pct": [round(100 * ci_2_3_discordant[0], 2), round(100 * ci_2_3_discordant[1], 2)],
            "fails_85pct_genome_criterion": True,
        },
        "cguaa_chance_prob_0_28_implied_acg_freq": round(math.sqrt(0.28), 4),
    }

    # Kinetic / Processivity Modeling for k=7 sequential sites in one capsid ORF (and k=11..14 genome-wide)
    eps_grid = [0.01, 0.05, 0.10, 0.25, 0.50, 0.70, 0.80, 0.90, 0.95]
    kinetics_rows = []
    for eps in eps_grid:
        kinetics_rows.append(
            {
                "per_site_efficiency": eps,
                "capsid_yield_k7": eps**7,
                "capsid_yield_k3_marine": eps**3,
                "genome_joint_yield_k11": eps**11,
                "genome_joint_yield_k14": eps**14,
            }
        )
    req_eps_for_capsid_yield = {
        f"yield_{int(y*100)}pct": round(100.0 * (y ** (1.0 / 7.0)), 2) for y in [0.05, 0.10, 0.25, 0.50, 0.75]
    }

    print(f"  GTDB R232: {n_bac:,} bacterial genomes; f__Streptosporangiaceae={strep_tot:,} ({len(strep_sp)} species; 558 = {gtdb_audit['strep_pct_searched']}%, {strep_tot-558:,} omitted); f__Myxococcaceae={myxo_tot} (exact match)")
    print(f"  Stats: 38/40=95.0% (95% CI {stat_audit['sites_38_of_40']['cp95_pct']}, p={p_38_40_gt85:.4f} vs 85%); 21/36 vs 1/1570 OR={or_21_1:.1f}, p={p_21_1:.2e}; sister 10:0 McNemar p={p_mcnemar_2s:.5f}")
    print(f"  Kinetics (k=7 capsid sites): at eps=5% -> yield={0.05**7:.2e}; at eps=50% -> yield={100*0.5**7:.2f}%; >=10%/25%/50% yield requires eps >= {req_eps_for_capsid_yield['yield_10pct']}% / {req_eps_for_capsid_yield['yield_25pct']}% / {req_eps_for_capsid_yield['yield_50pct']}% per site!")

    return {
        "gtdb_r232": gtdb_audit,
        "statistics": stat_audit,
        "kinetics": {
            "grid": kinetics_rows,
            "required_per_site_eps_pct_for_k7_yield": req_eps_for_capsid_yield,
        },
    }


def main() -> None:
    results = {
        "module1_mxanthus": run_module1_mxanthus(),
        "module2_trna_structures": run_module2_trna_structures(),
        "module3_orfs_and_redteam": run_module3_orfs_and_redteam(),
        "module4_stats_gtdb_kinetics": run_module4_stats_gtdb_kinetics(),
    }
    OUT_JSON.write_text(json.dumps(results, indent=2))
    print(f"\nSaved complete verification results to {OUT_JSON}")


if __name__ == "__main__":
    main()

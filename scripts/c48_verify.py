#!/usr/bin/env python3
"""
Independent Computational Re-Measurement & Adversarial Red-Team Verification
for Claude Conjecture #48 (v3):
  "SR1 bacteria with a variant genetic code may carry genes that their bacterial hosts translate"

Reproducible primary-data pipeline operating on cached live downloads in data/c48/:
  1. All 213 public SR1 (Absconditabacterales) genomes:
       - All 143 GTDB r232 species-representative genomes (dat1)
       - All 70 newer NCBI taxid 221235 assemblies released >= 2025-11-01 (dat3)
       - All 6 single-contig chromosomes + 1 single-scaffold bin GCA_057283355.1 (dat2)
  2. Reference host genomes & UniProt profiles:
       - Bacteroides thetaiotaomicron (GCF_000011065.1)
       - Flavobacterium johnsoniae (GCF_000016645.1)
       - Allochromatium vinosum (GCF_000025485.1, Chromatiales Gammaproteobacteria)
       - UniProt T9SS CTD Type A/B (IPR026444 / IPR026341) and SprA (TIGR04189)
  3. Live Logan S3 metatranscriptome contigs (dat4/dat5):
       - SRR15242183 (human saliva RNA-seq)
       - ERR12687112 (PRJEB60856 human dental plaque RNA-seq)
       - ERR12687133 (PRJEB60856 human dental plaque RNA-seq)

Outputs structured JSON to data/c48/c48_results.json.
"""

import glob
import json
import math
import os
import pickle
import re
import subprocess
import time
from collections import Counter, defaultdict

import numpy as np
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices
from scipy.optimize import minimize
from scipy.stats import fisher_exact, mannwhitneyu, spearmanr

DATA_DIR = "data/c48"
OUT_JSON = os.path.join(DATA_DIR, "c48_results.json")

COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
SD_MOTIFS = ("AGGAG", "GGAGG", "GAGGA", "AAGGA", "AGGA", "GGAG")
FOURFOLD_PFX = {"GC", "GT", "AC", "CC"}  # Ala, Val, Thr, Pro (strictly excluding Gly & Arg)
PROM_BACT_RE = re.compile(r"TA[ACGT]{2}TTTG")
MOBILE_KW = (
    "integrase", "transposase", "recombinase", "phage", "prophage", "capsid",
    "tail", "terminase", "portal", "holin", "lysin", "relaxase", "conjugat",
    "mobiliz", "plasmid", "insertion sequence", "toxin", "antitoxin",
    "restriction", "crispr", "cas", "integron", "excisionase", "resolvase",
)
DAT2_ACCS = [
    "GCA_000503875.1",  # RAAC1
    "GCA_001007975.1",  # Aalborg-AAW-1
    "GCF_021057185.1",  # Candidatus Absconditicoccus praedator
    "GCA_023898485.1",  # HK-STAS-PATE-9
    "GCA_030429145.1",  # JAGOPC01 sp1
    "GCA_965231145.1",  # JAGOPC01 sp2
    "GCA_057283355.1",  # single-scaffold bin (5 contigs / 4 gaps)
]

CODE11 = {
    'TTT':'F','TTC':'F','TTA':'L','TTG':'L','CTT':'L','CTC':'L','CTA':'L','CTG':'L',
    'ATT':'I','ATC':'I','ATA':'I','ATG':'M','GTT':'V','GTC':'V','GTA':'V','GTG':'V',
    'TCT':'S','TCC':'S','TCA':'S','TCG':'S','CCT':'P','CCC':'P','CCA':'P','CCG':'P',
    'ACT':'T','ACC':'T','ACA':'T','ACG':'T','GCT':'A','GCC':'A','GCA':'A','GCG':'A',
    'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','CAT':'H','CAC':'H','CAA':'Q','CAG':'Q',
    'AAT':'N','AAC':'N','AAA':'K','AAG':'K','GAT':'D','GAC':'D','GAA':'E','GAG':'E',
    'TGT':'C','TGC':'C','TGA':'*','TGG':'W','CGT':'R','CGC':'R','CGA':'R','CGG':'R',
    'AGT':'S','AGC':'S','AGA':'R','AGG':'R','GGT':'G','GGC':'G','GGA':'G','GGG':'G',
}
CODE_SR1 = dict(CODE11)
CODE_SR1['TGA'] = 'G'
CODE_SR1['CGA'] = 'W'
CODE_SR1['CGG'] = 'W'


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def canon31(kmer: str) -> str:
    rc = revcomp(kmer)
    return kmer if kmer < rc else rc


def has_sd(up25: str) -> bool:
    win = up25[-18:-3]
    return any(m in win for m in SD_MOTIFS)


def has_a12(up25: str) -> bool:
    return len(up25) >= 12 and up25[-12] == "A"


def precompute_syn_sites(code):
    syn_s = {}
    for cod, aa in code.items():
        if aa == '*':
            continue
        s = 0.0
        for pos in range(3):
            for b in "ACGT":
                if b == cod[pos]:
                    continue
                if code[cod[:pos] + b + cod[pos + 1:]] == aa:
                    s += 1.0 / 3.0
        syn_s[cod] = (s, 3.0 - s)
    return syn_s


SYN11 = precompute_syn_sites(CODE11)
SYNSR1 = precompute_syn_sites(CODE_SR1)


def nei_gojobori_dn_ds(cods1, cods2, code, syn_tab):
    S = N = Sd = Nd = 0.0
    for c1, c2 in zip(cods1, cods2):
        if c1 not in syn_tab or c2 not in syn_tab:
            continue
        s1, n1 = syn_tab[c1]
        s2, n2 = syn_tab[c2]
        S += 0.5 * (s1 + s2)
        N += 0.5 * (n1 + n2)
        if c1 == c2:
            continue
        diffs = [p for p in range(3) if c1[p] != c2[p]]
        if len(diffs) == 1:
            if code[c1] == code[c2]:
                Sd += 1.0
            else:
                Nd += 1.0
        elif len(diffs) == 2:
            sd_p = nd_p = 0.0
            for first in diffs:
                mid = c1[:first] + c2[first] + c1[first + 1:]
                if code[mid] == '*':
                    continue
                sd_p += (1.0 if code[c1] == code[mid] else 0.0) + (1.0 if code[mid] == code[c2] else 0.0)
                nd_p += (0.0 if code[c1] == code[mid] else 1.0) + (0.0 if code[mid] == code[c2] else 1.0)
            Sd += 0.5 * sd_p
            Nd += 0.5 * nd_p
        else:
            if code[c1] == code[c2]:
                Sd += 1.5
                Nd += 1.5
            else:
                Sd += 0.5
                Nd += 2.5
    if S < 20 or N < 50:
        return None
    pS, pN = Sd / S, Nd / N
    if pS >= 0.72 or pN >= 0.72 or pS <= 0.01:
        return None
    dS = -0.75 * math.log(1.0 - (4.0 / 3.0) * pS)
    dN = -0.75 * math.log(1.0 - (4.0 / 3.0) * pN)
    return (dN, dS, dN / dS)


def compute_gc3_4fold(cseq: str):
    n4 = gc4 = 0
    for i in range(0, len(cseq) - 3, 3):
        cod = cseq[i:i + 3]
        if cod[:2] in FOURFOLD_PFX:
            n4 += 1
            if cod[2] in "GC":
                gc4 += 1
    return (gc4 / n4) if n4 >= 10 else None


def main():
    t0 = time.time()
    results = {"meta": {"timestamp": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}}

    # Load cached 213-genome ORF dataset and family analysis
    with open(os.path.join(DATA_DIR, "all213_orfs.pkl"), "rb") as f:
        all_genes = pickle.load(f)
    with open(os.path.join(DATA_DIR, "all213_summaries.json")) as f:
        summaries = json.load(f)
    with open(os.path.join(DATA_DIR, "family_analysis.pkl"), "rb") as f:
        fam_data = pickle.load(f)

    valid_accs = [a for a, s in summaries.items() if s["p_tga"] >= 0.12]
    gtdb_accs = {a for a in valid_accs if summaries[a]["source"] == "gtdb_r232"}
    recent_accs = {a for a in valid_accs if summaries[a]["source"] == "ncbi_recent"}
    flat_genes = [g for acc in valid_accs for g in all_genes[acc]]
    contig_map = defaultdict(list)
    for g in flat_genes:
        contig_map[(g["acc"], g["contig"])].append(g)
    for k in contig_map:
        contig_map[k].sort(key=lambda x: x["oi"])

    results["corpus"] = {
        "total_genomes_downloaded": len(summaries),
        "valid_p_tga_ge_012": len(valid_accs),
        "gtdb_r232_valid": len(gtdb_accs),
        "ncbi_recent_valid": len(recent_accs),
        "low_p_tga_excluded": [
            {"acc": a, "p_tga": s["p_tga"], "gc": s["gc"], "n_orfs": s["n_orfs"]}
            for a, s in summaries.items() if s["p_tga"] < 0.12
        ],
        "total_code25_orfs": len(flat_genes),
        "total_ugaf_informative_p005": sum(s["n_ugaf_inf"] for a, s in summaries.items() if a in valid_accs),
        "total_ugaf_at3_informative_p005": sum(s["n_ugaf_at3_inf"] for a, s in summaries.items() if a in valid_accs),
    }

    # --- 1. Benchmark unbiased Code-25 ORF caller & audit dat2 chromosomes (PGAP + Code-25) ---
    dat2_base = os.path.join(DATA_DIR, "dat2/ncbi_dataset/data")
    dat2_audit = {}
    for acc in DAT2_ACCS:
        s = summaries[acc]
        gs = all_genes[acc]
        ugau = [g for g in gs if g["n_tga"] > 0]
        ugaf = [g for g in gs if g["n_tga"] == 0 and g["p_zero"] < 0.05]
        a12_u = sum(has_a12(g["up25"]) for g in ugau) / max(1, len(ugau))
        a12_f = sum(has_a12(g["up25"]) for g in ugaf) / max(1, len(ugaf))
        sd_u = sum(has_sd(g["up25"]) for g in ugau) / max(1, len(ugau))
        sd_f = sum(has_sd(g["up25"]) for g in ugaf) / max(1, len(ugaf))
        entry = {
            "n_contigs": s["n_contigs"], "tot_len": s["tot_len"], "gc_pct": round(s["gc"] * 100, 2),
            "code25_orfs": s["n_orfs"], "p_tga": s["p_tga"], "p_tga_at3": s["p_tga_at3"],
            "n_ugaf_inf": len(ugaf),
            "a12_ugau_pct": round(a12_u * 100, 1), "a12_ugaf_pct": round(a12_f * 100, 1),
            "sd_ugau_pct": round(sd_u * 100, 1), "sd_ugaf_pct": round(sd_f * 100, 1),
        }
        # If PGAP Table-25 GenBank exists, also record exact PGAP stats and benchmark recall
        gbff = os.path.join(dat2_base, acc, "genomic.gbff")
        if os.path.exists(gbff):
            rec = next(SeqIO.parse(gbff, "genbank"))
            ttables = Counter()
            pgap_cds = []
            trna_key = []
            rfs = []
            for f in rec.features:
                if f.type == "tRNA":
                    prod = f.qualifiers.get("product", [""])[0]
                    note = f.qualifiers.get("note", [""])[0]
                    ac = f.qualifiers.get("anticodon", [""])[0]
                    if any(k in prod.lower() for k in ("gly", "trp", "arg")):
                        tseq = str(f.extract(rec.seq)).upper()
                        core = tseq[:-3] if tseq.endswith("CCA") else tseq
                        trna_key.append({"prod": prod, "len": len(tseq), "n73": core[-1], "info": (ac or note)[:50]})
                elif f.type == "CDS" and "pseudo" not in f.qualifiers:
                    tt = f.qualifiers.get("transl_table", ["?"])[0]
                    ttables[tt] += 1
                    prod = f.qualifiers.get("product", [""])[0]
                    gene = f.qualifiers.get("gene", [""])[0]
                    if any(k in (prod + " " + gene).lower() for k in ("release factor", "prfa", "prfb")):
                        rfs.append({"gene": gene, "prod": prod})
                    cseq = str(f.extract(rec.seq)).upper()
                    if len(cseq) % 3 == 0 and len(cseq) >= 90:
                        cods = [cseq[i:i + 3] for i in range(0, len(cseq) - 3, 3)]
                        loc = f.location
                        seq_s = str(rec.seq).upper()
                        up = seq_s[max(0, int(loc.start) - 25):int(loc.start)] if loc.strand == 1 else revcomp(seq_s[int(loc.end):min(len(seq_s), int(loc.end) + 25)])
                        pgap_cds.append({
                            "start": int(loc.start), "end": int(loc.end), "strand": loc.strand,
                            "n_tga": cods.count("TGA"),
                            "n_gly": sum(cods.count(c) for c in ("GGA", "GGC", "GGG", "GGT", "TGA")),
                            "up": up, "prod": prod,
                        })
            entry["pgap_transl_tables"] = dict(ttables)
            entry["pgap_release_factors"] = rfs
            entry["pgap_key_trnas"] = trna_key
            if ttables.get("25", 0) > 100:
                pg_tot_tga = sum(c["n_tga"] for c in pgap_cds)
                pg_tot_gly = sum(c["n_gly"] for c in pgap_cds)
                pg_ptga = pg_tot_tga / max(1, pg_tot_gly)
                pg_u = [c for c in pgap_cds if c["n_tga"] > 0]
                pg_f = [c for c in pgap_cds if c["n_tga"] == 0 and (1 - pg_ptga) ** c["n_gly"] < 0.05]
                entry["pgap_p_tga"] = round(pg_ptga, 4)
                entry["pgap_ugaf_inf"] = len(pg_f)
                entry["pgap_a12_ugau_pct"] = round(100 * sum(has_a12(c["up"]) for c in pg_u) / max(1, len(pg_u)), 1)
                entry["pgap_a12_ugaf_pct"] = round(100 * sum(has_a12(c["up"]) for c in pg_f) / max(1, len(pg_f)), 1)
                entry["pgap_sd_ugau_pct"] = round(100 * sum(has_sd(c["up"]) for c in pg_u) / max(1, len(pg_u)), 1)
                entry["pgap_sd_ugaf_pct"] = round(100 * sum(has_sd(c["up"]) for c in pg_f) / max(1, len(pg_f)), 1)
                _, p_sd_pg = fisher_exact([
                    [sum(has_sd(c["up"]) for c in pg_f), len(pg_f) - sum(has_sd(c["up"]) for c in pg_f)],
                    [sum(has_sd(c["up"]) for c in pg_u), len(pg_u) - sum(has_sd(c["up"]) for c in pg_u)],
                ])
                _, p_a12_pg = fisher_exact([
                    [sum(has_a12(c["up"]) for c in pg_f), len(pg_f) - sum(has_a12(c["up"]) for c in pg_f)],
                    [sum(has_a12(c["up"]) for c in pg_u), len(pg_u) - sum(has_a12(c["up"]) for c in pg_u)],
                ])
                entry["pgap_sd_fisher_p"] = float(p_sd_pg)
                entry["pgap_a12_fisher_p"] = float(p_a12_pg)
        dat2_audit[acc] = entry
    results["dat2_chromosomes"] = dat2_audit

    # --- 2. Core ev-code 212-genome family alignment summary (CGA & CGG separately + loose & strict majority) ---
    fam_results = fam_data["fam_results"]
    ctrl_results = fam_data["ctrl_results"]
    arg_fams = [r for r in fam_results if (r["cga_R_loose"] + r["cgg_R_loose"]) > (r["cga_W_loose"] + r["cgg_W_loose"])]
    trp_fams = [r for r in fam_results if (r["cga_W_loose"] + r["cgg_W_loose"]) > (r["cga_R_loose"] + r["cgg_R_loose"])]
    tie_fams = [r for r in fam_results if (r["cga_R_loose"] + r["cgg_R_loose"]) == (r["cga_W_loose"] + r["cgg_W_loose"])]
    best_arg_fams = sorted(
        [r for r in fam_results if r["R_cols"] >= 3 and r["R_cols"] >= 3 * r["W_cols"]],
        key=lambda x: x["R_cols"], reverse=True,
    )

    def tally_code(fams):
        cga_R = sum(r["cga_R_loose"] for r in fams)
        cga_W = sum(r["cga_W_loose"] for r in fams)
        cga_N = sum(r["cga_N_loose"] for r in fams)
        cgg_R = sum(r["cgg_R_loose"] for r in fams)
        cgg_W = sum(r["cgg_W_loose"] for r in fams)
        cgg_N = sum(r["cgg_N_loose"] for r in fams)
        cga_Rm = sum(r["cga_R_maj"] for r in fams)
        cga_Wm = sum(r["cga_W_maj"] for r in fams)
        cgg_Rm = sum(r["cgg_R_maj"] for r in fams)
        cgg_Wm = sum(r["cgg_W_maj"] for r in fams)
        return {
            "n_families": len(fams),
            "loose_total": {"Arg": cga_R + cgg_R, "Trp": cga_W + cgg_W, "Neither": cga_N + cgg_N,
                            "Arg_pct_RW": round(100 * (cga_R + cgg_R) / max(1, cga_R + cgg_R + cga_W + cgg_W), 2)},
            "loose_CGA": {"Arg": cga_R, "Trp": cga_W, "Neither": cga_N,
                          "Arg_pct_RW": round(100 * cga_R / max(1, cga_R + cga_W), 2)},
            "loose_CGG": {"Arg": cgg_R, "Trp": cgg_W, "Neither": cgg_N,
                          "Arg_pct_RW": round(100 * cgg_R / max(1, cgg_R + cgg_W), 2)},
            "strict_maj_total": {"Arg": cga_Rm + cgg_Rm, "Trp": cga_Wm + cgg_Wm},
            "strict_maj_CGA": {"Arg": cga_Rm, "Trp": cga_Wm},
            "strict_maj_CGG": {"Arg": cgg_Rm, "Trp": cgg_Wm},
        }

    ugaf_code = tally_code(fam_results)
    ctrl_code = tally_code(ctrl_results)
    _, p_code_rev = fisher_exact([
        [ugaf_code["loose_total"]["Arg"], ugaf_code["loose_total"]["Trp"]],
        [ctrl_code["loose_total"]["Arg"], ctrl_code["loose_total"]["Trp"]],
    ])
    _, p_cga_rev = fisher_exact([
        [ugaf_code["loose_CGA"]["Arg"], ugaf_code["loose_CGA"]["Trp"]],
        [ctrl_code["loose_CGA"]["Arg"], ctrl_code["loose_CGA"]["Trp"]],
    ])
    _, p_cgg_rev = fisher_exact([
        [ugaf_code["loose_CGG"]["Arg"], ugaf_code["loose_CGG"]["Trp"]],
        [ctrl_code["loose_CGG"]["Arg"], ctrl_code["loose_CGG"]["Trp"]],
    ])

    # Per-genome counts of Arg-favoring families
    acc_arg_fams = Counter()
    for r in arg_fams:
        for acc in {flat_genes[i]["acc"] for i in r["comp"]}:
            acc_arg_fams[acc] += 1
    arg_fam_counts_nonzero = list(acc_arg_fams.values())

    results["ev_code"] = {
        "pure_ugaf_families": ugaf_code,
        "ugau_control_families": ctrl_code,
        "fisher_p_all": float(p_code_rev),
        "fisher_p_CGA": float(p_cga_rev),
        "fisher_p_CGG": float(p_cgg_rev),
        "family_class_counts": {
            "Arg_favoring": len(arg_fams), "Best_Arg_ge3cols_ge3x": len(best_arg_fams),
            "Trp_favoring": len(trp_fams), "Tie_or_no_CGX": len(tie_fams),
            "Mixed_lt90pct_free": len(fam_data["mixed_families"]),
        },
        "genomes_with_ge1_Arg_fam": len(acc_arg_fams),
        "median_Arg_fams_per_positive_genome": float(np.median(arg_fam_counts_nonzero)) if arg_fam_counts_nonzero else 0,
        "max_Arg_fams_per_genome": max(arg_fam_counts_nonzero) if arg_fam_counts_nonzero else 0,
    }

    # --- 3. Stratification: Flanking synteny, GC/GC12/GC3/4f-GC3 amelioration, -12A, SD, AT3-Gly ---
    genome_gc3 = {acc: float(np.median([g["gc3"] for g in all_genes[acc] if g["n_tga"] > 0])) for acc in valid_accs}
    genome_gc12 = {acc: float(np.median([(3 * g["gc"] - g["gc3"]) / 2 for g in all_genes[acc] if g["n_tga"] > 0])) for acc in valid_accs}

    def stratify(idxs):
        gs = [flat_genes[i] for i in idxs]
        n = len(gs)
        dgc = [(g["gc"] - summaries[g["acc"]]["gc"]) * 100 for g in gs]
        dgc12 = [(((3 * g["gc"] - g["gc3"]) / 2) - genome_gc12[g["acc"]]) * 100 for g in gs]
        dgc3 = [(g["gc3"] - genome_gc3[g["acc"]]) * 100 for g in gs]
        dcgc = [(g["contig_gc"] - summaries[g["acc"]]["gc"]) * 100 for g in gs]
        return {
            "n_genes": n,
            "btwn_ugau_pct": round(100 * sum(g["has_left_ugau"] and g["has_right_ugau"] for g in gs) / max(1, n), 2),
            "imm_ugau_pct": round(100 * sum(g["imm_left_ugau"] and g["imm_right_ugau"] for g in gs) / max(1, n), 2),
            "any_ugau_pct": round(100 * sum(g["has_left_ugau"] or g["has_right_ugau"] for g in gs) / max(1, n), 2),
            "a12_pct": round(100 * sum(has_a12(g["up25"]) for g in gs) / max(1, n), 2),
            "sd_pct": round(100 * sum(has_sd(g["up25"]) for g in gs) / max(1, n), 2),
            "at3_gly_p005_pct": round(100 * sum(g["p_zero_at3"] < 0.05 for g in gs) / max(1, n), 2),
            "taa_stop_pct": round(100 * sum(g["stop"] == "TAA" for g in gs) / max(1, n), 2),
            "dGC_median": round(float(np.median(dgc)), 2),
            "dGC_iqr": [round(float(np.percentile(dgc, 25)), 2), round(float(np.percentile(dgc, 75)), 2)],
            "dGC12_median": round(float(np.median(dgc12)), 2),
            "dGC3_median": round(float(np.median(dgc3)), 2),
            "dGC3_iqr": [round(float(np.percentile(dgc3, 25)), 2), round(float(np.percentile(dgc3, 75)), 2)],
            "dContigGC_median": round(float(np.median(dcgc)), 2),
        }

    results["stratification"] = {
        "UGA_using_ALL": stratify([i for i, g in enumerate(flat_genes) if g["n_tga"] > 0]),
        "Pure_UGAf_Arg_favoring": stratify([i for r in arg_fams for i in r["comp"]]),
        "Pure_UGAf_Best_Arg": stratify([i for r in best_arg_fams for i in r["comp"]]),
        "Pure_UGAf_Trp_favoring": stratify([i for r in trp_fams for i in r["comp"]]),
        "Pure_UGAf_NoCGX_Tie": stratify([i for r in tie_fams for i in r["comp"]]),
        "Mixed_lt90pct_UGAf": stratify([i for comp, _, _ in fam_data["mixed_families"] for i in comp]),
    }

    # --- 4. Control 2: Per-genome GC3-adjusted binomial logistic regression for P(UGA | Gly) ---
    best_arg_gids = {flat_genes[i]["gid"] for r in best_arg_fams for i in r["comp"]}
    arg_gids = {flat_genes[i]["gid"] for r in arg_fams for i in r["comp"]}
    best_accs = {g["acc"] for g in flat_genes if g["gid"] in best_arg_gids}

    gc3_p0_best, gc3_tga_best, naive_p0_best = [], [], []
    gc3_p0_arg = []
    for acc in best_accs:
        gs = [g for g in all_genes[acc] if g["n_gly"] >= 3 and g["gid"] not in arg_gids]
        gc3s = np.array([g["gc3"] for g in gs])
        ks = np.array([g["n_tga"] for g in gs], dtype=float)
        ns = np.array([g["n_gly"] for g in gs], dtype=float)
        def nll(theta):
            eta = np.clip(theta[0] + theta[1] * gc3s, -20, 20)
            p = 1.0 / (1.0 + np.exp(-eta))
            return -np.sum(ks * np.log(p + 1e-12) + (ns - ks) * np.log(1 - p + 1e-12))
        b0, b1 = minimize(nll, [0.0, -3.0], method="BFGS").x
        p_naive = summaries[acc]["p_tga"]
        for g in all_genes[acc]:
            if g["gid"] in arg_gids:
                p_gc3 = float(1.0 / (1.0 + np.exp(-np.clip(b0 + b1 * g["gc3"], -20, 20))))
                p0 = (1.0 - p_gc3) ** g["n_gly"]
                gc3_p0_arg.append(p0)
                if g["gid"] in best_arg_gids:
                    gc3_p0_best.append(p0)
                    gc3_tga_best.append(p_gc3 * g["n_gly"])
                    naive_p0_best.append((1.0 - p_naive) ** g["n_gly"])

    results["control2_gc3_regression"] = {
        "best_arg_n": len(gc3_p0_best),
        "best_arg_total_gly": sum(g["n_gly"] for g in flat_genes if g["gid"] in best_arg_gids),
        "best_arg_observed_uga": 0,
        "best_arg_expected_uga_gc3_adjusted": round(float(sum(gc3_tga_best)), 1),
        "best_arg_expected_ugafree_naive": round(float(sum(naive_p0_best)), 2),
        "best_arg_expected_ugafree_gc3_adjusted": round(float(sum(gc3_p0_best)), 2),
        "best_arg_still_p005_after_gc3": sum(p < 0.05 for p in gc3_p0_best),
        "all_arg_n": len(gc3_p0_arg),
        "all_arg_expected_ugafree_gc3_adjusted": round(float(sum(gc3_p0_arg)), 2),
        "all_arg_still_p005_after_gc3": sum(p < 0.05 for p in gc3_p0_arg),
    }

    # --- 5. Within-same-genome code control, neutral 4f-GC3, deep GTDB synteny, dN/dS, Arg substitutions ---
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -0.5

    # Within-same-genome control
    wsg_cga_R = wsg_cga_W = wsg_cgg_R = wsg_cgg_W = 0
    per_acc_rw = defaultdict(lambda: [0, 0])
    for r in ctrl_results:
        memb = [i for i in r["members"] if flat_genes[i]["acc"] in best_accs]
        if len(memb) < 2:
            continue
        anc = memb[0]
        ap = flat_genes[anc]["prot_x"]
        col_obs = [[] for _ in range(len(ap))]
        anc_cga, anc_cgg = set(flat_genes[anc]["cga_pos"]), set(flat_genes[anc]["cgg_pos"])
        for p in range(len(ap)):
            ct = "CGA" if p in anc_cga else ("CGG" if p in anc_cgg else "OTH")
            col_obs[p].append((flat_genes[anc]["acc"], ap[p], ct))
        for m in memb[1:]:
            mp = flat_genes[m]["prot_x"]
            m_cga, m_cgg = set(flat_genes[m]["cga_pos"]), set(flat_genes[m]["cgg_pos"])
            aln = aligner.align(ap, mp)[0]
            for (a0, a1), (b0, b1) in zip(*aln.aligned):
                for off in range(a1 - a0):
                    bp = b0 + off
                    ct = "CGA" if bp in m_cga else ("CGG" if bp in m_cgg else "OTH")
                    col_obs[a0 + off].append((flat_genes[m]["acc"], mp[bp], ct))
        for obs in col_obs:
            for k, (acc, aa, ct) in enumerate(obs):
                if ct not in ("CGA", "CGG"):
                    continue
                others = [o[1] for j, o in enumerate(obs) if j != k and o[1] != "X"]
                if not others:
                    continue
                nR, nW = others.count("R"), others.count("W")
                if nR > nW:
                    if ct == "CGA": wsg_cga_R += 1
                    else: wsg_cgg_R += 1
                    per_acc_rw[acc][0] += 1
                elif nW > nR:
                    if ct == "CGA": wsg_cga_W += 1
                    else: wsg_cgg_W += 1
                    per_acc_rw[acc][1] += 1

    results["within_same_genome_control"] = {
        "n_best_arg_genomes": len(best_accs),
        "n_testable_in_ugau_ctrl": len(per_acc_rw),
        "genomes_trp_gt_arg": sum(1 for r, w in per_acc_rw.values() if w > r),
        "genomes_arg_ge_trp": sum(1 for r, w in per_acc_rw.values() if r >= w),
        "ugau_CGA_R_W": [wsg_cga_R, wsg_cga_W],
        "ugau_CGG_R_W": [wsg_cgg_R, wsg_cgg_W],
    }

    # Load genome DNA seqs lazily for Best-Arg + control dN/dS & 4f-GC3
    genome_seqs = {}
    def get_cseq(g):
        acc = g["acc"]
        if acc not in genome_seqs:
            fna = glob.glob(os.path.join(DATA_DIR, f"genomes/{acc}/*_genomic.fna"))[0]
            genome_seqs[acc] = {r.id: str(r.seq).upper() for r in SeqIO.parse(fna, "fasta")}
        s = genome_seqs[acc][g["contig"]][g["start"]:g["end"]]
        return s if g["strand"] == 1 else revcomp(s)

    # Neutral 4-fold GC3 (Ala/Val/Thr/Pro)
    genome_4f = {}
    for acc in best_accs:
        vals = [compute_gc3_4fold(get_cseq(g)) for g in all_genes[acc] if g["n_tga"] > 0 and g["len_aa"] >= 100]
        vals = [v for v in vals if v is not None]
        genome_4f[acc] = float(np.median(vals)) if vals else 0.25

    ba_d4f = []
    for r in best_arg_fams:
        for i in r["comp"]:
            g = flat_genes[i]
            v = compute_gc3_4fold(get_cseq(g))
            if v is not None:
                ba_d4f.append((v - genome_4f[g["acc"]]) * 100)

    # dN/dS on GTDB pairs
    def sample_dnds(fams, code, syn_tab, max_fams=40):
        vals = []
        for r in fams[:max_fams]:
            comp = r.get("comp", r.get("members", []))
            by_acc = {}
            for i in comp:
                a = flat_genes[i]["acc"]
                if a in gtdb_accs and a not in by_acc:
                    by_acc[a] = i
            reps = list(by_acc.values())[:8]
            for a_i in range(len(reps)):
                for b_i in range(a_i + 1, len(reps)):
                    g1, g2 = flat_genes[reps[a_i]], flat_genes[reps[b_i]]
                    c1s, c2s = get_cseq(g1), get_cseq(g2)
                    c1 = [c1s[k:k + 3] for k in range(0, len(c1s) - 3, 3)]
                    c2 = [c2s[k:k + 3] for k in range(0, len(c2s) - 3, 3)]
                    aln = aligner.align(g1["prot_x"], g2["prot_x"])[0]
                    ac1, ac2 = [], []
                    for (a0, a1), (b0, b1) in zip(*aln.aligned):
                        for off in range(a1 - a0):
                            ac1.append(c1[a0 + off])
                            ac2.append(c2[b0 + off])
                    res = nei_gojobori_dn_ds(ac1, ac2, code, syn_tab)
                    if res:
                        vals.append(res)
        return vals

    ba_dnds = sample_dnds(best_arg_fams, CODE11, SYN11, 40)
    ct_dnds = sample_dnds(ctrl_results, CODE_SR1, SYNSR1, 40)
    _, p_dnds = mannwhitneyu([x[2] for x in ba_dnds], [x[2] for x in ct_dnds])

    results["selection_and_amelioration"] = {
        "best_arg_dGC3_4fold_median": round(float(np.median(ba_d4f)), 2),
        "best_arg_dGC3_4fold_iqr": [round(float(np.percentile(ba_d4f, 25)), 2), round(float(np.percentile(ba_d4f, 75)), 2)],
        "best_arg_dNdS": {
            "n_gtdb_pairs": len(ba_dnds),
            "median": round(float(np.median([x[2] for x in ba_dnds])), 3),
            "iqr": [round(float(np.percentile([x[2] for x in ba_dnds], 25)), 3),
                    round(float(np.percentile([x[2] for x in ba_dnds], 75)), 3)],
            "median_dS": round(float(np.median([x[1] for x in ba_dnds])), 2),
            "pct_lt_025": round(100 * float(np.mean([x[2] < 0.25 for x in ba_dnds])), 1),
        },
        "ugau_ctrl_dNdS": {
            "n_gtdb_pairs": len(ct_dnds),
            "median": round(float(np.median([x[2] for x in ct_dnds])), 3),
            "iqr": [round(float(np.percentile([x[2] for x in ct_dnds], 25)), 3),
                    round(float(np.percentile([x[2] for x in ct_dnds], 75)), 3)],
            "median_dS": round(float(np.median([x[1] for x in ct_dnds])), 2),
            "pct_lt_025": round(100 * float(np.mean([x[2] < 0.25 for x in ct_dnds])), 1),
        },
        "dNdS_mannwhitney_p": float(p_dnds),
    }

    # --- 6. Load cached T9SS + Promoter results ---
    with open(os.path.join(DATA_DIR, "t9ss_and_promoters.json")) as f:
        results["t9ss_and_promoters"] = json.load(f)

    # --- 7. Live 3-run Logan S3 RNA-seq Audit (SRR15242183, ERR12687112, ERR12687133) ---
    rng = np.random.default_rng(42)
    kmer_to_probes = defaultdict(list)
    gene_probe_counts = defaultdict(int)
    for acc in valid_accs:
        fna = glob.glob(os.path.join(DATA_DIR, f"genomes/{acc}/*_genomic.fna"))[0]
        seqs = {r.id: str(r.seq).upper() for r in SeqIO.parse(fna, "fasta")}
        genes = all_genes[acc]
        arg_g = [g for g in genes if g["gid"] in arg_gids]
        ugau_g = [g for g in genes if g["n_tga"] > 0 and g["len_aa"] >= 100]
        ugau_sample = [ugau_g[i] for i in rng.choice(len(ugau_g), min(50, len(ugau_g)), replace=False)]

        def add_probes(g, cls):
            s = seqs[g["contig"]][g["start"]:g["end"]]
            L = len(s)
            if L < 60:
                return
            positions = np.linspace(15, L - 46, min(8, max(1, (L - 60) // 35)), dtype=int)
            seen = set()
            for p in positions:
                km = s[p:p + 31]
                if len(km) == 31 and set(km) <= {"A", "C", "G", "T"}:
                    ck = canon31(km)
                    if ck not in seen:
                        seen.add(ck)
                        kmer_to_probes[ck].append((acc, cls, g["gid"]))
                        gene_probe_counts[(acc, cls, g["gid"])] += 1

        for g in arg_g:
            add_probes(g, "best_arg" if g["gid"] in best_arg_gids else "other_arg")
        for g in ugau_sample:
            add_probes(g, "ugau_ctrl")

        by_c = defaultdict(list)
        for g in genes:
            by_c[g["contig"]].append((g["start"], g["end"]))
        ig_n = 0
        for cid, ivs in by_c.items():
            if ig_n >= 80:
                break
            ivs.sort()
            s = seqs[cid]
            for k in range(len(ivs) - 1):
                gst, gen = ivs[k][1] + 20, ivs[k + 1][0] - 20
                if gen - gst >= 31:
                    km = s[gst:gst + 31]
                    if set(km) <= {"A", "C", "G", "T"}:
                        ck = canon31(km)
                        kmer_to_probes[ck].append((acc, "intergenic", f"{acc}|ig_{ig_n}"))
                        gene_probe_counts[(acc, "intergenic", f"{acc}|ig_{ig_n}")] += 1
                        ig_n += 1
                        if ig_n >= 80:
                            break

    probe_set = set(kmer_to_probes.keys())
    both_set = probe_set | {revcomp(k) for k in probe_set}

    logan_runs = {}
    pass_pairs = []  # (run, acc, u_rate, ig_rate, ba_h, ba_t, oa_h, oa_t, ba_det, ba_n, oa_det, oa_n)
    for run in ["SRR15242183", "ERR12687112", "ERR12687133"]:
        zst = os.path.join(DATA_DIR, f"logan/{run}.contigs.fa.zst")
        if not os.path.exists(zst):
            continue
        proc = subprocess.Popen(["/opt/homebrew/bin/zstd", "-dc", zst], stdout=subprocess.PIPE, text=True, bufsize=1024 * 1024)
        matched = set()
        n_ctgs = 0
        for line in proc.stdout:
            if line.startswith(">"):
                n_ctgs += 1
                continue
            seq = line.strip().upper()
            if len(seq) < 31:
                continue
            for i in range(len(seq) - 30):
                km = seq[i:i + 31]
                if km in both_set:
                    matched.add(canon31(km))
        proc.wait()

        acc_hits = defaultdict(lambda: defaultdict(int))
        acc_tot = defaultdict(lambda: defaultdict(int))
        gene_hits = defaultdict(int)
        for ck in probe_set:
            hit = ck in matched
            for acc, cls, gid in kmer_to_probes[ck]:
                acc_tot[acc][cls] += 1
                if hit:
                    acc_hits[acc][cls] += 1
                    gene_hits[(acc, cls, gid)] += 1

        det_rows = []
        for acc in valid_accs:
            ut = acc_tot[acc]["ugau_ctrl"]
            if ut == 0:
                continue
            ur = acc_hits[acc]["ugau_ctrl"] / ut
            igr = acc_hits[acc]["intergenic"] / max(1, acc_tot[acc]["intergenic"])
            if ur >= 0.10:
                ba_genes = [gid for (a, c, gid) in gene_probe_counts if a == acc and c == "best_arg"]
                oa_genes = [gid for (a, c, gid) in gene_probe_counts if a == acc and c == "other_arg"]
                ba_det = sum(1 for gid in ba_genes if gene_hits[(acc, "best_arg", gid)] >= 2)
                oa_det = sum(1 for gid in oa_genes if gene_hits[(acc, "other_arg", gid)] >= 2)
                passed = igr < 0.5 * ur
                row = {
                    "acc": acc, "pass_rna_filter": passed,
                    "ugau_rate": round(ur, 4), "ig_rate": round(igr, 4),
                    "best_arg_31m": [acc_hits[acc]["best_arg"], acc_tot[acc]["best_arg"]],
                    "best_arg_genes_det": [ba_det, len(ba_genes)],
                    "other_arg_31m": [acc_hits[acc]["other_arg"], acc_tot[acc]["other_arg"]],
                    "other_arg_genes_det": [oa_det, len(oa_genes)],
                }
                det_rows.append(row)
                if passed:
                    pass_pairs.append((run, acc, ur, igr,
                                       acc_hits[acc]["best_arg"], acc_tot[acc]["best_arg"],
                                       acc_hits[acc]["other_arg"], acc_tot[acc]["other_arg"],
                                       ba_det, len(ba_genes), oa_det, len(oa_genes)))
        det_rows.sort(key=lambda x: x["ugau_rate"], reverse=True)
        logan_runs[run] = {
            "n_contigs": n_ctgs,
            "matched_sr1_31mers": len(matched),
            "n_genomes_ge10pct_ugau": len(det_rows),
            "n_genomes_passing_dna_ctrl": sum(r["pass_rna_filter"] for r in det_rows),
            "genomes": det_rows,
        }

    # Compute pooled within-pair rate ratio (Best-Arg / UGAu and All-Arg / UGAu) across passing RNA genome-run pairs
    ba_num = sum(p[4] for p in pass_pairs)
    ba_exp = sum(p[5] * p[2] for p in pass_pairs)
    all_arg_num = sum(p[4] + p[6] for p in pass_pairs)
    all_arg_exp = sum((p[5] + p[7]) * p[2] for p in pass_pairs)
    results["logan_rna_audit"] = {
        "runs": logan_runs,
        "passing_pairs_count": len(pass_pairs),
        "best_arg_31m_observed": ba_num,
        "best_arg_31m_expected_at_ugau_rate": round(ba_exp, 2),
        "best_arg_rate_ratio": round(ba_num / ba_exp, 2) if ba_exp > 0 else None,
        "all_arg_31m_observed": all_arg_num,
        "all_arg_31m_expected_at_ugau_rate": round(all_arg_exp, 2),
        "all_arg_rate_ratio": round(all_arg_num / all_arg_exp, 2) if all_arg_exp > 0 else None,
        "passing_pairs_detail": [
            {"run": p[0], "acc": p[1], "ugau_pct": round(p[2] * 100, 1), "ig_pct": round(p[3] * 100, 1),
             "best_arg_31m": f"{p[4]}/{p[5]}", "best_arg_genes": f"{p[8]}/{p[9]}",
             "other_arg_31m": f"{p[6]}/{p[7]}", "other_arg_genes": f"{p[10]}/{p[11]}"}
            for p in pass_pairs
        ],
    }

    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=2)
    print(f"Wrote {OUT_JSON} in {time.time() - t0:.1f}s")
    print("Logan 3-run RNA summary:", json.dumps({k: v for k, v in results["logan_rna_audit"].items() if k != "runs"}, indent=2))


if __name__ == "__main__":
    main()

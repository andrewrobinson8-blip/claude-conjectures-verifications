#!/usr/bin/env python3
"""
Deep Open-Data Follow-Up Research on Claude Conjecture #152:
  "De novo 3-4-bp duplications in human genomic hotspots may be predominantly maternal"

Addresses three decisive open questions using cached open public datasets:
  1. Oocyte-Expression vs. Gene-Length, Exon-Count, Transcript-Density & Local-GC Confounding
     across all 3,096 GENCODE v46 convergent 3' protein-coding gene pairs, using three
     independent expression atlases:
       - Zhang et al. (2018, Mol Cell, GSE107746): 80 human single oocytes across 5
         folliculogenesis stages (primordial, primary, secondary, antral, preovulatory)
         + 71 matched somatic granulosa cells
       - Human Protein Atlas (HPA) single-cell RNA-seq (155 human cell types: oocytes,
         granulosa, ovarian stroma, 6 male spermatogenesis cell types, somatic median)
       - GTEx v8 bulk tissue median TPM (54 tissues: Ovary, Testis, somatic median)
  2. GC/AT-Stratified Convergent-3' Enrichment & Maternal Flip (controlling for 21-bp GC
     and mismatched-period STR / >=85% AT masking) + Head-to-Head 4-bp vs 3-bp Dissection
     and TOP2 4-bp Staggered-Overhang Cleavage-Site Biochemistry Footprint (controlled
     against both paternal/outside empirical dups and GC-matched simulated left-aligned dups).
  3. Stratified Maternal Age Slopes (Palsson proband.info.tsv, n=5,400 probands with ages)
     by 3-bp vs 4-bp, AT-rich vs GC-balanced, oocyte-expression strata, and clean vs flagged,
     plus exact analytical & Monte Carlo Poisson statistical power calculations.

Run with:
  /Users/andrewrobinson/research/claude-conjectures-verifications/.venv/bin/python scripts/c152_followup_deep.py
"""

import bisect
import csv
import gzip
import json
import math
import re
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, stats

OUT = Path("data/c152_followup")
DNM_PATH = OUT / "palsson/DecodeGenetics-PalssonEtAl_Nature_2024-8e49794/data/DNMs/dnms.tsv"
PROBAND_PATH = OUT / "palsson/DecodeGenetics-PalssonEtAl_Nature_2024-8e49794/data/cohort/proband.info.tsv"
GENCODE_BASIC = OUT / "wgEncodeGencodeBasicV46.txt.gz"
GENCODE_ATTRS = OUT / "wgEncodeGencodeAttrsV46.txt.gz"
GTEX_PATH = OUT / "GTEx_v8_gene_median_tpm.gct.gz"
HPA_SC_PATH = OUT / "hpa_rna_single_cell_type.tsv.zip"
GSE107746_PATH = OUT / "GSE107746_Folliculogenesis_FPKM.log2.txt.gz"

INS34_CACHE = OUT / "iceland_ins34_flanks.json"
PAIR_GC_CACHE = OUT / "conv3p_pair_seqstats.json"
SNV_GC_CACHE = OUT / "snv_gc21_sample.json"
SIM_NULL_CACHE = OUT / "sim_conv3p_dup_null.json"

AUTOS = {f"chr{i}" for i in range(1, 23)}
COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def revcomp(s):
    return s.translate(COMP)[::-1]


# =============================================================================
# STATISTICAL HELPERS
# =============================================================================

def wilson_ci(k, n, z=1.959963984540054):
    if n == 0:
        return (0.0, 0.0)
    p = k / n
    d = 1.0 + z * z / n
    c = (p + z * z / (2.0 * n)) / d
    h = z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / d
    return (max(0.0, c - h), min(1.0, c + h))


def rate_ratio_ci(k1, n1, k2, n2, z=1.959963984540054):
    if k1 <= 0 or k2 <= 0 or n1 <= 0 or n2 <= 0:
        return (0.0, 0.0, 0.0)
    rr = (k1 / n1) / (k2 / n2)
    se = math.sqrt((1.0 / k1) - (1.0 / n1) + (1.0 / k2) - (1.0 / n2))
    return (rr, rr * math.exp(-z * se), rr * math.exp(z * se))


def or_ci(a, b, c, d, z=1.959963984540054):
    if min(a, b, c, d) <= 0:
        a2, b2, c2, d2 = a + 0.5, b + 0.5, c + 0.5, d + 0.5
        orm = (a2 * d2) / (b2 * c2)
        se = math.sqrt(1.0 / a2 + 1.0 / b2 + 1.0 / c2 + 1.0 / d2)
        return orm, orm * math.exp(-z * se), orm * math.exp(z * se)
    orm = (a * d) / (b * c)
    se = math.sqrt(1.0 / a + 1.0 / b + 1.0 / c + 1.0 / d)
    return orm, orm * math.exp(-z * se), orm * math.exp(z * se)


def cmh_test(tables):
    """Cochran-Mantel-Haenszel pooled OR, 95% Robins-Breslow-Greenland CI, and chi2 P."""
    num_or = den_or = num_z = var_z = 0.0
    P_sum = Q_sum = R_sum = 0.0
    for a, b, c, d in tables:
        n = a + b + c + d
        if n <= 0:
            continue
        r1, r2 = a + b, c + d
        c1, c2 = a + c, b + d
        num_or += a * d / n
        den_or += b * c / n
        num_z += a - (r1 * c1 / n)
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


def fit_poisson_glm(y, X, offset=None):
    """Exact Poisson GLM via Newton-Raphson (IRLS) with log-likelihood, Wald SEs, and deviance."""
    y = np.asarray(y, dtype=float)
    X = np.asarray(X, dtype=float)
    off = np.zeros_like(y) if offset is None else np.asarray(offset, dtype=float)
    n, p = X.shape
    b = np.zeros(p, dtype=float)
    mean_rate = max(y.sum(), 0.5) / np.exp(off).sum()
    b[0] = math.log(mean_rate)

    def nll(beta):
        eta = np.clip(X @ beta + off, -25.0, 25.0)
        return float(np.sum(np.exp(eta) - y * eta))

    def grad(beta):
        eta = np.clip(X @ beta + off, -25.0, 25.0)
        return X.T @ (np.exp(eta) - y)

    for _ in range(40):
        eta = np.clip(X @ b + off, -25.0, 25.0)
        mu = np.exp(eta)
        g = X.T @ (mu - y)
        H = (X.T * mu) @ X + 1e-10 * np.eye(p)
        try:
            step = np.linalg.solve(H, g)
        except np.linalg.LinAlgError:
            break
        # Backtracking line search
        f0 = nll(b)
        alpha = 1.0
        while alpha > 1e-6 and nll(b - alpha * step) > f0 + 1e-8:
            alpha *= 0.5
        b = b - alpha * step
        if np.max(np.abs(alpha * step)) < 1e-10:
            break

    # Polish with BFGS if gradient not tiny
    if np.max(np.abs(grad(b))) > 1e-6:
        res = optimize.minimize(nll, b, jac=grad, method="BFGS", options={"gtol": 1e-9})
        if res.fun <= nll(b):
            b = res.x

    eta = np.clip(X @ b + off, -25.0, 25.0)
    mu = np.exp(eta)
    H = (X.T * mu) @ X
    cov = np.linalg.pinv(H)
    se = np.sqrt(np.maximum(np.diag(cov), 1e-30))
    z = b / se
    pvals = 2.0 * stats.norm.sf(np.abs(z))
    # Exact Poisson log-likelihood (including -lgamma(y+1))
    ll = float(np.sum(y * eta - mu - np.array([math.lgamma(v + 1.0) for v in y])))
    # Deviance & Pearson dispersion
    nz = y > 0
    dev = 2.0 * float(np.sum(np.where(nz, y * np.log(np.where(nz, y / np.maximum(mu, 1e-30), 1.0)), 0.0) - (y - mu)))
    pearson = float(np.sum(((y - mu) ** 2) / np.maximum(mu, 1e-30)))
    return {
        "b": b, "se": se, "z": z, "p": pvals, "ll": ll,
        "dev": dev, "pearson": pearson, "df": n - p, "cov": cov,
    }


def fit_logistic_glm(y, X):
    """Exact Logistic GLM via Newton-Raphson with BFGS polish."""
    y = np.asarray(y, dtype=float)
    X = np.asarray(X, dtype=float)
    n, p = X.shape
    b = np.zeros(p, dtype=float)
    p0 = np.clip(y.mean(), 1e-4, 1.0 - 1e-4)
    b[0] = math.log(p0 / (1.0 - p0))

    def nll(beta):
        z = np.clip(X @ beta, -30.0, 30.0)
        return float(np.sum(np.logaddexp(0.0, z) - y * z))

    def grad(beta):
        z = np.clip(X @ beta, -30.0, 30.0)
        pr = 1.0 / (1.0 + np.exp(-z))
        return X.T @ (pr - y)

    for _ in range(40):
        z = np.clip(X @ b, -30.0, 30.0)
        pr = 1.0 / (1.0 + np.exp(-z))
        w = np.maximum(pr * (1.0 - pr), 1e-12)
        g = X.T @ (pr - y)
        H = (X.T * w) @ X + 1e-10 * np.eye(p)
        try:
            step = np.linalg.solve(H, g)
        except np.linalg.LinAlgError:
            break
        f0 = nll(b)
        alpha = 1.0
        while alpha > 1e-6 and nll(b - alpha * step) > f0 + 1e-8:
            alpha *= 0.5
        b = b - alpha * step
        if np.max(np.abs(alpha * step)) < 1e-10:
            break

    if np.max(np.abs(grad(b))) > 1e-6:
        res = optimize.minimize(nll, b, jac=grad, method="BFGS", options={"gtol": 1e-9})
        if res.fun <= nll(b):
            b = res.x

    z = np.clip(X @ b, -30.0, 30.0)
    pr = 1.0 / (1.0 + np.exp(-z))
    w = np.maximum(pr * (1.0 - pr), 1e-12)
    cov = np.linalg.pinv((X.T * w) @ X)
    se = np.sqrt(np.maximum(np.diag(cov), 1e-30))
    zv = b / se
    pvals = 2.0 * stats.norm.sf(np.abs(zv))
    ll = -nll(b)
    return {"b": b, "se": se, "z": zv, "p": pvals, "ll": ll, "cov": cov}


def lrt_poisson_drop1(y, df_X, cols, offset=None):
    """Fit full Poisson GLM and compute exact drop-1 Likelihood Ratio Test P for each column."""
    X_full = np.column_stack([np.ones(len(df_X))] + [df_X[c].to_numpy(dtype=float) for c in cols])
    full = fit_poisson_glm(y, X_full, offset=offset)
    lrt_p = []
    for i in range(len(cols)):
        sub_cols = [c for j, c in enumerate(cols) if j != i]
        X_sub = np.column_stack([np.ones(len(df_X))] + [df_X[c].to_numpy(dtype=float) for c in sub_cols])
        sub = fit_poisson_glm(y, X_sub, offset=offset)
        lr = max(0.0, 2.0 * (full["ll"] - sub["ll"]))
        lrt_p.append(float(stats.chi2.sf(lr, 1)))
    full["lrt_p"] = lrt_p
    return full


# =============================================================================
# SEQUENCE & INTERVAL HELPERS
# =============================================================================

def is_primitive(s):
    n = len(s)
    for d in range(1, n):
        if n % d == 0 and s[:d] * (n // d) == s:
            return False
    return True


def classify_ins34(info):
    seq = info["seq"].upper()
    a = info["anchor_idx"]
    ins = info["alt"].upper()[1:]
    k = len(ins)
    L = seq[: a + 1]
    R = seq[a + 1 :]
    if R[:k] != ins:
        return "non_dup_ins34"
    if R[k : 2 * k] == ins or L[-k:] == ins:
        return "tandem_repeat_dup34"
    if not is_primitive(ins):
        return "periodic_unit_dup34"
    return "unrepeated_dup34"


def seq_context_features(info):
    seq = info["seq"].upper()
    a = info["anchor_idx"]
    ins = info["alt"].upper()[1:]
    k = len(ins)
    seq21 = seq[max(0, a - 10) : a + 11]
    gc21 = (seq21.count("G") + seq21.count("C")) / len(seq21)
    gc61 = (seq.count("G") + seq.count("C")) / len(seq)
    win = seq[max(0, a - 12) : a + 16]
    rflag = "clean"
    for p in range(1, 7):
        min_rep = {1: 6, 2: 4, 3: 3, 4: 3, 5: 3, 6: 3}[p]
        if re.search(rf"([ACGT]{{{p}}})\1{{{min_rep - 1},}}", win):
            rflag = f"STR_p{p}"
            break
    win20 = seq[max(0, a - 10) : a + 10]
    if rflag == "clean" and len(win20) > 0 and (win20.count("A") + win20.count("T")) / len(win20) >= 0.85:
        rflag = "extreme_AT_85pct"
    # Cleavage context: -4..-1 | dup(k) | +1..+4 (dup is seq[a+1 : a+1+k])
    ctx = seq[a - 3 : a + 1 + k + 4]  # len = 4 + k + 4
    unambig = (seq[a] != ins[-1]) and (seq[a + 1 + k] != ins[0])
    return {
        "k": k, "ins": ins, "gc21": gc21, "gc61": gc61,
        "rflag": rflag, "is_clean": (rflag == "clean"),
        "ctx": ctx, "unambig": unambig,
    }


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


# =============================================================================
# DATA LOADERS (GENCODE v46 + 3 EXPRESSION ATLASES + PALSSON DNMs)
# =============================================================================

def load_gencode_genes_rich():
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
                    "id": gid, "id_base": gid.split(".")[0], "name": gname,
                    "chrom": ch, "strand": st, "start": s, "end": e,
                    "n_tx": 1, "max_exons": n_ex, "sum_exons": n_ex,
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
    for g in genes.values():
        g["length"] = max(1, g["end"] - g["start"])
        g["mean_exons"] = g["sum_exons"] / g["n_tx"]
        g["tx_density"] = g["n_tx"] / (g["length"] / 1000.0)
    return list(genes.values())


def load_expression_atlases():
    # 1. HPA single-cell RNA-seq (Ensembl gene ID -> cell type nCPM)
    male_germ_cts = {
        "undifferentiated spermatogonia", "differentiating spermatogonia",
        "early primary spermatocytes", "late primary spermatocytes",
        "early spermatids", "late spermatids",
    }
    gonad_cts = male_germ_cts | {"oocytes", "granulosa cells", "ovarian stromal cells"}
    hpa = {}
    somatic_vals = defaultdict(list)
    male_vals = defaultdict(list)
    with zipfile.ZipFile(HPA_SC_PATH) as z:
        with z.open(z.namelist()[0]) as f:
            _ = f.readline()
            for line in f:
                gid, gname, ct, val_s = line.decode("utf-8").rstrip("\n").split("\t")
                v = float(val_s)
                if gid not in hpa:
                    hpa[gid] = {"oocyte": 0.0, "granulosa": 0.0, "ov_stroma": 0.0}
                if ct == "oocytes":
                    hpa[gid]["oocyte"] = v
                elif ct == "granulosa cells":
                    hpa[gid]["granulosa"] = v
                elif ct == "ovarian stromal cells":
                    hpa[gid]["ov_stroma"] = v
                elif ct in male_germ_cts:
                    male_vals[gid].append(v)
                else:
                    somatic_vals[gid].append(v)
    for gid, d in hpa.items():
        d["male_germ_max"] = max(male_vals[gid]) if male_vals[gid] else 0.0
        d["male_germ_mean"] = float(np.mean(male_vals[gid])) if male_vals[gid] else 0.0
        d["somatic_med"] = float(np.median(somatic_vals[gid])) if somatic_vals[gid] else 0.0
        d["somatic_mean"] = float(np.mean(somatic_vals[gid])) if somatic_vals[gid] else 0.0

    # 2. Zhang et al. 2018 Mol Cell (GSE107746): 80 human oocytes (5 stages) + 71 granulosa cells
    zhang = {}
    with gzip.open(GSE107746_PATH, "rt") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        cols = hdr[1:]
        idx_o_all = [i for i, c in enumerate(cols) if c.endswith("O")]
        idx_o_prim = [i for i, c in enumerate(cols) if c.endswith("O") and c.startswith("Primordial_")]
        idx_o_grow = [
            i for i, c in enumerate(cols)
            if c.endswith("O") and (c.startswith("Primary_") or c.startswith("Secondary_") or c.startswith("Antral_"))
        ]
        idx_o_preov = [i for i, c in enumerate(cols) if c.endswith("O") and c.startswith("Preovulatory_")]
        idx_g_all = [i for i, c in enumerate(cols) if c.endswith("G")]
        for line in f:
            p = line.rstrip("\n").split("\t")
            sym = p[0]
            arr = np.array([float(x) for x in p[1:]], dtype=float)
            zhang[sym] = {
                "ooc_all": float(arr[idx_o_all].mean()),
                "ooc_primordial": float(arr[idx_o_prim].mean()),
                "ooc_growing": float(arr[idx_o_grow].mean()),
                "ooc_preov": float(arr[idx_o_preov].mean()),
                "granulosa": float(arr[idx_g_all].mean()),
                "ooc_det_frac": float((arr[idx_o_all] > 0).mean()),
            }
    zhang_meta = {
        "n_ooc_all": len(idx_o_all),
        "n_ooc_prim": len(idx_o_prim),
        "n_ooc_grow": len(idx_o_grow),
        "n_ooc_preov": len(idx_o_preov),
        "n_gran": len(idx_g_all),
    }

    # 3. GTEx v8 bulk median TPM
    gtex = {}
    with gzip.open(GTEX_PATH, "rt") as f:
        f.readline()
        f.readline()
        hdr = f.readline().rstrip("\n").split("\t")
        tissues = hdr[2:]
        i_ov = tissues.index("Ovary")
        i_te = tissues.index("Testis")
        i_som = [i for i, t in enumerate(tissues) if t not in ("Ovary", "Testis")]
        for line in f:
            p = line.rstrip("\n").split("\t")
            gid_base = p[0].split(".")[0]
            arr = np.array([float(x) for x in p[2:]], dtype=float)
            gtex[gid_base] = {
                "ovary": float(arr[i_ov]),
                "testis": float(arr[i_te]),
                "somatic_med": float(np.median(arr[i_som])),
                "somatic_mean": float(np.mean(arr[i_som])),
            }

    return hpa, zhang, zhang_meta, gtex


# =============================================================================
# MAIN ANALYSIS
# =============================================================================

def main():
    print("=" * 92)
    print("CLAUDE CONJECTURE #152: DEEP OPEN-DATA FOLLOW-UP RESEARCH")
    print("=" * 92)

    # -------------------------------------------------------------------------
    # LOAD PALSSON DNMs, FLANKS, GENCODE v46, AND 3 EXPRESSION ATLASES
    # -------------------------------------------------------------------------
    flanks = json.loads(INS34_CACHE.read_text())
    pair_seqstats = json.loads(PAIR_GC_CACHE.read_text())
    snv_gc_data = json.loads(SNV_GC_CACHE.read_text())
    sim_null = json.loads(SIM_NULL_CACHE.read_text())

    genes = load_gencode_genes_rich()
    hpa, zhang, zhang_meta, gtex = load_expression_atlases()

    # Attach expression to each GENCODE protein-coding gene
    n_hpa = n_zhang = n_gtex = 0
    for g in genes:
        hd = hpa.get(g["id_base"])
        zd = zhang.get(g["name"])
        gd = gtex.get(g["id_base"])
        g["has_hpa"] = hd is not None
        g["has_zhang"] = zd is not None
        g["has_gtex"] = gd is not None
        if hd:
            n_hpa += 1
            g["hpa_ooc"] = math.log1p(hd["oocyte"])
            g["hpa_ooc_raw"] = hd["oocyte"]
            g["hpa_gran"] = math.log1p(hd["granulosa"])
            g["hpa_ov_stroma"] = math.log1p(hd["ov_stroma"])
            g["hpa_male_germ"] = math.log1p(hd["male_germ_max"])
            g["hpa_som_med"] = math.log1p(hd["somatic_med"])
        else:
            g["hpa_ooc"] = g["hpa_ooc_raw"] = g["hpa_gran"] = g["hpa_ov_stroma"] = g["hpa_male_germ"] = g["hpa_som_med"] = np.nan
        if zd:
            n_zhang += 1
            g["z_ooc_all"] = zd["ooc_all"]
            g["z_ooc_prim"] = zd["ooc_primordial"]
            g["z_ooc_grow"] = zd["ooc_growing"]
            g["z_ooc_preov"] = zd["ooc_preov"]
            g["z_gran"] = zd["granulosa"]
        else:
            g["z_ooc_all"] = g["z_ooc_prim"] = g["z_ooc_grow"] = g["z_ooc_preov"] = g["z_gran"] = np.nan
        if gd:
            n_gtex += 1
            g["gtex_ovary"] = math.log1p(gd["ovary"])
            g["gtex_ovary_raw"] = gd["ovary"]
            g["gtex_testis"] = math.log1p(gd["testis"])
            g["gtex_som_med"] = math.log1p(gd["somatic_med"])
        else:
            g["gtex_ovary"] = g["gtex_ovary_raw"] = g["gtex_testis"] = g["gtex_som_med"] = np.nan

    print(
        f"[DATA] GENCODE v46 PC autosomal genes: {len(genes):,} | "
        f"Expression coverage: HPA={n_hpa:,} ({100*n_hpa/len(genes):.1f}%), "
        f"Zhang GSE107746={n_zhang:,} ({100*n_zhang/len(genes):.1f}%), "
        f"GTEx v8={n_gtex:,} ({100*n_gtex/len(genes):.1f}%)"
    )
    print(
        f"[DATA] Zhang GSE107746 single cells: {zhang_meta['n_ooc_all']} oocytes "
        f"(primordial={zhang_meta['n_ooc_prim']}, growing[prim+sec+ant]={zhang_meta['n_ooc_grow']}, "
        f"preovulatory={zhang_meta['n_ooc_preov']}) + {zhang_meta['n_gran']} granulosa cells"
    )
    hpa_ooc_arr = np.array([hpa[g["id_base"]]["oocyte"] for g in genes if g["has_hpa"]])
    hpa_gran_arr = np.array([hpa[g["id_base"]]["granulosa"] for g in genes if g["has_hpa"]])
    z_ooc_arr = np.array([zhang[g["name"]]["ooc_all"] for g in genes if g["has_zhang"]])
    z_gran_arr = np.array([zhang[g["name"]]["granulosa"] for g in genes if g["has_zhang"]])
    print(
        f"[DATA] Atlas sparsity audit: HPA oocyte zeros={100*(hpa_ooc_arr==0).mean():.1f}% (gran={100*(hpa_gran_arr==0).mean():.1f}%) "
        f"| Zhang GSE107746 oocyte zeros={100*(z_ooc_arr==0).mean():.1f}% (gran={100*(z_gran_arr==0).mean():.1f}%)"
    )

    # Load Palsson DNMs & proband.info.tsv
    dnm_df = pd.read_csv(DNM_PATH, sep="\t", comment="#")
    pinfo = pd.read_csv(PROBAND_PATH, sep="\t", comment="#")
    dnm_df["lr"] = dnm_df["Ref"].str.len()
    dnm_df["la"] = dnm_df["Alt"].str.len()
    dnm_df["dlen"] = dnm_df["la"] - dnm_df["lr"]

    pid_ph = dnm_df.groupby("pid")["mut_orig"].apply(lambda s: (s != "unknown").mean()).rename("phased_rate")
    dnm_df = dnm_df.merge(pid_ph, on="pid", how="left")
    dnm_df["is_3gen"] = dnm_df["phased_rate"] > 0.80

    piv = pinfo.pivot(index="pid", columns="ptype", values=["paab", "oNCOs"])
    piv.columns = [f"{a}_{b}" for a, b in piv.columns]
    piv = piv.reset_index()
    piv_all = piv.merge(pid_ph.reset_index(), on="pid", how="inner")
    piv_all["is_3gen"] = (piv_all["phased_rate"] > 0.80).astype(int)

    # Unique SNVs & del34
    orig_rank = {"mother": 0, "father": 1, "unknown": 2}
    dnm_df["orank"] = dnm_df["mut_orig"].map(orig_rank)

    snv_df = dnm_df[(dnm_df["lr"] == 1) & (dnm_df["la"] == 1)]
    snv_u = snv_df.sort_values("orank").drop_duplicates(["Chr", "pos", "Ref", "Alt"])
    del34_df = dnm_df[(dnm_df["lr"].isin([4, 5])) & (dnm_df["la"] == 1)]
    del34_u = del34_df.sort_values("orank").drop_duplicates(["Chr", "pos", "Ref", "Alt"])

    # Classify pure 3-4 bp insertions
    ins34_df = dnm_df[(dnm_df["lr"] == 1) & (dnm_df["la"].isin([4, 5])) & (dnm_df["Alt"].str[0] == dnm_df["Ref"].str[0])].copy()
    ins34_df["key"] = ins34_df["Chr"] + ":" + ins34_df["pos"].astype(str) + ":" + ins34_df["Ref"] + ":" + ins34_df["Alt"]
    ins34_df["cls"] = ins34_df["key"].map(lambda k: classify_ins34(flanks[k]))

    dups_calls = ins34_df[ins34_df["cls"] == "unrepeated_dup34"].copy()
    dups_u = dups_calls.sort_values(["key", "orank"]).drop_duplicates("key").copy().reset_index(drop=True)
    # Also compute >80%-phased orig per unique site
    gt80_orig = (
        dups_calls[dups_calls["is_3gen"]]
        .sort_values(["key", "orank"])
        .drop_duplicates("key")
        .set_index("key")["mut_orig"]
        .to_dict()
    )
    dups_u["orig_gt80"] = dups_u["key"].map(gt80_orig)

    # Attach sequence context features to dups_u
    ctx_df = pd.DataFrame([seq_context_features(flanks[k]) for k in dups_u["key"]])
    dups_u = pd.concat([dups_u, ctx_df], axis=1)

    assert len(dups_u) == 818, f"Expected 818 dup sites, got {len(dups_u)}"
    assert (dups_u["mut_orig"] == "father").sum() == 245
    assert (dups_u["mut_orig"] == "mother").sum() == 148
    assert (dups_u["k"] == 3).sum() == 343 and (dups_u["k"] == 4).sum() == 475
    print(
        f"[DATA] Verified Palsson exact counts: {len(dnm_df):,} rows, {len(snv_u):,} unique SNVs, "
        f"{len(dups_calls)} dup34 calls -> {len(dups_u)} unique sites "
        f"(245 F, 148 M, 425 U; 343 3-bp, 475 4-bp; clean={int(dups_u['is_clean'].sum())}); "
        f"probands with ages in dnms.tsv: {len(piv_all):,}"
    )

    # Build convergent 3' pairs (-50kb <= sep <= 20kb) & masks
    by_chr_g = defaultdict(list)
    for g in genes:
        by_chr_g[g["chrom"]].append(g)
    adj_conv = []
    for ch, gl in by_chr_g.items():
        gl.sort(key=lambda g: (g["start"], g["end"]))
        for i in range(len(gl) - 1):
            g1, g2 = gl[i], gl[i + 1]
            if g1["strand"] == "+" and g2["strand"] == "-":
                sep = g2["start"] - g1["end"]
                adj_conv.append((ch, g1, g2, sep))

    def make_conv_mask(sep_hi, pad, sep_lo=-50000):
        ivs = defaultdict(list)
        cnt = 0
        for ch, g1, g2, sep in adj_conv:
            if sep_lo <= sep <= sep_hi:
                cnt += 1
                ivs[ch].append((max(1, min(g1["end"], g2["start"]) - pad), max(g1["end"], g2["start"]) + pad))
        m, bp = merge_intervals(ivs)
        return m, bp, cnt

    m20_2, bp20_2, n_pairs_20 = make_conv_mask(20000, 2000)
    m10_5, bp10_5, n_pairs_10 = make_conv_mask(10000, 5000)
    m20_5, bp20_5, _ = make_conv_mask(20000, 5000)

    dups_u["in_20_2"] = [in_intervals(m20_2, c, int(p)) for c, p in zip(dups_u["Chr"], dups_u["pos"])]
    dups_u["in_10_5"] = [in_intervals(m10_5, c, int(p)) for c, p in zip(dups_u["Chr"], dups_u["pos"])]
    dups_u["in_20_5"] = [in_intervals(m20_5, c, int(p)) for c, p in zip(dups_u["Chr"], dups_u["pos"])]

    snv_in_20_2 = sum(1 for c, p in zip(snv_u["Chr"], snv_u["pos"]) if in_intervals(m20_2, c, int(p)))
    snv_in_10_5 = sum(1 for c, p in zip(snv_u["Chr"], snv_u["pos"]) if in_intervals(m10_5, c, int(p)))
    snv_in_20_5 = sum(1 for c, p in zip(snv_u["Chr"], snv_u["pos"]) if in_intervals(m20_5, c, int(p)))
    assert dups_u["in_20_2"].sum() == 57
    print(f"[DATA] conv3p sep<=20kb+-2kb: {n_pairs_20:,} pairs ({bp20_2/1e6:.2f} Mb), dup818 in={int(dups_u['in_20_2'].sum())}, SNVs in={snv_in_20_2:,}/{len(snv_u):,}")

    # =========================================================================
    # SECTION 1: OOCYTE-EXPRESSION vs GENE-LENGTH / STRUCTURAL / GC CONFOUNDING
    # =========================================================================
    print("\n" + "=" * 92)
    print("SECTION 1. OOCYTE-EXPRESSION vs. GENE-LENGTH, EXON, TRANSCRIPT & GC CONFOUNDING TEST")
    print("=" * 92)

    # Index SNVs, dup818, and del34 by chromosome for fast interval counting
    def index_by_chr(df_pts):
        d = defaultdict(list)
        for row in df_pts.itertuples(index=False):
            d[row.Chr].append(int(row.pos))
        for ch in d:
            d[ch].sort()
        return d

    snv_pos_chr = index_by_chr(snv_u[["Chr", "pos"]])
    del34_pos_chr = index_by_chr(del34_u[["Chr", "pos"]])

    def count_in_win(sorted_pos, s, e):
        if not sorted_pos:
            return 0
        return bisect.bisect_right(sorted_pos, e) - bisect.bisect_left(sorted_pos, s)

    # Build pair-level DataFrame for all 3,096 pairs (-50kb <= sep <= 20kb)
    dup_by_chr_rows = defaultdict(list)
    for row in dups_u.itertuples(index=False):
        dup_by_chr_rows[row.Chr].append(row)

    pair_rows = []
    dup_pair_hits = defaultdict(list)  # verify whether any dup hits >1 pair
    for ch, g1, g2, sep in adj_conv:
        if not (-50000 <= sep <= 20000):
            continue
        pid = f"{g1['id']}|{g2['id']}"
        ws = max(1, min(g1["end"], g2["start"]) - 2000)
        we = max(g1["end"], g2["start"]) + 2000
        mid = 0.5 * (g1["end"] + g2["start"])
        ps = pair_seqstats[pid]

        hits = [r for r in dup_by_chr_rows[ch] if ws <= int(r.pos) <= we]
        for r in hits:
            dup_pair_hits[r.key].append((pid, abs(int(r.pos) - mid)))

        snv_c = count_in_win(snv_pos_chr[ch], ws, we)
        del_c = count_in_win(del34_pos_chr[ch], ws, we)

        def pair_agg(key):
            v1, v2 = g1[key], g2[key]
            if np.isnan(v1) or np.isnan(v2):
                return np.nan, np.nan, np.nan
            return 0.5 * (v1 + v2), min(v1, v2), max(v1, v2)

        row_d = {
            "pair_id": pid, "chrom": ch, "g1": g1["name"], "g2": g2["name"],
            "ws": ws, "we": we, "win_bp": we - ws + 1, "sep": sep,
            "abs_sep_kb": abs(sep) / 1000.0, "is_overlap": int(sep < 0),
            "snv_cnt": snv_c, "del34_cnt": del_c,
            "dup_all": len(hits),
            "dup_mat": sum(1 for r in hits if r.mut_orig == "mother"),
            "dup_pat": sum(1 for r in hits if r.mut_orig == "father"),
            "dup_unk": sum(1 for r in hits if r.mut_orig == "unknown"),
            "dup_clean": sum(1 for r in hits if r.is_clean),
            "dup_mat_clean": sum(1 for r in hits if r.mut_orig == "mother" and r.is_clean),
            "dup_4bp": sum(1 for r in hits if r.k == 4),
            "dup_3bp": sum(1 for r in hits if r.k == 3),
            "dup_mat_4bp": sum(1 for r in hits if r.mut_orig == "mother" and r.k == 4),
            "dup_mat_3bp": sum(1 for r in hits if r.mut_orig == "mother" and r.k == 3),
            # Exact GRCh38 window sequence features
            "win_gc": ps["gc"], "win_cpg_oe": ps["cpg_oe"], "win_at85": ps["at85_frac"],
            # Gene structural features
            "len1": g1["length"], "len2": g2["length"],
            "log10_mean_len": math.log10(0.5 * (g1["length"] + g2["length"])),
            "log10_min_len": math.log10(min(g1["length"], g2["length"])),
            "log10_max_len": math.log10(max(g1["length"], g2["length"])),
            "log1p_mean_exons": math.log1p(0.5 * (g1["max_exons"] + g2["max_exons"])),
            "log1p_mean_ntx": math.log1p(0.5 * (g1["n_tx"] + g2["n_tx"])),
            "log1p_mean_txdens": math.log1p(0.5 * (g1["tx_density"] + g2["tx_density"])),
        }
        for ek in [
            "hpa_ooc", "hpa_gran", "hpa_ov_stroma", "hpa_male_germ", "hpa_som_med",
            "z_ooc_all", "z_ooc_prim", "z_ooc_grow", "z_ooc_preov", "z_gran",
            "gtex_ovary", "gtex_testis", "gtex_som_med",
        ]:
            mn, mi, mx = pair_agg(ek)
            row_d[f"{ek}_mean"] = mn
            row_d[f"{ek}_min"] = mi
            row_d[f"{ek}_max"] = mx
        # Raw expression thresholds for non-parametric "both / one / neither" tests
        row_d["hpa_ooc_n_ge5"] = int((g1["hpa_ooc_raw"] >= 5.0) if not np.isnan(g1["hpa_ooc_raw"]) else 0) + int((g2["hpa_ooc_raw"] >= 5.0) if not np.isnan(g2["hpa_ooc_raw"]) else 0) if (g1["has_hpa"] and g2["has_hpa"]) else -1
        row_d["z_ooc_n_ge1"] = (int(g1["z_ooc_all"] >= 1.0) + int(g2["z_ooc_all"] >= 1.0)) if (g1["has_zhang"] and g2["has_zhang"]) else -1
        pair_rows.append(row_d)

    pdf = pd.DataFrame(pair_rows)
    multi_hit_dups = {k: v for k, v in dup_pair_hits.items() if len(v) > 1}
    print(
        f"\n[1.0] Pair-level table: {len(pdf):,} pairs | total dup_all sum={int(pdf['dup_all'].sum())} "
        f"(unique dup818={len(dup_pair_hits)}, multi-pair overlaps={len(multi_hit_dups)}), "
        f"dup_mat sum={int(pdf['dup_mat'].sum())}, dup_pat sum={int(pdf['dup_pat'].sum())}, "
        f"pairs with >=1 dup={int((pdf['dup_all']>0).sum())}, >=1 mat dup={int((pdf['dup_mat']>0).sum())}"
    )

    # Complete-case counts across atlases
    n_cc_z = int(pdf["z_ooc_all_mean"].notna().sum())
    n_cc_h = int(pdf["hpa_ooc_mean"].notna().sum())
    n_cc_g = int(pdf["gtex_ovary_mean"].notna().sum())
    n_cc_all = int(pdf[["z_ooc_all_mean", "hpa_ooc_mean", "gtex_ovary_mean"]].notna().all(axis=1).sum())
    print(f"      Complete pairs: Zhang={n_cc_z:,}, HPA={n_cc_h:,}, GTEx={n_cc_g:,}, All 3={n_cc_all:,}")

    # 1.1 Collinearity diagnostic matrix
    print("\n[1.1] Collinearity Matrix (Spearman r across 3,096 conv3p pairs):")
    corr_cols = [
        "z_ooc_all_min", "hpa_ooc_min", "gtex_ovary_min", "z_gran_min",
        "hpa_male_germ_min", "gtex_som_med_min", "log10_mean_len",
        "log1p_mean_exons", "log1p_mean_ntx", "win_gc", "win_at85", "abs_sep_kb",
    ]
    sub_c = pdf[corr_cols].dropna()
    print(f"  (n={len(sub_c):,} complete pairs)")
    for target in ["z_ooc_all_min", "hpa_ooc_min", "gtex_ovary_min", "log10_mean_len", "win_gc"]:
        parts = []
        for c in ["z_ooc_all_min", "hpa_ooc_min", "gtex_ovary_min", "gtex_som_med_min", "log10_mean_len", "log1p_mean_exons", "win_gc", "win_at85"]:
            r, _ = stats.spearmanr(sub_c[target], sub_c[c])
            parts.append(f"{c[:8]}={r:+.2f}")
        print(f"  {target:15s}: " + " | ".join(parts))

    # 1.2 Univariate comparison: hit pairs (dup_all>=1 and dup_mat>=1) vs non-hit pairs
    print("\n[1.2] Univariate Feature Comparison: Hit Pairs vs Non-Hit Pairs (Mann-Whitney U):")
    feat_list = [
        ("z_ooc_all_min", "Zhang Oocyte (min of pair, log2 FPKM)"),
        ("z_ooc_all_mean", "Zhang Oocyte (mean of pair, log2 FPKM)"),
        ("z_ooc_all_max", "Zhang Oocyte (max of pair, log2 FPKM)"),
        ("z_ooc_prim_min", "Zhang Primordial Oocyte (min)"),
        ("z_ooc_grow_min", "Zhang Growing Oocyte (min)"),
        ("z_ooc_preov_min", "Zhang Preovulatory Oocyte (min)"),
        ("z_gran_min", "Zhang Granulosa Cell (min, somatic ctrl)"),
        ("hpa_ooc_min", "HPA Oocyte (min, log1p nCPM)"),
        ("hpa_ooc_mean", "HPA Oocyte (mean, log1p nCPM)"),
        ("hpa_gran_min", "HPA Granulosa (min, somatic ctrl)"),
        ("hpa_male_germ_min", "HPA Male Germline max (min)"),
        ("hpa_som_med_min", "HPA Somatic Median (min)"),
        ("gtex_ovary_min", "GTEx Ovary (min, log1p TPM)"),
        ("gtex_testis_min", "GTEx Testis (min, log1p TPM)"),
        ("gtex_som_med_min", "GTEx Somatic Median (min, log1p TPM)"),
        ("log10_mean_len", "log10 Mean Gene Length (bp)"),
        ("log10_min_len", "log10 Min Gene Length (bp)"),
        ("log1p_mean_exons", "log1p Mean Max-Exon Count"),
        ("log1p_mean_ntx", "log1p Mean Transcript Count"),
        ("log1p_mean_txdens", "log1p Mean Transcript Density (tx/kb)"),
        ("win_gc", "Window GRCh38 GC Fraction"),
        ("win_at85", "Window >=85% AT 20-bp Sub-Window Frac"),
        ("win_cpg_oe", "Window CpG O/E"),
        ("abs_sep_kb", "|3'-to-3' Separation| (kb)"),
        ("win_bp", "Window Length (bp)"),
    ]
    for col, lbl in feat_list:
        s = pdf[[col, "dup_all", "dup_mat"]].dropna()
        a_hit = s[s["dup_all"] >= 1][col]
        a_no = s[s["dup_all"] == 0][col]
        m_hit = s[s["dup_mat"] >= 1][col]
        m_no = s[s["dup_mat"] == 0][col]
        pa = float(stats.mannwhitneyu(a_hit, a_no).pvalue)
        pm = float(stats.mannwhitneyu(m_hit, m_no).pvalue)
        print(
            f"  {lbl:42s} | ALL hit ({len(a_hit):2d})={a_hit.mean():7.3f} vs no={a_no.mean():7.3f} (P={pa:.3g}) "
            f"| MAT hit ({len(m_hit):2d})={m_hit.mean():7.3f} vs no={m_no.mean():7.3f} (P={pm:.3g})"
        )

    # 1.3 Non-parametric Mechanistic Test: BOTH genes vs ONE gene vs NEITHER expressed in Oocyte!
    print("\n[1.3] Convergent Collision Test: BOTH vs ONE vs NEITHER Gene Expressed in Human Oocytes:")
    for col, lbl in [("z_ooc_n_ge1", "Zhang Oocyte (log2 FPKM >= 1.0)"), ("hpa_ooc_n_ge5", "HPA Oocyte (nCPM >= 5.0)")]:
        print(f"  --- {lbl} ---")
        sub = pdf[pdf[col] >= 0]
        base_snv = sub["snv_cnt"].sum()
        for k_exp, tag in [(0, "Neither (0/2)"), (1, "One gene (1/2)"), (2, "Both genes (2/2)")]:
            g = sub[sub[col] == k_exp]
            da, dm, dp = int(g["dup_all"].sum()), int(g["dup_mat"].sum()), int(g["dup_pat"].sum())
            sn = int(g["snv_cnt"].sum())
            bp_mb = g["win_bp"].sum() / 1e6
            rate_mb = da / bp_mb if bp_mb > 0 else 0
            rate_mat_mb = dm / bp_mb if bp_mb > 0 else 0
            mat_pct = 100.0 * dm / (dm + dp) if (dm + dp) else float("nan")
            print(
                f"    {tag:18s}: pairs={len(g):4d} ({bp_mb:5.2f} Mb, {sn:4d} SNVs) | "
                f"dup_all={da:2d} ({rate_mb:.2f}/Mb, {1000*da/sn if sn else 0:.2f}/1kSNV) | "
                f"MAT={dm:2d} ({rate_mat_mb:.2f}/Mb), PAT={dp:2d} (mat={mat_pct:4.1f}%) | "
                f"mean_len=10^{g['log10_mean_len'].mean():.2f}, GC={100*g['win_gc'].mean():.1f}%"
            )
        # Rate ratio 2/2 vs 0/2 (per SNV)
        g2, g0 = sub[sub[col] == 2], sub[sub[col] == 0]
        rr_a, lo_a, hi_a = rate_ratio_ci(int(g2["dup_all"].sum()), int(g2["snv_cnt"].sum()), int(g0["dup_all"].sum()), int(g0["snv_cnt"].sum()))
        p_a = float(stats.fisher_exact([[int(g2["dup_all"].sum()), int(g2["snv_cnt"].sum())], [int(g0["dup_all"].sum()), int(g0["snv_cnt"].sum())]])[1])
        rr_m, lo_m, hi_m = rate_ratio_ci(int(g2["dup_mat"].sum()), int(g2["snv_cnt"].sum()), int(g0["dup_mat"].sum()), int(g0["snv_cnt"].sum()))
        p_m = float(stats.fisher_exact([[int(g2["dup_mat"].sum()), int(g2["snv_cnt"].sum())], [int(g0["dup_mat"].sum()), int(g0["snv_cnt"].sum())]])[1])
        print(f"    2/2 vs 0/2 per-SNV RR: ALL={rr_a:.2f}x (CI {lo_a:.2f}-{hi_a:.2f}, P={p_a:.3g}) | MAT={rr_m:.2f}x (CI {lo_m:.2f}-{hi_m:.2f}, P={p_m:.3g})")
        # Also 2/2 vs 1/2!
        g1 = sub[sub[col] == 1]
        rr_21, lo_21, hi_21 = rate_ratio_ci(int(g2["dup_all"].sum()), int(g2["snv_cnt"].sum()), int(g1["dup_all"].sum()), int(g1["snv_cnt"].sum()))
        p_21 = float(stats.fisher_exact([[int(g2["dup_all"].sum()), int(g2["snv_cnt"].sum())], [int(g1["dup_all"].sum()), int(g1["snv_cnt"].sum())]])[1])
        rr_21m, lo_21m, hi_21m = rate_ratio_ci(int(g2["dup_mat"].sum()), int(g2["snv_cnt"].sum()), int(g1["dup_mat"].sum()), int(g1["snv_cnt"].sum()))
        p_21m = float(stats.fisher_exact([[int(g2["dup_mat"].sum()), int(g2["snv_cnt"].sum())], [int(g1["dup_mat"].sum()), int(g1["snv_cnt"].sum())]])[1])
        print(f"    2/2 vs 1/2 per-SNV RR: ALL={rr_21:.2f}x (CI {lo_21:.2f}-{hi_21:.2f}, P={p_21:.3g}) | MAT={rr_21m:.2f}x (CI {lo_21m:.2f}-{hi_21m:.2f}, P={p_21m:.3g})")

    # 1.4 2x2 Stratification: Oocyte Expression (High vs Low) x Gene Length (Short vs Long)
    print("\n[1.4] 2x2 Non-Parametric Cross-Stratification: Oocyte Expression x Gene Length (per-SNV rate):")
    sub_2x2 = pdf.dropna(subset=["z_ooc_all_min", "log10_mean_len"]).copy()
    med_ooc = sub_2x2["z_ooc_all_min"].median()
    med_len = sub_2x2["log10_mean_len"].median()
    print(f"  Cutpoints: median z_ooc_all_min = {med_ooc:.3f} (log2 FPKM), median log10_mean_len = {med_len:.3f} ({10**med_len/1000:.1f} kb)")
    for l_lbl, l_cond in [("Short genes (<=med)", sub_2x2["log10_mean_len"] <= med_len), ("Long genes (>med)", sub_2x2["log10_mean_len"] > med_len)]:
        for o_lbl, o_cond in [("Low Oocyte", sub_2x2["z_ooc_all_min"] <= med_ooc), ("High Oocyte", sub_2x2["z_ooc_all_min"] > med_ooc)]:
            g = sub_2x2[l_cond & o_cond]
            da, dm, dp, sn = int(g["dup_all"].sum()), int(g["dup_mat"].sum()), int(g["dup_pat"].sum()), int(g["snv_cnt"].sum())
            print(
                f"    {l_lbl:20s} | {o_lbl:12s}: pairs={len(g):4d}, SNVs={sn:4d} | "
                f"dup_all={da:2d} ({1000*da/sn:.2f}/1kSNV), MAT={dm:2d} ({1000*dm/sn:.2f}/1kSNV), PAT={dp:2d} | GC={100*g['win_gc'].mean():.1f}%"
            )
    # CMH across length strata for High vs Low Oocyte; and across Oocyte strata for Long vs Short genes
    tabs_ooc_adj_len_all, tabs_ooc_adj_len_mat = [], []
    for l_cond in [sub_2x2["log10_mean_len"] <= med_len, sub_2x2["log10_mean_len"] > med_len]:
        hi = sub_2x2[l_cond & (sub_2x2["z_ooc_all_min"] > med_ooc)]
        lo = sub_2x2[l_cond & (sub_2x2["z_ooc_all_min"] <= med_ooc)]
        tabs_ooc_adj_len_all.append((int(hi["dup_all"].sum()), int(hi["snv_cnt"].sum()), int(lo["dup_all"].sum()), int(lo["snv_cnt"].sum())))
        tabs_ooc_adj_len_mat.append((int(hi["dup_mat"].sum()), int(hi["snv_cnt"].sum()), int(lo["dup_mat"].sum()), int(lo["snv_cnt"].sum())))
    tabs_len_adj_ooc_all, tabs_len_adj_ooc_mat = [], []
    for o_cond in [sub_2x2["z_ooc_all_min"] <= med_ooc, sub_2x2["z_ooc_all_min"] > med_ooc]:
        lg = sub_2x2[o_cond & (sub_2x2["log10_mean_len"] > med_len)]
        sh = sub_2x2[o_cond & (sub_2x2["log10_mean_len"] <= med_len)]
        tabs_len_adj_ooc_all.append((int(lg["dup_all"].sum()), int(lg["snv_cnt"].sum()), int(sh["dup_all"].sum()), int(sh["snv_cnt"].sum())))
        tabs_len_adj_ooc_mat.append((int(lg["dup_mat"].sum()), int(lg["snv_cnt"].sum()), int(sh["dup_mat"].sum()), int(sh["snv_cnt"].sum())))
    print("  CMH High vs Low Oocyte (length-stratified)  : ALL OR=%.2fx (CI %.2f-%.2f, P=%.3g) | MAT OR=%.2fx (CI %.2f-%.2f, P=%.3g)" % (*cmh_test(tabs_ooc_adj_len_all), *cmh_test(tabs_ooc_adj_len_mat)))
    print("  CMH Long vs Short Genes (oocyte-stratified) : ALL OR=%.2fx (CI %.2f-%.2f, P=%.3g) | MAT OR=%.2fx (CI %.2f-%.2f, P=%.3g)" % (*cmh_test(tabs_len_adj_ooc_all), *cmh_test(tabs_len_adj_ooc_mat)))

    # 1.5 Multivariable Poisson & Logistic Regressions (Standardized covariates for apples-to-apples IRR per +1 SD!)
    print("\n[1.5] Multivariable Poisson Regressions (Offset = log(win_bp) and Offset = log(snv_cnt+0.5))")
    print("      All predictors standardized to mean=0, SD=1 -> IRR = incidence rate ratio per +1 SD")

    def run_pois_model(title, df_in, y_col, pred_cols, offset_mode="bp"):
        sub = df_in[[y_col, "win_bp", "snv_cnt"] + pred_cols].dropna().copy()
        stds = {}
        for c in pred_cols:
            sd = float(sub[c].std())
            stds[c] = sd
            sub[c] = (sub[c] - sub[c].mean()) / (sd if sd > 0 else 1.0)
        if offset_mode == "bp":
            off = np.log(sub["win_bp"].to_numpy(dtype=float))
        else:
            off = np.log(sub["snv_cnt"].to_numpy(dtype=float) + 0.5)
        y = sub[y_col].to_numpy(dtype=float)
        res = lrt_poisson_drop1(y, sub, pred_cols, offset=off)
        print(f"\n  >>> {title} [offset={offset_mode}, n_pairs={len(sub):,}, events={int(y.sum())}, pearson/df={res['pearson']/res['df']:.2f}]")
        for i, c in enumerate(pred_cols):
            b, se, p_w, p_lrt = res["b"][i + 1], res["se"][i + 1], res["p"][i + 1], res["lrt_p"][i]
            irr = math.exp(b)
            lo, hi = math.exp(b - 1.96 * se), math.exp(b + 1.96 * se)
            print(f"    {c:22s} (1SD={stds[c]:6.3f}): IRR={irr:5.2f} (95% CI {lo:4.2f}-{hi:5.2f}), Wald P={p_w:.3g}, LRT P={p_lrt:.3g}")
        return res

    base_struct = ["log10_mean_len", "log1p_mean_exons", "log1p_mean_ntx", "win_gc", "win_at85", "abs_sep_kb", "is_overlap"]

    # Primary Models: Zhang Oocyte (min & mean), HPA Oocyte (min), GTEx Ovary (min) on dup_all & dup_mat
    for expr_col in ["z_ooc_all_min", "z_ooc_all_mean", "z_ooc_all_max", "hpa_ooc_min", "gtex_ovary_min"]:
        run_pois_model(f"Model A1: dup_all ~ {expr_col} + struct + GC", pdf, "dup_all", [expr_col] + base_struct, "bp")
        run_pois_model(f"Model A2: dup_mat ~ {expr_col} + struct + GC", pdf, "dup_mat", [expr_col] + base_struct, "bp")

    # Sensitivity with SNV offset (controls directly for local mutability/mappability!)
    run_pois_model("Sensitivity (SNV offset): dup_all ~ z_ooc_all_min + struct + GC", pdf, "dup_all", ["z_ooc_all_min"] + base_struct, "snv")
    run_pois_model("Sensitivity (SNV offset): dup_mat ~ z_ooc_all_min + struct + GC", pdf, "dup_mat", ["z_ooc_all_min"] + base_struct, "snv")
    run_pois_model("Sensitivity (SNV offset): dup_clean ~ z_ooc_all_min + struct + GC", pdf, "dup_clean", ["z_ooc_all_min"] + base_struct, "snv")
    run_pois_model("Sensitivity (tight -10kb<=sep<=10kb): dup_mat ~ z_ooc_all_min + struct + GC", pdf[(pdf["sep"] >= -10000) & (pdf["sep"] <= 10000)], "dup_mat", ["z_ooc_all_min"] + base_struct, "bp")

    # Model B: Tissue-Specificity Horse Race (Oocyte vs Granulosa vs Male Germline vs Ubiquitous Somatic!)
    horse_preds_1 = ["z_ooc_all_min", "z_gran_min", "hpa_male_germ_min", "gtex_som_med_min", "log10_mean_len", "log1p_mean_exons", "win_gc", "win_at85", "abs_sep_kb", "is_overlap"]
    run_pois_model("Model B1 (Horse Race, Zhang+HPA+GTEx): dup_all", pdf, "dup_all", horse_preds_1, "bp")
    run_pois_model("Model B2 (Horse Race, Zhang+HPA+GTEx): dup_mat", pdf, "dup_mat", horse_preds_1, "bp")
    horse_preds_2 = ["hpa_ooc_min", "hpa_gran_min", "hpa_male_germ_min", "hpa_som_med_min", "log10_mean_len", "log1p_mean_exons", "win_gc", "win_at85", "abs_sep_kb", "is_overlap"]
    run_pois_model("Model B3 (Pure HPA Single-Cell Horse Race): dup_all", pdf, "dup_all", horse_preds_2, "bp")
    run_pois_model("Model B4 (Pure HPA Single-Cell Horse Race): dup_mat", pdf, "dup_mat", horse_preds_2, "bp")

    # Model C: Oocyte Developmental Stage (Dormant Primordial vs Growing vs Preovulatory!)
    for stg in ["z_ooc_prim_min", "z_ooc_grow_min", "z_ooc_preov_min"]:
        run_pois_model(f"Model C (Stage): dup_mat ~ {stg} + struct + GC", pdf, "dup_mat", [stg, "log10_mean_len", "win_gc", "win_at85", "abs_sep_kb", "is_overlap"], "bp")
    run_pois_model("Model C_joint (Primordial vs Growing vs Preov): dup_all", pdf, "dup_all", ["z_ooc_prim_min", "z_ooc_grow_min", "z_ooc_preov_min", "log10_mean_len", "win_gc", "win_at85"], "bp")
    run_pois_model("Model C_joint (Primordial vs Growing vs Preov): dup_mat", pdf, "dup_mat", ["z_ooc_prim_min", "z_ooc_grow_min", "z_ooc_preov_min", "log10_mean_len", "win_gc", "win_at85"], "bp")

    # Model D: Negative Controls (dup_pat and del_3-4bp in the EXACT same 3,096 conv3p pairs!)
    run_pois_model("Model D1 (Neg Ctrl: Paternal dup818): dup_pat ~ z_ooc_all_min + struct + GC", pdf, "dup_pat", ["z_ooc_all_min"] + base_struct, "bp")
    run_pois_model("Model D2 (Neg Ctrl: 3-4bp deletions): del34_cnt ~ z_ooc_all_min + struct + GC", pdf, "del34_cnt", ["z_ooc_all_min"] + base_struct, "bp")
    # Also 4-bp vs 3-bp separately in conv3p pairs!
    run_pois_model("Model D3 (4-bp dup818 in conv3p): dup_4bp ~ z_ooc_all_min + struct + GC", pdf, "dup_4bp", ["z_ooc_all_min"] + base_struct, "bp")
    run_pois_model("Model D4 (3-bp dup818 in conv3p): dup_3bp ~ z_ooc_all_min + struct + GC", pdf, "dup_3bp", ["z_ooc_all_min"] + base_struct, "bp")

    # Model E: Logistic Regression on binary hit (dup_all>=1, dup_mat>=1) controlling for log(win_bp)
    print("\n[1.6] Multivariable Logistic Regression Verification (Binary Pair Hit, controlling for log_win_bp):")
    for y_lbl, y_bin_col in [("dup_all >= 1", "dup_all"), ("dup_mat >= 1", "dup_mat")]:
        preds_l = ["z_ooc_all_min", "log10_mean_len", "log1p_mean_exons", "log1p_mean_ntx", "win_gc", "win_at85", "abs_sep_kb", "is_overlap"]
        sub_l = pdf[[y_bin_col, "win_bp"] + preds_l].dropna().copy()
        sub_l["log_win_bp"] = np.log(sub_l["win_bp"])
        use_cols = preds_l + ["log_win_bp"]
        for c in use_cols:
            sub_l[c] = (sub_l[c] - sub_l[c].mean()) / sub_l[c].std()
        X_l = np.column_stack([np.ones(len(sub_l))] + [sub_l[c].to_numpy() for c in use_cols])
        y_l = (sub_l[y_bin_col] >= 1).astype(float).to_numpy()
        rl = fit_logistic_glm(y_l, X_l)
        print(f"  Logistic {y_lbl} (n={len(sub_l):,}, hits={int(y_l.sum())}):")
        for i, c in enumerate(use_cols):
            b, se, pv = rl["b"][i + 1], rl["se"][i + 1], rl["p"][i + 1]
            print(f"    {c:20s}: OR={math.exp(b):5.2f} (95% CI {math.exp(b-1.96*se):4.2f}-{math.exp(b+1.96*se):5.2f}), P={pv:.3g}")

    # =========================================================================
    # SECTION 2: GC/AT-STRATIFIED ENRICHMENT & TOP2 4-bp OVERHANG BIOCHEMISTRY
    # =========================================================================
    print("\n" + "=" * 92)
    print("SECTION 2. GC/AT-STRATIFIED ENRICHMENT, 4-bp vs 3-bp DISSECTION & TOP2 CLEAVAGE FOOTPRINT")
    print("=" * 92)

    # 2A. Exact GC-Stratified conv3p Enrichment (using stratified SNV 21-bp GC sample)
    snv_in_gc = np.array([x[2] for x in snv_gc_data["in_conv3p"]], dtype=float)
    snv_out_gc = np.array([x[2] for x in snv_gc_data["out_conv3p"]], dtype=float)
    N_pop_in = int(snv_gc_data["n_pop_in"])
    N_pop_out = int(snv_gc_data["n_pop_out"])
    print(
        f"\n[2A.1] SNV 21-bp GC baseline: conv3p (n={len(snv_in_gc)}/{N_pop_in:,}) mean={100*snv_in_gc.mean():.2f}% "
        f"vs outside (n={len(snv_out_gc)}/{N_pop_out:,}) mean={100*snv_out_gc.mean():.2f}% "
        f"(MW P={stats.mannwhitneyu(snv_in_gc, snv_out_gc).pvalue:.3g})"
    )
    # Define 4 clean integer-count GC21 bins matching genome-wide SNV quartiles
    # Check SNV quartiles
    q25, q50, q75 = np.percentile(snv_out_gc, [25, 50, 75])
    print(f"       Outside-SNV gc21 quartiles: Q1={100*q25:.1f}%, Q2={100*q50:.1f}%, Q3={100*q75:.1f}%")
    # Integer GC count out of 21 bp: <=6 (<=28.6%), 7-8 (33.3-38.1%), 9-10 (42.9-47.6%), >=11 (>=52.4%)
    gc_bins = [
        ("Q1: <=28.6% (<=6/21)", -0.01, 6.5 / 21.0),
        ("Q2: 33.3-38.1% (7-8/21)", 6.5 / 21.0, 8.5 / 21.0),
        ("Q3: 42.9-47.6% (9-10/21)", 8.5 / 21.0, 10.5 / 21.0),
        ("Q4: >=52.4% (>=11/21)", 10.5 / 21.0, 1.01),
    ]

    # Precompute population-projected SNV counts per GC bin (and exact sampling-weighted table)
    snv_bin_pop = []
    for blbl, lo, hi in gc_bins:
        f_in = float(((snv_in_gc > lo) & (snv_in_gc <= hi)).mean())
        f_out = float(((snv_out_gc > lo) & (snv_out_gc <= hi)).mean())
        n_in_est = N_pop_in * f_in
        n_out_est = N_pop_out * f_out
        snv_bin_pop.append((blbl, lo, hi, n_in_est, n_out_est, int(((snv_in_gc > lo) & (snv_in_gc <= hi)).sum()), int(((snv_out_gc > lo) & (snv_out_gc <= hi)).sum())))
        print(
            f"  SNV bin {blbl:26s}: in_conv3p={100*f_in:5.1f}% (est {n_in_est:6.0f}), "
            f"out={100*f_out:5.1f}% (est {n_out_est:7.0f}) -> baseline conv3p frac={100*n_in_est/(n_in_est+n_out_est):.3f}%"
        )

    def eval_gc_stratified(label, sub_dups):
        print(f"\n  >>> GC-Stratified conv3p Enrichment: {label} (n={len(sub_dups)})")
        # Unadjusted OR
        a_tot = int(sub_dups["in_20_2"].sum())
        b_tot = len(sub_dups) - a_tot
        or_raw, rlo, rhi = or_ci(a_tot, b_tot, N_pop_in, N_pop_out)
        p_raw = float(stats.fisher_exact([[a_tot, b_tot], [N_pop_in, N_pop_out]])[1])
        tabs_cmh = []
        for blbl, lo, hi, n_in_est, n_out_est, s_in_k, s_out_k in snv_bin_pop:
            sb = sub_dups[(sub_dups["gc21"] > lo) & (sub_dups["gc21"] <= hi)]
            a = int(sb["in_20_2"].sum())
            b = len(sb) - a
            c = round(n_in_est)
            d = round(n_out_est)
            tabs_cmh.append((a, b, c, d))
            # Exact OR with sampling variance of SNV proportions included!
            # log(OR) = log((a/b) / (N_in_est/N_out_est)); var includes SNV sample binomial variance
            if a > 0 and b > 0:
                orm = (a / b) / (n_in_est / n_out_est)
                # Var(log(p_in_bin)) = (1-p)/ (n_samp * p)
                p1 = s_in_k / len(snv_in_gc)
                p2 = s_out_k / len(snv_out_gc)
                se = math.sqrt(1.0 / a + 1.0 / b + (1.0 - p1) / (len(snv_in_gc) * p1) + (1.0 - p2) / (len(snv_out_gc) * p2))
                ci_l, ci_h = orm * math.exp(-1.96 * se), orm * math.exp(1.96 * se)
            else:
                orm, ci_l, ci_h = 0.0, 0.0, 0.0
            pv = float(stats.fisher_exact([[a, b], [c, d]])[1]) if (a + b) > 0 else 1.0
            # Also parent-of-origin inside this GC bin!
            fi = int(((sb["in_20_2"]) & (sb["mut_orig"] == "father")).sum())
            mi = int(((sb["in_20_2"]) & (sb["mut_orig"] == "mother")).sum())
            fo = int(((~sb["in_20_2"]) & (sb["mut_orig"] == "father")).sum())
            mo = int(((~sb["in_20_2"]) & (sb["mut_orig"] == "mother")).sum())
            ori_str = f" | PO in={mi}M:{fi}F vs out={mo}M:{fo}F" if (mi + fi + mo + fo) > 0 else ""
            print(
                f"    {blbl:26s}: {a:2d}/{a+b:3d} ({100*a/(a+b) if (a+b) else 0:5.2f}%) vs SNV {100*c/(c+d):.2f}% "
                f"| OR={orm:5.2f}x (CI {ci_l:4.2f}-{ci_h:5.2f}, P={pv:.3g}){ori_str}"
            )
        or_mh, mlo, mhi, pmh = cmh_test(tabs_cmh)
        print(f"    --> Unadjusted OR={or_raw:.2f}x (CI {rlo:.2f}-{rhi:.2f}, P={p_raw:.3e}) | GC-Adjusted CMH OR={or_mh:.2f}x (CI {mlo:.2f}-{mhi:.2f}, P={pmh:.3e})")

    eval_gc_stratified("ALL dup818", dups_u)
    eval_gc_stratified("CLEAN dup818 (no hidden STR / >=85% AT)", dups_u[dups_u["is_clean"]])
    eval_gc_stratified("MATERNAL dup818", dups_u[dups_u["mut_orig"] == "mother"])
    eval_gc_stratified("CLEAN MATERNAL dup818", dups_u[(dups_u["mut_orig"] == "mother") & dups_u["is_clean"]])
    eval_gc_stratified("PATERNAL dup818", dups_u[dups_u["mut_orig"] == "father"])
    eval_gc_stratified("4-bp dup818 (ALL)", dups_u[dups_u["k"] == 4])
    eval_gc_stratified("3-bp dup818 (ALL)", dups_u[dups_u["k"] == 3])
    eval_gc_stratified("4-bp CLEAN dup818", dups_u[(dups_u["k"] == 4) & dups_u["is_clean"]])
    eval_gc_stratified("3-bp CLEAN dup818", dups_u[(dups_u["k"] == 3) & dups_u["is_clean"]])

    # 2A.2 Exact GC-Stratified Maternal Flip (M vs F inside vs outside conv3p within each GC quartile!)
    print("\n[2A.2] GC-Stratified Maternal Parent-of-Origin Flip (Phased dup818: M vs F, IN vs OUT conv3p):")
    for tag, sub in [("ALL phased dup818", dups_u), ("CLEAN phased dup818", dups_u[dups_u["is_clean"]])]:
        ph = sub[sub["mut_orig"].isin(["mother", "father"])].copy()
        tabs_po = []
        print(f"  --- {tag} (n={len(ph)}) ---")
        for blbl, lo, hi, *_ in snv_bin_pop:
            sb = ph[(ph["gc21"] > lo) & (ph["gc21"] <= hi)]
            mi = int(((sb["in_20_2"]) & (sb["mut_orig"] == "mother")).sum())
            fi = int(((sb["in_20_2"]) & (sb["mut_orig"] == "father")).sum())
            mo = int(((~sb["in_20_2"]) & (sb["mut_orig"] == "mother")).sum())
            fo = int(((~sb["in_20_2"]) & (sb["mut_orig"] == "father")).sum())
            tabs_po.append((mi, fi, mo, fo))
            pv = float(stats.fisher_exact([[mi, fi], [mo, fo]])[1]) if (mi + fi > 0 and mo + fo > 0) else 1.0
            pin = 100.0 * mi / (mi + fi) if (mi + fi) else float("nan")
            pout = 100.0 * mo / (mo + fo) if (mo + fo) else float("nan")
            print(f"    {blbl:26s}: IN {mi:2d}M/{fi:2d}F ({pin:5.1f}% M) vs OUT {mo:2d}M/{fo:3d}F ({pout:5.1f}% M) | Fisher P={pv:.3g}")
        orm, mlo, mhi, pmh = cmh_test(tabs_po)
        print(f"    --> GC-Stratified CMH Maternal Flip OR (IN vs OUT conv3p) = {orm:.2f}x (95% CI {mlo:.2f}-{mhi:.2f}, P={pmh:.3e})")

        # Joint logistic regression: is_maternal ~ in_20_2 + gc21(per -10% GC) + is_4bp + is_clean
        ph["y_mat"] = (ph["mut_orig"] == "mother").astype(float)
        ph["in_c"] = ph["in_20_2"].astype(float)
        ph["at21_10pct"] = (1.0 - ph["gc21"]) * 10.0  # per +10% AT (i.e., -10% GC)
        ph["is_4bp"] = (ph["k"] == 4).astype(float)
        ph["cln"] = ph["is_clean"].astype(float)
        cols_po = ["in_c", "at21_10pct", "is_4bp"] + (["cln"] if "ALL" in tag else [])
        X_po = np.column_stack([np.ones(len(ph))] + [ph[c].to_numpy() for c in cols_po])
        rl = fit_logistic_glm(ph["y_mat"].to_numpy(), X_po)
        print(f"    Joint Logistic P(maternal):")
        for i, c in enumerate(cols_po):
            b, se, pv = rl["b"][i + 1], rl["se"][i + 1], rl["p"][i + 1]
            print(f"      {c:12s}: OR={math.exp(b):5.2f} (95% CI {math.exp(b-1.96*se):4.2f}-{math.exp(b+1.96*se):5.2f}), P={pv:.3g}")

    # 2B. Head-to-Head 4-bp vs 3-bp Dissection
    print("\n[2B.1] Head-to-Head Dissection: 4-bp (Canonical TOP2 Overhang) vs 3-bp Duplications:")
    # Also compute pure de novo self-clustering (gap <= 10kb) within all 818 and separately within 4bp vs 3bp
    dups_s = dups_u.sort_values(["Chr", "pos"]).reset_index(drop=True)
    dp = np.where(dups_s["Chr"] == dups_s["Chr"].shift(1), dups_s["pos"] - dups_s["pos"].shift(1), np.inf)
    dn = np.where(dups_s["Chr"] == dups_s["Chr"].shift(-1), dups_s["pos"].shift(-1) - dups_s["pos"], np.inf)
    dups_s["min_dist_all818"] = np.minimum(dp, dn)
    dups_u = dups_u.merge(dups_s[["key", "min_dist_all818"]], on="key", how="left")

    for k_val in [4, 3]:
        sk = dups_u[dups_u["k"] == k_val]
        sk_c = sk[sk["is_clean"]]
        n_tot = len(sk)
        f_all, m_all, u_all = int((sk["mut_orig"] == "father").sum()), int((sk["mut_orig"] == "mother").sum()), int((sk["mut_orig"] == "unknown").sum())
        # conv3p 20kb+-2kb
        in20 = sk[sk["in_20_2"]]
        out20 = sk[~sk["in_20_2"]]
        rr20, lo20, hi20 = rate_ratio_ci(len(in20), n_tot, snv_in_20_2, len(snv_u))
        p20 = float(stats.fisher_exact([[len(in20), n_tot - len(in20)], [snv_in_20_2, len(snv_u) - snv_in_20_2]])[1])
        fi, mi, ui = int((in20["mut_orig"] == "father").sum()), int((in20["mut_orig"] == "mother").sum()), int((in20["mut_orig"] == "unknown").sum())
        fo, mo = int((out20["mut_orig"] == "father").sum()), int((out20["mut_orig"] == "mother").sum())
        p_ori20 = float(stats.fisher_exact([[mi, fi], [mo, fo]])[1]) if (mi + fi) else 1.0
        # conv3p 10kb+-5kb
        in10 = sk[sk["in_10_5"]]
        rr10, lo10, hi10 = rate_ratio_ci(len(in10), n_tot, snv_in_10_5, len(snv_u))
        p10 = float(stats.fisher_exact([[len(in10), n_tot - len(in10)], [snv_in_10_5, len(snv_u) - snv_in_10_5]])[1])
        fi10, mi10 = int((in10["mut_orig"] == "father").sum()), int((in10["mut_orig"] == "mother").sum())
        # >80% phased in conv3p 20kb+-5kb
        in20_5 = sk[sk["in_20_5"]]
        f80 = int((in20_5["orig_gt80"] == "father").sum())
        m80 = int((in20_5["orig_gt80"] == "mother").sum())
        # self-clusters <=10kb
        c10 = sk[sk["min_dist_all818"] <= 10000]
        fc10, mc10 = int((c10["mut_orig"] == "father").sum()), int((c10["mut_orig"] == "mother").sum())
        print(
            f"\n  [{k_val}-bp dup818: n={n_tot}, clean={len(sk_c)} ({100*len(sk_c)/n_tot:.1f}%)]\n"
            f"    Overall PO: {m_all} M, {f_all} F, {u_all} U ({100*m_all/(m_all+f_all):.1f}% maternal) | mean gc21={100*sk['gc21'].mean():.1f}%\n"
            f"    conv3p 20kb+-2kb: {len(in20)}/{n_tot} ({100*len(in20)/n_tot:.2f}%), RR={rr20:.2f}x (CI {lo20:.2f}-{hi20:.2f}, P={p20:.3e})\n"
            f"      PO inside: {mi} M, {fi} F, {ui} U ({100*mi/(mi+fi):.1f}% M) vs outside {mo} M, {fo} F ({100*mo/(mo+fo):.1f}% M), Fisher P={p_ori20:.3e}\n"
            f"      gc21 inside: ALL={100*in20['gc21'].mean():.1f}%, MAT={100*in20[in20['mut_orig']=='mother']['gc21'].mean():.1f}%, PAT={100*in20[in20['mut_orig']=='father']['gc21'].mean():.1f}%\n"
            f"    conv3p 10kb+-5kb: {len(in10)}/{n_tot} ({100*len(in10)/n_tot:.2f}%), RR={rr10:.2f}x (CI {lo10:.2f}-{hi10:.2f}, P={p10:.3e}) | PO={mi10} M, {fi10} F\n"
            f"    >80%-phased inside conv3p 20kb+-5kb: {m80} M, {f80} F\n"
            f"    In <=10kb self-clusters (of 818): {len(c10)} sites ({mc10} M, {fc10} F)"
        )
    # Direct head-to-head Fisher tests: 4-bp vs 3-bp!
    s4, s3 = dups_u[dups_u["k"] == 4], dups_u[dups_u["k"] == 3]
    p_4v3_conv = float(stats.fisher_exact([[int(s4["in_20_2"].sum()), len(s4) - int(s4["in_20_2"].sum())], [int(s3["in_20_2"].sum()), len(s3) - int(s3["in_20_2"].sum())]])[1])
    p_4v3_conv10 = float(stats.fisher_exact([[int(s4["in_10_5"].sum()), len(s4) - int(s4["in_10_5"].sum())], [int(s3["in_10_5"].sum()), len(s3) - int(s3["in_10_5"].sum())]])[1])
    m4i, f4i = int(((s4["in_20_2"]) & (s4["mut_orig"] == "mother")).sum()), int(((s4["in_20_2"]) & (s4["mut_orig"] == "father")).sum())
    m3i, f3i = int(((s3["in_20_2"]) & (s3["mut_orig"] == "mother")).sum()), int(((s3["in_20_2"]) & (s3["mut_orig"] == "father")).sum())
    p_4v3_po = float(stats.fisher_exact([[m4i, f4i], [m3i, f3i]])[1])
    p_4v3_gc = float(stats.mannwhitneyu(s4["gc21"], s3["gc21"]).pvalue)
    p_4v3_cln = float(stats.fisher_exact([[int(s4["is_clean"].sum()), len(s4) - int(s4["is_clean"].sum())], [int(s3["is_clean"].sum()), len(s3) - int(s3["is_clean"].sum())]])[1])
    print(
        f"\n  Head-to-head 4-bp vs 3-bp comparisons:\n"
        f"    conv3p 20kb+-2kb share: {100*s4['in_20_2'].mean():.2f}% vs {100*s3['in_20_2'].mean():.2f}% (OR={or_ci(int(s4['in_20_2'].sum()), len(s4)-int(s4['in_20_2'].sum()), int(s3['in_20_2'].sum()), len(s3)-int(s3['in_20_2'].sum()))[0]:.2f}, Fisher P={p_4v3_conv:.3g})\n"
        f"    conv3p 10kb+-5kb share: {100*s4['in_10_5'].mean():.2f}% vs {100*s3['in_10_5'].mean():.2f}% (Fisher P={p_4v3_conv10:.3g})\n"
        f"    Inside conv3p maternal share: {m4i}/{m4i+f4i} ({100*m4i/(m4i+f4i):.1f}%) vs {m3i}/{m3i+f3i} ({100*m3i/(m3i+f3i):.1f}%) (Fisher P={p_4v3_po:.3g})\n"
        f"    Overall gc21: 4bp={100*s4['gc21'].mean():.1f}% vs 3bp={100*s3['gc21'].mean():.1f}% (MW P={p_4v3_gc:.3g}) | clean: {100*s4['is_clean'].mean():.1f}% vs {100*s3['is_clean'].mean():.1f}% (P={p_4v3_cln:.3g})"
    )

    # 2B.2 TOP2 Cleavage-Site Biochemistry Footprint (-4..-1 | dup[+1..+k] | +1..+4)
    print("\n[2B.2] TOP2 Staggered-Overhang Cleavage-Site Base Composition & Palindromic Symmetry:")
    print("       (Double-strand folded: every motif pooled with its exact reverse complement so -1 & +5")
    print("        represent both TOP2 dimer scissile-bond -1 nucleotides symmetrically!)")

    def cleavage_metrics(ctx_list, k):
        """Compute double-strand-folded base composition at positions -4..-1 | +1..+k | +1'..+4',
        plus internal AT%, flank AT%, dyad symmetry, and dinucleotide profile."""
        n = len(ctx_list)
        if n == 0:
            return None
        L_tot = 4 + k + 4
        # Double-strand fold: each ctx of length 4+k+4 plus revcomp(ctx)
        folded = []
        for s in ctx_list:
            if len(s) == L_tot and all(ch in "ACGT" for ch in s):
                folded.append(s)
                folded.append(revcomp(s))
        nf = len(folded)
        pos_counts = [Counter(s[i] for s in folded) for i in range(L_tot)]
        # Raw (unfolded) site-level metrics (avoiding double-counting n in statistical tests!)
        raw_valid = [s for s in ctx_list if len(s) == L_tot and all(ch in "ACGT" for ch in s)]
        nr = len(raw_valid)
        # Per-site -1 pyrimidine count across the two scissile bonds (0, 1, or 2: top -1 in {C,T} + bot -1 i.e. top +1' in {A,G})
        # Note: revcomp(s)[3] is comp(s[4+k])! So bot -1 is pyrimidine iff s[4+k] in {'A','G'}!
        scis_pyr = [int(s[3] in "CT") + int(s[4 + k] in "AG") for s in raw_valid]
        scis_T = [int(s[3] == "T") + int(s[4 + k] == "A") for s in raw_valid]
        scis_C = [int(s[3] == "C") + int(s[4 + k] == "G") for s in raw_valid]
        scis_A = [int(s[3] == "A") + int(s[4 + k] == "T") for s in raw_valid]
        scis_G = [int(s[3] == "G") + int(s[4 + k] == "C") for s in raw_valid]
        # Internal dup AT fraction vs immediate 4-bp flanks AT fraction
        dup_at = [(s[4 : 4 + k].count("A") + s[4 : 4 + k].count("T")) / k for s in raw_valid]
        flk_at = [((s[:4] + s[4 + k :]).count("A") + (s[:4] + s[4 + k :]).count("T")) / 8.0 for s in raw_valid]
        # 2-fold dyad (palindromic) symmetry of the dup unit & immediate flanks
        # For k=4: dup[0]==comp(dup[3]) and dup[1]==comp(dup[2]) (max 2 pairs; random=0.5, exact palindrome=2)
        if k == 4:
            dup_pal = [int(s[4] == revcomp(s[7])) + int(s[5] == revcomp(s[6])) for s in raw_valid]
            dup_exact_pal = [int(s[4:8] == revcomp(s[4:8])) for s in raw_valid]
        else:
            dup_pal = [int(s[4] == revcomp(s[6])) for s in raw_valid]
            dup_exact_pal = [0 for _ in raw_valid]
        flk_pal = [sum(int(s[3 - j] == revcomp(s[4 + k + j])) for j in range(4)) for s in raw_valid]
        # Dinucleotide counts inside dup (folded to canonical revcomp-collapsed dinucs)
        canon_dn = Counter()
        for s in raw_valid:
            dseq = s[4 : 4 + k]
            for j in range(k - 1):
                dn = dseq[j : j + 2]
                rc = revcomp(dn)
                canon_dn[min(dn, rc)] += 1
        return {
            "n": nr, "nf": nf, "pos_counts": pos_counts,
            "scis_pyr_rate": sum(scis_pyr) / (2.0 * nr),
            "scis_T_rate": sum(scis_T) / (2.0 * nr),
            "scis_C_rate": sum(scis_C) / (2.0 * nr),
            "scis_A_rate": sum(scis_A) / (2.0 * nr),
            "scis_G_rate": sum(scis_G) / (2.0 * nr),
            "scis_pyr_list": scis_pyr,
            "scis_T_list": scis_T,
            "scis_C_list": scis_C,
            "dup_at": dup_at, "flk_at": flk_at,
            "dup_pal": dup_pal, "dup_exact_pal": dup_exact_pal, "flk_pal": flk_pal,
            "canon_dn": canon_dn,
        }

    # Build GC-matched simulated left-aligned null from sim_null (matching gc21 distribution of conv3p MAT!)
    rng_null = np.random.default_rng(123)
    for k_val in [4, 3]:
        sk = dups_u[dups_u["k"] == k_val]
        grp_conv_mat = sk[sk["in_20_2"] & (sk["mut_orig"] == "mother")]
        grp_conv_all = sk[sk["in_20_2"]]
        grp_mat_all = sk[sk["mut_orig"] == "mother"]
        grp_pat_out = sk[(~sk["in_20_2"]) & (sk["mut_orig"] == "father")]
        grp_conv_unamb = sk[sk["in_20_2"] & sk["unambig"]]
        grp_pat_out_unamb = sk[(~sk["in_20_2"]) & (sk["mut_orig"] == "father") & sk["unambig"]]

        # GC-matched simulated null (matched to grp_conv_mat gc21 within +-0.05!)
        sim_pool = sim_null[str(k_val)]
        sim_all_ctx = [c for _, c in sim_pool]
        matched_sim = []
        for g_val in grp_conv_mat["gc21"]:
            cands = [c for gc, c in sim_pool if abs(gc - g_val) <= 0.05]
            if not cands:
                cands = [c for gc, c in sim_pool if abs(gc - g_val) <= 0.10]
            take = rng_null.choice(cands, size=min(40, len(cands)), replace=False)
            matched_sim.extend(take.tolist())

        print(f"\n  ================ {k_val}-bp DUPLICATIONS CLEAVAGE-SITE FOOTPRINT ================")
        groups = [
            (f"{k_val}bp conv3p MAT", grp_conv_mat["ctx"].tolist()),
            (f"{k_val}bp conv3p ALL", grp_conv_all["ctx"].tolist()),
            (f"{k_val}bp ALL MAT", grp_mat_all["ctx"].tolist()),
            (f"{k_val}bp outside PAT (emp ctrl)", grp_pat_out["ctx"].tolist()),
            (f"{k_val}bp conv3p UNAMBIG", grp_conv_unamb["ctx"].tolist()),
            (f"{k_val}bp out-PAT UNAMBIG", grp_pat_out_unamb["ctx"].tolist()),
            (f"{k_val}bp GC-matched SIM NULL", matched_sim),
            (f"{k_val}bp ALL conv3p SIM NULL", sim_all_ctx),
        ]
        mres = {}
        for glbl, clist in groups:
            m = cleavage_metrics(clist, k_val)
            mres[glbl] = m
            if not m:
                continue
            print(
                f"    {glbl:26s} (n={m['n']:4d}): -1[Pyr={100*m['scis_pyr_rate']:4.1f}%, T={100*m['scis_T_rate']:4.1f}%, "
                f"C={100*m['scis_C_rate']:4.1f}%, A={100*m['scis_A_rate']:4.1f}%, G={100*m['scis_G_rate']:4.1f}%] "
                f"| dup_AT={100*np.mean(m['dup_at']):4.1f}%, flk_AT={100*np.mean(m['flk_at']):4.1f}% "
                f"| dup_pal={np.mean(m['dup_pal']):.2f}, flk_pal={np.mean(m['flk_pal']):.2f}"
            )

        # Formal tests: conv3p ALL & conv3p MAT vs (a) outside PAT and (b) GC-matched SIM NULL
        for tgt in [f"{k_val}bp conv3p MAT", f"{k_val}bp conv3p ALL", f"{k_val}bp ALL MAT"]:
            mt = mres[tgt]
            for ctrl in [f"{k_val}bp outside PAT (emp ctrl)", f"{k_val}bp GC-matched SIM NULL"]:
                mc = mres[ctrl]
                p_pyr = float(stats.mannwhitneyu(mt["scis_pyr_list"], mc["scis_pyr_list"]).pvalue)
                p_T = float(stats.mannwhitneyu(mt["scis_T_list"], mc["scis_T_list"]).pvalue)
                p_C = float(stats.mannwhitneyu(mt["scis_C_list"], mc["scis_C_list"]).pvalue)
                p_dat = float(stats.mannwhitneyu(mt["dup_at"], mc["dup_at"]).pvalue)
                p_fat = float(stats.mannwhitneyu(mt["flk_at"], mc["flk_at"]).pvalue)
                p_dpal = float(stats.mannwhitneyu(mt["dup_pal"], mc["dup_pal"]).pvalue)
                p_fpal = float(stats.mannwhitneyu(mt["flk_pal"], mc["flk_pal"]).pvalue)
                print(
                    f"      TEST {tgt:16s} vs {ctrl:26s}: "
                    f"P(-1 Pyr)={p_pyr:.3g}, P(-1 T)={p_T:.3g}, P(-1 C)={p_C:.3g}, "
                    f"P(dup_AT)={p_dat:.3g}, P(flk_AT)={p_fat:.3g}, P(dup_pal)={p_dpal:.3g}, P(flk_pal)={p_fpal:.3g}"
                )

        # Print exact position-by-position folded base profile for conv3p ALL vs GC-matched SIM NULL
        pos_names = ["-4", "-3", "-2", "-1"] + [f"d{j+1}" for j in range(k_val)] + ["+1", "+2", "+3", "+4"]
        print(f"    Position-by-position folded base % ({k_val}bp conv3p ALL vs GC-matched SIM NULL):")
        m_obs = mres[f"{k_val}bp conv3p ALL"]
        m_sim = mres[f"{k_val}bp GC-matched SIM NULL"]
        for idx_p, pname in enumerate(pos_names):
            co, cs = m_obs["pos_counts"][idx_p], m_sim["pos_counts"][idx_p]
            no, ns = m_obs["nf"], m_sim["nf"]
            print(
                f"      pos {pname:3s}: OBS [A={100*co['A']/no:4.1f} T={100*co['T']/no:4.1f} C={100*co['C']/no:4.1f} G={100*co['G']/no:4.1f} | AT={100*(co['A']+co['T'])/no:4.1f}] "
                f"vs SIM [A={100*cs['A']/ns:4.1f} T={100*cs['T']/ns:4.1f} C={100*cs['C']/ns:4.1f} G={100*cs['G']/ns:4.1f} | AT={100*(cs['A']+cs['T'])/ns:4.1f}]"
            )

        # Dinucleotide profile inside duplicated motif
        m_pat = mres[f"{k_val}bp outside PAT (emp ctrl)"]
        tot_o = sum(m_obs["canon_dn"].values())
        tot_p = sum(m_pat["canon_dn"].values())
        tot_s = sum(m_sim["canon_dn"].values())
        print(f"    Canonical dinucleotide composition inside {k_val}-bp duplicated motif (conv3p ALL vs out-PAT vs GC-sim):")
        for dn in sorted(set(m_obs["canon_dn"]) | set(m_sim["canon_dn"])):
            fo_d = 100.0 * m_obs["canon_dn"][dn] / tot_o
            fp_d = 100.0 * m_pat["canon_dn"][dn] / tot_p
            fs_d = 100.0 * m_sim["canon_dn"][dn] / tot_s
            p_dn = float(stats.fisher_exact([[m_obs["canon_dn"][dn], tot_o - m_obs["canon_dn"][dn]], [m_sim["canon_dn"][dn], tot_s - m_sim["canon_dn"][dn]]])[1])
            print(f"      {dn}/{revcomp(dn)}: conv3p={fo_d:5.1f}% ({m_obs['canon_dn'][dn]:2d}) | out-PAT={fp_d:5.1f}% | GC-sim={fs_d:5.1f}% (P_vs_sim={p_dn:.3g})")

        # Paired local AT contrast (dup_AT - flk_AT) & position-specific overhang tests (matched to conv3p ALL gc21!)
        matched_all = []
        for g_val in grp_conv_all["gc21"]:
            cands = [c for gc, c in sim_pool if abs(gc - g_val) <= 0.05]
            if not cands:
                cands = [c for gc, c in sim_pool if abs(gc - g_val) <= 0.10]
            matched_all.extend(rng_null.choice(cands, size=min(40, len(cands)), replace=False).tolist())
        m_sim_all = cleavage_metrics(matched_all, k_val)
        da_obs = np.array(m_obs["dup_at"]) - np.array(m_obs["flk_at"])
        da_pat = np.array(m_pat["dup_at"]) - np.array(m_pat["flk_at"])
        da_sim = np.array(m_sim_all["dup_at"]) - np.array(m_sim_all["flk_at"])
        p_wilc = float(stats.wilcoxon(da_obs).pvalue)
        p_vs_sim = float(stats.mannwhitneyu(da_obs, da_sim).pvalue)
        p_vs_pat = float(stats.mannwhitneyu(da_obs, da_pat).pvalue)
        print(
            f"    Paired local AT spike (dup_AT - flk_AT): conv3p={100*da_obs.mean():+.1f}% (Wilcoxon P={p_wilc:.3g}) "
            f"| out-PAT={100*da_pat.mean():+.1f}% | GC-matched sim={100*da_sim.mean():+.1f}% "
            f"| MW vs sim P={p_vs_sim:.3g}, vs out-PAT P={p_vs_pat:.3g}"
        )
        c_obs = grp_conv_all["ctx"].tolist()
        c_pat = grp_pat_out["ctx"].tolist()
        if k_val == 4:
            e_obs = [int(s[4] in "AT") + int(s[7] in "AT") for s in c_obs]
            e_sim = [int(s[4] in "AT") + int(s[7] in "AT") for s in matched_all]
            e_pat = [int(s[4] in "AT") + int(s[7] in "AT") for s in c_pat]
            print(
                f"    4-bp overhang-edge (d1/d4) AT%: conv3p={100*np.mean(e_obs)/2:.1f}% vs GC-sim={100*np.mean(e_sim)/2:.1f}% "
                f"(MW P={stats.mannwhitneyu(e_obs, e_sim).pvalue:.3g}) vs out-PAT={100*np.mean(e_pat)/2:.1f}% "
                f"(MW P={stats.mannwhitneyu(e_obs, e_pat).pvalue:.3g})"
            )
        else:
            a_obs = [int(s[3] == "A") + int(s[7] == "T") for s in c_obs]
            a_sim = [int(s[3] == "A") + int(s[7] == "T") for s in matched_all]
            a_pat = [int(s[3] == "A") + int(s[7] == "T") for s in c_pat]
            d2_obs = [int(s[5] in "AT") for s in c_obs]
            d2_sim = [int(s[5] in "AT") for s in matched_all]
            d2_pat = [int(s[5] in "AT") for s in c_pat]
            print(
                f"    3-bp folded -1 A / +1 T%: conv3p={100*np.mean(a_obs)/2:.1f}% vs GC-sim={100*np.mean(a_sim)/2:.1f}% "
                f"(MW P={stats.mannwhitneyu(a_obs, a_sim).pvalue:.3g}) vs out-PAT={100*np.mean(a_pat)/2:.1f}% "
                f"(MW P={stats.mannwhitneyu(a_obs, a_pat).pvalue:.3g})"
            )
            print(
                f"    3-bp middle-base d2 AT%: conv3p={100*np.mean(d2_obs):.1f}% ({sum(d2_obs)}/{len(d2_obs)}) "
                f"vs GC-sim={100*np.mean(d2_sim):.1f}% (Fisher P={stats.fisher_exact([[sum(d2_obs), len(d2_obs)-sum(d2_obs)], [sum(d2_sim), len(d2_sim)-sum(d2_sim)]])[1]:.3g}) "
                f"vs out-PAT={100*np.mean(d2_pat):.1f}% (Fisher P={stats.fisher_exact([[sum(d2_obs), len(d2_obs)-sum(d2_obs)], [sum(d2_pat), len(d2_pat)-sum(d2_pat)]])[1]:.3g})"
            )

    # =========================================================================
    # SECTION 3: MATERNAL AGE SLOPE STRATIFICATION & STATISTICAL POWER
    # =========================================================================
    print("\n" + "=" * 92)
    print("SECTION 3. MATERNAL AGE SLOPE STRATIFICATION & STATISTICAL POWER CALCULATIONS")
    print("=" * 92)

    # Map each dup818 site to its conv3p oocyte expression (if in a pair) AND nearest gene oocyte expression
    # First build interval map for high-oocyte vs low-oocyte conv3p pairs (split at median z_ooc_all_min)
    sub_z = pdf.dropna(subset=["z_ooc_all_min"])
    med_z_pair = sub_z["z_ooc_all_min"].median()
    ivs_hi_ooc, ivs_lo_ooc = defaultdict(list), defaultdict(list)
    for r in sub_z.itertuples(index=False):
        if r.z_ooc_all_min > med_z_pair:
            ivs_hi_ooc[r.chrom].append((r.ws, r.we))
        else:
            ivs_lo_ooc[r.chrom].append((r.ws, r.we))
    m_hi_ooc, _ = merge_intervals(ivs_hi_ooc)
    m_lo_ooc, _ = merge_intervals(ivs_lo_ooc)

    # Also build genome-wide high-oocyte gene bodies (+-5kb) vs rest
    g_z_vals = [g["z_ooc_all"] for g in genes if not np.isnan(g["z_ooc_all"])]
    med_g_z = float(np.median(g_z_vals))
    ivs_g_hi = defaultdict(list)
    for g in genes:
        if not np.isnan(g["z_ooc_all"]) and g["z_ooc_all"] > med_g_z:
            ivs_g_hi[g["chrom"]].append((max(1, g["start"] - 5000), g["end"] + 5000))
    m_gene_hi_ooc, _ = merge_intervals(ivs_g_hi)

    dups_u["in_conv_hi_ooc"] = [in_intervals(m_hi_ooc, c, int(p)) for c, p in zip(dups_u["Chr"], dups_u["pos"])]
    dups_u["in_conv_lo_ooc"] = [in_intervals(m_lo_ooc, c, int(p)) for c, p in zip(dups_u["Chr"], dups_u["pos"])]
    dups_u["in_gene_hi_ooc"] = [in_intervals(m_gene_hi_ooc, c, int(p)) for c, p in zip(dups_u["Chr"], dups_u["pos"])]

    # Attach proband ages to dups_u (note: unique site level -> use the carrier row from dups_u)
    dups_u_mat = dups_u[dups_u["mut_orig"] == "mother"].copy()
    age_pids = set(piv_all["pid"])
    n_mat_with_age = int(dups_u_mat["pid"].isin(age_pids).sum())
    print(f"\n[3.1] Maternal dup818 with proband.info.tsv parental ages: {n_mat_with_age}/{len(dups_u_mat)} ({100*n_mat_with_age/len(dups_u_mat):.1f}%)")
    print(
        f"      Proband cohort (n={len(piv_all):,}): maternal age mean={piv_all['paab_M'].mean():.2f} yr, "
        f"SD={piv_all['paab_M'].std():.2f} yr, IQR={piv_all['paab_M'].quantile(0.25):.1f}-{piv_all['paab_M'].quantile(0.75):.1f} yr, "
        f"3-gen (>80% phased)={int(piv_all['is_3gen'].sum()):,} ({100*piv_all['is_3gen'].mean():.1f}%)"
    )

    def run_age_pois(label, sub_df):
        cnt = sub_df.groupby("pid").size().rename("cnt")
        m = piv_all.merge(cnt, on="pid", how="left")
        m["cnt"] = m["cnt"].fillna(0.0)
        y = m["cnt"].to_numpy()
        n_ev = int(y.sum())
        if n_ev < 3:
            print(f"  {label:38s} (n={n_ev:6d}): too few events for regression")
            return None
        Xm = np.column_stack([np.ones(len(m)), m["paab_M"] / 10.0, m["is_3gen"]])
        rm = fit_poisson_glm(y, Xm)
        Xmp = np.column_stack([np.ones(len(m)), m["paab_M"] / 10.0, m["paab_P"] / 10.0, m["is_3gen"]])
        rmp = fit_poisson_glm(y, Xmp)
        b, se, pv = rm["b"][1], rm["se"][1], rm["p"][1]
        rr, lo, hi = math.exp(b), math.exp(b - 1.96 * se), math.exp(b + 1.96 * se)
        bm_j, sem_j = rmp["b"][1], rmp["se"][1]
        bp_j, sep_j = rmp["b"][2], rmp["se"][2]
        # Mean maternal age of event carriers
        ev_ages = np.repeat(m["paab_M"].to_numpy(), y.astype(int))
        print(
            f"  {label:38s} (n={n_ev:6d}, meanAge={ev_ages.mean():5.2f}y) | "
            f"matRR/10y={rr:.3f} (95% CI {lo:.3f}-{hi:.3f}, P={pv:.3g}) | "
            f"Joint: matRR={math.exp(bm_j):.3f} (P={rmp['p'][1]:.3g}), patRR={math.exp(bp_j):.3f} (P={rmp['p'][2]:.3g})"
        )
        return {"n": n_ev, "b": b, "se": se, "rr": rr, "lo": lo, "hi": hi, "p": pv, "bm_j": bm_j, "sem_j": sem_j}

    print("\n[3.2] Stratified Maternal Age Poisson Regressions (controlling for is_3gen; + joint paab_P model):")
    age_benchmarks = {}
    age_benchmarks["SNV_mat"] = run_age_pois("Benchmark: SNV_mat (all)", dnm_df[(dnm_df["dlen"] == 0) & (dnm_df["mut_orig"] == "mother")])
    age_benchmarks["C>G_mat"] = run_age_pois("Benchmark: C>G_mat", dnm_df[(dnm_df["mut_class"] == "C>G") & (dnm_df["mut_orig"] == "mother")])
    age_benchmarks["dup818_MAT_all"] = run_age_pois("ALL dup818 MAT (unique sites)", dups_u_mat)
    age_benchmarks["dup818_MAT_4bp"] = run_age_pois("  4-bp dup818 MAT (all)", dups_u_mat[dups_u_mat["k"] == 4])
    age_benchmarks["dup818_MAT_3bp"] = run_age_pois("  3-bp dup818 MAT (all)", dups_u_mat[dups_u_mat["k"] == 3])
    age_benchmarks["dup818_MAT_clean"] = run_age_pois("  CLEAN dup818 MAT (no hidden STR)", dups_u_mat[dups_u_mat["is_clean"]])
    age_benchmarks["dup818_MAT_flag"] = run_age_pois("  FLAGGED dup818 MAT (STR/>=85%AT)", dups_u_mat[~dups_u_mat["is_clean"]])
    age_benchmarks["dup818_MAT_AT"] = run_age_pois("  AT-rich dup818 MAT (gc21 <= 35%)", dups_u_mat[dups_u_mat["gc21"] <= 0.35])
    age_benchmarks["dup818_MAT_GC"] = run_age_pois("  GC-bal dup818 MAT (gc21 > 35%)", dups_u_mat[dups_u_mat["gc21"] > 0.35])
    age_benchmarks["dup818_MAT_gHiOoc"] = run_age_pois("  Genome-wide High-Oocyte genes MAT", dups_u_mat[dups_u_mat["in_gene_hi_ooc"]])
    age_benchmarks["dup818_MAT_gLoOoc"] = run_age_pois("  Genome-wide Low/Non-Ooc genes MAT", dups_u_mat[~dups_u_mat["in_gene_hi_ooc"]])
    age_benchmarks["conv3p_MAT_20_2"] = run_age_pois("conv3p (20kb+-2kb) MAT (all)", dups_u_mat[dups_u_mat["in_20_2"]])
    age_benchmarks["conv3p_MAT_20_5"] = run_age_pois("conv3p (20kb+-5kb) MAT (all)", dups_u_mat[dups_u_mat["in_20_5"]])
    age_benchmarks["conv3p_MAT_4bp"] = run_age_pois("  conv3p (20kb+-2kb) 4-bp MAT", dups_u_mat[dups_u_mat["in_20_2"] & (dups_u_mat["k"] == 4)])
    age_benchmarks["conv3p_MAT_3bp"] = run_age_pois("  conv3p (20kb+-2kb) 3-bp MAT", dups_u_mat[dups_u_mat["in_20_2"] & (dups_u_mat["k"] == 3)])
    age_benchmarks["conv3p_MAT_AT"] = run_age_pois("  conv3p (20kb+-2kb) AT-rich MAT", dups_u_mat[dups_u_mat["in_20_2"] & (dups_u_mat["gc21"] <= 0.35)])
    age_benchmarks["conv3p_MAT_GC"] = run_age_pois("  conv3p (20kb+-2kb) GC-bal MAT", dups_u_mat[dups_u_mat["in_20_2"] & (dups_u_mat["gc21"] > 0.35)])
    age_benchmarks["conv3p_MAT_hiOoc"] = run_age_pois("  conv3p High-Oocyte pair MAT", dups_u_mat[dups_u_mat["in_conv_hi_ooc"]])
    age_benchmarks["conv3p_MAT_loOoc"] = run_age_pois("  conv3p Low-Oocyte pair MAT", dups_u_mat[dups_u_mat["in_conv_lo_ooc"]])
    age_benchmarks["outside_MAT_20_2"] = run_age_pois("OUTSIDE conv3p (20kb+-2kb) MAT", dups_u_mat[~dups_u_mat["in_20_2"]])
    age_benchmarks["outside_MAT_4bp"] = run_age_pois("  OUTSIDE conv3p 4-bp MAT", dups_u_mat[(~dups_u_mat["in_20_2"]) & (dups_u_mat["k"] == 4)])
    age_benchmarks["outside_MAT_3bp"] = run_age_pois("  OUTSIDE conv3p 3-bp MAT", dups_u_mat[(~dups_u_mat["in_20_2"]) & (dups_u_mat["k"] == 3)])
    # Paternal age negative/positive controls for 4-bp and 3-bp
    dups_u_pat = dups_u[dups_u["mut_orig"] == "father"].copy()
    for k_val in [4, 3]:
        sub_p = dups_u_pat[dups_u_pat["k"] == k_val]
        cnt_p = sub_p.groupby("pid").size().rename("cnt")
        mp = piv_all.merge(cnt_p, on="pid", how="left").fillna({"cnt": 0.0})
        Xp = np.column_stack([np.ones(len(mp)), mp["paab_P"] / 10.0, mp["is_3gen"]])
        rp = fit_poisson_glm(mp["cnt"].to_numpy(), Xp)
        b, se, pv = rp["b"][1], rp["se"][1], rp["p"][1]
        print(f"  Control: PAT {k_val}-bp dup818 (paternal age) (n={int(mp['cnt'].sum()):4d}) | patRR/10y={math.exp(b):.3f} (95% CI {math.exp(b-1.96*se):.3f}-{math.exp(b+1.96*se):.3f}, P={pv:.3g})")

    print("\n[3.3] Formal Z-Tests Comparing Stratified Slopes vs Maternal Benchmarks (SNV_mat & C>G_mat) & Between Strata:")
    for key in ["dup818_MAT_all", "dup818_MAT_4bp", "dup818_MAT_3bp", "dup818_MAT_AT", "dup818_MAT_GC", "conv3p_MAT_20_2", "conv3p_MAT_hiOoc", "outside_MAT_20_2"]:
        r = age_benchmarks.get(key)
        if not r:
            continue
        parts = []
        for ref in ["SNV_mat", "C>G_mat"]:
            rr_ref = age_benchmarks[ref]
            z = (r["b"] - rr_ref["b"]) / math.sqrt(r["se"] ** 2 + rr_ref["se"] ** 2)
            p = float(2.0 * stats.norm.sf(abs(z)))
            parts.append(f"vs {ref}: z={z:+.2f} (P={p:.3g})")
        print(f"  {key:20s}: " + " | ".join(parts))

    # Compare 4bp vs 3bp, AT vs GC, conv3p vs outside
    for k1, k2 in [("dup818_MAT_4bp", "dup818_MAT_3bp"), ("dup818_MAT_AT", "dup818_MAT_GC"), ("conv3p_MAT_20_2", "outside_MAT_20_2")]:
        r1, r2 = age_benchmarks.get(k1), age_benchmarks.get(k2)
        if r1 and r2:
            z = (r1["b"] - r2["b"]) / math.sqrt(r1["se"] ** 2 + r2["se"] ** 2)
            p = float(2.0 * stats.norm.sf(abs(z)))
            print(f"  Stratum diff {k1} vs {k2}: z={z:+.2f}, P={p:.3g}")

    # 3.4 Exact Analytical & Monte Carlo Poisson Statistical Power Calculations
    print("\n[3.4] Exact Poisson Statistical Power & Minimum Detectable Effect Size (MDES) on Palsson Cohort (n=5,400 probands):")
    # Compute exact effective variance of paab_M/10 controlling for is_3gen weighted by the 3-gen phasing multiplier!
    # In dup818_MAT_all, observe exact ratio of per-proband rate in 3-gen vs 2-gen:
    cnt_all = dups_u_mat.groupby("pid").size().rename("cnt")
    m_all = piv_all.merge(cnt_all, on="pid", how="left").fillna({"cnt": 0.0})
    r0 = fit_poisson_glm(m_all["cnt"].to_numpy(), np.column_stack([np.ones(len(m_all)), m_all["is_3gen"].to_numpy()]))
    w_i = np.exp(r0["b"][0] + r0["b"][1] * m_all["is_3gen"].to_numpy())
    w_norm = w_i / w_i.sum()  # exact probability weights across the 5,400 probands
    age10 = (m_all["paab_M"] / 10.0).to_numpy()
    is3 = m_all["is_3gen"].to_numpy()
    # Weighted residual variance of age10 given is_3gen (exact Fisher information per event!)
    # Info_per_event = sum_i w_norm_i * (age10_i - E_w[age10 | is3_i])^2
    var_eff = 0.0
    for g_val in [0, 1]:
        mask = is3 == g_val
        wg = w_norm[mask]
        ag = age10[mask]
        mu_g = np.sum(wg * ag) / np.sum(wg)
        var_eff += float(np.sum(wg * (ag - mu_g) ** 2))
    print(f"  Exact weighted effective Var(paab_M/10 | is_3gen) = {var_eff:.4f} (SD_eff = {math.sqrt(var_eff)*10:.2f} yr; 3-gen rate mult = {math.exp(r0['b'][1]):.2f}x)")

    # Analytical power & 80% MDES + Monte Carlo verification for key event counts N
    rng_pw = np.random.default_rng(2026)
    test_RRs = [1.33, 1.50, 1.83, 2.00, 2.50]
    ns_to_eval = [
        (148, "All 148 dup818_MAT (if 100% had ages)"),
        (89, "Observed ALL dup818_MAT with ages (n=89)"),
        (58, "Observed 4-bp dup818_MAT with ages (n=58)"),
        (41, "Anthropic 41 hotspot MAT (if 100% had ages)"),
        (31, "Observed 3-bp dup818_MAT with ages (n=31)"),
        (25, "Anthropic 41 hotspot MAT in proband.info (~60%=25)"),
        (16, "Observed conv3p (20kb+-5kb) MAT with ages (n=16)"),
        (14, "Observed conv3p (20kb+-2kb) MAT with ages (n=14)"),
        (11, "Observed conv3p High-Oocyte MAT with ages (n=11)"),
    ]
    z_crit = 1.959963984540054
    z_80 = 0.8416212335729143
    for N_ev, desc in ns_to_eval:
        se_null = 1.0 / math.sqrt(N_ev * var_eff)
        mdes_80 = math.exp((z_crit + z_80) * se_null)
        pw_strs = []
        for rr_true in test_RRs:
            b_true = math.log(rr_true)
            # Two-sided Wald power
            pw = float(stats.norm.sf(z_crit - b_true / se_null) + stats.norm.cdf(-z_crit - b_true / se_null))
            pw_strs.append(f"RR={rr_true:.2f}:{100*pw:4.1f}%")
        print(f"  N={N_ev:3d} ({desc:52s}) | SE(b)={se_null:.3f} | 80% MDES={mdes_80:.2f}x | Power: " + ", ".join(pw_strs))
    print("\n  Sample size N required for 80% power (two-sided alpha=0.05):")
    for rr_req in [1.33, 1.50, 1.83, 2.00]:
        n_req = math.ceil(((z_crit + z_80) / math.log(rr_req)) ** 2 / var_eff)
        print(f"    True RR/10y = {rr_req:.2f} -> N = {n_req:3d} aged maternal events (~{math.ceil(n_req/0.601):3d} total at 60.1% age coverage)")

    # Monte Carlo confirmation for N=89, N=25, N=16 at RR=1.33 and RR=1.83
    print("\n  Monte Carlo Poisson Power Verification (1,000 replicates using exact 5,400-proband covariates):")
    X_mc = np.column_stack([np.ones(len(m_all)), age10, is3])
    for N_ev in [89, 25, 16]:
        for rr_true in [1.33, 1.83]:
            b_true = math.log(rr_true)
            eta0 = b_true * (age10 - np.sum(w_norm * age10)) + r0["b"][1] * is3
            lam = np.exp(eta0)
            lam = lam * (N_ev / lam.sum())
            sig = 0
            n_sim = 1000
            for _ in range(n_sim):
                ys = rng_pw.poisson(lam)
                if ys.sum() < 3:
                    continue
                rf = fit_poisson_glm(ys, X_mc)
                if rf["p"][1] < 0.05 and rf["b"][1] > 0:
                    sig += 1
            print(f"    MC Power (N={N_ev:2d}, true RR={rr_true:.2f}): {100*sig/n_sim:5.1f}% (1,000 sims)")


if __name__ == "__main__":
    main()

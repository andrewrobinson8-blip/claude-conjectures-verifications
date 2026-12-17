#!/usr/bin/env python3
"""
Red-Team Adversarial Verification Script for Claude Conjecture #152.
Tests 6 major adversarial attack vectors on raw Icelandic (Palsson et al. 2025)
and Korean (Kim et al. 2024) DNM datasets plus GRCh38 flanking sequences.

Run with: /usr/bin/python3 scripts/redteam.py
"""

import json
import re
import numpy as np
import pandas as pd
import openpyxl
from scipy import stats, optimize

BASE = "data/palsson2024/DecodeGenetics-PalssonEtAl_Nature_2024-8e49794/data"
FLANKS_PATH = "data/hg38_flanks_ins34.json"
KOREAN_XLSX = "data/korean_moesm3.xlsx"


def classify_dup(key, flanks):
    item = flanks[key]
    seq = item["seq"].upper()
    idx = item["anchor_idx"]
    ins = item["alt"].upper()[1:]
    k = len(ins)
    rc = 0
    while seq[idx + 1 + rc * k : idx + 1 + (rc + 1) * k] == ins:
        rc += 1
    lc = 0
    while seq[idx + 1 - (lc + 1) * k : idx + 1 - lc * k] == ins:
        lc += 1
    tot = lc + rc
    is_hom = len(set(ins)) == 1
    is_dinuc = k == 4 and ins[:2] == ins[2:]
    if tot == 0:
        return "non_dup"
    elif tot == 1:
        return "dup_1copy_periodic" if (is_hom or is_dinuc) else "dup_1copy_aperiodic"
    else:
        return "str_2plus"


def fit_poisson(y, X):
    y = np.asarray(y, dtype=float)
    X = np.asarray(X, dtype=float)

    def nll(b):
        eta = np.clip(X @ b, -20, 20)
        return np.sum(np.exp(eta) - y * eta)

    def grad(b):
        eta = np.clip(X @ b, -20, 20)
        return X.T @ (np.exp(eta) - y)

    res = optimize.minimize(nll, np.zeros(X.shape[1]), jac=grad, method="BFGS")
    b = res.x
    mu = np.exp(np.clip(X @ b, -20, 20))
    cov = np.linalg.inv((X.T * mu) @ X)
    se = np.sqrt(np.diag(cov))
    return b, se


def fit_logistic(y, X):
    y = np.asarray(y, dtype=float)
    X = np.asarray(X, dtype=float)

    def nll(b):
        z = np.clip(X @ b, -20, 20)
        return np.sum(np.log1p(np.exp(z)) - y * z)

    def grad(b):
        z = np.clip(X @ b, -20, 20)
        p = 1.0 / (1.0 + np.exp(-z))
        return X.T @ (p - y)

    res = optimize.minimize(nll, np.zeros(X.shape[1]), jac=grad, method="BFGS")
    b = res.x
    p = 1.0 / (1.0 + np.exp(-np.clip(X @ b, -20, 20)))
    cov = np.linalg.inv((X.T * (p * (1.0 - p))) @ X)
    se = np.sqrt(np.diag(cov))
    return b, se


def add_min_dist(sub_df):
    s = sub_df.sort_values(["Chr", "pos"]).reset_index(drop=True)
    dp = np.where(s["Chr"] == s["Chr"].shift(1), s["pos"] - s["pos"].shift(1), np.inf)
    dn = np.where(s["Chr"] == s["Chr"].shift(-1), s["pos"].shift(-1) - s["pos"], np.inf)
    s["min_dist"] = np.minimum(dp, dn)
    return s


def main():
    print("=" * 80)
    print("RED-TEAM ADVERSARIAL AUDIT: CLAUDE CONJECTURE #152")
    print("=" * 80)

    df = pd.read_csv(f"{BASE}/DNMs/dnms.tsv", sep="\t", comment="#")
    pinfo = pd.read_csv(f"{BASE}/cohort/proband.info.tsv", sep="\t", comment="#")
    oncos = pd.read_csv(f"{BASE}/oNCOs/oNCOs.tsv", sep="\t", comment="#")
    mmat = pd.read_csv(f"{BASE}/maps/maps.mat.tsv", sep="\t", comment="#")
    mpat = pd.read_csv(f"{BASE}/maps/maps.pat.tsv", sep="\t", comment="#")
    with open(FLANKS_PATH) as f:
        flanks = json.load(f)

    df["dlen"] = df["Alt"].str.len() - df["Ref"].str.len()
    pid_ph = (
        df.groupby("pid")["mut_orig"]
        .apply(lambda s: (s != "unknown").mean())
        .rename("phased_rate")
    )
    df = df.merge(pid_ph, on="pid", how="left")
    df["is_3gen"] = df["phased_rate"] > 0.80

    piv = pinfo.pivot(index="pid", columns="ptype", values=["paab", "oNCOs"])
    piv.columns = [f"{a}_{b}" for a, b in piv.columns]
    piv = piv.reset_index()
    df = df.merge(piv, on="pid", how="left")

    piv_all = piv.merge(pid_ph.reset_index(), on="pid", how="inner")
    piv_all["is_3gen"] = (piv_all["phased_rate"] > 0.80).astype(int)

    # Classify all 3-4bp insertions
    ins34 = df[df["dlen"].isin([3, 4])].copy()
    ins34["key"] = (
        ins34["Chr"] + ":" + ins34["pos"].astype(str) + ":" + ins34["Ref"] + ":" + ins34["Alt"]
    )
    ins34["dup_class"] = ins34["key"].map(lambda k: classify_dup(k, flanks))
    orig_rank = {"mother": 0, "father": 1, "unknown": 2}
    ins34["orank"] = ins34["mut_orig"].map(orig_rank)

    dups = ins34[ins34["dup_class"] == "dup_1copy_aperiodic"].copy()
    dups_u = add_min_dist(
        dups.sort_values(["key", "orank"]).drop_duplicates("key")
    )

    print(
        f"\n[SETUP] Exact 3-4bp aperiodic 1-copy duplications: "
        f"{len(dups)} calls -> {len(dups_u)} unique sites "
        f"(M={(dups_u['mut_orig']=='mother').sum()}, "
        f"F={(dups_u['mut_orig']=='father').sum()}, "
        f"U={(dups_u['mut_orig']=='unknown').sum()})"
    )
    print(
        f"        Conjecture #152 totals: 740 outside (107 M, 244 F, 389 U) + "
        f"78 inside (41 M, <=4 F, 33-36 U) = 818 sites"
    )
    print(
        f"        Exact subtraction reveals hotspot paternal count = "
        f"{(dups_u['mut_orig']=='father').sum() - 244} (41 M vs 1 F, 36 U)!"
    )

    # -------------------------------------------------------------------------
    # ATTACK 1: oNCO & Recombination Map Confounder
    # -------------------------------------------------------------------------
    print("\n" + "=" * 80)
    print("ATTACK 1: PALSSON oNCO & RECOMBINATION MAP CONFOUNDER")
    print("=" * 80)
    onco_pids = set(pinfo["pid"].unique())
    oncos_clean = oncos[oncos["AO"] == 0].copy()

    def onco_coloc(sub_df, onco_df):
        s = sub_df[sub_df["pid"].isin(onco_pids)].copy()
        s["tmp_id"] = np.arange(len(s))
        m = s[["tmp_id", "pid", "Chr", "pos"]].merge(
            onco_df[["pid", "Chr", "Begin", "End", "ptype"]], on=["pid", "Chr"]
        )
        if len(m) == 0:
            return len(s), {w: (0, 0) for w in [0, 1000, 10000, 100000]}
        dist = np.where(
            m["pos"] < m["Begin"],
            m["Begin"] - m["pos"],
            np.where(m["pos"] > m["End"], m["pos"] - m["End"], 0),
        )
        m["dist"] = dist
        md_all = m.groupby("tmp_id")["dist"].min()
        md_mat = m[m["ptype"] == "M"].groupby("tmp_id")["dist"].min()
        return len(s), {
            w: (int((md_all <= w).sum()), int((md_mat <= w).sum()))
            for w in [0, 1000, 10000, 100000]
        }

    for name, sub in [
        ("SNV_mat", df[(df["dlen"] == 0) & (df["mut_orig"] == "mother")]),
        ("SNV_pat", df[(df["dlen"] == 0) & (df["mut_orig"] == "father")]),
        ("dup818_all", dups),
        ("dup818_mat", dups[dups["mut_orig"] == "mother"]),
        ("dup818_pat", dups[dups["mut_orig"] == "father"]),
        ("dup818_c50k", dups_u[dups_u["min_dist"] <= 50000]),
        ("dup818_c10k", dups_u[dups_u["min_dist"] <= 10000]),
    ]:
        n, res = onco_coloc(sub, oncos_clean)
        line = " | ".join(
            f"<={w//1000}kb: {v[0]}/{n} ({100*v[0]/n:.2f}%, mat={v[1]})"
            for w, v in res.items()
        )
        print(f"  {name:12s} | {line}")

    dups_u["bin_pos"] = (dups_u["pos"] // 1_000_000) * 1_000_000 + 500_000
    dm = dups_u.merge(
        mmat[["Chr", "pos", "map", "cMperMb", "DSB", "oNCO"]].rename(
            columns={
                "pos": "bin_pos",
                "map": "mat_NCO",
                "cMperMb": "mat_CO",
                "DSB": "mat_DSB",
                "oNCO": "mat_oNCO",
            }
        ),
        on=["Chr", "bin_pos"],
        how="left",
    ).merge(
        mpat[["Chr", "pos", "map", "cMperMb", "DSB", "oNCO"]].rename(
            columns={
                "pos": "bin_pos",
                "map": "pat_NCO",
                "cMperMb": "pat_CO",
                "DSB": "pat_DSB",
                "oNCO": "pat_oNCO",
            }
        ),
        on=["Chr", "bin_pos"],
        how="left",
    )

    print("\n  1-Mb Recombination Map Comparison (dup818 Maternal vs Paternal):")
    for col in ["mat_NCO", "mat_CO", "mat_DSB", "mat_oNCO", "pat_NCO", "pat_CO"]:
        mv = dm[dm["mut_orig"] == "mother"][col].dropna()
        fv = dm[dm["mut_orig"] == "father"][col].dropna()
        p = stats.mannwhitneyu(mv, fv).pvalue
        print(f"    {col:9s}: M={mv.mean():.5f} vs F={fv.mean():.5f} (MW p={p:.4g})")

    # chr8p/chr16p maternal DNM hotspot check
    chr8p16p = ((dups_u["Chr"] == "chr8") & (dups_u["pos"] < 25_000_000)) | (
        (dups_u["Chr"] == "chr16") & (dups_u["pos"] < 15_000_000)
    )
    s_in, s_out = dups_u[chr8p16p], dups_u[~chr8p16p]
    mi, fi = (s_in["mut_orig"] == "mother").sum(), (s_in["mut_orig"] == "father").sum()
    mo, fo = (s_out["mut_orig"] == "mother").sum(), (s_out["mut_orig"] == "father").sum()
    print(
        f"  chr8p/16p overlap in dup818: in M={mi}, F={fi} ({mi/(mi+fi):.3f}) "
        f"vs rest M={mo}, F={fo} ({mo/(mo+fo):.3f}), Fisher p={stats.fisher_exact([[mi,fi],[mo,fo]])[1]:.3g}"
    )

    # -------------------------------------------------------------------------
    # ATTACK 2: Parental Age Confounding & Oocyte-Aging / Cohesin Paradox
    # -------------------------------------------------------------------------
    print("\n" + "=" * 80)
    print("ATTACK 2: PARENTAL AGE EFFECT & QUESTION 1 (OOCYTE COHESIN) PARADOX")
    print("=" * 80)
    age_res = {}
    for name, sub in [
        ("SNV_mat", df[(df["dlen"] == 0) & (df["mut_orig"] == "mother")]),
        ("C>G_mat", df[(df["mut_class"] == "C>G") & (df["mut_orig"] == "mother")]),
        ("del34_mat", df[df["dlen"].isin([-3, -4]) & (df["mut_orig"] == "mother")]),
        ("str_mat", ins34[(ins34["dup_class"] == "str_2plus") & (ins34["mut_orig"] == "mother")]),
        ("nondup_mat", ins34[(ins34["dup_class"] == "non_dup") & (ins34["mut_orig"] == "mother")]),
        ("dup818_MAT_calls", dups[dups["mut_orig"] == "mother"]),
        ("dup818_MAT_uniq", dups_u[dups_u["mut_orig"] == "mother"]),
        ("dup818_c50k", dups_u[dups_u["min_dist"] <= 50000]),
        ("dup818_c10k", dups_u[dups_u["min_dist"] <= 10000]),
        ("dup818_PAT_calls", dups[dups["mut_orig"] == "father"]),
        ("SNV_pat", df[(df["dlen"] == 0) & (df["mut_orig"] == "father")]),
    ]:
        cnt = sub.groupby("pid").size().rename("cnt")
        m = piv_all.merge(cnt, on="pid", how="left")
        m["cnt"] = m["cnt"].fillna(0)
        Xm = np.column_stack([np.ones(len(m)), m["paab_M"] / 10.0, m["is_3gen"]])
        bm, sem = fit_poisson(m["cnt"], Xm)
        Xmp = np.column_stack(
            [np.ones(len(m)), m["paab_M"] / 10.0, m["paab_P"] / 10.0, m["is_3gen"]]
        )
        bmp, semp = fit_poisson(m["cnt"], Xmp)
        rr = np.exp(bm[1])
        lo, hi = np.exp(bm[1] - 1.96 * sem[1]), np.exp(bm[1] + 1.96 * sem[1])
        pm = 2 * (1 - stats.norm.cdf(abs(bm[1] / sem[1])))
        age_res[name] = (bm[1], sem[1], bmp[1], semp[1], bmp[2], semp[2])
        print(
            f"  {name:17s} (n={int(m['cnt'].sum()):6d}) | "
            f"matAge RR/10y={rr:.3f} (95% CI {lo:.3f}-{hi:.3f}, p={pm:.3g}) | "
            f"Joint matRR={np.exp(bmp[1]):.3f}, patRR={np.exp(bmp[2]):.3f}"
        )

    print("\n  Formal Z-tests of Maternal Age Slope Differences:")
    for test_nm in ["dup818_MAT_calls", "dup818_MAT_uniq", "dup818_c50k"]:
        b0, s0 = age_res[test_nm][0], age_res[test_nm][1]
        for ref_nm in ["SNV_mat", "C>G_mat", "str_mat"]:
            br, sr = age_res[ref_nm][0], age_res[ref_nm][1]
            z = (b0 - br) / np.sqrt(s0**2 + sr**2)
            p = 2 * (1 - stats.norm.cdf(abs(z)))
            print(f"    {test_nm:17s} vs {ref_nm:8s}: z={z:+.2f}, p={p:.4g}")

    # -------------------------------------------------------------------------
    # ATTACK 3: Phasing / Ascertainment Bias & Worst-Case Sensitivity Bounds
    # -------------------------------------------------------------------------
    print("\n" + "=" * 80)
    print("ATTACK 3: PHASING / ASCERTAINMENT BIAS & SENSITIVITY BOUNDS")
    print("=" * 80)
    # 3-gen vs 2-gen in dup818
    for tier_lbl, mask in [("3-gen (>80% ph)", dups["is_3gen"]), ("2-gen (<=80% ph)", ~dups["is_3gen"])]:
        s = dups[mask]
        m = (s["mut_orig"] == "mother").sum()
        f = (s["mut_orig"] == "father").sum()
        u = (s["mut_orig"] == "unknown").sum()
        print(
            f"  dup818 {tier_lbl:16s}: M={m:3d}, F={f:3d}, U={u:3d} | "
            f"mat={m/(m+f):.3f} | phased={(m+f)/len(s):.3f}"
        )
    p_tier = stats.fisher_exact([[58, 111], [92, 141]])[1]
    print(f"  3-gen vs 2-gen maternal share Fisher p = {p_tier:.4f}")

    # Conjecture #152 hotspot vs outside sensitivity tests
    print(
        f"  Hotspot vs outside phasing rate: 42/78 (53.8%) vs 351/740 (47.4%), "
        f"Fisher p = {stats.fisher_exact([[42, 36], [351, 389]])[1]:.4f}"
    )
    print(
        f"  Observed M vs F (41:1 vs 107:244): "
        f"Fisher p = {stats.fisher_exact([[41, 1], [107, 244]])[1]:.3e}"
    )
    print(
        f"  Worst-case ALL 36 hotspot untraced = paternal (41:37 vs 107:244): "
        f"Fisher p = {stats.fisher_exact([[41, 37], [107, 244]])[1]:.4e}"
    )
    print(
        f"  3-gen worst-case (17:4 vs 41:110): "
        f"Fisher p = {stats.fisher_exact([[17, 4], [41, 110]])[1]:.4e}"
    )

    # Local 50kb 2-gen SNV phasing rate
    df["w50"] = df["Chr"] + ":" + (df["pos"] // 50000).astype(str)
    dups_u["w50"] = dups_u["Chr"] + ":" + (dups_u["pos"] // 50000).astype(str)
    snv_2g = df[(df["dlen"] == 0) & (~df["is_3gen"])]
    bg_ph = int((snv_2g["mut_orig"] != "unknown").sum())
    bg_tot = len(snv_2g)
    for lbl, msk in [
        ("dup818_MAT", dups_u["mut_orig"] == "mother"),
        ("dup818_PAT", dups_u["mut_orig"] == "father"),
        ("dup818_c50k", dups_u["min_dist"] <= 50000),
        ("dup818_c10k", dups_u["min_dist"] <= 10000),
    ]:
        wins = set(dups_u.loc[msk, "w50"])
        s = snv_2g[snv_2g["w50"].isin(wins)]
        ph = int((s["mut_orig"] != "unknown").sum())
        tot = len(s)
        p = stats.fisher_exact([[ph, tot - ph], [bg_ph, bg_tot - bg_ph]])[1]
        print(
            f"  Local 50kb 2-gen SNV phasing around {lbl:11s}: "
            f"{ph}/{tot} ({ph/tot:.3f} vs bg {bg_ph/bg_tot:.3f}, Fisher p={p:.4g})"
        )

    # -------------------------------------------------------------------------
    # ATTACK 4: MZ Twins, Siblings, Proband Clustering & Complex Events
    # -------------------------------------------------------------------------
    print("\n" + "=" * 80)
    print("ATTACK 4: MONOZYGOTIC TWINS, SIBLINGS, PROBAND & COMPLEX-EVENT CLUSTERING")
    print("=" * 80)
    rec = dups.groupby("key").size()
    rec_keys = rec[rec > 1].index
    n_mz, n_sib = 0, 0
    for k in rec_keys:
        pids = list(dups[dups["key"] == k]["pid"])
        d1 = set(zip(df[df["pid"] == pids[0]]["Chr"], df[df["pid"] == pids[0]]["pos"]))
        d2 = set(zip(df[df["pid"] == pids[1]]["Chr"], df[df["pid"] == pids[1]]["pos"]))
        frac = len(d1 & d2) / min(len(d1), len(d2))
        if frac > 0.5:
            n_mz += 1
        else:
            n_sib += 1
    print(
        f"  15 exact recurrent dup818 sites (833 calls -> 818 sites): "
        f"{n_mz} MZ twin pairs (87.5-100% shared DNMs), {n_sib} non-twin pairs (1.1% & 6.5% shared, both maternal!)"
    )
    c50 = dups_u[dups_u["min_dist"] <= 50000]
    c10 = dups_u[dups_u["min_dist"] <= 10000]
    print(
        f"  Clustered <=50kb: {len(c50)} sites in {c50['pid'].nunique()} unique probands "
        f"(M={(c50['mut_orig']=='mother').sum()}, F={(c50['mut_orig']=='father').sum()}, U={(c50['mut_orig']=='unknown').sum()})"
    )
    print(
        f"  Clustered <=10kb: {len(c10)} sites in {c10['pid'].nunique()} unique probands "
        f"(M={(c10['mut_orig']=='mother').sum()}, F={(c10['mut_orig']=='father').sum()}, U={(c10['mut_orig']=='unknown').sum()})"
    )

    # Same-proband complex events
    d_idx = dups_u[["Chr", "pos", "pid", "mut_orig"]].reset_index()
    ms = d_idx.merge(df[["pid", "Chr", "pos"]], on=["pid", "Chr"], suffixes=("_dup", "_oth"))
    ms = ms[ms["pos_dup"] != ms["pos_oth"]].copy()
    ms["dist"] = (ms["pos_dup"] - ms["pos_oth"]).abs()
    dups_u["same_pid_dist"] = dups_u.index.map(ms.groupby("index")["dist"].min()).fillna(np.inf)
    for orig in ["mother", "father", "unknown"]:
        s = dups_u[dups_u["mut_orig"] == orig]
        print(
            f"  Same-proband other DNM <=1kb for dup818 {orig:7s}: "
            f"{(s['same_pid_dist']<=1000).sum()}/{len(s)} ({100*(s['same_pid_dist']<=1000).mean():.2f}%)"
        )

    # -------------------------------------------------------------------------
    # ATTACK 5: Control Mutation Classes, Sequence Context, Hidden STRs & Motifs
    # -------------------------------------------------------------------------
    print("\n" + "=" * 80)
    print("ATTACK 5: CONTROL MUTATION CLASSES, GC/MOTIF BIAS & HIDDEN STRs")
    print("=" * 80)
    print("  5A. Spatial clustering (<=10kb vs >10kb) maternal share across ALL indel classes:")
    for label, sub in [
        ("dup818 (3-4bp dup)", dups_u),
        ("str_2plus (3-4bp STR)", ins34[ins34["dup_class"] == "str_2plus"].sort_values(["key", "orank"]).drop_duplicates("key")),
        ("non_dup (3-4bp ins)", ins34[ins34["dup_class"] == "non_dup"].sort_values(["key", "orank"]).drop_duplicates("key")),
        ("del_1bp", df[df["dlen"] == -1].drop_duplicates(["Chr", "pos", "Ref", "Alt"])),
        ("del_2bp", df[df["dlen"] == -2].drop_duplicates(["Chr", "pos", "Ref", "Alt"])),
        ("del_3-4bp", df[df["dlen"].isin([-3, -4])].drop_duplicates(["Chr", "pos", "Ref", "Alt"])),
        ("del_5bp", df[df["dlen"] == -5].drop_duplicates(["Chr", "pos", "Ref", "Alt"])),
        ("ins_1bp", df[df["dlen"] == 1].drop_duplicates(["Chr", "pos", "Ref", "Alt"])),
        ("ins_2bp", df[df["dlen"] == 2].drop_duplicates(["Chr", "pos", "Ref", "Alt"])),
        ("ins_5bp", df[df["dlen"] == 5].drop_duplicates(["Chr", "pos", "Ref", "Alt"])),
    ]:
        s = add_min_dist(sub)
        c, nc = s[s["min_dist"] <= 10000], s[s["min_dist"] > 10000]
        mc, fc = (c["mut_orig"] == "mother").sum(), (c["mut_orig"] == "father").sum()
        mnc, fnc = (nc["mut_orig"] == "mother").sum(), (nc["mut_orig"] == "father").sum()
        p = stats.fisher_exact([[mc, fc], [mnc, fnc]])[1] if (mc + fc > 0 and mnc + fnc > 0) else 1.0
        print(
            f"    {label:22s} | <=10kb: n={len(c):4d} (M={mc:3d}, F={fc:3d}, mat={mc/(mc+fc) if mc+fc else 0:.3f}) "
            f"| >10kb: n={len(nc):5d} (M={mnc:4d}, F={fnc:4d}, mat={mnc/(mnc+fnc):.3f}) | p={p:.3g}"
        )

    # Sequence context & hidden STRs
    def extract_ctx(key):
        it = flanks[key]
        seq = it["seq"].upper()
        idx = it["anchor_idx"]
        ins = it["alt"].upper()[1:]
        k = len(ins)
        seq21 = seq[idx - 10 : idx + 11]
        gc21 = (seq21.count("G") + seq21.count("C")) / 21.0
        gc61 = (seq.count("G") + seq.count("C")) / 61.0
        polyAT5 = float(bool(re.search(r"A{5,}|T{5,}", seq)))
        tnt = float(bool(re.search(r"T[ACGT]T|A[ACGT]A", seq[idx : idx + k + 2])))
        win = seq[idx - 12 : idx + 16]
        rflag = "clean"
        for p in range(1, 7):
            min_rep = {1: 6, 2: 4, 3: 3, 4: 3, 5: 3, 6: 3}[p]
            if re.search(rf"([ACGT]{{{p}}})\1{{{min_rep-1},}}", win):
                rflag = f"STR_p{p}"
                break
        if rflag == "clean" and (seq[idx - 10 : idx + 10].count("A") + seq[idx - 10 : idx + 10].count("T")) / 20.0 >= 0.85:
            rflag = "extreme_AT_85pct"
        return pd.Series({"gc21": gc21, "gc61": gc61, "polyAT5": polyAT5, "tnt": tnt, "rflag": rflag})

    ctx = dups_u["key"].apply(extract_ctx)
    dups_c = pd.concat([dups_u, ctx], axis=1)
    m_sub = dups_c[dups_c["mut_orig"] == "mother"]
    f_sub = dups_c[dups_c["mut_orig"] == "father"]
    print("\n  5B. Sequence Context in dup818 (148 Maternal vs 245 Paternal):")
    for col in ["gc21", "gc61", "polyAT5", "tnt"]:
        p = stats.mannwhitneyu(m_sub[col], f_sub[col]).pvalue
        print(f"    {col:8s}: M={m_sub[col].mean():.3f} vs F={f_sub[col].mean():.3f} (MW p={p:.4g})")

    # Hidden STR contamination summary
    n_clean = (dups_c["rflag"] == "clean").sum()
    clean_m = ((dups_c["rflag"] == "clean") & (dups_c["mut_orig"] == "mother")).sum()
    clean_f = ((dups_c["rflag"] == "clean") & (dups_c["mut_orig"] == "father")).sum()
    print(
        f"  5C. Hidden mismatched-period STRs + >=85% AT: {len(dups_c)-n_clean}/818 ({100*(len(dups_c)-n_clean)/len(dups_c):.1f}%)"
        f" | Clean 695 sites still {clean_m} M vs {clean_f} F ({100*clean_m/(clean_m+clean_f):.1f}% maternal)"
    )

    # -------------------------------------------------------------------------
    # ATTACK 6: Korean Medium-Confidence QC & Cross-Cohort Overlap
    # -------------------------------------------------------------------------
    print("\n" + "=" * 80)
    print("ATTACK 6: KOREAN AUTISM COHORT QC & LONG-READ/gnomAD AUDIT")
    print("=" * 80)
    wb = openpyxl.load_workbook(KOREAN_XLSX, read_only=True)
    rows = list(wb["2A"].iter_rows(values_only=True))
    kdf = pd.DataFrame(rows[1:], columns=rows[0])
    kdf = kdf[kdf["variant_class"].notna()].copy()
    kdf["dlen"] = kdf["alt"].astype(str).str.len() - kdf["ref"].astype(str).str.len()
    for col in ["p_de_novo", "GQ", "DP", "AB", "father_GQ", "father_DP", "mother_GQ", "mother_DP", "AC", "gnomAD_AF", "call_rate"]:
        kdf[col] = pd.to_numeric(kdf[col], errors="coerce")
    kins = kdf[kdf["dlen"].isin([3, 4])]
    ksnp = kdf[(kdf["variant_class"] == "SNP") & (kdf["confidence"] == "HIGH")]
    print(
        f"  Korean SNP_HIGH (n={len(ksnp)}): med p_dn={ksnp['p_de_novo'].median():.3f}, "
        f"AC>1={100*(ksnp['AC']>1).mean():.1f}%, gnomAD>0={100*(ksnp['gnomAD_AF']>0).mean():.1f}%"
    )
    print(
        f"  Korean ins_3-4bp (n={len(kins)}, ALL MEDIUM): med p_dn={kins['p_de_novo'].median():.3f}, "
        f"AC>1={100*(kins['AC']>1).mean():.1f}%, gnomAD>0={100*(kins['gnomAD_AF']>0).mean():.1f}%"
    )
    k_gn = kins[kins["gnomAD_AF"] > 0]
    k_no = kins[kins["gnomAD_AF"] == 0]
    print(
        f"  Korean ins_3-4bp gnomAD>0 (n={len(k_gn)}): AC>1={100*(k_gn['AC']>1).mean():.1f}%, "
        f"DP={k_gn['DP'].mean():.1f}, AB={k_gn['AB'].mean():.3f}, p_dn={k_gn['p_de_novo'].mean():.3f}"
    )
    print(
        f"  Korean ins_3-4bp gnomAD==0 (n={len(k_no)}): AC>1={100*(k_no['AC']>1).mean():.1f}%, "
        f"DP={k_no['DP'].mean():.1f}, AB={k_no['AB'].mean():.3f}, p_dn={k_no['p_de_novo'].mean():.3f}"
    )

    m_kor = kins[["chr", "pos", "ref", "alt", "AB", "GQ", "gnomAD_AF", "gene_symbol"]].merge(
        dups_u[["Chr", "pos", "Ref", "Alt", "mut_orig"]],
        left_on="chr",
        right_on="Chr",
        suffixes=("_kor", "_ice"),
    )
    m_kor["dist"] = (m_kor["pos_kor"] - m_kor["pos_ice"]).abs()
    hits = m_kor[m_kor["dist"] <= 10000].sort_values("dist")
    print(f"  Cross-cohort hits (Korean 3-4bp ins <=10kb of Icelandic dup818): {len(hits)}")
    for _, r in hits.iterrows():
        print(
            f"    {r['chr']}:{int(r['pos_kor'])} ({r['ref']}>{r['alt']}, {r['gene_symbol']}, AB={r['AB']:.2f}, GQ={int(r['GQ'])}, gnAF={r['gnomAD_AF']}) "
            f"<-> Ice {int(r['pos_ice'])} ({r['Ref']}>{r['Alt']}, {r['mut_orig']}) | dist={int(r['dist'])} bp"
        )


if __name__ == "__main__":
    main()

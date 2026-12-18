#!/usr/bin/env python3
"""
Exact Mass-Spectrometry Stoichiometry/Isobar Audit, Live ENA/PRIDE Cohort Verification,
and Statistical Re-computation of Conjecture #20 Claims.
"""

import csv
import json
from collections import Counter
from pathlib import Path
import requests
from scipy.stats import fisher_exact, binomtest

DATA_DIR = Path("/Users/andrewrobinson/research/claude-conjectures-verifications/data/c20")

# Exact monoisotopic masses
AA = {
    'G': 57.02146372, 'A': 71.03711379, 'S': 87.03202841, 'P': 97.05276385,
    'V': 99.06841391, 'T': 101.04767847, 'C': 103.00918450, 'C_CAM': 160.03064867,
    'I/L': 113.08406398, 'N': 114.04292745, 'D': 115.02694303,
    'Q': 128.05857751, 'K': 128.09496302, 'E': 129.04259309, 'M': 131.04048465,
    'H': 137.05891186, 'F': 147.06841391, 'R': 156.10111103, 'Y': 163.06332853,
    'W': 186.07931295,
}
PTMS = {
    'Methyl': 14.01565006, 'Dimethyl': 28.03130013, 'Oxidation': 15.99491462,
    'Formyl': 27.99491462, 'Acetyl': 42.01056468, 'Carbamyl': 43.00581366,
    'Carbamidomethyl': 57.02146372, 'Deamidation': 0.98401558, 'Dehydration': -18.01056468,
    'Ammonia_loss': -17.02654910, 'Phospho': 79.96633089, 'Propionyl': 56.02621475,
}


def ms_isobar_audit():
    q_mass = AA['Q']
    cands = []
    # Single AAs
    for a, m in AA.items():
        if abs(m - q_mass) <= 1.2:
            cands.append((a, m, m - q_mass, "single_AA"))
    # Dipeptides
    aa_keys = [k for k in AA if k != 'C_CAM']
    for i, a1 in enumerate(aa_keys):
        for a2 in aa_keys[i:]:
            m = AA[a1] + AA[a2]
            if abs(m - q_mass) <= 0.25:
                cands.append((f"{a1}+{a2}", m, m - q_mass, "dipeptide"))
    # Single AA + PTM
    for a, m0 in AA.items():
        for p, pm in PTMS.items():
            m = m0 + pm
            if abs(m - q_mass) <= 0.15:
                cands.append((f"{a}+{p}", m, m - q_mass, "AA+PTM"))

    cands.sort(key=lambda x: abs(x[2]))
    print("=== MS ISOBARS & NEAR-ISOBARS OF GLN (128.058578 Da) ===")
    for name, m, dm, kind in cands:
        print(f"  {name:24s} ({kind:10s}): {m:10.6f} Da  (Δm = {dm:+.6f} Da)")

    # Q vs K precursor ppm across peptide masses
    dm_qk = AA['K'] - AA['Q']
    print(f"\nQ vs K Δm = {dm_qk:.6f} Da:")
    for pep_m in (800, 1000, 1200, 1500, 2000):
        print(f"  1x stop at M={pep_m} Da: {dm_qk/pep_m*1e6:.2f} ppm | 2x stops: {2*dm_qk/pep_m*1e6:.2f} ppm")
    return {"q_mass": q_mass, "k_mass": AA['K'], "dm_qk": dm_qk, "isobars": cands}


def audit_sdrf_and_cohorts():
    # 1. PXD008622 SDRF
    sdrf_rows = []
    with open(DATA_DIR / "PXD008622_sdrf.tsv") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            sdrf_rows.append({
                "sample": row.get("source name"),
                "assay": row.get("assay name"),
                "file": row.get("comment[data file]"),
                "treatment": row.get("factor value[treatment]") or row.get("characteristics[treatment]"),
                "instrument": row.get("comment[instrument]"),
                "part": row.get("characteristics[organism part]"),
            })
    print(f"\n=== PXD008622 SDRF ({len(sdrf_rows)} assays) ===")
    print("  Treatments:", dict(Counter(r["treatment"] for r in sdrf_rows)))

    # 2. PXD064337 woodlouse / sea slater file audit
    pxd64 = json.load(open(DATA_DIR / "pride_PXD064337_files.json"))
    raws64 = [fi["fileName"] for fi in pxd64 if fi["fileCategory"]["value"] == "RAW"]
    searches64 = [fi["fileName"] for fi in pxd64 if fi["fileCategory"]["value"] == "SEARCH"]
    print(f"\n=== PXD064337 (Woodlouse / Terrestrialisation) ===")
    print(f"  RAW files ({len(raws64)}): sample={raws64[:6]}")
    print(f"  SEARCH files ({len(searches64)}): {searches64}")

    # 3. ENA exact run counts across cited RNA-seq projects
    rna_bps = ["PRJEB5098", "PRJNA497972", "PRJEB56296", "PRJNA556212"]
    gf_rna_runs = 0
    total_rna_runs = 0
    bp_detail = {}
    for bp in rna_bps:
        rows = json.load(open(DATA_DIR / f"ena_{bp}.json"))
        sp_c = Counter(r.get("scientific_name", "") for r in rows)
        gf_n = sp_c.get("Gammarus fossarum", 0)
        gf_rna_runs += gf_n
        total_rna_runs += len(rows)
        bp_detail[bp] = {"total": len(rows), "species": dict(sp_c)}
    print(f"\n=== CITED G. FOSSARUM RNA-SEQ PROJECTS (Conjecture claims 91 runs) ===")
    print(f"  Total runs={total_rna_runs}, labeled Gammarus fossarum={gf_rna_runs}")
    for bp, d in bp_detail.items():
        print(f"    {bp}: {d}")

    # 4. Exact count for PRJNA1163041 (ddRAD — Conjecture claims 227 wild G. fossarum)
    ddrad_cache = DATA_DIR / "ena_PRJNA1163041_all.json"
    if not ddrad_cache.exists():
        r = requests.get(
            "https://www.ebi.ac.uk/ena/portal/api/filereport",
            params={
                "accession": "PRJNA1163041",
                "result": "read_run",
                "fields": "run_accession,scientific_name,sample_title,read_count,fastq_bytes",
                "format": "json",
                "limit": 0,
            },
            timeout=60,
        )
        r.raise_for_status()
        ddrad_rows = r.json()
        with open(ddrad_cache, "w") as f:
            json.dump(ddrad_rows, f)
    else:
        ddrad_rows = json.load(open(ddrad_cache))
    dd_sp = Counter(r.get("scientific_name", "") for r in ddrad_rows)
    print(f"\n=== PRJNA1163041 (ddRAD — Conjecture claims 227 wild G. fossarum) ===")
    print(f"  Total runs in project: {len(ddrad_rows)} | species breakdown: {dict(dd_sp)}")

    # 5. Woodlouse RNA-seq PRJEB108695 (Conjecture claims 53 P. laevis runs)
    pl_rows = json.load(open(DATA_DIR / "ena_PRJEB108695.json"))
    print(f"\n=== PRJEB108695 (P. laevis RNA-seq — Conjecture claims 53 runs) ===")
    print(f"  Total runs: {len(pl_rows)} | platforms: {dict(Counter(r.get('instrument_model') for r in pl_rows))}")

    return {
        "pxd008622_sdrf": sdrf_rows,
        "pxd064337_search_files": searches64,
        "rna_projects": bp_detail,
        "gf_rna_runs_labeled": gf_rna_runs,
        "total_rna_runs": total_rna_runs,
        "ddrad_total": len(ddrad_rows),
        "ddrad_species": dict(dd_sp),
        "pl_rna_runs": len(pl_rows),
    }


def recompute_conjecture_stats():
    print("\n=== STATISTICAL RE-COMPUTATION OF CONJECTURE #20 CLAIMS ===")
    stats = {}

    # 1. Amphipod stop-rich (18/119) vs ordinary proteins (0/1390)
    or1, p1 = fisher_exact([[18, 119 - 18], [0, 1390]], alternative="two-sided")
    stats["amphipod_18of119_vs_0of1390"] = {"rate_stop_rich": 18/119, "rate_ord": 0.0, "fisher_p": p1}
    print(f"  1. Amphipod 18/119 (15.13%) vs 0/1,390 (0.00%): Fisher two-sided p = {p1:.3e}")

    # 2. Woodlouse 3/242 vs 0/690 and 0/879
    _, p2_lo = fisher_exact([[3, 242 - 3], [0, 690]], alternative="two-sided")
    _, p2_hi = fisher_exact([[3, 242 - 3], [0, 879]], alternative="two-sided")
    stats["woodlouse_3of242_vs_ord"] = {"rate": 3/242, "p_vs_690": p2_lo, "p_vs_879": p2_hi}
    print(f"  2. Woodlouse 3/242 (1.24%) vs 0/690 (p={p2_lo:.4f}) or 0/879 (p={p2_hi:.4f})")

    # 3. RNA editing test: 1/2439 vs 1/786 (excluding 2 outlying stops!)
    _, p3 = fisher_exact([[1, 2438], [1, 785]], alternative="two-sided")
    stats["editing_1of2439_vs_1of786"] = {"rate_stop": 1/2439, "rate_ctrl": 1/786, "fisher_p": p3}
    print(f"  3. RNA editing 1/2,439 (0.041%) vs 1/786 (0.127%): Fisher p = {p3:.4f}")

    # 4. Gly-Ala extra fragment ion: 7/297 (2.36%)
    stats["gly_ala_7of297"] = {"rate": 7/297}
    print(f"  4. Gly-Ala diagnostic ion rate: 7/297 = {7/297*100:.2f}%")

    # 5. Pyriproxyfen exposed (9/10) vs unexposed (9/10)
    _, p5 = fisher_exact([[9, 1], [9, 1]], alternative="two-sided")
    stats["pyriproxyfen_9of10_vs_9of10"] = {"fisher_p": p5}
    print(f"  5. Exposed (9/10) vs Unexposed (9/10) males: Fisher p = {p5:.4f} (no insecticide artifact)")

    # 6. Pre-specified gene count expectation: 26 observed vs 36 expected out of 119
    b6 = binomtest(26, 119, 36/119, alternative="two-sided")
    stats["genes_26_vs_36_expected"] = {"obs": 26, "exp": 36, "n": 119, "binom_p": b6.pvalue}
    print(f"  6. Genes across/beyond stop: 26 observed vs 36 predicted (n=119): binomial p = {b6.pvalue:.4f}")

    # 7. Allele-frequency sensitivity in pooled river RNA (ERR386132)
    # Pool combines 4 tissues (including 173 male testes) + multiple lineages incl. G. pulex!
    # Suppose a stop-crossing Gln allele is fixed (p=1.0) in a minor cryptic lineage comprising
    # fraction f_lin of the pool (say 2-5%), OR present at allele freq q in a lineage comprising f_lin.
    # Also note: if a gene is testis-specific, only the testis fraction of the pool contributes reads,
    # so tissue dilution cancels out for testis-specific genes, EXCEPT lineage mixing (G. pulex + multiple G. fossarum lineages)!
    # If 20 proteomics males came from 1 sampling batch (e.g., 12 males from Lineage A), and Lineage A is
    # 50% of the pool, then a fixed allele in Lineage A would be ~50% in the pool — UNLESS Lineage A is rare in the pool (<2%)!
    # Let's quantify exact binomial detection probability in pool coverage N=500 or N=1000.
    allele_sensitivity = {}
    for q_eff in (0.002, 0.005, 0.01, 0.02, 0.05, 0.10):
        # Prob of seeing <= 0.2% (<= 2 reads in 1000) when true pool freq is q_eff
        p_miss = sum(binomtest(k, 1000, q_eff).statistic * 0 for k in range(1))  # placeholder
        from scipy.stats import binom
        allele_sensitivity[str(q_eff)] = {
            "p_le_0.2pct_at_N1000": round(float(binom.cdf(2, 1000, q_eff)), 5),
            "p_le_0.2pct_at_N200": round(float(binom.cdf(0, 200, q_eff)), 5),
        }
    stats["pool_allele_sensitivity"] = allele_sensitivity
    print(f"  7. Pool allele sensitivity (P(obs <= 0.2%) at N=1000 vs N=200): {allele_sensitivity}")
    return stats


if __name__ == "__main__":
    res = {
        "ms_isobars": ms_isobar_audit(),
        "cohorts": audit_sdrf_and_cohorts(),
        "stats": recompute_conjecture_stats(),
    }
    with open(DATA_DIR / "meta_stats_audit.json", "w") as f:
        json.dump(res, f, indent=2)
    print("\nSaved data/c20/meta_stats_audit.json")

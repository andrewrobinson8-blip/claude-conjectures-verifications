#!/usr/bin/env python3
"""
Parallelized 7-MGF Proteogenomic MS2 Search & Red-Team Verification Engine for Conjecture #20.
Runs across 5 diverse testis males (T1, TS1, TS4, Pyr_05_1, Pyr_50_4) + 1 caecum + 1 ovary MGF.
"""

import json
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np

from c20_ms2_search import (
    DATA_DIR, MGF_DIR, PROTON,
    build_pass1_database, global_paralog_check, is_complete_mgf,
    iter_mgf, run_all_aa_audit, score_spectrum_vs_peptide,
    pep_neutral_mass, reverse_tryptic,
)

# Worker globals for fast fork-based parallelism
_ENTRIES = None
_MASSES = None


def _search_one_mgf(args):
    mp_str, ppm_tol, frag_tol, min_hscore = args
    mp = Path(mp_str)
    t0 = time.time()
    n_spec = 0
    hits = []
    pos_ppm = []
    pos_frag = []
    fname = mp.name
    entries = _ENTRIES
    masses = _MASSES
    for title, scans, pepmass, charge, mz_a, in_a in iter_mgf(mp):
        n_spec += 1
        if charge < 2 or charge > 4:
            continue
        neutral_obs = (pepmass - PROTON) * charge
        dm = neutral_obs * ppm_tol * 1e-6
        lo = int(np.searchsorted(masses, neutral_obs - dm))
        hi = int(np.searchsorted(masses, neutral_obs + dm))
        if lo >= hi:
            continue
        best = None
        for idx in range(lo, hi):
            m_theo, seq, cat, st, meta = entries[idx]
            sc = score_spectrum_vs_peptide(mz_a, in_a, seq, charge, frag_tol=frag_tol, stop_positions=st if st else None)
            if sc is None:
                continue
            if sc["hscore"] >= min_hscore:
                ppm_err = (neutral_obs - m_theo) / m_theo * 1e6
                cand = {
                    "file": fname, "title": title, "scans": scans,
                    "pepmass": pepmass, "charge": charge,
                    "obs_mass": round(neutral_obs, 5), "theo_mass": round(m_theo, 5),
                    "ppm_err": round(ppm_err, 3), "seq": seq, "cat": cat,
                    "stop_pos": list(st), "contig": meta[0],
                    "codons": list(meta[2]), "plus4": list(meta[3]),
                    "gc": meta[4], "n_stops_gene": meta[5], "orf_len": meta[6],
                    **sc,
                }
                if best is None or cand["hscore"] > best["hscore"]:
                    best = cand
        if best is not None:
            if best["cat"] == "CTRL_ORD_POS":
                pos_ppm.append(best["ppm_err"])
                if best["median_frag_err"] is not None:
                    pos_frag.append(best["median_frag_err"])
            hits.append(best)
    return fname, n_spec, round(time.time() - t0, 1), hits, pos_ppm, pos_frag


def main():
    global _ENTRIES, _MASSES
    all_mgfs = [p for p in sorted(MGF_DIR.glob("*.mgf")) if is_complete_mgf(p)]
    testis_mgfs = [p for p in all_mgfs if p.name.startswith("Q")]
    ctrl_mgfs = [p for p in all_mgfs if not p.name.startswith("Q")]
    all_mgfs = testis_mgfs + ctrl_mgfs
    print(f"Running parallel search across {len(testis_mgfs)} testis + {len(ctrl_mgfs)} control MGFs:", [p.name for p in all_mgfs], flush=True)

    _ENTRIES, _MASSES, _ = build_pass1_database()

    hits = []
    spec_counts = {}
    pos_ppm = []
    pos_frag = []
    jobs = [(str(p), 6.0, 0.015, 20.0) for p in all_mgfs]
    # Use fork context on macOS so _ENTRIES/_MASSES are shared copy-on-write
    import multiprocessing as mp_mod
    ctx = mp_mod.get_context("fork")
    with ProcessPoolExecutor(max_workers=4, mp_context=ctx) as ex:
        for fname, n_spec, dt, hlist, p_ppm, p_fr in ex.map(_search_one_mgf, jobs):
            spec_counts[fname] = n_spec
            hits.extend(hlist)
            pos_ppm.extend(p_ppm)
            pos_frag.extend(p_fr)
            print(f"  {fname}: {n_spec:,} spectra in {dt}s -> {len(hlist)} hits (hscore>=20)", flush=True)

    decoy_scores = sorted([h["hscore"] for h in hits if h["cat"] == "DECOY_STOP"], reverse=True)
    max_decoy = decoy_scores[0] if decoy_scores else 0.0
    print(f"\n=== ALL-7 PASS 1 SUMMARY ===")
    print(f"Total spectra: {sum(spec_counts.values()):,} ({spec_counts})")
    print(f"Pos controls: n={len(pos_ppm)}, median ppm={np.median(pos_ppm):.3f} (IQR {np.percentile(pos_ppm,25):.3f} to {np.percentile(pos_ppm,75):.3f}), median frag={np.median(pos_frag):.5f} Da")
    print(f"Top 10 DECOY_STOP: {decoy_scores[:10]} (max={max_decoy})")

    for label, thr in [("above_max_decoy", max_decoy), ("hscore>=25", 25.0), ("hscore>=30", 30.0)]:
        c_test = Counter(h["cat"] for h in hits if h["hscore"] > thr and h["file"].startswith("Q"))
        c_ctrl = Counter(h["cat"] for h in hits if h["hscore"] > thr and not h["file"].startswith("Q"))
        print(f"  >{thr:.2f} ({label}): TESTIS={dict(c_test)} | CTRL={dict(c_ctrl)}")

    # Paralog check on ALL TARGET_STOP hits with hscore >= 25.0
    cand_peps = sorted({h["seq"].upper() for h in hits if h["cat"] == "TARGET_STOP" and h["hscore"] >= 25.0})
    print(f"\nRunning Pass 2 Global Standard-Code Paralog Check across all 344,409 contigs for {len(cand_peps)} peptides...", flush=True)
    t0 = time.time()
    paralogs = global_paralog_check(cand_peps)
    print(f"  Done in {time.time()-t0:.1f}s: {len(paralogs)}/{len(cand_peps)} peptides have Standard-Code paralogs!", flush=True)

    # Non-paralog strict stop-crossing hits!
    non_par_hits = [h for h in hits if h["cat"] == "TARGET_STOP" and h["hscore"] > max(max_decoy, 24.0) and h["seq"].upper() not in paralogs]
    non_par_contigs = sorted({h["contig"] for h in non_par_hits})
    non_par_peps = sorted({h["seq"].upper() for h in non_par_hits})
    print(f"\nNON-PARALOG STOP-CROSSING HITS (hscore > {max(max_decoy,24.0):.2f}): {len(non_par_hits)} PSMs, {len(non_par_peps)} unique peptides, {len(non_par_contigs)} contigs")
    print("  Per-file NON-PARALOG PSM counts:", dict(Counter(h["file"] for h in non_par_hits)))

    # Pass 3: Unbiased ALL-19-AA + K/R-cleavage ONLY on NON-PARALOG contigs across ALL 5 testis MGFs!
    all_aa_hits = run_all_aa_audit(testis_mgfs, non_par_contigs, ppm_tol=6.0, frag_tol=0.015)
    p3_decoy_max = max((h["hscore"] for h in all_aa_hits if h["cat"].startswith("DECOY_")), default=0.0)
    p3_thr = max(p3_decoy_max, 25.0)
    p3_counts = Counter(h["cat"] for h in all_aa_hits if h["hscore"] > p3_thr and not h["cat"].startswith("DECOY_"))
    print(f"\n=== PASS 3 ALL-19-AA & K/R-CLEAVAGE ON NON-PARALOG CONTIGS ({len(non_par_contigs)} contigs) ===")
    print(f"  Max decoy hscore: {p3_decoy_max:.2f}")
    print(f"  Hits > {p3_thr:.2f}: {dict(p3_counts)}")

    out = {
        "spec_counts": spec_counts,
        "pos_ctrl_stats": {
            "n": len(pos_ppm),
            "median_ppm": round(float(np.median(pos_ppm)), 3) if pos_ppm else None,
            "iqr_ppm": [round(float(np.percentile(pos_ppm, 25)), 3), round(float(np.percentile(pos_ppm, 75)), 3)] if pos_ppm else None,
            "median_frag_da": round(float(np.median(pos_frag)), 5) if pos_frag else None,
        },
        "pass1_max_decoy": max_decoy,
        "pass1_top20_decoys": decoy_scores[:20],
        "pass1_hits": [h for h in hits if h["cat"] != "CTRL_ORD_POS" and h["hscore"] >= 23.0],
        "pass2_paralogs": paralogs,
        "non_paralog_contigs": non_par_contigs,
        "pass3_max_decoy": p3_decoy_max,
        "pass3_hits": [h for h in all_aa_hits if h["hscore"] >= 24.0],
    }
    out_path = DATA_DIR / "ms2_search_all7.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()

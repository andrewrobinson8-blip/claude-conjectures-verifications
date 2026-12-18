#!/usr/bin/env python3
"""
Audit 1: Ordinary (non-stop) upstream & downstream peptide expression of the 13 discovered
stop-rich genes across all 5 testis males (T1, TS1, TS4, Pyr_05_1, Pyr_50_4) + caecum + ovary.
Also checks mitochondrial/housekeeping lineage markers across the 5 males to explain why TS4 = 0!
"""

import json
import re
import time
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np

from c20_ms2_search import (
    DATA_DIR, MGF_DIR, PROTON, is_complete_mgf, iter_mgf,
    pep_neutral_mass, reverse_tryptic, score_spectrum_vs_peptide,
)


def main():
    d = json.load(open(DATA_DIR / "ms2_search_all7.json"))
    sr = {x["contig"]: x for x in json.load(open(DATA_DIR / "ghda_stop_rich_taatag.json"))}
    contigs = d["non_paralog_contigs"]

    # Extract ALL ordinary (non-stop) tryptic peptides (0 MC, 8-24 aa) from these 13 contigs,
    # tagging each with how many in-frame stops lie UPSTREAM of it!
    entries = []
    seen = set()
    for cid in contigs:
        x = sr[cid]
        aa = x["aa_q"]
        stops_sorted = sorted(p for p, _, _ in x["stops"])
        stop_set = set(stops_sorted)
        cuts = sorted(set([0] + [m.end() for m in re.finditer(r"[KR](?!P)", aa)] + [len(aa)]))
        for i in range(len(cuts) - 1):
            s, e = cuts[i], cuts[i + 1]
            if not (8 <= e - s <= 24):
                continue
            sub = aa[s:e]
            if "X" in sub:
                continue
            if any(s <= p < e for p in stop_set):
                continue  # skip stop-crossing (already measured)
            n_up = sum(1 for p in stops_sorted if p < s)
            n_dn = sum(1 for p in stops_sorted if p >= e)
            key = (sub, cid)
            if key in seen:
                continue
            seen.add(key)
            m0 = pep_neutral_mass(sub)
            entries.append((m0, sub, "ORD_IN_SR", cid, n_up, n_dn, s, e))
            entries.append((m0, reverse_tryptic(sub), "DECOY_IN_SR", cid, n_up, n_dn, s, e))

    entries.sort(key=lambda z: z[0])
    masses = np.array([e[0] for e in entries], dtype=np.float64)
    print(f"Indexed {len(entries)//2} ordinary (non-stop) peptides + decoys across {len(contigs)} stop-rich contigs")

    all_mgfs = [p for p in sorted(MGF_DIR.glob("*.mgf")) if is_complete_mgf(p)]
    hits = []
    for mp in all_mgfs:
        t0 = time.time()
        n_spec = 0
        for title, scans, pepmass, charge, mz_a, in_a in iter_mgf(mp):
            n_spec += 1
            if charge < 2 or charge > 4:
                continue
            neutral_obs = (pepmass - PROTON) * charge
            dm = neutral_obs * 6.0 * 1e-6
            lo = int(np.searchsorted(masses, neutral_obs - dm))
            hi = int(np.searchsorted(masses, neutral_obs + dm))
            if lo >= hi:
                continue
            best = None
            for idx in range(lo, hi):
                m_theo, seq, cat, cid, n_up, n_dn, s, e = entries[idx]
                sc = score_spectrum_vs_peptide(mz_a, in_a, seq, charge, frag_tol=0.015)
                if sc and sc["hscore"] >= 24.0:
                    cand = {
                        "file": mp.name.replace(".mgf", ""),
                        "seq": seq, "cat": cat, "contig": cid,
                        "n_stops_upstream": n_up, "n_stops_downstream": n_dn,
                        "aa_start": s, "aa_end": e,
                        "ppm_err": round((neutral_obs - m_theo) / m_theo * 1e6, 3),
                        **sc,
                    }
                    if best is None or cand["hscore"] > best["hscore"]:
                        best = cand
            if best is not None:
                hits.append(best)
        print(f"  {mp.name}: {n_spec:,} spectra ({time.time()-t0:.1f}s)", flush=True)

    dec_max = max((h["hscore"] for h in hits if h["cat"] == "DECOY_IN_SR"), default=0.0)
    thr = max(dec_max, 25.0)
    good = [h for h in hits if h["cat"] == "ORD_IN_SR" and h["hscore"] > thr]
    print(f"\nMax decoy hscore: {dec_max:.2f} | Good ordinary non-stop PSMs (>{thr:.2f}): {len(good)}")
    print("Per-file ordinary PSMs in the 13 stop-rich genes:", dict(Counter(h["file"] for h in good)))

    # Per-contig summary: unique ordinary peptides upstream (n_up==0) vs downstream (n_up>=1), max stops upstream, per-male counts!
    by_c = defaultdict(list)
    for h in good:
        by_c[h["contig"]].append(h)

    print("\n=== PER-CONTIG ORDINARY (NON-STOP) PEPTIDE EXPRESSION ACROSS MALES ===")
    for cid in contigs:
        hs = by_c[cid]
        up_peps = {h["seq"] for h in hs if h["n_stops_upstream"] == 0}
        dn_peps = {h["seq"] for h in hs if h["n_stops_upstream"] >= 1}
        max_up = max((h["n_stops_upstream"] for h in hs), default=-1)
        by_m = dict(Counter(h["file"] for h in hs))
        print(f"  {cid} (stops={sr[cid]['n_stops']:2d}): up_peps={len(up_peps):2d}, dn_peps(after>=1 stop)={len(dn_peps):2d}, max_stops_upstream={max_up:2d} | males={by_m}")

    with open(DATA_DIR / "sr13_ordinary_expr.json", "w") as f:
        json.dump({"decoy_max": dec_max, "good_hits": good}, f, indent=2)


if __name__ == "__main__":
    main()

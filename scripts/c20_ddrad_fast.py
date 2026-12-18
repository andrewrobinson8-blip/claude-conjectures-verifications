#!/usr/bin/env python3
"""
Fast live wild-DNA ddRAD audit across 24 wild G. fossarum individuals (PRJNA1163041):
  1. Unbiased codon counts (TAA/TAG vs CAA/CAG/other) at every crossed & internal stop of our 13 MS-validated genes
  2. Host-vs-symbiont prevalence & relative DNA dosage comparison:
     13 MS-validated stop-rich genes vs 30 GC-matched ordinary amphipod genes vs 20 low-GC ciliate contigs!
"""

import json
import multiprocessing as mp
import re
import time
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from c20_rna_dna_audit import DATA_DIR, build_dosage_kmers, build_stop_probes, revcomp
from c20_rna_fast import stream_fastq_gz_timed

_STOP_PAT = None
_SENSE_MAP = None
_ANTI_MAP = None
_DOSAGE_PAT = None
_KMER_TO_GRP = None


def _scan_one_ddrad(row):
    run = row["run_accession"]
    url = "http://" + row["fastq_ftp"].split(";")[0]
    stop_cods = defaultdict(Counter)
    grp_reads = Counter()
    grp_contigs = defaultdict(set)
    n_r = 0
    for seq, _ in stream_fastq_gz_timed(url, 8_000_000, max_sec=40):
        n_r += 1
        L = len(seq)
        for m in _STOP_PAT.finditer(seq):
            k = m.group(0)
            s = m.start()
            if s + 23 > L:
                continue
            mid = seq[s + 10 : s + 13]
            rflank = seq[s + 13 : s + 23]
            if k in _SENSE_MAP:
                p = _SENSE_MAP[k]
                if sum(1 for a, b in zip(rflank, p["right"]) if a != b) <= 1:
                    stop_cods[p["id"]][mid] += 1
            if k in _ANTI_MAP:
                p = _ANTI_MAP[k]
                if sum(1 for a, b in zip(rflank, p["rc_right"]) if a != b) <= 1:
                    stop_cods[p["id"]][revcomp(mid)] += 1
        m2 = _DOSAGE_PAT.search(seq)
        if m2 is not None:
            grp, cid = _KMER_TO_GRP[m2.group(0)]
            grp_reads[grp] += 1
            grp_contigs[grp].add(cid)
    return run, n_r, {k: dict(v) for k, v in stop_cods.items()}, dict(grp_reads), {k: len(v) for k, v in grp_contigs.items()}


def main():
    global _STOP_PAT, _SENSE_MAP, _ANTI_MAP, _DOSAGE_PAT, _KMER_TO_GRP
    probes = build_stop_probes()
    _SENSE_MAP = {p["left"]: p for p in probes}
    _ANTI_MAP = {p["rc_left"]: p for p in probes}
    _STOP_PAT = re.compile("|".join(list(_SENSE_MAP.keys()) + list(_ANTI_MAP.keys())))

    # Build fast dosage kmer regex (8 unique 21-mers per gene -> ~1000 patterns, very fast in C regex engine)
    _KMER_TO_GRP, n_sr, n_ord, n_cil = build_dosage_kmers()
    _DOSAGE_PAT = re.compile("|".join(_KMER_TO_GRP.keys()))

    gf_runs = json.load(open(DATA_DIR / "ena_PRJNA1163041_gf_ftp.json"))
    step = max(1, len(gf_runs) // 24)
    chosen = gf_runs[::step][:24]
    print(f"Scanning {len(chosen)} wild G. fossarum ddRAD runs (max 8 MB gz / 40s each, 6 parallel procs)...", flush=True)

    t0 = time.time()
    ctx = mp.get_context("fork")
    inds = []
    agg_stops = defaultdict(Counter)
    with ProcessPoolExecutor(max_workers=6, mp_context=ctx) as ex:
        for run, n_r, sc, gh, gc in ex.map(_scan_one_ddrad, chosen):
            inds.append({"run": run, "reads": n_r, "stop_codons": sc, "group_reads": gh, "group_contigs": gc})
            for pid, cd in sc.items():
                for cod, cnt in cd.items():
                    agg_stops[pid][cod] += cnt
            print(f"  {run}: {n_r:,} reads | grp={gh}", flush=True)

    out = {
        "elapsed_s": round(time.time() - t0, 1),
        "n_individuals": len(inds),
        "probe_gene_counts": {"STOP_RICH_13": n_sr, "ORDINARY_30": n_ord, "CILIATE_20": n_cil},
        "individuals": inds,
        "aggregated_stops": {k: dict(v) for k, v in agg_stops.items()},
    }
    with open(DATA_DIR / "ddrad_audit_fast.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved data/c20/ddrad_audit_fast.json in {out['elapsed_s']}s")


if __name__ == "__main__":
    main()

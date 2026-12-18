#!/usr/bin/env python3
"""
Fast live RNA-seq streaming audit (SRR8089722 stranded reference male + ERR386132 173-male river pool)
for all 20 MS-crossed stops, 127 non-crossed internal stops, and 49 control Tyr codons
across our 13 MS-validated non-paralog stop-rich contigs.
"""

import json
import re
import subprocess
import time
import zlib
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from c20_rna_dna_audit import DATA_DIR, build_stop_probes, revcomp


def stream_fastq_gz_timed(url, max_bytes, max_sec=110):
    cmd = ["curl", "-L", "-sS", "--max-time", str(max_sec), url]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    decomp = zlib.decompressobj(16 + zlib.MAX_WBITS)
    buf = ""
    n_bytes = 0
    try:
        while n_bytes < max_bytes:
            chunk = proc.stdout.read(262144)
            if not chunk:
                break
            n_bytes += len(chunk)
            data = chunk
            parts = []
            while data:
                try:
                    out = decomp.decompress(data)
                except zlib.error:
                    data = b""
                    break
                if out:
                    parts.append(out.decode("ascii", errors="ignore"))
                if decomp.eof:
                    rem = decomp.unused_data
                    decomp = zlib.decompressobj(16 + zlib.MAX_WBITS)
                    data = rem
                else:
                    data = b""
            if not parts:
                continue
            buf += "".join(parts)
            lines = buf.split("\n")
            buf = lines[-1]
            n_full = (len(lines) - 1) // 4 * 4
            for i in range(0, n_full, 4):
                yield lines[i + 1], lines[i + 3]
            if n_full < len(lines) - 1:
                buf = "\n".join(lines[n_full:])
    finally:
        proc.terminate()
        try:
            proc.wait(timeout=3)
        except Exception:
            proc.kill()


def scan_rna(args):
    ds, mate, url, max_bytes, probes = args
    t0 = time.time()
    sense_map = {p["left"]: p for p in probes}
    anti_map = {p["rc_left"]: p for p in probes}
    pat = re.compile("|".join(list(sense_map.keys()) + list(anti_map.keys())))

    counts = defaultdict(Counter)
    hq_counts = defaultdict(Counter)
    strands = defaultdict(Counter)
    n_reads = 0
    for seq, qual in stream_fastq_gz_timed(url, max_bytes, max_sec=110):
        n_reads += 1
        for m in pat.finditer(seq):
            k = m.group(0)
            s = m.start()
            if s + 23 > len(seq):
                continue
            mid = seq[s + 10 : s + 13]
            rflank = seq[s + 13 : s + 23]
            if k in sense_map:
                p = sense_map[k]
                if sum(1 for a, b in zip(rflank, p["right"]) if a != b) <= 1:
                    counts[p["id"]][mid] += 1
                    strands[p["id"]]["sense"] += 1
                    if len(qual) >= s + 13 and min(ord(c) - 33 for c in qual[s + 10 : s + 13]) >= 25:
                        hq_counts[p["id"]][mid] += 1
            if k in anti_map:
                p = anti_map[k]
                if sum(1 for a, b in zip(rflank, p["rc_right"]) if a != b) <= 1:
                    cod_s = revcomp(mid)
                    counts[p["id"]][cod_s] += 1
                    strands[p["id"]]["anti"] += 1
                    if len(qual) >= s + 13 and min(ord(c) - 33 for c in qual[s + 10 : s + 13]) >= 25:
                        hq_counts[p["id"]][cod_s] += 1
    print(f"  [{ds}_{mate}] {n_reads:,} reads in {time.time()-t0:.1f}s -> {len(counts)}/{len(probes)} probes", flush=True)
    return ds, mate, {"reads": n_reads, "counts": {k: dict(v) for k, v in counts.items()}, "hq_counts": {k: dict(v) for k, v in hq_counts.items()}, "strands": {k: dict(v) for k, v in strands.items()}}


def main():
    probes = build_stop_probes()
    srr = json.load(open(DATA_DIR / "ena_SRR8089722.json"))[0]
    err = json.load(open(DATA_DIR / "ena_ERR386132.json"))[0]
    srr_u = ["http://" + u for u in srr["fastq_ftp"].split(";")]
    err_u = ["http://" + u for u in err["fastq_ftp"].split(";")]

    jobs = [
        ("SRR8089722", "R1", srr_u[0], 200_000_000, probes),
        ("SRR8089722", "R2", srr_u[1], 200_000_000, probes),
        ("ERR386132", "R1", err_u[0], 300_000_000, probes),
        ("ERR386132", "R2", err_u[1], 300_000_000, probes),
    ]
    out = {"probes": probes, "SRR8089722": {}, "ERR386132": {}}
    with ThreadPoolExecutor(max_workers=4) as ex:
        for ds, mate, res in ex.map(scan_rna, jobs):
            out[ds][mate] = res

    with open(DATA_DIR / "rna_audit_fast.json", "w") as f:
        json.dump(out, f, indent=2)
    print("Saved data/c20/rna_audit_fast.json")


if __name__ == "__main__":
    main()

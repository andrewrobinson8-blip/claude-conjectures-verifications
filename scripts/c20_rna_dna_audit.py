#!/usr/bin/env python3
"""
Live Primary-Data RNA & DNA Verification for Conjecture #20:
  1. Streams raw RNA-seq reads from SRR8089722 (reference male, stranded) -> tests heterozygosity & U-to-C RNA editing
     at every crossed stop and internal stop of our 13 discovered non-paralog stop-rich contigs!
  2. Streams raw RNA-seq reads from ERR386132 (pooled river RNA of 173 males from PXD008622's river) ->
     measures unbiased population codon frequencies (TAA/TAG vs CAA/CAG/other) at every crossed stop!
  3. Streams raw ddRAD DNA reads from 24 wild G. fossarum individuals (PRJNA1163041) ->
     (a) measures wild genomic DNA codon frequencies (specifically testing if GHDA01130602.1 or others are CAA/CAG alleles!),
     (b) independently tests ev-dna host-vs-symbiont dosage & prevalence across individuals:
         13 stop-rich genes vs 30 ordinary amphipod genes vs 20 low-GC ciliate contigs!
"""

import json
import re
import subprocess
import time
import zlib
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

DATA_DIR = Path("/Users/andrewrobinson/research/claude-conjectures-verifications/data/c20")
RC_TRANS = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s):
    return s.translate(RC_TRANS)[::-1]


def build_stop_probes():
    """
    Build unbiased flanking-kmer probes (10nt left + 3nt codon + 10nt right) for:
      - ALL crossed stops in the 13 discovered non-paralog stop-rich contigs (tagged 'CROSSED')
      - ALL other internal stops in those 13 contigs (tagged 'INTERNAL')
      - Control TAT/TAC (Tyr) codons in those 13 contigs (tagged 'CTRL_TYR' for U->C editing baseline)
    """
    d = json.load(open(DATA_DIR / "ms2_search_all7.json"))
    sr = {x["contig"]: x for x in json.load(open(DATA_DIR / "ghda_stop_rich_taatag.json"))}
    par = d["pass2_paralogs"]
    max_dec = d["pass1_max_decoy"]

    # Map (contig, aa_stop_idx) for all crossed stops
    crossed_stops = {}  # (cid, stop_aa_idx) -> peptide seq
    for h in d["pass1_hits"]:
        if h["cat"] == "TARGET_STOP" and h["hscore"] > max(max_dec, 24.0) and h["seq"].upper() not in par:
            cid = h["contig"]
            x = sr[cid]
            aa = x["aa_q"]
            pep_clean = h["seq"].upper()
            pos_in_aa = aa.find(pep_clean)
            if pos_in_aa >= 0:
                for sp in h["stop_pos"]:
                    crossed_stops[(cid, pos_in_aa + sp)] = pep_clean

    probes = []
    seen_left = set()
    for cid in d["non_paralog_contigs"]:
        x = sr[cid]
        cds = x["cds_nt"]
        L = len(cds)
        for aa_idx, cod, p4 in x["stops"]:
            nt_pos = aa_idx * 3
            if nt_pos < 10 or nt_pos + 13 > L:
                continue
            left = cds[nt_pos - 10 : nt_pos]
            right = cds[nt_pos + 3 : nt_pos + 13]
            if "N" in left or "N" in right or left in seen_left:
                continue
            seen_left.add(left)
            is_cross = (cid, aa_idx) in crossed_stops
            probes.append({
                "id": f"{cid}:{aa_idx}",
                "contig": cid,
                "aa_idx": aa_idx,
                "ref_codon": cod,
                "plus4": p4,
                "kind": "CROSSED" if is_cross else "INTERNAL",
                "peptide": crossed_stops.get((cid, aa_idx), ""),
                "left": left,
                "right": right,
                "rc_left": revcomp(right),
                "rc_right": revcomp(left),
            })
        # Add up to 3 control TAT/TAC codons per contig for editing baseline
        n_tyr = 0
        for nt_pos in range(30, L - 30, 3):
            cod = cds[nt_pos : nt_pos + 3]
            if cod in ("TAT", "TAC"):
                left = cds[nt_pos - 10 : nt_pos]
                right = cds[nt_pos + 3 : nt_pos + 13]
                if "N" not in left and "N" not in right and left not in seen_left:
                    seen_left.add(left)
                    probes.append({
                        "id": f"{cid}:TYR:{nt_pos//3}",
                        "contig": cid,
                        "aa_idx": nt_pos // 3,
                        "ref_codon": cod,
                        "plus4": cds[nt_pos+3:nt_pos+4],
                        "kind": "CTRL_TYR",
                        "peptide": "",
                        "left": left,
                        "right": right,
                        "rc_left": revcomp(right),
                        "rc_right": revcomp(left),
                    })
                    n_tyr += 1
                    if n_tyr >= 4:
                        break
    return probes


def stream_fastq_gz(url, max_compressed_bytes):
    """Stream up to max_compressed_bytes of a remote .fastq.gz (handling multi-member BGZF/gzip!)."""
    # Use curl piped to gunzip (system gunzip natively handles concatenated/multi-member BGZF streams!)
    # Stop after reading max_compressed_bytes from curl!
    cmd = ["curl", "-L", "-sS", "--max-time", "180", url]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    decomp = zlib.decompressobj(16 + zlib.MAX_WBITS)
    buf = ""
    n_bytes = 0
    try:
        while n_bytes < max_compressed_bytes:
            chunk = proc.stdout.read(262144)
            if not chunk:
                break
            n_bytes += len(chunk)
            data = chunk
            text_parts = []
            while data:
                try:
                    out = decomp.decompress(data)
                except zlib.error:
                    data = b""
                    break
                if out:
                    text_parts.append(out.decode("ascii", errors="ignore"))
                if decomp.eof:
                    rem = decomp.unused_data
                    decomp = zlib.decompressobj(16 + zlib.MAX_WBITS)
                    data = rem
                else:
                    data = b""
            if not text_parts:
                continue
            buf += "".join(text_parts)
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
            proc.wait(timeout=5)
        except Exception:
            proc.kill()


def scan_stream_with_probes(url, max_bytes, probes, label):
    t0 = time.time()
    # Build fast regex matching any probe's left (sense) or rc_left (antisense)
    sense_map = {p["left"]: p for p in probes}
    anti_map = {p["rc_left"]: p for p in probes}
    all_kmers = list(sense_map.keys()) + list(anti_map.keys())
    pat = re.compile("|".join(all_kmers))

    counts = defaultdict(Counter)       # probe_id -> Counter(codon)
    hq_counts = defaultdict(Counter)    # probe_id -> Counter(codon) with min Phred >= 25
    strand_counts = defaultdict(Counter)
    n_reads = 0

    for seq, qual in stream_fastq_gz(url, max_bytes):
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
                # Allow <= 1 mismatch in 10nt right flank
                mm = sum(1 for a, b in zip(rflank, p["right"]) if a != b)
                if mm <= 1:
                    counts[p["id"]][mid] += 1
                    strand_counts[p["id"]]["sense"] += 1
                    if len(qual) >= s + 13 and min(ord(c) - 33 for c in qual[s + 10 : s + 13]) >= 25:
                        hq_counts[p["id"]][mid] += 1
            if k in anti_map:
                p = anti_map[k]
                mm = sum(1 for a, b in zip(rflank, p["rc_right"]) if a != b)
                if mm <= 1:
                    cod_sense = revcomp(mid)
                    counts[p["id"]][cod_sense] += 1
                    strand_counts[p["id"]]["anti"] += 1
                    if len(qual) >= s + 13 and min(ord(c) - 33 for c in qual[s + 10 : s + 13]) >= 25:
                        hq_counts[p["id"]][cod_sense] += 1

    print(f"  [{label}] streamed {n_reads:,} reads ({max_bytes/1e6:.0f} MB gz) in {time.time()-t0:.1f}s -> matched {len(counts)}/{len(probes)} probes", flush=True)
    return n_reads, {k: dict(v) for k, v in counts.items()}, {k: dict(v) for k, v in hq_counts.items()}, {k: dict(v) for k, v in strand_counts.items()}


def build_dosage_kmers():
    """
    Build unique 21-mer probes (both strands) from:
      - 13 discovered non-paralog stop-rich contigs (15 non-overlapping 21-mers per contig)
      - 30 GC-matched ordinary amphipod contigs (15 non-overlapping 21-mers per contig)
      - 20 low-GC ciliate contigs (15 non-overlapping 21-mers per contig)
    to independently test host-vs-symbiont prevalence and relative DNA dosage in wild ddRAD!
    """
    d = json.load(open(DATA_DIR / "ms2_search_all7.json"))
    sr_list = json.load(open(DATA_DIR / "ghda_stop_rich_taatag.json"))
    sr_by = {x["contig"]: x for x in sr_list}

    # Grab 20 low-GC ciliate contigs (GC < 0.30, >= 300 aa, >= 15 stops)
    ciliates = [x for x in sr_list if x["gc"] < 0.30 and x["orf_len"] >= 350 and x["n_stops"] >= 20][:20]

    # Grab 30 GC-matched ordinary amphipod contigs (0.41 <= GC <= 0.47) from GHDA01.1 directly
    ord_list = json.load(open(DATA_DIR / "ghda_ordinary_controls.json"))
    ord_cids = {g["contig"] for g in ord_list if 0.41 <= g["gc"] <= 0.47 and g["orf_len"] >= 350}
    ord_seqs = {}
    import gzip
    with gzip.open(DATA_DIR / "GHDA01.1.fsa_nt.gz", "rt") as f:
        name, chunks = None, []
        for line in f:
            if line.startswith(">"):
                if name in ord_cids:
                    ord_seqs[name] = "".join(chunks).upper()
                    if len(ord_seqs) >= 30:
                        break
                name = line[1:].strip().split()[0]
                chunks = []
            elif name in ord_cids:
                chunks.append(line.strip())

    kmer_to_group = {}
    def add_kmers(cid, seq, grp):
        L = len(seq)
        step = max(30, L // 20)
        added = 0
        for pos in range(20, L - 25, step):
            k = seq[pos : pos + 21]
            if "N" in k:
                continue
            rc = revcomp(k)
            kmer_to_group[k] = (grp, cid)
            kmer_to_group[rc] = (grp, cid)
            added += 1
            if added >= 15:
                break

    for cid in d["non_paralog_contigs"]:
        add_kmers(cid, sr_by[cid]["cds_nt"], "STOP_RICH_13")
    for cid, seq in ord_seqs.items():
        add_kmers(cid, seq, "ORDINARY_30")
    for x in ciliates:
        add_kmers(x["contig"], x["cds_nt"], "CILIATE_20")

    return kmer_to_group, len(d["non_paralog_contigs"]), len(ord_seqs), len(ciliates)


def scan_ddrad_wild(probes):
    """
    Stream 20 wild G. fossarum ddRAD runs from PRJNA1163041 (15 MB gz each) to test:
      1. Codons at crossed/internal stops of our 13 stop-rich genes
      2. Relative DNA dosage & cross-individual prevalence of STOP_RICH_13 vs ORDINARY_30 vs CILIATE_20!
    """
    dd = json.load(open(DATA_DIR / "ena_PRJNA1163041_all.json"))
    # Need fastq_ftp — fetch if missing
    dd_ftp_cache = DATA_DIR / "ena_PRJNA1163041_gf_ftp.json"
    if not dd_ftp_cache.exists():
        import requests
        r = requests.get(
            "https://www.ebi.ac.uk/ena/portal/api/filereport",
            params={
                "accession": "PRJNA1163041",
                "result": "read_run",
                "fields": "run_accession,scientific_name,sample_title,read_count,fastq_ftp,fastq_bytes",
                "format": "json",
                "limit": 0,
            },
            timeout=60,
        )
        r.raise_for_status()
        gf_runs = [x for x in r.json() if x.get("scientific_name") == "Gammarus fossarum" and x.get("fastq_ftp")]
        with open(dd_ftp_cache, "w") as f:
            json.dump(gf_runs, f)
    else:
        gf_runs = json.load(open(dd_ftp_cache))

    # Pick 24 diverse G. fossarum individuals (spanning the list evenly)
    step = max(1, len(gf_runs) // 24)
    chosen = gf_runs[::step][:24]

    kmer_to_group, n_sr, n_ord, n_cil = build_dosage_kmers()
    sense_map = {p["left"]: p for p in probes}
    anti_map = {p["rc_left"]: p for p in probes}
    stop_pat = re.compile("|".join(list(sense_map.keys()) + list(anti_map.keys())))

    # For dosage, use exact 21-mer sliding lookup via set of first-10-mer prefix or direct 21-mer step?
    # Better: build regex? Too big (1,800 kmers) — instead, build a dict of 15-mers -> 21-mer check, OR
    # fast set lookup of every 21-mer? Wait: 100k reads x 80 positions = 8M hashes per run (2s)!
    # Even faster: sample 21-mer at offsets 0, 15, 30, 45, 60? No, ddRAD reads start at restriction site!
    # So check every 5th offset? Wait: if we have 15 probes per gene spaced ~30-60bp apart, exact 21-mer
    # check using a fast prefix-index (11-mer dict) is O(len(seq))! Even better: regex on 12-mers?
    # Wait: let's just check exact set membership of 21-mers? Let's use 15-mers in a set? No, 21-mers in a set
    # checked at every position for 150k reads takes ~4s per run, with 6 threads = 16s for 24 runs!
    k21_set = set(kmer_to_group.keys())

    def scan_one_ind(row):
        run = row["run_accession"]
        ftp1 = row["fastq_ftp"].split(";")[0]
        url = "http://" + ftp1
        stop_cods = defaultdict(Counter)
        grp_hits = Counter()
        grp_contigs = defaultdict(set)
        n_r = 0
        # Stream 12 MB compressed per individual (~200k-300k ddRAD reads)
        for seq, qual in stream_fastq_gz(url, 12_000_000):
            n_r += 1
            L = len(seq)
            # 1. Stop probes
            for m in stop_pat.finditer(seq):
                k = m.group(0)
                s = m.start()
                if s + 23 > L:
                    continue
                mid = seq[s + 10 : s + 13]
                rflank = seq[s + 13 : s + 23]
                if k in sense_map:
                    p = sense_map[k]
                    if sum(1 for a, b in zip(rflank, p["right"]) if a != b) <= 1:
                        stop_cods[p["id"]][mid] += 1
                if k in anti_map:
                    p = anti_map[k]
                    if sum(1 for a, b in zip(rflank, p["rc_right"]) if a != b) <= 1:
                        stop_cods[p["id"]][revcomp(mid)] += 1
            # 2. Dosage 21-mers (check on first 80k reads per ind for speed!)
            if n_r <= 80_000 and L >= 21:
                for i in range(0, L - 20):
                    w = seq[i : i + 21]
                    if w in k21_set:
                        grp, cid = kmer_to_group[w]
                        grp_hits[grp] += 1
                        grp_contigs[grp].add(cid)
                        break  # count read once per hit
        return run, n_r, {k: dict(v) for k, v in stop_cods.items()}, dict(grp_hits), {k: len(v) for k, v in grp_contigs.items()}

    print(f"\nStreaming 24 wild G. fossarum ddRAD runs from PRJNA1163041 (12 MB gz each)...", flush=True)
    t0 = time.time()
    ddrad_res = []
    agg_stops = defaultdict(Counter)
    with ThreadPoolExecutor(max_workers=6) as ex:
        for run, n_r, sc, gh, gc in ex.map(scan_one_ind, chosen):
            ddrad_res.append({"run": run, "reads": n_r, "stop_codons": sc, "group_reads": gh, "group_contigs": gc})
            for pid, cdict in sc.items():
                for cod, cnt in cdict.items():
                    agg_stops[pid][cod] += cnt
    print(f"  Completed 24 wild ddRAD runs in {time.time()-t0:.1f}s (total reads={sum(x['reads'] for x in ddrad_res):,})", flush=True)
    return {
        "n_individuals": len(ddrad_res),
        "probe_counts": {"STOP_RICH_13": n_sr, "ORDINARY_30": n_ord, "CILIATE_20": n_cil},
        "individuals": ddrad_res,
        "aggregated_stops": {k: dict(v) for k, v in agg_stops.items()},
    }


def main():
    probes = build_stop_probes()
    print(f"Built {len(probes)} probes: {Counter(p['kind'] for p in probes)}", flush=True)

    # 1 & 2. Stream SRR8089722 (150 MB R1+R2) and ERR386132 (300 MB R1+R2) in parallel!
    srr = json.load(open(DATA_DIR / "ena_SRR8089722.json"))[0]
    srr_urls = ["http://" + u for u in srr["fastq_ftp"].split(";")]
    err = json.load(open(DATA_DIR / "ena_ERR386132.json"))[0]
    err_urls = ["http://" + u for u in err["fastq_ftp"].split(";")]

    stream_jobs = [
        ("SRR8089722", "R1", srr_urls[0], 150_000_000),
        ("SRR8089722", "R2", srr_urls[1], 150_000_000),
        ("ERR386132", "R1", err_urls[0], 300_000_000),
        ("ERR386132", "R2", err_urls[1], 300_000_000),
    ]
    srr_res = {}
    err_res = {}

    def run_job(j):
        ds, mate, url, mb = j
        n_r, cnt, hq, st = scan_stream_with_probes(url, mb, probes, f"{ds}_{mate}")
        return ds, mate, {"reads": n_r, "counts": cnt, "hq_counts": hq, "strands": st}

    with ThreadPoolExecutor(max_workers=4) as ex:
        for ds, mate, res_d in ex.map(run_job, stream_jobs):
            if ds == "SRR8089722":
                srr_res[mate] = res_d
            else:
                err_res[mate] = res_d

    # 3. PRJNA1163041 (24 wild G. fossarum ddRAD runs)
    ddrad_res = scan_ddrad_wild(probes)

    out = {
        "probes": probes,
        "SRR8089722": srr_res,
        "ERR386132": err_res,
        "PRJNA1163041_ddrad": ddrad_res,
    }
    out_path = DATA_DIR / "rna_dna_audit.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()

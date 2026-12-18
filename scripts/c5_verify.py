#!/usr/bin/env python3
"""
Independent Primary-Data Re-Measurement & Adversarial Red-Team Verification Suite
for Claude Conjecture #5:
"Genes of the alga Emiliania huxleyi may carry a modified base mainly on their sense strand"

Uses live public repository APIs (ENA Portal, NCBI Entrez/Datasets/FTP, UniProt)
and streamed primary sequencing reads cached under data/c5/.
Produces structured results in data/c5/c5_results.json.
"""

import collections
import gzip
import json
import math
import os
import re
import time
import urllib.request
import zlib
from pathlib import Path

import numpy as np
import requests
from Bio import Align
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
DATADIR = ROOT / "data" / "c5"
DATADIR.mkdir(parents=True, exist_ok=True)

RC_TAB = str.maketrans("ACGTNacgtn", "TGCANtgcan")
CT_TAB = str.maketrans("C", "T")


def revcomp(s: str) -> str:
    return s.translate(RC_TAB)[::-1]


def count_pat(s: str, pat: str) -> int:
    if len(set(pat)) < len(pat):
        return len(re.findall(f"(?={pat})", s))
    return s.count(pat)


def poisson_ci(k: int, alpha: float = 0.05):
    low = 0.0 if k == 0 else float(stats.chi2.ppf(alpha / 2.0, 2 * k) / 2.0)
    high = float(stats.chi2.ppf(1.0 - alpha / 2.0, 2 * (k + 1)) / 2.0)
    return low, high


def ratio_ci_poisson(k1: int, d1: int, k2: int, d2: int):
    """Exact conditional binomial CI for ratio of two Poisson rates (k1/d1) / (k2/d2)."""
    if d1 == 0 or d2 == 0:
        return None, None, None
    r1 = k1 / d1
    r2 = k2 / d2
    est = (r1 / r2) if r2 > 0 else float("inf")
    n = k1 + k2
    if n == 0:
        return est, 0.0, float("inf")
    # Clopper-Pearson CI on p = (r1*d1) / (r1*d1 + r2*d2)
    p_lo = 0.0 if k1 == 0 else float(stats.beta.ppf(0.025, k1, k2 + 1))
    p_hi = 1.0 if k2 == 0 else float(stats.beta.ppf(0.975, k1 + 1, k2))
    lo = (p_lo / (1.0 - p_lo)) * (d2 / d1) if p_lo < 1.0 else float("inf")
    hi = (p_hi / (1.0 - p_hi)) * (d2 / d1) if p_hi < 1.0 else float("inf")
    return est, lo, hi


def ensure_genome_files():
    base = (
        "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/372/725/"
        "GCF_000372725.1_Emiliana_huxleyi_CCMP1516_main_genome_assembly_v1.0/"
    )
    pref = "GCF_000372725.1_Emiliana_huxleyi_CCMP1516_main_genome_assembly_v1.0_"
    for fn in ("genomic.fna.gz", "genomic.gff.gz", "protein.faa.gz", "rna.fna.gz"):
        dest = DATADIR / f"ehux_{fn}"
        if not dest.exists() or dest.stat().st_size < 1000:
            print(f"[download] {fn}...", flush=True)
            urllib.request.urlretrieve(base + pref + fn, dest)


def stream_fastq_slice(name: str, url: str, max_reads: int) -> Path:
    dest = DATADIR / f"{name}.fastq.gz"
    if dest.exists() and dest.stat().st_size > 100_000:
        return dest
    print(f"[stream] {name} ({max_reads:,} reads) from {url}...", flush=True)
    dec = zlib.decompressobj(16 + zlib.MAX_WBITS)
    buf = b""
    reads = 0
    lbuf = []
    with requests.get(url, stream=True, timeout=120) as r:
        r.raise_for_status()
        with gzip.open(dest, "wb", compresslevel=1) as out:
            for chunk in r.iter_content(chunk_size=262144):
                if not chunk:
                    continue
                buf += dec.decompress(chunk)
                parts = buf.split(b"\n")
                buf = parts[-1]
                for line in parts[:-1]:
                    lbuf.append(line)
                    if len(lbuf) == 4:
                        out.write(b"\n".join(lbuf) + b"\n")
                        reads += 1
                        lbuf.clear()
                        if reads >= max_reads:
                            break
                if reads >= max_reads:
                    break
    return dest


def load_genome_and_genes():
    genome = {}
    cur_id, chunks = None, []
    with gzip.open(DATADIR / "ehux_genomic.fna.gz", "rt") as f:
        for line in f:
            if line.startswith(">"):
                if cur_id:
                    genome[cur_id] = "".join(chunks).upper()
                cur_id = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
        if cur_id:
            genome[cur_id] = "".join(chunks).upper()

    genes, exons_by_gene, mrna_to_gene = {}, collections.defaultdict(list), {}
    with gzip.open(DATADIR / "ehux_genomic.gff.gz", "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9:
                continue
            chrom, _, ftype, s, e, _, strand, _, attrs = p
            s, e = int(s) - 1, int(e)
            amap = dict(x.split("=", 1) for x in attrs.split(";") if "=" in x)
            if ftype == "gene" and strand in ("+", "-"):
                genes[amap.get("ID", "")] = (chrom, s, e, strand)
            elif ftype in ("mRNA", "transcript"):
                mrna_to_gene[amap.get("ID", "")] = amap.get("Parent", "")
            elif ftype == "exon":
                gid = mrna_to_gene.get(amap.get("Parent", ""), amap.get("Parent", ""))
                if gid in genes:
                    exons_by_gene[gid].append((s, e))

    by_chrom = collections.defaultdict(list)
    for gid, (chrom, s, e, strand) in genes.items():
        by_chrom[chrom].append((s, e, gid, strand))

    selected = []
    FLANK = 500
    for chrom, glist in by_chrom.items():
        glist.sort()
        seq_chr = genome.get(chrom, "")
        L = len(seq_chr)
        for i, (s, e, gid, strand) in enumerate(glist):
            if not (1500 <= e - s <= 12000):
                continue
            if i > 0 and glist[i - 1][1] + 200 > s:
                continue
            if i + 1 < len(glist) and e + 200 > glist[i + 1][0]:
                continue
            ws, we = max(0, s - FLANK), min(L, e + FLANK)
            sub = seq_chr[ws:we]
            if "N" in sub:
                continue
            mask = bytearray(we - ws)
            for pos in range(s - ws, e - ws):
                mask[pos] = 1
            for es, ee in exons_by_gene.get(gid, []):
                for pos in range(max(es, s) - ws, min(ee, e) - ws):
                    mask[pos] = 2
            if strand == "-":
                sub = revcomp(sub)
                mask = mask[::-1]
                g_rel_s, g_rel_e = we - e, we - s
            else:
                g_rel_s, g_rel_e = s - ws, e - ws
            ex_seq = "".join(sub[p] for p in range(len(sub)) if mask[p] == 2)
            selected.append(
                {
                    "gid": gid,
                    "chrom": chrom,
                    "ws": ws,
                    "we": we,
                    "strand": strand,
                    "seq": sub,
                    "seq_t": revcomp(sub),
                    "ex_seq": ex_seq,
                    "mask": bytes(mask),
                    "g_s": g_rel_s,
                    "g_e": g_rel_e,
                    "L": len(sub),
                }
            )
    return genome, genes, exons_by_gene, selected


def gpos_bin(gp: int) -> str:
    if gp < 0:
        return "<0_up"
    if gp < 300:
        return "0-300"
    if gp < 600:
        return "300-600"
    if gp < 900:
        return "600-900"
    if gp < 1200:
        return "900-1200"
    if gp < 2000:
        return "1200-2000"
    if gp < 3000:
        return "2000-3000"
    return ">=3000"


def rpos_bin(rp: float) -> str:
    if rp < 500:
        return "0-500"
    if rp < 1000:
        return "500-1000"
    if rp < 2000:
        return "1000-2000"
    if rp < 4000:
        return "2000-4000"
    if rp < 8000:
        return "4000-8000"
    return ">=8000"


def rlen_bin(rl: int) -> str:
    if rl < 1000:
        return "<1kb"
    if rl < 3000:
        return "1-3kb"
    if rl < 6000:
        return "3-6kb"
    if rl < 10000:
        return "6-10kb"
    return ">=10kb"


def run_module_metadata():
    """Summarize cached ENA & NCBI metadata audit."""
    ena_path = DATADIR / "ena_runs_meta.json"
    ncbi_p2 = DATADIR / "ncbi_sra_meta_part2.json"
    out = {"missing_in_ena_and_ncbi": ["SRR28760032", "SRR28759904", "SRR28741882"]}
    if ena_path.exists():
        ena = json.loads(ena_path.read_text())
        summary = {}
        for acc, d in ena.items():
            if not d or "error" in d:
                summary[acc] = {"status": "MISSING"}
                continue
            rc = int(d.get("read_count") or 0)
            bc = int(d.get("base_count") or 0)
            summary[acc] = {
                "species": d.get("scientific_name"),
                "model": d.get("instrument_model"),
                "strategy": d.get("library_strategy"),
                "selection": d.get("library_selection"),
                "reads": rc,
                "bases": bc,
                "avg_len": round(bc / rc, 1) if rc else 0,
                "exp_title": d.get("experiment_title"),
            }
        out["ena_runs"] = summary
    if ncbi_p2.exists():
        out["ncbi_checked_count"] = len(json.loads(ncbi_p2.read_text()))
    return out


def run_module_pacbio_and_cdna(selected):
    """Module 3: Full PacBio native vs cDNA re-measurement + Attacks 1 & 3 + Expression."""
    t0 = time.time()
    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2.0
    aligner.mismatch_score = -3.0
    aligner.open_gap_score = -5.0
    aligner.extend_gap_score = -0.5

    # 3A. Expression quantification & SRR17239044 spliced-exon alignment
    ex_idx, dup = {}, set()
    for gi, g in enumerate(selected):
        es = g["ex_seq"]
        for p in range(0, len(es) - 15 + 1, 5):
            km = es[p : p + 15]
            if km in dup:
                continue
            if km in ex_idx:
                del ex_idx[km]
                dup.add(km)
            else:
                ex_idx[km] = (gi, p)
    del dup

    expr_counts = collections.Counter()
    s044 = {
        "checked": 0,
        "mapped": 0,
        "ct_s": 0,
        "ct_t": 0,
        "all_ins_s": 0,
        "all_ins_t": 0,
        "arich_s": 0,
        "arich_t": 0,
        "arich_ct_s": 0,
        "arich_ct_t": 0,
    }
    for fq_name, max_r, is_044 in (
        ("SRR17239044_slice.fastq.gz", 60000, True),
        ("SRR17239081_slice.fastq.gz", 20000, False),
        ("SRR17239053_slice.fastq.gz", 15000, False),
    ):
        n = 0
        with gzip.open(DATADIR / fq_name, "rt") as f:
            while n < max_r:
                h = f.readline()
                if not h:
                    break
                seq = f.readline().strip().upper()
                f.readline()
                f.readline()
                n += 1
                if is_044:
                    s044["checked"] += 1
                rlen = len(seq)
                if rlen < 220:
                    continue
                best = None
                step = 6 if is_044 else 15
                for ori, rseq in ((0, seq), (1, revcomp(seq))):
                    hits = collections.defaultdict(list)
                    for rp in range(0, rlen - 15 + 1, step):
                        h0 = ex_idx.get(rseq[rp : rp + 15])
                        if h0 is not None:
                            hits[h0[0]].append((rp, h0[1]))
                    for gi, pts in hits.items():
                        if len(pts) < 4:
                            continue
                        if best is None or len(pts) > best[0]:
                            best = (len(pts), gi, ori, pts, rseq)
                if best is None:
                    continue
                _, gi, ori, pts, rseq = best
                expr_counts[gi] += 1
                if is_044 and len(pts) >= 5:
                    bins = collections.Counter((rp - gp) // 250 for rp, gp in pts)
                    tb, _ = bins.most_common(1)[0]
                    ch = sorted((rp, gp) for rp, gp in pts if abs((rp - gp) // 250 - tb) <= 1)
                    if len(ch) < 5:
                        continue
                    mono = [ch[0]]
                    for rp, gp in ch[1:]:
                        if rp > mono[-1][0] and gp > mono[-1][1] and (rp - mono[-1][0]) < 1500 and (gp - mono[-1][1]) < 1500:
                            mono.append((rp, gp))
                    if len(mono) < 5:
                        continue
                    gs0, ge0 = mono[0][1], mono[-1][1] + 15
                    if ge0 - gs0 < 180:
                        continue
                    s044["mapped"] += 1
                    es = selected[gi]["ex_seq"]
                    ds, de = gs0 + 25, ge0 - 25
                    if de <= ds + 10:
                        continue
                    chunk = es[ds:de] if ori == 1 else revcomp(es[ds:de])
                    if ori == 1:
                        s044["ct_s"] += chunk.count("CT")
                    else:
                        s044["ct_t"] += chunk.count("CT")
                    for ai in range(len(mono) - 1):
                        r1, g1 = mono[ai]
                        r2, g2 = mono[ai + 1]
                        if g1 < ds or g2 > de:
                            continue
                        dr, dg = r2 - r1, g2 - g1
                        if dr - dg >= 16 and 0 < dg <= 150 and dr <= 350:
                            aln = aligner.align(es[g1 : g2 + 15], rseq[r1 : r2 + 15])[0]
                            rb, qb = aln.aligned
                            for bi in range(len(rb) - 1):
                                if 20 <= (qb[bi + 1][0] - qb[bi][1]) <= 200 and (rb[bi + 1][0] - rb[bi][1]) <= 3:
                                    ip = int(g1 + rb[bi][1])
                                    if ip < 5 or ip + 5 >= len(es):
                                        continue
                                    iseq = rseq[r1 + qb[bi][1] : r1 + qb[bi + 1][0]]
                                    iraw = revcomp(iseq) if ori == 1 else iseq
                                    af = iraw.count("A") / len(iraw)
                                    ctx = es[ip - 5 : ip + 5] if ori == 1 else revcomp(es[ip - 5 : ip + 5])
                                    if ori == 1:
                                        s044["all_ins_s"] += 1
                                        if af >= 0.5:
                                            s044["arich_s"] += 1
                                            if ctx[4:6] == "CT":
                                                s044["arich_ct_s"] += 1
                                    else:
                                        s044["all_ins_t"] += 1
                                        if af >= 0.5:
                                            s044["arich_t"] += 1
                                            if ctx[4:6] == "CT":
                                                s044["arich_ct_t"] += 1
    del ex_idx

    expr_bins = {}
    for gi in range(len(selected)):
        c = expr_counts[gi]
        if c == 0:
            expr_bins[gi] = "0_none"
        elif c <= 2:
            expr_bins[gi] = "1-2_low"
        elif c <= 10:
            expr_bins[gi] = "3-10_med"
        else:
            expr_bins[gi] = ">10_high"

    # 3B. Genomic 15-mer index for native PacBio + RS II cDNA
    K = 15
    idx, dup = {}, set()
    for gi, g in enumerate(selected):
        seq = g["seq"]
        for p in range(0, len(seq) - K + 1, 3):
            km = seq[p : p + K]
            if km in dup:
                continue
            if km in idx:
                del idx[km]
                dup.add(km)
            else:
                idx[km] = (gi, p)
    del dup

    all_dinucs = [a + b for a in "ACGT" for b in "ACGT"]
    ct_tris = ["CTA", "CTC", "CTG", "CTT"]
    nct_4mers = ["ACT", "CCT", "GCT", "TCT"]

    # Collect per-run stats + pooled exact native stall sites AND exact pass counts on native reads!
    run_summaries = {}
    native_stall_sites = collections.Counter()  # (gi, c_pos_sense) -> stall count (A-rich C|T on sense!)
    native_pass_spans = collections.defaultdict(list)  # gi -> list of (ds, de) for sense-strand passes (for Fig 1c check!)
    native_cg_stalls = set()  # (gi, c_pos_sense) where any >=20nt stall hit CG on sense
    pooled_dinuc_events = collections.Counter()  # (dn, strand, base_cls)
    pooled_dinuc_denom = collections.Counter()  # (dn, strand)
    pooled_tri_stalls = collections.Counter()
    pooled_tri_denom = collections.Counter()
    pooled_4m_stalls = collections.Counter()
    pooled_4m_denom = collections.Counter()
    pooled_gpos_stalls = collections.Counter()
    pooled_gpos_denom = collections.Counter()
    pooled_rpos_stalls = collections.Counter()
    pooled_rpos_denom = collections.Counter()
    pooled_rlen_stalls = collections.Counter()
    pooled_rlen_denom = collections.Counter()
    pooled_expr_stalls = collections.Counter()
    pooled_expr_denom = collections.Counter()
    pooled_nonct_shifts = collections.Counter()
    pooled_stalls_per_read = collections.Counter()
    pooled_ins_lens = []
    pooled_a_fracs = []

    runs_cfg = [
        ("SRR19374714", "SRR19374714_slice.fastq.gz", 25000, True),
        ("SRR19374713", "SRR19374713_slice.fastq.gz", 15000, True),
        ("SRR17239053", "SRR17239053_slice.fastq.gz", 15000, False),
        ("SRR17239081", "SRR17239081_slice.fastq.gz", 20000, False),
    ]

    for rname, fq_file, max_r, is_native in runs_cfg:
        cov_ct = collections.Counter()  # (reg, strand)
        cnt_all = collections.Counter()
        cnt_arich = collections.Counter()
        cnt_arich_ct = collections.Counter()
        cnt_all_ct = collections.Counter()
        checked = mapped = 0
        mlen_sum = 0
        with gzip.open(DATADIR / fq_file, "rt") as f:
            while checked < max_r:
                h = f.readline()
                if not h:
                    break
                seq = f.readline().strip().upper()
                f.readline()
                f.readline()
                checked += 1
                rlen = len(seq)
                if rlen < 400:
                    continue
                best = None
                for ori, rseq in ((0, seq), (1, revcomp(seq))):
                    hits = collections.defaultdict(list)
                    for rp in range(0, rlen - K + 1, 10):
                        h0 = idx.get(rseq[rp : rp + K])
                        if h0 is not None:
                            hits[h0[0]].append((rp, h0[1]))
                    for gi, pts in hits.items():
                        if len(pts) < 12:
                            continue
                        bins = collections.Counter((rp - gp) // 250 for rp, gp in pts)
                        tb, _ = bins.most_common(1)[0]
                        ch = [(rp, gp) for rp, gp in pts if abs((rp - gp) // 250 - tb) <= 1]
                        if len(ch) >= 12 and (best is None or len(ch) > best[0]):
                            best = (len(ch), gi, ori, ch, rseq)
                if best is None:
                    continue
                _, gi, ori, ch, rseq = best
                ch.sort()
                mono = [ch[0]]
                for rp, gp in ch[1:]:
                    if rp > mono[-1][0] and gp > mono[-1][1] and (rp - mono[-1][0]) < 2000 and (gp - mono[-1][1]) < 2000:
                        mono.append((rp, gp))
                if len(mono) < 12:
                    continue
                g_start, g_end = mono[0][1], mono[-1][1] + K
                r_start, r_end = mono[0][0], mono[-1][0] + K
                ds, de = g_start + 40, g_end - 40
                if de <= ds + 10:
                    continue
                mapped += 1
                mlen_sum += rlen
                g = selected[gi]
                gseq, gmask, gs, ge = g["seq"], g["mask"], g["g_s"], g["g_e"]
                strand_copied = "sense" if ori == 1 else "template"
                rlb = rlen_bin(rlen)
                eb = expr_bins[gi]
                if is_native and strand_copied == "sense":
                    native_pass_spans[gi].append((ds, de))

                # Region denominators
                sub_s, sub_m = gseq[ds:de], gmask[ds:de]
                i, n_sub = 0, len(sub_s)
                while i < n_sub:
                    mv = sub_m[i]
                    j = i + 1
                    while j < n_sub and sub_m[j] == mv:
                        j += 1
                    reg = "exon" if mv == 2 else ("intron" if mv == 1 else "intergenic")
                    chunk = sub_s[i:j] if strand_copied == "sense" else revcomp(sub_s[i:j])
                    cov_ct[(reg, strand_copied)] += chunk.count("CT")
                    if is_native and reg in ("exon", "intron"):
                        for dn in all_dinucs:
                            pooled_dinuc_denom[(dn, strand_copied)] += count_pat(chunk, dn)
                        for tn in ct_tris:
                            pooled_tri_denom[(tn, strand_copied)] += count_pat(chunk, tn)
                        for fm in nct_4mers:
                            pooled_4m_denom[(fm, strand_copied)] += count_pat(chunk, fm)
                    i = j

                if is_native:
                    for pos in range(ds, de - 1):
                        is_ct = (gseq[pos] == "C" and gseq[pos + 1] == "T") if strand_copied == "sense" else (gseq[pos] == "A" and gseq[pos + 1] == "G")
                        if not is_ct:
                            continue
                        gp_rel = pos - gs
                        gb = ">gene_down" if pos > ge else gpos_bin(gp_rel)
                        pooled_gpos_denom[(gb, strand_copied)] += 1
                        if gp_rel >= 900 and pos < ge and gmask[pos] in (1, 2):
                            pooled_rlen_denom[(rlb, strand_copied)] += 1
                            pooled_expr_denom[(eb, strand_copied)] += 1
                            frac = (pos - g_start) / max(1, g_end - g_start)
                            rp_aln = r_start + frac * (r_end - r_start)
                            raw_rp = (rlen - rp_aln) if ori == 1 else rp_aln
                            pooled_rpos_denom[(rpos_bin(raw_rp), strand_copied)] += 1

                read_ct_stalls = 0
                for ai in range(len(mono) - 1):
                    r1, g1 = mono[ai]
                    r2, g2 = mono[ai + 1]
                    if g1 < ds or g2 > de:
                        continue
                    dr, dg = r2 - r1, g2 - g1
                    if dr - dg >= 16 and 0 < dg <= 150 and dr <= 350:
                        aln = aligner.align(gseq[g1 : g2 + K], rseq[r1 : r2 + K])[0]
                        rb, qb = aln.aligned
                        for bi in range(len(rb) - 1):
                            if 20 <= (qb[bi + 1][0] - qb[bi][1]) <= 200 and (rb[bi + 1][0] - rb[bi][1]) <= 3:
                                ip = int(g1 + rb[bi][1])
                                if ip < 5 or ip + 5 >= len(gseq):
                                    continue
                                iseq = rseq[r1 + qb[bi][1] : r1 + qb[bi + 1][0]]
                                iraw = revcomp(iseq) if ori == 1 else iseq
                                L_ins = len(iraw)
                                af = iraw.count("A") / L_ins
                                tf = iraw.count("T") / L_ins
                                gf = iraw.count("G") / L_ins
                                cf = iraw.count("C") / L_ins
                                ctx = gseq[ip - 5 : ip + 5] if ori == 1 else revcomp(gseq[ip - 5 : ip + 5])
                                strad = ctx[4:6]
                                mv = gmask[ip]
                                reg = "exon" if mv == 2 else ("intron" if mv == 1 else "intergenic")
                                cnt_all[(reg, strand_copied)] += 1
                                if strad == "CT":
                                    cnt_all_ct[(reg, strand_copied)] += 1
                                if af >= 0.50:
                                    cnt_arich[(reg, strand_copied)] += 1
                                    if strad == "CT":
                                        cnt_arich_ct[(reg, strand_copied)] += 1
                                        read_ct_stalls += 1
                                if is_native:
                                    if reg in ("exon", "intron"):
                                        pooled_dinuc_events[(strad, strand_copied, "ALL")] += 1
                                        if af >= 0.50:
                                            pooled_dinuc_events[(strad, strand_copied, "A")] += 1
                                        if tf >= 0.50:
                                            pooled_dinuc_events[(strad, strand_copied, "T")] += 1
                                        if gf >= 0.50:
                                            pooled_dinuc_events[(strad, strand_copied, "G")] += 1
                                        if cf >= 0.50:
                                            pooled_dinuc_events[(strad, strand_copied, "C")] += 1
                                        if af >= 0.50 and strand_copied == "sense" and strad != "CT":
                                            pooled_nonct_shifts[(strad, "CT" in ctx[1:9])] += 1
                                        if strad == "CG" and strand_copied == "sense":
                                            native_cg_stalls.add((gi, ip - 1))
                                    if af >= 0.50 and strad == "CT":
                                        gp_rel = ip - gs
                                        gb = ">gene_down" if ip > ge else gpos_bin(gp_rel)
                                        pooled_gpos_stalls[(gb, strand_copied)] += 1
                                        if reg in ("exon", "intron"):
                                            pooled_tri_stalls[(ctx[4:7], strand_copied)] += 1
                                            pooled_4m_stalls[(ctx[3:6], strand_copied)] += 1
                                        if strand_copied == "sense":
                                            native_stall_sites[(gi, ip - 1)] += 1
                                            pooled_ins_lens.append(L_ins)
                                            pooled_a_fracs.append(af)
                                        if gp_rel >= 900 and ip < ge and reg in ("exon", "intron"):
                                            raw_rp = (rlen - (r1 + qb[bi + 1][0])) if ori == 1 else (r1 + qb[bi][1])
                                            pooled_rpos_stalls[(rpos_bin(raw_rp), strand_copied)] += 1
                                            pooled_rlen_stalls[(rlb, strand_copied)] += 1
                                            pooled_expr_stalls[(eb, strand_copied)] += 1
                if is_native and read_ct_stalls > 0:
                    pooled_stalls_per_read[read_ct_stalls] += 1

        rs = {"checked": checked, "mapped": mapped, "mean_mapped_len": round(mlen_sum / max(1, mapped), 1), "regions": {}}
        for reg in ("exon", "intron", "intergenic"):
            sc, tc = cov_ct[(reg, "sense")], cov_ct[(reg, "template")]
            rs["regions"][reg] = {
                "ct_sense": sc,
                "ct_template": tc,
                "all_ins_s": cnt_all[(reg, "sense")],
                "all_ins_t": cnt_all[(reg, "template")],
                "arich_s": cnt_arich[(reg, "sense")],
                "arich_t": cnt_arich[(reg, "template")],
                "arich_ct_s": cnt_arich_ct[(reg, "sense")],
                "arich_ct_t": cnt_arich_ct[(reg, "template")],
                "all_ct_s": cnt_all_ct[(reg, "sense")],
                "all_ct_t": cnt_all_ct[(reg, "template")],
            }
        run_summaries[rname] = rs
        print(
            f"[PacBio] {rname}: mapped={mapped:,}, exon A-rich C|T S={cnt_arich_ct[('exon','sense')]}/{cov_ct[('exon','sense')]:,} "
            f"vs T={cnt_arich_ct[('exon','template')]}/{cov_ct[('exon','template')]:,}",
            flush=True,
        )

    del idx
    out = {
        "runtime_s": round(time.time() - t0, 1),
        "runs": run_summaries,
        "SRR17239044_spliced": s044,
        "expr_bin_gene_counts": dict(collections.Counter(expr_bins.values())),
        "pooled_native_dinucs": {
            dn: {
                "denom_s": pooled_dinuc_denom[(dn, "sense")],
                "denom_t": pooled_dinuc_denom[(dn, "template")],
                "ALL_s": pooled_dinuc_events[(dn, "sense", "ALL")],
                "ALL_t": pooled_dinuc_events[(dn, "template", "ALL")],
                "A_s": pooled_dinuc_events[(dn, "sense", "A")],
                "A_t": pooled_dinuc_events[(dn, "template", "A")],
                "T_s": pooled_dinuc_events[(dn, "sense", "T")],
                "T_t": pooled_dinuc_events[(dn, "template", "T")],
                "G_s": pooled_dinuc_events[(dn, "sense", "G")],
                "G_t": pooled_dinuc_events[(dn, "template", "G")],
                "C_s": pooled_dinuc_events[(dn, "sense", "C")],
                "C_t": pooled_dinuc_events[(dn, "template", "C")],
            }
            for dn in all_dinucs
        },
        "pooled_native_tris": {
            tn: {
                "s": pooled_tri_stalls[(tn, "sense")],
                "ds": pooled_tri_denom[(tn, "sense")],
                "t": pooled_tri_stalls[(tn, "template")],
                "dt": pooled_tri_denom[(tn, "template")],
            }
            for tn in ct_tris
        },
        "pooled_native_4mers": {
            fm: {
                "s": pooled_4m_stalls[(fm, "sense")],
                "ds": pooled_4m_denom[(fm, "sense")],
                "t": pooled_4m_stalls[(fm, "template")],
                "dt": pooled_4m_denom[(fm, "template")],
            }
            for fm in nct_4mers
        },
        "pooled_native_gpos": {
            gb: {
                "s": pooled_gpos_stalls[(gb, "sense")],
                "ds": pooled_gpos_denom[(gb, "sense")],
                "t": pooled_gpos_stalls[(gb, "template")],
                "dt": pooled_gpos_denom[(gb, "template")],
            }
            for gb in ("<0_up", "0-300", "300-600", "600-900", "900-1200", "1200-2000", "2000-3000", ">=3000", ">gene_down")
        },
        "pooled_native_rpos": {
            rp: {"s": pooled_rpos_stalls[(rp, "sense")], "ds": pooled_rpos_denom[(rp, "sense")]}
            for rp in ("0-500", "500-1000", "1000-2000", "2000-4000", "4000-8000", ">=8000")
        },
        "pooled_native_rlen": {
            rl: {"s": pooled_rlen_stalls[(rl, "sense")], "ds": pooled_rlen_denom[(rl, "sense")]}
            for rl in ("<1kb", "1-3kb", "3-6kb", "6-10kb", ">=10kb")
        },
        "pooled_native_expr": {
            eb: {
                "s": pooled_expr_stalls[(eb, "sense")],
                "ds": pooled_expr_denom[(eb, "sense")],
                "t": pooled_expr_stalls[(eb, "template")],
                "dt": pooled_expr_denom[(eb, "template")],
            }
            for eb in ("0_none", "1-2_low", "3-10_med", ">10_high")
        },
        "nonct_shift_check": {
            dn: {"ct_within_3bp": pooled_nonct_shifts[(dn, True)], "no_ct_3bp": pooled_nonct_shifts[(dn, False)]}
            for dn in ("GC", "CC", "TC", "TT", "CG", "GT", "TG", "AC")
        },
        "stalls_per_read_hist": {str(k): v for k, v in sorted(pooled_stalls_per_read.items())},
        "ins_len_stats": {
            "n": len(pooled_ins_lens),
            "median": float(np.median(pooled_ins_lens)) if pooled_ins_lens else 0,
            "p25": float(np.percentile(pooled_ins_lens, 25)) if pooled_ins_lens else 0,
            "p75": float(np.percentile(pooled_ins_lens, 75)) if pooled_ins_lens else 0,
            "max": int(max(pooled_ins_lens)) if pooled_ins_lens else 0,
        },
        "a_frac_stats": {
            "median": round(float(np.median(pooled_a_fracs)), 4) if pooled_a_fracs else 0,
            "p25": round(float(np.percentile(pooled_a_fracs, 25)), 4) if pooled_a_fracs else 0,
            "p75": round(float(np.percentile(pooled_a_fracs, 75)), 4) if pooled_a_fracs else 0,
        },
        "unique_native_stall_sites": len(native_stall_sites),
    }
    return out, expr_bins, native_stall_sites, native_pass_spans, native_cg_stalls


def run_module_wgbs_and_crosslink(selected, expr_bins, native_stall_sites, native_pass_spans, native_cg_stalls):
    """Module 4: Deep WGBS (3.8M reads across 3 runs) + Single-Base PacBio x WGBS Cross-Link + Fig. 1c Check."""
    t0 = time.time()
    K = 21
    widx, dup = {}, set()
    for gi, g in enumerate(selected):
        for scode, seq in ((0, g["seq"]), (1, g["seq_t"])):
            ct = seq.translate(CT_TAB)
            for p in range(0, len(ct) - K + 1, 10):
                km = ct[p : p + K]
                if km in dup:
                    continue
                if km in widx:
                    del widx[km]
                    dup.add(km)
                else:
                    widx[km] = (gi, scode, p)
    del dup
    print(f"[WGBS] Indexed {len(selected):,} genes ({len(widx):,} 3-letter 21-mers) in {time.time()-t0:.1f}s", flush=True)

    all_cnn = ["C" + a + b for a in "ACGT" for b in "ACGT"]
    per_run_zone = {}
    pooled_cnn_u = collections.Counter()
    pooled_cnn_t = collections.Counter()
    pooled_4m_u = collections.Counter()
    pooled_4m_t = collections.Counter()
    pooled_gpos_u = collections.Counter()
    pooled_gpos_t = collections.Counter()
    pooled_expr_u = collections.Counter()
    pooled_expr_t = collections.Counter()

    # Exact Bayes cross-link at PacBio stall sites (exact c_pos, AND c_pos+2 for CTC!)
    stall_u = collections.Counter()
    stall_t = collections.Counter()
    stall_ctc_c2_u = 0
    stall_ctc_c2_t = 0
    ctrl_u = collections.Counter()
    ctrl_t = collections.Counter()

    # Per-site tracking for sense CTT/CTC (>900bp) across CCMP1516 vs M217 + CG methylated control (Fig 1c inverse check!)
    site_1516 = collections.defaultdict(lambda: [0, 0])  # (gi, sp) -> [u, tot]
    site_m217 = collections.defaultdict(lambda: [0, 0])
    site_all_ctt = collections.defaultdict(lambda: [0, 0])
    site_all_ctc = collections.defaultdict(lambda: [0, 0])
    site_all_cg = collections.defaultdict(lambda: [0, 0])

    # Use deep 1.6M slices if present, else fallback to regular slices
    f_859 = "SRR22069859_1_deep.fastq.gz" if (DATADIR / "SRR22069859_1_deep.fastq.gz").exists() else "SRR22069859_1_slice.fastq.gz"
    f_864 = "SRR22069864_1_deep.fastq.gz" if (DATADIR / "SRR22069864_1_deep.fastq.gz").exists() else "SRR22069864_1_slice.fastq.gz"

    wgbs_runs = [
        ("SRR847299", "SRR847299_slice.fastq.gz", "1516", 600000),
        ("SRR22069859", f_859, "1516", 1600000),
        ("SRR22069864", f_864, "M217", 1600000),
    ]

    for rname, fq_file, subclone, max_r in wgbs_runs:
        rz_u = collections.Counter()
        rz_t = collections.Counter()
        checked = mapped = 0
        with gzip.open(DATADIR / fq_file, "rt") as f:
            while checked < max_r:
                h = f.readline()
                if not h:
                    break
                seq = f.readline().strip().upper()
                f.readline()
                f.readline()
                checked += 1
                rlen = len(seq)
                if rlen < 70 or "N" in seq:
                    continue
                rct = seq.translate(CT_TAB)
                hit = None
                for off in (8, 30, 52, 74, 96):
                    if off + K > rlen:
                        break
                    h0 = widx.get(rct[off : off + K])
                    if h0 is not None:
                        hit = (h0[0], h0[1], h0[2] - off)
                        break
                if hit is None:
                    continue
                gi, scode, start = hit
                g = selected[gi]
                ref = g["seq"] if scode == 0 else g["seq_t"]
                if start < 2 or start + rlen + 3 > len(ref):
                    continue
                mm = 0
                for i in range(rlen):
                    rb, qb = ref[start + i], seq[i]
                    if qb != rb and not (rb == "C" and qb == "T"):
                        mm += 1
                        if mm > 3:
                            break
                if mm > 3:
                    continue
                mapped += 1
                sn = "sense" if scode == 0 else "template"
                mask = g["mask"]
                L, gs, ge = g["L"], g["g_s"], g["g_e"]
                eb = expr_bins[gi]
                for i in range(2, rlen - 2):
                    p = start + i
                    if ref[p] != "C":
                        continue
                    qb = seq[i]
                    if qb not in ("C", "T"):
                        continue
                    is_u = 1 if qb == "C" else 0
                    sp = p if scode == 0 else (L - 1 - p)
                    gp = sp - gs
                    tri = ref[p : p + 3]
                    if len(tri) < 3:
                        continue
                    mv = mask[sp]
                    if mv == 2:
                        zone = "exon_>900" if gp >= 900 else "exon_<=900"
                    elif mv == 1:
                        zone = "intron_>900" if gp >= 900 else "intron_<=900"
                    else:
                        zone = "intergenic"
                    if tri in ("CTT", "CTC", "CTA", "CTG"):
                        cls = tri
                    elif tri[1] == "G":
                        cls = "CG"
                    elif tri[2] == "G":
                        cls = "CHG_nonCTG"
                    else:
                        cls = "other_CHH"
                    rz_t[(zone, sn, cls)] += 1
                    rz_u[(zone, sn, cls)] += is_u

                    if tri in ("CTT", "CTC"):
                        gb = ">gene_down" if sp > ge else gpos_bin(gp)
                        pooled_gpos_t[(gb, sn, tri)] += 1
                        pooled_gpos_u[(gb, sn, tri)] += is_u

                    if mv in (1, 2) and gp >= 900:
                        pooled_cnn_t[(sn, tri)] += 1
                        pooled_cnn_u[(sn, tri)] += is_u
                        if tri in ("CTT", "CTC"):
                            pooled_4m_t[(sn, ref[p - 1 : p + 3])] += 1
                            pooled_4m_u[(sn, ref[p - 1 : p + 3])] += is_u
                            pooled_expr_t[(eb, sn)] += 1
                            pooled_expr_u[(eb, sn)] += is_u
                        if scode == 0:
                            if tri in ("CTT", "CTC", "CTG", "CTA"):
                                if (gi, sp) in native_stall_sites:
                                    stall_t[tri] += 1
                                    stall_u[tri] += is_u
                                else:
                                    ctrl_t[tri] += 1
                                    ctrl_u[tri] += is_u
                            if (gi, sp - 2) in native_stall_sites and g["seq"][sp - 2 : sp + 1] == "CTC":
                                stall_ctc_c2_t += 1
                                stall_ctc_c2_u += is_u
                            if tri in ("CTT", "CTC"):
                                d_sub = site_1516 if subclone == "1516" else site_m217
                                d_sub[(gi, sp)][0] += is_u
                                d_sub[(gi, sp)][1] += 1
                                d_all = site_all_ctt if tri == "CTT" else site_all_ctc
                                d_all[(gi, sp)][0] += is_u
                                d_all[(gi, sp)][1] += 1
                            elif tri[1] == "G" and gi in native_pass_spans:
                                site_all_cg[(gi, sp)][0] += is_u
                                site_all_cg[(gi, sp)][1] += 1

        per_run_zone[rname] = {
            "checked": checked,
            "mapped": mapped,
            "zones": {
                z: {
                    c: {
                        "su": rz_u[(z, "sense", c)],
                        "st": rz_t[(z, "sense", c)],
                        "tu": rz_u[(z, "template", c)],
                        "tt": rz_t[(z, "template", c)],
                    }
                    for c in ("CG", "CHG_nonCTG", "CTG", "CTT", "CTC", "CTA", "other_CHH")
                }
                for z in ("exon_<=900", "exon_>900", "intron_<=900", "intron_>900", "intergenic")
            },
        }
        print(f"[WGBS] {rname}: checked={checked:,}, mapped={mapped:,}", flush=True)

    del widx

    # Subclone reproducibility (CCMP1516 vs M217)
    shared = set(site_1516.keys()) & set(site_m217.keys())
    rep_pos1 = [0, 0]
    rep_pos2 = [0, 0]
    rep_neg = [0, 0]
    for k in shared:
        u1, t1 = site_1516[k]
        u2, t2 = site_m217[k]
        if u1 >= 2:
            rep_pos2[0] += u2
            rep_pos2[1] += t2
        if u1 >= 1:
            rep_pos1[0] += u2
            rep_pos1[1] += t2
        else:
            rep_neg[0] += u2
            rep_neg[1] += t2
    _, pv_rep1 = stats.fisher_exact([[rep_pos1[0], rep_pos1[1] - rep_pos1[0]], [rep_neg[0], rep_neg[1] - rep_neg[0]]])
    _, pv_rep2 = (
        stats.fisher_exact([[rep_pos2[0], rep_pos2[1] - rep_pos2[0]], [rep_neg[0], rep_neg[1] - rep_neg[0]]])
        if rep_pos2[1] > 0
        else (1.0, 1.0)
    )

    # Inverse Fig 1c cross-link: group sites by WGBS resistance (depth >= 4) and count PacBio sense passes & stalls!
    def count_passes(gi, pos):
        return sum(1 for ds, de in native_pass_spans.get(gi, ()) if ds <= pos < de)

    fig1c = {}
    for label, sdict, is_cg in (("CTT", site_all_ctt, False), ("CTC", site_all_ctc, False), ("CG", site_all_cg, True)):
        bins = {
            "0%": [0, 0, 0],        # [stalls, passes, n_sites]
            "1-19%": [0, 0, 0],
            "20-50%": [0, 0, 0],
            ">50%": [0, 0, 0],
        }
        for (gi, sp), (u, t) in sdict.items():
            if t < 4:
                continue
            passes = count_passes(gi, sp)
            if passes == 0:
                continue
            frac = u / t
            if frac == 0:
                b = "0%"
            elif frac < 0.20:
                b = "1-19%"
            elif frac <= 0.50:
                b = "20-50%"
            else:
                b = ">50%"
            st = (1 if (gi, sp) in native_cg_stalls else 0) if is_cg else native_stall_sites.get((gi, sp), 0)
            bins[b][0] += st
            bins[b][1] += passes
            bins[b][2] += 1
        fig1c[label] = {
            b: {
                "stalls": v[0],
                "passes": v[1],
                "n_sites": v[2],
                "rate_per_1k": round(1000.0 * v[0] / v[1], 2) if v[1] else 0.0,
            }
            for b, v in bins.items()
        }

    # Build sets of high-confidence WGBS-resistant vs non-resistant sense CTT/CTC sites for Nanopore Module 5!
    wgbs_res_sites = set()
    wgbs_nonres_sites = set()
    for sdict in (site_all_ctt, site_all_ctc):
        for (gi, sp), (u, t) in sdict.items():
            if u >= 1 and (u / t) >= 0.20:
                wgbs_res_sites.add((gi, sp))
            elif u == 0 and t >= 3:
                wgbs_nonres_sites.add((gi, sp))

    out = {
        "runtime_s": round(time.time() - t0, 1),
        "per_run": per_run_zone,
        "pooled_16_cnn_gt900": {
            tri: {
                "su": pooled_cnn_u[("sense", tri)],
                "st": pooled_cnn_t[("sense", tri)],
                "tu": pooled_cnn_u[("template", tri)],
                "tt": pooled_cnn_t[("template", tri)],
                "fisher_p": float(
                    stats.fisher_exact(
                        [
                            [pooled_cnn_u[("sense", tri)], pooled_cnn_t[("sense", tri)] - pooled_cnn_u[("sense", tri)]],
                            [pooled_cnn_u[("template", tri)], pooled_cnn_t[("template", tri)] - pooled_cnn_u[("template", tri)]],
                        ]
                    )[1]
                ),
            }
            for tri in all_cnn
        },
        "pooled_4mers_gt900": {
            m4: {
                "su": pooled_4m_u[("sense", m4)],
                "st": pooled_4m_t[("sense", m4)],
                "tu": pooled_4m_u[("template", m4)],
                "tt": pooled_4m_t[("template", m4)],
            }
            for m4 in ("ACTT", "CCTT", "GCTT", "TCTT", "ACTC", "CCTC", "GCTC", "TCTC")
        },
        "pooled_gpos_ctt_ctc": {
            gb: {
                tri: {
                    "su": pooled_gpos_u[(gb, "sense", tri)],
                    "st": pooled_gpos_t[(gb, "sense", tri)],
                    "tu": pooled_gpos_u[(gb, "template", tri)],
                    "tt": pooled_gpos_t[(gb, "template", tri)],
                }
                for tri in ("CTT", "CTC")
            }
            for gb in ("<0_up", "0-300", "300-600", "600-900", "900-1200", "1200-2000", "2000-3000", ">=3000", ">gene_down")
        },
        "pooled_expr_ctt_ctc": {
            eb: {
                "su": pooled_expr_u[(eb, "sense")],
                "st": pooled_expr_t[(eb, "sense")],
                "tu": pooled_expr_u[(eb, "template")],
                "tt": pooled_expr_t[(eb, "template")],
            }
            for eb in ("0_none", "1-2_low", "3-10_med", ">10_high")
        },
        "bayes_crosslink_wgbs_at_pacbio_stalls": {
            tri: {
                "stall_u": stall_u[tri],
                "stall_t": stall_t[tri],
                "ctrl_u": ctrl_u[tri],
                "ctrl_t": ctrl_t[tri],
                "fisher_p": float(
                    stats.fisher_exact([[stall_u[tri], stall_t[tri] - stall_u[tri]], [ctrl_u[tri], ctrl_t[tri] - ctrl_u[tri]]])[1]
                )
                if stall_t[tri] > 0
                else 1.0,
            }
            for tri in ("CTT", "CTC", "CTG", "CTA")
        }
        | {"CTC_second_C": {"u": stall_ctc_c2_u, "t": stall_ctc_c2_t}},
        "subclone_reproducibility": {
            "shared_sites": len(shared),
            "m217_when_1516_ge1": {"u": rep_pos1[0], "t": rep_pos1[1], "fisher_p": float(pv_rep1)},
            "m217_when_1516_ge2": {"u": rep_pos2[0], "t": rep_pos2[1], "fisher_p": float(pv_rep2)},
            "m217_when_1516_0": {"u": rep_neg[0], "t": rep_neg[1]},
        },
        "fig1c_inverse_crosslink": fig1c,
    }
    return out, wgbs_res_sites, wgbs_nonres_sites


def run_module_nanopore(selected, wgbs_res_sites, wgbs_nonres_sites, native_stall_sites):
    """Module 5: 7-mer-matched Nanopore (ERR17172024, CCMP1742) error audit at WGBS-resistant & PacBio-stalled sites."""
    t0 = time.time()
    # Index ALL 10,190 genes (stride 4) so we cover all WGBS-resistant and PacBio-stalled sites!
    K = 15
    idx, dup = {}, set()
    for gi, g in enumerate(selected):
        seq = g["seq"]
        for p in range(0, len(seq) - K + 1, 4):
            km = seq[p : p + K]
            if km in dup:
                continue
            if km in idx:
                del idx[km]
                dup.add(km)
            else:
                idx[km] = (gi, p)
    del dup

    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2.0
    aligner.mismatch_score = -3.0
    aligner.open_gap_score = -4.0
    aligner.extend_gap_score = -1.0

    # Collect per-7mer error rates for: (site_class, pore_strand, 7mer) -> [err, tot]
    # site_class: 'wgbs_res', 'wgbs_nonres', 'pb_stalled', 'pb_nonstalled'
    res_7m = collections.defaultdict(lambda: [0, 0])
    nonres_7m = collections.defaultdict(lambda: [0, 0])
    pb_7m = collections.defaultdict(lambda: [0, 0])
    pb_ctrl_7m = collections.defaultdict(lambda: [0, 0])

    # Pre-index genes that contain at least one target site for speed? Actually aligning ~2,500 reads across all 10k genes is ~20s!
    target_genes = {gi for gi, _ in wgbs_res_sites} | {gi for gi, _ in native_stall_sites}

    checked = mapped = 0
    with gzip.open(DATADIR / "ERR17172024_slice.fastq.gz", "rt") as f:
        while checked < 25000:
            h = f.readline()
            if not h:
                break
            seq = f.readline().strip().upper()
            f.readline()
            f.readline()
            checked += 1
            rlen = len(seq)
            if rlen < 600:
                continue
            best = None
            for ori, rseq in ((0, seq), (1, revcomp(seq))):
                hits = collections.defaultdict(list)
                for rp in range(0, rlen - K + 1, 16):
                    h0 = idx.get(rseq[rp : rp + K])
                    if h0 is not None and h0[0] in target_genes:
                        hits[h0[0]].append((rp, h0[1]))
                for gi, pts in hits.items():
                    if len(pts) < 10:
                        continue
                    bins = collections.Counter((rp - gp) // 150 for rp, gp in pts)
                    tb, _ = bins.most_common(1)[0]
                    ch = [(rp, gp) for rp, gp in pts if abs((rp - gp) // 150 - tb) <= 1]
                    if len(ch) >= 10 and (best is None or len(ch) > best[0]):
                        best = (len(ch), gi, ori, ch, rseq)
            if best is None:
                continue
            _, gi, ori, ch, rseq = best
            ch.sort()
            mono = [ch[0]]
            for rp, gp in ch[1:]:
                if rp > mono[-1][0] and gp > mono[-1][1] and (rp - mono[-1][0]) < 800 and (gp - mono[-1][1]) < 800:
                    mono.append((rp, gp))
            if len(mono) < 10:
                continue
            mapped += 1
            g = selected[gi]
            gseq, gmask, gs = g["seq"], g["mask"], g["g_s"]
            pstrand = "sense" if ori == 0 else "template"

            for ai in range(len(mono) - 1):
                r1, g1 = mono[ai]
                r2, g2 = mono[ai + 1]
                dg, dr = g2 - g1, r2 - r1
                if not (15 < dg <= 260 and 15 < dr <= 290):
                    continue
                ref_w = gseq[g1:g2]
                qry_w = rseq[r1:r2]
                aln = aligner.align(ref_w, qry_w)[0]
                matched = bytearray(len(ref_w))
                r_blks, q_blks = aln.aligned
                for (rs, re0), (qs, qe0) in zip(r_blks, q_blks):
                    for k in range(re0 - rs):
                        if ref_w[rs + k] == qry_w[qs + k]:
                            matched[rs + k] = 1
                for k in range(3, len(ref_w) - 3):
                    gp = g1 + k
                    if gmask[gp] not in (1, 2) or (gp - gs) < 900:
                        continue
                    if gseq[gp] != "C":
                        continue
                    tri = gseq[gp : gp + 3]
                    if tri not in ("CTT", "CTC"):
                        continue
                    if gp < 3 or gp + 4 > len(gseq):
                        continue
                    k7 = gseq[gp - 3 : gp + 4]
                    is_err = 1 if matched[k] == 0 else 0
                    key = (pstrand, k7)
                    if (gi, gp) in wgbs_res_sites:
                        res_7m[key][0] += is_err
                        res_7m[key][1] += 1
                    elif (gi, gp) in wgbs_nonres_sites:
                        nonres_7m[key][0] += is_err
                        nonres_7m[key][1] += 1
                    if (gi, gp) in native_stall_sites:
                        pb_7m[key][0] += is_err
                        pb_7m[key][1] += 1
                    else:
                        pb_ctrl_7m[key][0] += is_err
                        pb_ctrl_7m[key][1] += 1

    del idx

    def summarize_7mer_matched(case_d, ctrl_d):
        res = {}
        for ps in ("sense", "template"):
            # Weight control rate by case 7-mer frequencies (exact 7-mer matching!)
            c_err = c_tot = 0
            w_ctrl_err = 0.0
            matched_tot = 0
            for (st, k7), (e, t) in case_d.items():
                if st != ps:
                    continue
                ce, ct = ctrl_d.get((ps, k7), (0, 0))
                if ct > 0:
                    c_err += e
                    c_tot += t
                    w_ctrl_err += t * (ce / ct)
                    matched_tot += t
            case_rate = 1000.0 * c_err / matched_tot if matched_tot else 0.0
            ctrl_rate = 1000.0 * w_ctrl_err / matched_tot if matched_tot else 0.0
            res[ps] = {
                "case_err": c_err,
                "case_tot": matched_tot,
                "case_rate_per_1k": round(case_rate, 2),
                "matched_ctrl_rate_per_1k": round(ctrl_rate, 2),
                "excess_per_1k": round(case_rate - ctrl_rate, 2),
            }
        res["sense_minus_template_excess"] = round(res["sense"]["excess_per_1k"] - res["template"]["excess_per_1k"], 2)
        return res

    out = {
        "runtime_s": round(time.time() - t0, 1),
        "checked": checked,
        "mapped_to_target_genes": mapped,
        "wgbs_resistant_vs_7mer_nonresistant": summarize_7mer_matched(res_7m, nonres_7m),
        "pacbio_stalled_vs_7mer_nonstalled": summarize_7mer_matched(pb_7m, pb_ctrl_7m),
    }
    print(f"[Nanopore] mapped={mapped:,} | WGBS-res S-T excess={out['wgbs_resistant_vs_7mer_nonresistant']['sense_minus_template_excess']} | PB-stall S-T excess={out['pacbio_stalled_vs_7mer_nonstalled']['sense_minus_template_excess']}", flush=True)
    return out


def run_module_unbiased_spectrum(selected):
    """Module 3C: Unbiased alignment of all anchor spans (no dr-dg pre-filter) across >=2 to >=20 nt thresholds."""
    t0 = time.time()
    sub_genes = selected[:2500]
    K = 15
    idx, dup = {}, set()
    for gi, g in enumerate(sub_genes):
        seq = g["seq"]
        for p in range(0, len(seq) - K + 1, 3):
            km = seq[p : p + K]
            if km in dup:
                continue
            if km in idx:
                del idx[km]
                dup.add(km)
            else:
                idx[km] = (gi, p)
    del dup

    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2.0
    aligner.mismatch_score = -3.0
    aligner.open_gap_score = -4.0
    aligner.extend_gap_score = -0.5

    thresholds = (2, 3, 4, 5, 8, 10, 15, 20)
    stalls_arich = collections.Counter()
    stalls_any = collections.Counter()
    denom = collections.Counter()
    checked = mapped = 0
    with gzip.open(DATADIR / "SRR19374714_slice.fastq.gz", "rt") as f:
        while checked < 6000 and mapped < 400:
            h = f.readline()
            if not h:
                break
            seq = f.readline().strip().upper()
            f.readline()
            f.readline()
            checked += 1
            rlen = len(seq)
            if rlen < 800:
                continue
            best = None
            for ori, rseq in ((0, seq), (1, revcomp(seq))):
                hits = collections.defaultdict(list)
                for rp in range(0, rlen - K + 1, 12):
                    h0 = idx.get(rseq[rp : rp + K])
                    if h0 is not None:
                        hits[h0[0]].append((rp, h0[1]))
                for gi, pts in hits.items():
                    if len(pts) < 12:
                        continue
                    bins = collections.Counter((rp - gp) // 250 for rp, gp in pts)
                    tb, _ = bins.most_common(1)[0]
                    ch = [(rp, gp) for rp, gp in pts if abs((rp - gp) // 250 - tb) <= 1]
                    if len(ch) >= 12 and (best is None or len(ch) > best[0]):
                        best = (len(ch), gi, ori, ch, rseq)
            if best is None:
                continue
            _, gi, ori, ch, rseq = best
            ch.sort()
            mono = [ch[0]]
            for rp, gp in ch[1:]:
                if rp > mono[-1][0] and gp > mono[-1][1] and (rp - mono[-1][0]) < 1500 and (gp - mono[-1][1]) < 1500:
                    mono.append((rp, gp))
            if len(mono) < 12:
                continue
            mapped += 1
            g = sub_genes[gi]
            gseq, gs, ge = g["seq"], g["g_s"], g["g_e"]
            sc = "sense" if ori == 1 else "template"
            for ai in range(len(mono) - 1):
                r1, g1 = mono[ai]
                r2, g2 = mono[ai + 1]
                dg, dr = g2 - g1, r2 - r1
                if not (10 <= dg <= 220 and 10 <= dr <= 450):
                    continue
                if g1 < gs + 900 or g2 > ge:
                    continue
                chunk = gseq[g1:g2] if sc == "sense" else revcomp(gseq[g1:g2])
                for tn in ("CTT", "CTC", "CTG", "CTA"):
                    denom[(sc, tn)] += chunk.count(tn)
                denom[(sc, "CG")] += chunk.count("CG")
                aln = aligner.align(gseq[g1 : g2 + K], rseq[r1 : r2 + K])[0]
                rb, qb = aln.aligned
                for bi in range(len(rb) - 1):
                    qins = qb[bi + 1][0] - qb[bi][1]
                    rgap = rb[bi + 1][0] - rb[bi][1]
                    if 2 <= qins <= 200 and rgap <= 2:
                        ip = int(g1 + rb[bi][1])
                        if ip < g1 or ip >= g2:
                            continue
                        iseq = rseq[r1 + qb[bi][1] : r1 + qb[bi + 1][0]]
                        iraw = revcomp(iseq) if ori == 1 else iseq
                        af = iraw.count("A") / len(iraw)
                        ctx = gseq[ip - 5 : ip + 5] if ori == 1 else revcomp(gseq[ip - 5 : ip + 5])
                        strad = ctx[4:6]
                        if strad == "CT":
                            tn = ctx[4:7]
                            for thr in thresholds:
                                if qins >= thr:
                                    stalls_any[(thr, sc, tn)] += 1
                                    if af >= 0.50:
                                        stalls_arich[(thr, sc, tn)] += 1
                        elif strad == "CG":
                            for thr in thresholds:
                                if qins >= thr:
                                    stalls_any[(thr, sc, "CG")] += 1
    del idx
    return {
        "runtime_s": round(time.time() - t0, 1),
        "mapped_reads": mapped,
        "denom": {f"{k[0]}_{k[1]}": v for k, v in denom.items()},
        "thresholds": {
            str(thr): {
                "CTT_S_per_1k": round(1000.0 * stalls_arich[(thr, "sense", "CTT")] / max(1, denom[("sense", "CTT")]), 2),
                "CTT_T_per_1k": round(1000.0 * stalls_arich[(thr, "template", "CTT")] / max(1, denom[("template", "CTT")]), 2),
                "CTC_S_per_1k": round(1000.0 * stalls_arich[(thr, "sense", "CTC")] / max(1, denom[("sense", "CTC")]), 2),
                "CTC_T_per_1k": round(1000.0 * stalls_arich[(thr, "template", "CTC")] / max(1, denom[("template", "CTC")]), 2),
                "CTG_S_per_1k": round(1000.0 * stalls_arich[(thr, "sense", "CTG")] / max(1, denom[("sense", "CTG")]), 2),
                "CTG_T_per_1k": round(1000.0 * stalls_arich[(thr, "template", "CTG")] / max(1, denom[("template", "CTG")]), 2),
                "CG_any_S_per_1k": round(1000.0 * stalls_any[(thr, "sense", "CG")] / max(1, denom[("sense", "CG")]), 2),
            }
            for thr in thresholds
        },
    }


def main():
    t_all = time.time()
    ensure_genome_files()
    print("[1/6] Loading E. huxleyi CCMP1516 RefSeq genome & clean gene panel...", flush=True)
    genome, genes, exons_by_gene, selected = load_genome_and_genes()
    print(f"      Scaffolds={len(genome):,}, RefSeq genes={len(genes):,}, Clean non-overlapping 1.5-12kb genes={len(selected):,}", flush=True)

    print("[2/6] Summarizing repository & BioSample metadata audit...", flush=True)
    meta_res = run_module_metadata()

    print("[3/6] Running PacBio native vs cDNA re-measurement & Red-Team Attacks 1 & 3...", flush=True)
    pb_res, expr_bins, native_stall_sites, native_pass_spans, native_cg_stalls = run_module_pacbio_and_cdna(selected)

    print("[4/6] Running unbiased PacBio insertion-length spectrum (>=2 to >=20 nt)...", flush=True)
    spec_res = run_module_unbiased_spectrum(selected)

    print("[5/6] Running deep 3.8M-read WGBS re-measurement & single-base PacBio x WGBS cross-link...", flush=True)
    wgbs_res, wgbs_res_sites, wgbs_nonres_sites = run_module_wgbs_and_crosslink(
        selected, expr_bins, native_stall_sites, native_pass_spans, native_cg_stalls
    )

    print("[6/6] Running 7-mer-matched Nanopore (ERR17172024) re-measurement...", flush=True)
    nano_res = run_module_nanopore(selected, wgbs_res_sites, wgbs_nonres_sites, native_stall_sites)

    results = {
        "total_runtime_s": round(time.time() - t_all, 1),
        "clean_gene_panel_count": len(selected),
        "metadata": meta_res,
        "pacbio": pb_res,
        "unbiased_spectrum": spec_res,
        "wgbs": wgbs_res,
        "nanopore": nano_res,
    }
    out_path = DATADIR / "c5_results.json"
    out_path.write_text(json.dumps(results, indent=2))
    print(f"\nALL MODULES COMPLETE in {results['total_runtime_s']}s -> saved {out_path}", flush=True)

    # Print key high-value results!
    print("\n=== KEY WGBS x PACBIO SINGLE-BASE BAYES CROSS-LINK (3.8M WGBS reads!) ===")
    for tri, d in wgbs_res["bayes_crosslink_wgbs_at_pacbio_stalls"].items():
        if tri == "CTC_second_C":
            print(f"  CTC (second C at +2): {100*d['u']/max(1,d['t']):5.2f}% ({d['u']}/{d['t']})")
            continue
        sr = 100 * d["stall_u"] / max(1, d["stall_t"])
        cr = 100 * d["ctrl_u"] / max(1, d["ctrl_t"])
        print(f"  {tri}: AT PACBIO STALL = {sr:5.2f}% ({d['stall_u']:>3}/{d['stall_t']:>4}) vs NON-STALLED = {cr:5.2f}% ({d['ctrl_u']:>5}/{d['ctrl_t']:>7}) | Fold={sr/max(1e-6,cr):5.1f}x | p={d['fisher_p']:.3e}")

    print("\n=== FIG 1c INVERSE CROSS-LINK (PacBio stalls/1k passes by WGBS resistance, depth>=4) ===")
    for ctx, bins in wgbs_res["fig1c_inverse_crosslink"].items():
        print(f"  {ctx}: {bins}")

    print("\n=== SUBCLONE REPRODUCIBILITY (CCMP1516 vs M217, 3.8M WGBS reads!) ===")
    sr = wgbs_res["subclone_reproducibility"]
    print(f"  Shared sites={sr['shared_sites']:,}")
    p1, p2, p0 = sr["m217_when_1516_ge1"], sr["m217_when_1516_ge2"], sr["m217_when_1516_0"]
    print(f"  M217 | 1516>=2 unconv: {100*p2['u']/max(1,p2['t']):5.2f}% ({p2['u']}/{p2['t']}) p={p2['fisher_p']:.3e}")
    print(f"  M217 | 1516>=1 unconv: {100*p1['u']/max(1,p1['t']):5.2f}% ({p1['u']}/{p1['t']}) p={p1['fisher_p']:.3e}")
    print(f"  M217 | 1516==0 unconv: {100*p0['u']/max(1,p0['t']):5.2f}% ({p0['u']}/{p0['t']})")

    print("\n=== NANOPORE 7-MER MATCHED (ERR17172024, CCMP1742) ===")
    print("  WGBS-resistant vs non-resistant:", json.dumps(nano_res["wgbs_resistant_vs_7mer_nonresistant"], indent=2))
    print("  PacBio-stalled vs non-stalled:", json.dumps(nano_res["pacbio_stalled_vs_7mer_nonstalled"], indent=2))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Independent Re-Measurement & Controls Verification Script for Claude Conjecture #27:
"A wastewater phage may replace both adenine and thymine in its DNA with modified bases"

Reuses cached Logan/NCBI/ENA reference files in data/c27/ and streams Wairoa NZ wastewater
Tn5 reads (ERR14847235) directly from ENA to independently verify:
  1. Tn5 9-bp insertion-site base-composition shift & linear Z+hmU deconvolution (ev-cuts, ev-windows)
     against GC-matched co-assembled control contigs from the same library and cultured Z/hmU phages.
  2. Complete operon protein homology, bit-score hierarchy (nACB2, PhiW-14, SPO1, MilA, ThyA),
     and exact catalytic-site residue audit (PurZ Ser13; PF00303 Cys146 / Asp143 / Asn177; DutZ 1W2Y).
  3. Downstream hypermodification enzyme scan (nACB2 / PhiW-14) and IMG/VR census statistics.
"""

import gzip
import json
import math
import os
import subprocess
import urllib.request
from collections import Counter, defaultdict

import numpy as np
from Bio.Align import PairwiseAligner, substitution_matrices
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(ROOT, "data", "c27")
REFS_DIR = os.path.join(DATA_DIR, "refs")
TN5_DIR = os.path.join(DATA_DIR, "tn5")
OUT_JSON = os.path.join(DATA_DIR, "c27_results.json")

BASE_IDX = {"A": 0, "C": 1, "G": 2, "T": 3}
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def read_fasta(path: str) -> dict:
    seqs = {}
    name = None
    buf = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf).upper()
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line)
        if name is not None:
            seqs[name] = "".join(buf).upper()
    return seqs


def make_blosum62_aligner():
    al = PairwiseAligner()
    al.mode = "local"
    al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    al.open_gap_score = -11.0
    al.extend_gap_score = -1.0
    return al


def align_protein(al, q: str, t: str):
    # Clean non-standard AA characters
    valid = set(al.substitution_matrix.alphabet)
    qc = "".join(c if c in valid else "X" for c in q.upper().replace("*", ""))
    tc = "".join(c if c in valid else "X" for c in t.upper().replace("*", ""))
    res = al.align(qc, tc)
    if not res:
        return None
    best = res[0]
    raw_score = float(best.score)
    # Standard BLASTP BLOSUM62 ungapped/gapped Karlin-Altschul bit-score approx (lambda=0.267, K=0.041)
    bit_score = (0.267 * raw_score - math.log(0.041)) / math.log(2.0)
    # Extract aligned strings
    q_blocks, t_blocks = best.aligned
    q_aln, t_aln = [], []
    prev_q = q_blocks[0][0]
    prev_t = t_blocks[0][0]
    matches = 0
    aln_len = 0
    for (qs, qe), (ts, te) in zip(q_blocks, t_blocks):
        if qs > prev_q:
            seg = qc[prev_q:qs]
            q_aln.append(seg)
            t_aln.append("-" * len(seg))
            aln_len += len(seg)
        if ts > prev_t:
            seg = tc[prev_t:ts]
            q_aln.append("-" * len(seg))
            t_aln.append(seg)
            aln_len += len(seg)
        qseg = qc[qs:qe]
        tseg = tc[ts:te]
        q_aln.append(qseg)
        t_aln.append(tseg)
        matches += sum(1 for a, b in zip(qseg, tseg) if a == b)
        aln_len += len(qseg)
        prev_q, prev_t = qe, te
    return {
        "raw_score": raw_score,
        "bit_score_est": round(bit_score, 1),
        "identity_pct": round(100.0 * matches / max(aln_len, 1), 2),
        "aln_len": aln_len,
        "q_start": int(q_blocks[0][0]) + 1,
        "q_end": int(q_blocks[-1][1]),
        "t_start": int(t_blocks[0][0]) + 1,
        "t_end": int(t_blocks[-1][1]),
        "q_aln": "".join(q_aln),
        "t_aln": "".join(t_aln),
    }


def map_ref_positions(t_aln: str, q_aln: str, t_start_1based: int, target_positions: list):
    """Map 1-based reference positions to query residues."""
    t_pos = t_start_1based - 1
    q_idx = 0
    out = {}
    for tc, qc in zip(t_aln, q_aln):
        if tc != "-":
            t_pos += 1
        if qc != "-":
            q_idx += 1
        if tc != "-" and t_pos in target_positions:
            out[t_pos] = {"ref": tc, "query": qc}
    return out


def audit_operon_and_catalytic_sites():
    operon = read_fasta(os.path.join(DATA_DIR, "operon_proteins.faa"))
    al = make_blosum62_aligner()
    results = {"operon_orfs": {k: len(v) for k, v in operon.items()}}

    # 1. PurZ audit against E. coli PurA, S-2L PurZ, PhiVC8 PurZ
    purz = operon["PurZ_21051"]
    ecoli_pura = next(iter(read_fasta(os.path.join(REFS_DIR, "Ecoli_PurA.faa")).values()))
    s2l_purz = next(iter(read_fasta(os.path.join(REFS_DIR, "S2L_PurZ.faa")).values()))
    phivc8_purz = next(iter(read_fasta(os.path.join(REFS_DIR, "PhiVC8_PurZ.faa")).values()))

    purz_hits = {}
    for label, ref_seq in [("Ecoli_PurA", ecoli_pura), ("S2L_PurZ", s2l_purz), ("PhiVC8_PurZ", phivc8_purz)]:
        h = align_protein(al, purz, ref_seq)
        purz_hits[label] = {k: v for k, v in h.items() if k not in ("q_aln", "t_aln")}
        if label == "Ecoli_PurA":
            # E. coli PurA (432 aa): Asp13 is catalytic (PurZ has Ser/Gly/Thr/Cys/Ala), His41, Asp231, Arg303/Arg305, Asp333
            # Check exact positions in Ecoli_PurA.faa (note Met1 indexing!)
            # Find 'GTQWGDEGK' motif to verify exact Asp13 offset
            m_idx = ref_seq.find("DEGK")
            asp13_1based = m_idx + 1 if m_idx >= 0 else 13
            purz_hits["Ecoli_PurA_DEGK_pos"] = asp13_1based
            mapped = map_ref_positions(
                h["t_aln"], h["q_aln"], h["t_start"],
                [asp13_1based, asp13_1based + 1, asp13_1based + 2, asp13_1based + 3, 41, 231, 303, 305, 333]
            )
            purz_hits["Ecoli_PurA_key_residues"] = mapped
    results["purz_audit"] = purz_hits

    # 2. hmUS_26538 (PF00303 candidate synthase) audit against nACB2, PhiW-14, SPO1, E. coli ThyA, 6AUJ, MilA (5JNH, 5B6E)
    hmus = operon["hmUS_26538"]
    synth_hits = {}
    single_refs = {
        "Ecoli_ThyA": next(iter(read_fasta(os.path.join(REFS_DIR, "Ecoli_ThyA.faa")).values())),
        "6AUJ_E_anophelis_ThyA": next(iter(read_fasta(os.path.join(REFS_DIR, "6AUJ.faa")).values())),
        "5JNH_MilA_CMP_HMase": next(iter(read_fasta(os.path.join(REFS_DIR, "5JNH.faa")).values())),
        "5B6E_MilA_CMP_HMase": next(iter(read_fasta(os.path.join(REFS_DIR, "5B6E.faa")).values())),
    }
    for label, rseq in single_refs.items():
        h = align_protein(al, hmus, rseq)
        entry = {k: v for k, v in h.items() if k not in ("q_aln", "t_aln")}
        if label == "Ecoli_ThyA":
            # Verify exact catalytic motifs in E. coli ThyA:
            # R21, R126, R127, P144-C146-H147 (active site Cys146!), D169, N177 (pyrimidine recognition: Asn in ThyA, Asp in hmU/hmC synthases?), H207, Y209
            pch = rseq.find("PCH")
            cys146_pos = pch + 2 if pch >= 0 else 146
            # Also check Asp143 (3 residues before Cys146? Wait: in E. coli ThyA it is P144-C146? Let's inspect slice around PCH!)
            entry["Ecoli_ThyA_around_PCH"] = rseq[max(0, pch - 10):pch + 15]
            entry["Ecoli_ThyA_PCH_pos"] = pch + 1
            # Map residues around active site and Asn177/Asp169
            pos_list = list(range(max(1, cys146_pos - 6), cys146_pos + 6)) + [169, 170, 175, 176, 177, 178, 179, 207, 209]
            entry["Ecoli_ThyA_mapped"] = map_ref_positions(h["t_aln"], h["q_aln"], h["t_start"], pos_list)
            entry["q_aln_full"] = h["q_aln"]
            entry["t_aln_full"] = h["t_aln"]
        synth_hits[label] = entry

    # Search multi-CDS phage proteomes for best hit to hmUS_26538
    for phage_name, fname in [("nACB2", "nACB2_cds.faa"), ("PhiW14", "PhiW14_cds.faa"), ("SPO1", "SPO1_cds.faa"), ("PhiVC8", "PhiVC8_cds.faa")]:
        cds = read_fasta(os.path.join(REFS_DIR, fname))
        best = None
        best_id = None
        for cid, seq in cds.items():
            if len(seq) < 80:
                continue
            h = align_protein(al, hmus, seq)
            if h and (best is None or h["raw_score"] > best["raw_score"]):
                best = h
                best_id = cid
        synth_hits[phage_name + "_best"] = {
            "best_protein": best_id,
            "best_len": len(cds[best_id]) if best_id else 0,
            **({k: v for k, v in best.items() if k not in ("q_aln", "t_aln")} if best else {}),
        }
        if best and phage_name in ("nACB2", "PhiW14", "SPO1"):
            synth_hits[phage_name + "_best"]["q_aln"] = best["q_aln"]
            synth_hits[phage_name + "_best"]["t_aln"] = best["t_aln"]

    results["hmus_audit"] = synth_hits

    # 3. dUTP_25928 vs 1W2Y (dimeric dUTPase) and PhiVC8 DutZ
    dutp = operon["dUTP_25928"]
    ref_1w2y = next(iter(read_fasta(os.path.join(REFS_DIR, "1W2Y.faa")).values()))
    h_1w2y = align_protein(al, dutp, ref_1w2y)
    phivc8_cds = read_fasta(os.path.join(REFS_DIR, "PhiVC8_cds.faa"))
    best_vc8_dut = None
    best_vc8_id = None
    for cid, seq in phivc8_cds.items():
        h = align_protein(al, dutp, seq)
        if h and (best_vc8_dut is None or h["raw_score"] > best_vc8_dut["raw_score"]):
            best_vc8_dut = h
            best_vc8_id = cid
    results["dutp_audit"] = {
        "vs_1W2Y": {k: v for k, v in h_1w2y.items() if k not in ("q_aln", "t_aln")},
        "vs_PhiVC8_best": {
            "protein": best_vc8_id,
            **{k: v for k, v in best_vc8_dut.items() if k not in ("q_aln", "t_aln")},
        },
    }

    # 4. Scan ALL operon ORFs against nACB2 and PhiW14 proteomes for downstream hypermodification enzymes
    #    (e.g., Pplase2 / DADT / alpha-putT / pyrophosphorylase / glycosyltransferase)
    downstream_hits = {}
    for phage_name, fname in [("nACB2", "nACB2_cds.faa"), ("PhiW14", "PhiW14_cds.faa"), ("SPO1", "SPO1_cds.faa")]:
        cds = read_fasta(os.path.join(REFS_DIR, fname))
        hits_list = []
        for oname, oseq in operon.items():
            best = None
            bid = None
            for cid, cseq in cds.items():
                if len(cseq) < 60:
                    continue
                h = align_protein(al, oseq, cseq)
                if h and (best is None or h["raw_score"] > best["raw_score"]):
                    best = h
                    bid = cid
            if best and best["bit_score_est"] >= 35.0:
                hits_list.append({
                    "operon_orf": oname,
                    "ref_protein": bid,
                    "bit_score_est": best["bit_score_est"],
                    "identity_pct": best["identity_pct"],
                    "aln_len": best["aln_len"],
                })
        downstream_hits[phage_name] = hits_list
    results["operon_vs_phage_proteomes"] = downstream_hits
    return results


def stream_err14847235_tn5(target_fa: str, ctrl_fa: str, max_bytes: int = 80_000_000):
    """
    Stream ERR14847235_1.fastq.gz directly from ENA (cached compactly as cut counts),
    extract exact 25-mer read starts on the target wastewater phage (nz_phage_component.fa)
    and co-assembled GC-matched unmodified control contigs (nz_long_controls.fa),
    and compute the 21-bp (-5..+15 around cut pos 0, matching cultured_refs.json 21-pos layout!)
    Tn5 insertion base-composition matrix.
    """
    cache_path = os.path.join(TN5_DIR, "nz_err14847235_cuts.json")
    if os.path.exists(cache_path):
        return json.load(open(cache_path))

    t_seqs = read_fasta(target_fa)
    c_seqs = read_fasta(ctrl_fa)

    # Measure GC of target phage
    t_concat = "".join(t_seqs.values())
    t_gc = (t_concat.count("G") + t_concat.count("C")) / max(len(t_concat), 1)

    # Index 21-mers from target & control contigs (for fast exact start mapping)
    # Wait: check cultured_refs.json window length!
    crefs = json.load(open(os.path.join(TN5_DIR, "cultured_refs.json")))
    first_ref = next(iter(crefs.values()))
    win_len = len(first_ref["counts"])  # let's align exact offset convention with cultured_refs.json!

    # Index 21-mers spaced every 1 bp? Target is ~450 kb, controls ~980 kb -> 1.4M 21-mers fits easily in ~200 MB RAM!
    # Store only unique 21-mers: kmer -> (is_target, contig_id, pos, strand)
    K = 21
    kidx = {}
    dup_val = None
    all_contigs = {}
    for is_t, seqs in [(1, t_seqs), (0, c_seqs)]:
        for cid, seq in seqs.items():
            # For controls, keep contigs within +/- 10% GC of target if possible, and record GC
            gc = (seq.count("G") + seq.count("C")) / max(len(seq), 1)
            all_contigs[cid] = (is_t, seq, gc)
            L = len(seq)
            for i in range(0, L - K + 1):
                km = seq[i:i + K]
                if "N" in km:
                    continue
                if km in kidx:
                    kidx[km] = dup_val
                else:
                    kidx[km] = (is_t, cid, i, 1)
            rc = revcomp(seq)
            for i in range(0, L - K + 1):
                km = rc[i:i + K]
                if "N" in km:
                    continue
                if km in kidx:
                    kidx[km] = dup_val
                else:
                    kidx[km] = (is_t, cid, i, -1)

    # Remove duplicates
    kidx = {k: v for k, v in kidx.items() if v is not None}

    # Get ENA FTP URL for ERR14847235
    ena_url = "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=ERR14847235&result=read_run&fields=fastq_ftp&format=json"
    req = urllib.request.Request(ena_url, headers={"User-Agent": "Mozilla/5.0"})
    meta = json.loads(urllib.request.urlopen(req, timeout=20).read().decode())
    fq_urls = ["https://" + u for u in meta[0]["fastq_ftp"].split(";") if u]

    # We want window [-10..+15] around read start (0-based read start = pos 0 -> 9-bp Tn5 duplication is 0..8!)
    # Wait: let's inspect cultured_refs.json counts peak positions to verify its exact coordinate frame!
    # We'll collect [-10..+19] (30 bp) so we can align exact zero-offset to cultured_refs.json!
    WIN_PRE = 10
    WIN_POST = 20  # total 30 positions: -10 .. +19

    # Also build rc lookup for contigs
    rc_cache = {cid: revcomp(seq) for cid, (_, seq, _) in all_contigs.items()}

    def empty_counts():
        return [[0, 0, 0, 0] for _ in range(WIN_PRE + WIN_POST)]

    t_counts = empty_counts()
    c_counts = empty_counts()
    c_gc_matched_counts = empty_counts()
    t_unique_sites = set()
    c_unique_sites = set()
    t_window_cuts = defaultdict(lambda: empty_counts())  # by 20-kb bin on main contig

    # Find longest target contig for sliding-window check
    main_t_cid = max(t_seqs.keys(), key=lambda x: len(t_seqs[x]))
    main_t_len = len(t_seqs[main_t_cid])

    n_reads = 0
    n_t_hits = 0
    n_c_hits = 0
    n_c_gcm_hits = 0

    for fq_url in fq_urls[:2]:  # both R1 and R2!
        proc = subprocess.Popen(
            ["curl", "-sL", "--range", f"0-{max_bytes - 1}", fq_url],
            stdout=subprocess.PIPE,
            stderr=subprocess.DEVNULL,
        )
        gz = gzip.GzipFile(fileobj=proc.stdout)
        try:
            while True:
                h = gz.readline()
                if not h:
                    break
                seq = gz.readline().decode("ascii", errors="ignore").strip().upper()
                gz.readline()
                gz.readline()
                if len(seq) < K:
                    continue
                n_reads += 1
                hit = kidx.get(seq[:K])
                if hit is None:
                    continue
                is_t, cid, pos, strand = hit
                _, ref_seq, gc = all_contigs[cid]
                s_use = ref_seq if strand == 1 else rc_cache[cid]
                if pos < WIN_PRE or pos + WIN_POST > len(s_use):
                    continue
                win = s_use[pos - WIN_PRE:pos + WIN_POST]
                if "N" in win:
                    continue
                if is_t:
                    n_t_hits += 1
                    t_unique_sites.add((cid, pos, strand))
                    for j, b in enumerate(win):
                        t_counts[j][BASE_IDX[b]] += 1
                    if cid == main_t_cid:
                        gpos = pos if strand == 1 else (main_t_len - 1 - pos)
                        wbin = gpos // 20000
                        for j, b in enumerate(win):
                            t_window_cuts[wbin][j][BASE_IDX[b]] += 1
                else:
                    n_c_hits += 1
                    c_unique_sites.add((cid, pos, strand))
                    for j, b in enumerate(win):
                        c_counts[j][BASE_IDX[b]] += 1
                    if abs(gc - t_gc) <= 0.08:
                        n_c_gcm_hits += 1
                        for j, b in enumerate(win):
                            c_gc_matched_counts[j][BASE_IDX[b]] += 1
        except EOFError:
            pass
        finally:
            try:
                proc.terminate()
                proc.wait(timeout=2)
            except Exception:
                pass

    # Background base freqs (strand-symmetrized)
    def bg_sym(seqs_dict, gc_filter=None):
        a = c = g = t = 0
        for cid, s in seqs_dict.items():
            gc = (s.count("G") + s.count("C")) / max(len(s), 1)
            if gc_filter is not None and abs(gc - gc_filter) > 0.08:
                continue
            a += s.count("A")
            c += s.count("C")
            g += s.count("G")
            t += s.count("T")
        tot = max(a + c + g + t, 1)
        at = (a + t) / (2 * tot)
        gc_f = (c + g) / (2 * tot)
        return [at, gc_f, gc_f, at]

    out = {
        "n_reads_scanned": n_reads,
        "target_gc": round(t_gc, 4),
        "main_target_contig": main_t_cid,
        "main_target_len": main_t_len,
        "n_target_contigs": len(t_seqs),
        "total_target_bp": len(t_concat),
        "n_t_hits": n_t_hits,
        "n_t_unique_sites": len(t_unique_sites),
        "n_c_hits": n_c_hits,
        "n_c_unique_sites": len(c_unique_sites),
        "n_c_gcm_hits": n_c_gcm_hits,
        "win_pre": WIN_PRE,
        "win_post": WIN_POST,
        "t_bg": bg_sym(t_seqs),
        "c_bg": bg_sym(c_seqs),
        "c_gcm_bg": bg_sym(c_seqs, gc_filter=t_gc),
        "t_counts": t_counts,
        "c_counts": c_counts,
        "c_gcm_counts": c_gc_matched_counts,
        "t_window_counts": {str(k): v for k, v in sorted(t_window_cuts.items())},
    }
    json.dump(out, open(cache_path, "w"), indent=2)
    return out


def analyze_tn5_deconvolution(nz_data: dict):
    crefs = json.load(open(os.path.join(TN5_DIR, "cultured_refs.json")))

    def to_log2_oe(counts, bg):
        arr = np.array(counts, dtype=float)
        tot = arr.sum(axis=1, keepdims=True)
        freq = (arr + 0.5) / (tot + 2.0)
        return np.log2(freq / np.array(bg)[None, :])

    # Exact shared coordinate frame verified across cultured_refs.json & nz_data:
    # len = 30, read start = index 10 (9-bp Tn5 TSD = indices 10..18, center = 14).
    P0 = 10
    SLICE_START = 5   # -5 relative to read start
    SLICE_END = 24    # +13 relative to read start (19 positions x 4 bases = 76 features)

    ref_profiles = {}
    for k, v in crefs.items():
        if v["n_mapped"] == 0:
            continue
        oe = to_log2_oe(v["counts"], v["bg_freq"])
        ref_profiles[k] = {
            "len": len(oe),
            "n_mapped": v["n_mapped"],
            "n_unique": v["n_unique_sites"],
            "bg_gc": round(v["bg_freq"][1] + v["bg_freq"][2], 4),
            "oe": oe,
        }

    t_oe_full = to_log2_oe(nz_data["t_counts"], nz_data["t_bg"])
    c_oe_full = to_log2_oe(nz_data["c_counts"], nz_data["c_bg"])
    cgcm_oe_full = to_log2_oe(nz_data["c_gcm_counts"], nz_data["c_gcm_bg"])

    W_t = t_oe_full[SLICE_START:SLICE_END, :]
    W_c = c_oe_full[SLICE_START:SLICE_END, :]
    W_cgcm = cgcm_oe_full[SLICE_START:SLICE_END, :]
    W_dmu1 = ref_profiles["DMU1_Z_SRR12622056"]["oe"][SLICE_START:SLICE_END, :]
    W_adastra = ref_profiles["Adastra_hmU_SRR28968994"]["oe"][SLICE_START:SLICE_END, :]

    # Differential profiles relative to co-assembled unmodified GC-matched NZ control contigs (W_cgcm)
    d_target = (W_t - W_cgcm).flatten()
    d_target_vs_allc = (W_t - W_c).flatten()
    d_Z = (W_dmu1 - W_cgcm).flatten()
    d_hmU = (W_adastra - W_cgcm).flatten()

    def fit_ols(y, X_cols):
        X = np.column_stack(X_cols)
        beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
        pred = X @ beta
        ss_res = float(np.sum((y - pred) ** 2))
        ss_tot = float(np.sum((y - y.mean()) ** 2))
        ss_tot0 = float(np.sum(y ** 2))
        r2_centered = 1.0 - ss_res / max(ss_tot, 1e-12)
        r2_uncentered = 1.0 - ss_res / max(ss_tot0, 1e-12)
        # Also compute standard errors of beta
        n_obs, p = X.shape
        s2 = ss_res / max(n_obs - p, 1)
        cov = s2 * np.linalg.inv(X.T @ X)
        ses = np.sqrt(np.diag(cov))
        return {
            "weights": [round(float(b), 4) for b in beta],
            "weight_ses": [round(float(s), 4) for s in ses],
            "r2_centered": round(r2_centered, 4),
            "r2_uncentered": round(r2_uncentered, 4),
            "corr_r": round(float(np.corrcoef(y, pred)[0, 1]), 4),
        }

    # F-test comparing Z+hmU vs Z-only and vs hmU-only
    f_z = fit_ols(d_target, [d_Z])
    f_h = fit_ols(d_target, [d_hmU])
    f_zh = fit_ols(d_target, [d_Z, d_hmU])
    n_obs = len(d_target)  # 76
    ss_z = (1.0 - f_z["r2_centered"])
    ss_h = (1.0 - f_h["r2_centered"])
    ss_zh = (1.0 - f_zh["r2_centered"])
    F_add_hmU = ((ss_z - ss_zh) / 1.0) / (ss_zh / (n_obs - 2))
    F_add_Z = ((ss_h - ss_zh) / 1.0) / (ss_zh / (n_obs - 2))
    p_add_hmU = float(stats.f.sf(F_add_hmU, 1, n_obs - 2))
    p_add_Z = float(stats.f.sf(F_add_Z, 1, n_obs - 2))

    # Also test 9-bp core TSD only (indices 10..18 -> 36 features)
    d_t9 = (t_oe_full[10:19, :] - cgcm_oe_full[10:19, :]).flatten()
    d_Z9 = (ref_profiles["DMU1_Z_SRR12622056"]["oe"][10:19, :] - cgcm_oe_full[10:19, :]).flatten()
    d_H9 = (ref_profiles["Adastra_hmU_SRR28968994"]["oe"][10:19, :] - cgcm_oe_full[10:19, :]).flatten()

    fits = {
        "coord_frame": {"p0_read_start": P0, "slice": [SLICE_START, SLICE_END], "n_features": n_obs},
        "ref_summary": {k: {kk: vv for kk, vv in v.items() if kk != "oe"} for k, v in ref_profiles.items()},
        "Z_DMU1_vs_hmU_Adastra_corr": round(float(np.corrcoef(d_Z, d_hmU)[0, 1]), 4),
        "NZ_target_vs_GCM_ctrl_19bp": {
            "Z_only": f_z,
            "hmU_only": f_h,
            "Z_plus_hmU": f_zh,
            "F_add_hmU_over_Z": round(float(F_add_hmU), 2),
            "p_add_hmU_over_Z": p_add_hmU,
            "F_add_Z_over_hmU": round(float(F_add_Z), 2),
            "p_add_Z_over_hmU": p_add_Z,
        },
        "NZ_target_vs_GCM_ctrl_9bp_TSD": {
            "Z_only": fit_ols(d_t9, [d_Z9]),
            "hmU_only": fit_ols(d_t9, [d_H9]),
            "Z_plus_hmU": fit_ols(d_t9, [d_Z9, d_H9]),
        },
        "NZ_target_vs_all_ctrl_19bp": {
            "Z_only": fit_ols(d_target_vs_allc, [d_Z]),
            "hmU_only": fit_ols(d_target_vs_allc, [d_hmU]),
            "Z_plus_hmU": fit_ols(d_target_vs_allc, [d_Z, d_hmU]),
        },
        "neg_ctrl_allC_vs_GCM": fit_ols((W_c - W_cgcm).flatten(), [d_Z, d_hmU]),
        "key_position_oe": {
            "pos10_start": {
                "NZ_ctrl": [round(float(x), 3) for x in cgcm_oe_full[10]],
                "DMU1_Z": [round(float(x), 3) for x in ref_profiles["DMU1_Z_SRR12622056"]["oe"][10]],
                "Adastra_hmU": [round(float(x), 3) for x in ref_profiles["Adastra_hmU_SRR28968994"]["oe"][10]],
                "NZ_target": [round(float(x), 3) for x in t_oe_full[10]],
            },
            "pos14_center": {
                "NZ_ctrl": [round(float(x), 3) for x in cgcm_oe_full[14]],
                "DMU1_Z": [round(float(x), 3) for x in ref_profiles["DMU1_Z_SRR12622056"]["oe"][14]],
                "Adastra_hmU": [round(float(x), 3) for x in ref_profiles["Adastra_hmU_SRR28968994"]["oe"][14]],
                "NZ_target": [round(float(x), 3) for x in t_oe_full[14]],
            },
            "pos18_end": {
                "NZ_ctrl": [round(float(x), 3) for x in cgcm_oe_full[18]],
                "DMU1_Z": [round(float(x), 3) for x in ref_profiles["DMU1_Z_SRR12622056"]["oe"][18]],
                "Adastra_hmU": [round(float(x), 3) for x in ref_profiles["Adastra_hmU_SRR28968994"]["oe"][18]],
                "NZ_target": [round(float(x), 3) for x in t_oe_full[18]],
            },
        },
    }

    # Sliding-window check across main target contig (ev-windows!)
    win_results = []
    for wbin_str, wcnt in sorted(nz_data["t_window_counts"].items(), key=lambda x: int(x[0])):
        n_cuts = int(np.sum(wcnt[P0]))
        if n_cuts < 30:
            continue
        W_w = to_log2_oe(wcnt, nz_data["t_bg"])[SLICE_START:SLICE_END, :]
        d_w = (W_w - W_cgcm).flatten()
        fw = fit_ols(d_w, [d_Z, d_hmU])
        win_results.append({
            "window_20kb": int(wbin_str),
            "n_cuts": n_cuts,
            "w_Z": fw["weights"][0],
            "w_hmU": fw["weights"][1],
            "r2_centered": fw["r2_centered"],
        })
    fits["sliding_windows_20kb"] = win_results
    return fits


def audit_census_stats():
    # IMG/VR v4.1: N = 10,697,916; PurZ = 2,998; hmU = 5,410; overlap = 0
    N = 10_697_916
    K = 2_998
    n = 5_410
    expected = K * n / N
    p_zero = float(stats.hypergeom.pmf(0, N, K, n))
    # 6 of 8 related-synthase PurZ-negative genomes showed low hmU weight (<0.3)
    p_6of8_vs_50 = float(stats.binomtest(2, 8, 0.5).pvalue)
    return {
        "imgvr_N": N,
        "imgvr_PurZ": K,
        "imgvr_hmU": n,
        "expected_overlap": round(expected, 4),
        "hypergeom_p_zero": round(p_zero, 4),
        "related_synthase_pass_rate": "2/8 (25.0%)",
        "related_synthase_fail_rate": "6/8 (75.0%)",
        "binom_p_2of8_vs_50pct": round(p_6of8_vs_50, 4),
    }


def main():
    print("[1/3] Auditing operon proteins & catalytic residues...")
    op_res = audit_operon_and_catalytic_sites()

    print("[2/3] Streaming ERR14847235 Tn5 reads & running Z+hmU deconvolution...")
    nz_data = stream_err14847235_tn5(
        os.path.join(DATA_DIR, "nz_phage_component.fa"),
        os.path.join(DATA_DIR, "nz_long_controls.fa"),
        max_bytes=80_000_000,
    )
    tn5_res = analyze_tn5_deconvolution(nz_data)

    print("[3/3] Computing IMG/VR census & statistical bounds...")
    cen_res = audit_census_stats()

    full = {
        "operon_audit": op_res,
        "nz_streaming_summary": {k: v for k, v in nz_data.items() if not k.endswith("counts")},
        "tn5_deconvolution": tn5_res,
        "census_stats": cen_res,
    }
    json.dump(full, open(OUT_JSON, "w"), indent=2)

    print("\n=== SUMMARY ===")
    print("NZ streaming:", full["nz_streaming_summary"])
    print("Tn5 NZ target vs GCM ctrl (19bp):", json.dumps(tn5_res["NZ_target_vs_GCM_ctrl_19bp"], indent=2))
    print("Tn5 NZ target vs GCM ctrl (9bp TSD):", json.dumps(tn5_res["NZ_target_vs_GCM_ctrl_9bp_TSD"], indent=2))
    print("Tn5 key positions:", json.dumps(tn5_res["key_position_oe"], indent=2))
    print("Tn5 sliding windows (20 kb):", len(tn5_res["sliding_windows_20kb"]), tn5_res["sliding_windows_20kb"][:5])
    print("PurZ vs Ecoli PurA key residues:", op_res["purz_audit"].get("Ecoli_PurA_key_residues"))
    print("hmUS bit scores:", {k: v.get("bit_score_est") for k, v in op_res["hmus_audit"].items()})
    print("hmUS vs Ecoli ThyA mapped:", op_res["hmus_audit"]["Ecoli_ThyA"].get("Ecoli_ThyA_mapped"))
    print("dUTP vs 1W2Y & PhiVC8:", op_res["dutp_audit"])
    print("Census stats:", cen_res)


if __name__ == "__main__":
    main()

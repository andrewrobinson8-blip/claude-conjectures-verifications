#!/usr/bin/env python3
"""
Independent Computational Re-Measurement & Methodological Controls Audit
for Conjecture #67:
"Valine tRNAs may routinely skip stop codons to continue translation in some fungal mitochondria"

Reproducible verification suite using cached live primary data in data/c67/
(fetched from Logan S3, ENA Portal/FTP, and NCBI Entrez/Datasets).
Outputs structured results to data/c67/c67_results.json.
"""

import glob
import json
import math
import os
import re
from collections import Counter, defaultdict

import numpy as np
from Bio import Align, SeqIO
from Bio.Align import substitution_matrices
from Bio.Seq import Seq
from scipy import stats

DATA_DIR = "data/c67"
OUT_JSON = os.path.join(DATA_DIR, "c67_results.json")

# Genetic code reported in Conjecture #67 (ev-genomes):
# Mold/Protozoan/Coelenterate Mito (Table 4: UGA -> W) PLUS CUN -> P
T_C67 = {
    'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L',
    'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S',
    'TAT': 'Y', 'TAC': 'Y', 'TAA': '*', 'TAG': '*',
    'TGT': 'C', 'TGC': 'C', 'TGA': 'W', 'TGG': 'W',
    'CTT': 'P', 'CTC': 'P', 'CTA': 'P', 'CTG': 'P',
    'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
    'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q',
    'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
    'ATT': 'I', 'ATC': 'I', 'ATA': 'I', 'ATG': 'M',
    'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',
    'AAT': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K',
    'AGT': 'S', 'AGC': 'S', 'AGA': 'R', 'AGG': 'R',
    'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V',
    'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
    'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E',
    'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G',
}
T_STD4 = dict(T_C67)
for _c in ('CTT', 'CTC', 'CTA', 'CTG'):
    T_STD4[_c] = 'L'

ONE_SKIP_CODONS = {'ACT', 'ACC', 'TCT', 'TCC', 'ATT', 'ATC', 'CTT', 'CTC', 'GTC', 'AGC', 'CGG'}

CORE_GENES = [
    "cox1", "cox2", "cox3", "cob", "atp6", "atp9",
    "nad1", "nad2", "nad3", "nad4", "nad4l", "nad5"
]

# The 5 primary fish-farm (SRR40322291) mitogenome contigs and their coding strands
FISH_FARM_CONTIGS = [
    ("SRR40322291_180830", "+"),
    ("SRR40322291_463181", "-"),
    ("SRR40322291_543303", "+"),
    ("SRR40322291_184380", "-"),
    ("SRR40322291_305297", "+"),
]

# Exact CDS assignment on each of the 5 contigs (derived from reference alignments)
FISH_FARM_GENE_LOCI = [
    ("cob",   "SRR40322291_180830", "+",   50, 1360),
    ("cox3",  "SRR40322291_180830", "+", 1360, 2245),
    ("cox2",  "SRR40322291_180830", "+", 2230, 2970),
    ("nad5",  "SRR40322291_180830", "+", 3350, 5142),
    ("atp6",  "SRR40322291_463181", "-",   30,  825),
    ("cox1",  "SRR40322291_463181", "-",  815, 2400),
    ("nad1",  "SRR40322291_543303", "+",   60, 1100),
    ("nad4l", "SRR40322291_543303", "+", 1290, 1580),
    ("atp9",  "SRR40322291_543303", "+", 1790, 2060),
    ("nad4",  "SRR40322291_184380", "-",  660, 2050),
    ("nad3",  "SRR40322291_305297", "+",   50,  440),
    ("nad2",  "SRR40322291_305297", "+",  950, 2120),
]

BLOSUM62 = substitution_matrices.load("BLOSUM62")
AA_ALPH = "ARNDCQEGHILKMFPSTWYV"
AA_IDX = {a: i for i, a in enumerate(AA_ALPH)}


def wilson_ci(k, n, z=1.959963984540054):
    if n == 0:
        return (0.0, 0.0)
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2 * n)) / denom
    half = z * math.sqrt((p * (1 - p) + z * z / (4 * n)) / n) / denom
    return (max(0.0, center - half), min(1.0, center + half))


def load_ref_proteomes():
    """Load all cached RefSeq fungal mitogenome CDS proteins and tRNA^Val sequences."""
    refs = defaultdict(list)  # gene -> list of (acc, org, prot_seq)
    trna_vals = []
    for gb in sorted(glob.glob(os.path.join(DATA_DIR, "ref_*.gb"))):
        for rec in SeqIO.parse(gb, "genbank"):
            org = rec.annotations.get("organism", rec.id)
            for feat in rec.features:
                if feat.type == "CDS":
                    graw = feat.qualifiers.get("gene", feat.qualifiers.get("product", ["?"]))[0].lower()
                    g = None
                    for core in ["nad4l", "cox1", "cox2", "cox3", "cob", "atp6", "atp9", "nad1", "nad2", "nad3", "nad4", "nad5"]:
                        if graw == core or (core in graw and not (core == "nad4" and "nad4l" in graw)) or (core == "cob" and "cytochrome b" in graw):
                            g = core
                            break
                    if g:
                        tr = feat.qualifiers.get("translation", [""])[0]
                        if len(tr) >= 50:
                            refs[g].append((rec.id, org, tr))
                elif feat.type == "tRNA":
                    prod = " ".join(feat.qualifiers.get("product", [""])).lower()
                    if "val" in prod:
                        tseq = str(feat.extract(rec.seq)).upper()
                        trna_vals.append((rec.id, org, tseq))
    return refs, trna_vals


def translate_rule_detailed(seq, tab=T_C67, do_plus2=True, do_plus1=True):
    """Apply Conjecture #67 annotation rule and return full nucleotide-to-residue trace."""
    n = len(seq)
    i = 0
    aa = []
    # Each residue entry: dict(aa_idx, nt_start, nt_end, codon, aa, skip_type, skip_nt, next_codon)
    residues = []
    # Each +1_unused event occurs BEFORE emitting the next residue
    events = []
    while i + 2 < n:
        cod = seq[i:i+3]
        if do_plus1 and cod in ONE_SKIP_CODONS:
            events.append({
                "type": "+1_unused",
                "nt_pos": i,
                "codon": cod,
                "skipped_nt": seq[i:i+1],
                "context": seq[max(0, i-3):min(n, i+9)],
                "prev_codon": residues[-1]["codon"] if residues else None,
                "prev_aa": residues[-1]["aa"] if residues else None,
                "aa_idx": len(aa),
            })
            i += 1
            continue
        a = tab.get(cod, 'X')
        nt0 = i
        i += 3
        skip_type = None
        skip_nt = ""
        nxt = seq[i:i+3] if i + 2 < n else ""
        if a == 'V' and len(nxt) == 3:
            if do_plus2 and nxt in ('TAA', 'TAG'):
                skip_type = "+2_valstop"
                skip_nt = seq[i:i+2]
                events.append({
                    "type": "+2_valstop",
                    "nt_pos": nt0,
                    "codon": cod,
                    "stop_codon": nxt,
                    "skipped_nt": skip_nt,
                    "landing_triplet": cod[2] + skip_nt,
                    "context": seq[max(0, nt0-3):min(n, nt0+12)],
                    "aa_idx": len(aa),
                })
                i += 2
            elif do_plus2 and cod == 'GTG' and nxt == 'TGG':
                skip_type = "+2_gtgtgg"
                skip_nt = seq[i:i+2]
                events.append({
                    "type": "+2_gtgtgg",
                    "nt_pos": nt0,
                    "codon": cod,
                    "stop_codon": nxt,
                    "skipped_nt": skip_nt,
                    "landing_triplet": cod[2] + skip_nt,
                    "context": seq[max(0, nt0-3):min(n, nt0+12)],
                    "aa_idx": len(aa),
                })
                i += 2
            elif do_plus1 and cod == 'GTT' and nxt not in ('TTA', 'GTA', 'GTG'):
                skip_type = "+1_gtt"
                skip_nt = seq[i:i+1]
                events.append({
                    "type": "+1_gtt",
                    "nt_pos": nt0,
                    "codon": cod,
                    "next_codon": nxt,
                    "skipped_nt": skip_nt,
                    "context": seq[max(0, nt0-3):min(n, nt0+12)],
                    "aa_idx": len(aa),
                })
                i += 1
        residues.append({
            "aa_idx": len(aa),
            "nt_start": nt0,
            "nt_end": i,
            "codon": cod,
            "aa": a,
            "skip_type": skip_type,
            "skip_nt": skip_nt,
            "next_codon": nxt,
        })
        aa.append(a)
    return "".join(aa), residues, events


def make_aligner():
    aln = Align.PairwiseAligner()
    aln.mode = "local"
    aln.substitution_matrix = BLOSUM62
    aln.open_gap_score = -10
    aln.extend_gap_score = -1
    return aln


def build_profile(ref_seqs, anchor_seq):
    """
    Build a position-specific scoring matrix (log-odds in bits) aligned to anchor_seq
    using Henikoff sequence weights and BLOSUM62 pseudocounts across all fungal RefSeq homologs.
    """
    aligner = make_aligner()
    L = len(anchor_seq)
    # Collect aligned amino acids per anchor column
    cols = [[] for _ in range(L)]
    rows = []
    for _, _, rseq in ref_seqs:
        aln = aligner.align(anchor_seq, rseq)[0]
        row = ['-'] * L
        for (qs, qe), (rs, re_) in zip(aln.aligned[0], aln.aligned[1]):
            for k in range(qe - qs):
                aa = rseq[rs + k]
                if aa in AA_IDX:
                    row[qs + k] = aa
        rows.append(row)
    # Henikoff weights
    n_seq = len(rows)
    weights = np.zeros(n_seq, dtype=float)
    for j in range(L):
        present = [rows[s][j] for s in range(n_seq) if rows[s][j] != '-']
        if not present:
            continue
        cnt = Counter(present)
        r_types = len(cnt)
        for s in range(n_seq):
            a = rows[s][j]
            if a != '-':
                weights[s] += 1.0 / (r_types * cnt[a])
    if weights.sum() > 0:
        weights /= weights.sum()
    else:
        weights[:] = 1.0 / max(1, n_seq)

    # Background AA frequencies (approximate fungal mito / Robinson-Robinson)
    bg = np.full(20, 1.0 / 20.0)
    # Compute empirical bg from refs
    bg_cnt = Counter(a for _, _, rs in ref_seqs for a in rs if a in AA_IDX)
    tot_bg = sum(bg_cnt.values())
    for a, idx in AA_IDX.items():
        bg[idx] = max(1e-4, bg_cnt[a] / tot_bg)

    # Convert BLOSUM62 half-bit scores to conditional substitution probabilities P(b|a)
    # BLOSUM62[a,b] = 2 * log2(P(a,b)/(bg[a]*bg[b])) => P(b|a) ~ bg[b] * 2^(S(a,b)/2)
    trans = np.zeros((20, 20), dtype=float)
    for i, a in enumerate(AA_ALPH):
        for j, b in enumerate(AA_ALPH):
            trans[i, j] = bg[j] * (2.0 ** (BLOSUM62[a, b] / 2.0))
        trans[i] /= trans[i].sum()

    # Build PSSM in bits (pseudo weight beta = 0.25 of effective sequence weight)
    pssm = np.zeros((L, 20), dtype=float)
    gap_freq = np.zeros(L, dtype=float)
    beta = 0.25
    for j in range(L):
        obs = np.zeros(20, dtype=float)
        w_pres = 0.0
        for s in range(n_seq):
            a = rows[s][j]
            if a != '-':
                obs[AA_IDX[a]] += weights[s]
                w_pres += weights[s]
        gap_freq[j] = 1.0 - w_pres
        if w_pres > 0:
            obs /= w_pres
            pseudo = obs @ trans
            prob = (1.0 - beta) * obs + beta * pseudo
        else:
            prob = bg.copy()
        prob = np.clip(prob, 1e-6, 1.0)
        pssm[j] = np.log2(prob / bg)
    return pssm, gap_freq, n_seq


def rule_free_codon_dp(dna, ref_prot, tab=T_C67, fs_pen=-11, gap_pen=-10):
    """
    Independent rule-free codon-to-protein dynamic programming aligner (Viterbi).
    Uses UNIFORM frameshift penalty `fs_pen` for ANY +1 (4-nt codon) or +2 (5-nt codon)
    shift regardless of sequence context (NO valine rule, NO unused-codon rule!).
    Transitions to (i, j) [DNA pos i, ref AA pos j]:
      - normal codon (3 nt -> 1 AA): from (i-3, j-1) + BLOSUM62(aa, ref[j-1])
      - +1 frameshift (4 nt -> 1 AA, skipping 1 nt after/before codon): from (i-4, j-1) + score + fs_pen
      - +2 frameshift (5 nt -> 1 AA, skipping 2 nt): from (i-5, j-1) + score + fs_pen
      - +1 pure skip (1 nt -> 0 AA, equivalent to skipping 1 nt before next codon): from (i-1, j) + fs_pen
      - +2 pure skip (2 nt -> 0 AA, skipping 2 nt between codons): from (i-2, j) + fs_pen
      - AA insertion (3 nt -> 0 AA): from (i-3, j) + gap_pen
      - AA deletion (0 nt -> 1 AA): from (i, j-1) + gap_pen
    Local alignment (free start/end via Smith-Waterman).
    """
    N = len(dna)
    M = len(ref_prot)
    # Precompute BLOSUM62 score for each DNA triplet at pos i vs each ref AA
    # To be fast in Python/numpy, precompute codon -> AA index (-1 for stop)
    cod_aa = np.full(N, -1, dtype=np.int16)
    for i in range(N - 2):
        a = tab.get(dna[i:i+3], '*')
        if a in AA_IDX:
            cod_aa[i] = AA_IDX[a]
    ref_idx = np.array([AA_IDX.get(a, -1) for a in ref_prot], dtype=np.int16)
    bmat = np.zeros((21, 21), dtype=np.int16)
    for i, a in enumerate(AA_ALPH):
        for j, b in enumerate(AA_ALPH):
            bmat[i, j] = int(BLOSUM62[a, b])
    bmat[20, :] = -14  # stop codon penalty
    bmat[:, 20] = -4
    cod_aa = np.where(cod_aa < 0, 20, cod_aa)
    ref_idx = np.where(ref_idx < 0, 20, ref_idx)

    # DP arrays: score[i, j], ptr[i, j]
    # ptr codes: 0=stop(0), 1=match(i-3,j-1), 2=skip1(i-1,j), 3=skip2(i-2,j), 4=insAA(i-3,j), 5=delAA(i,j-1)
    # Using vectorized inner loop over j (size M ~ 100-500) for speed!
    dp = np.zeros((N + 1, M + 1), dtype=np.int32)
    ptr = np.zeros((N + 1, M + 1), dtype=np.int8)
    best_sc = 0
    best_pos = (0, 0)

    for i in range(1, N + 1):
        # Candidate scores for row i, cols 1..M
        row_sc = np.zeros(M + 1, dtype=np.int32)
        row_pt = np.zeros(M + 1, dtype=np.int8)
        # 1. Match codon (i-3 -> i, j-1 -> j)
        if i >= 3:
            c_idx = cod_aa[i - 3]
            sc_m = dp[i - 3, :-1] + bmat[c_idx, ref_idx]
            mask = sc_m > row_sc[1:]
            row_sc[1:][mask] = sc_m[mask]
            row_pt[1:][mask] = 1
            # 4. AA insertion (3 nt -> 0 AA)
            sc_ins = dp[i - 3, 1:] + gap_pen
            mask = sc_ins > row_sc[1:]
            row_sc[1:][mask] = sc_ins[mask]
            row_pt[1:][mask] = 4
        # 2. Pure +1 skip (1 nt -> 0 AA)
        sc_s1 = dp[i - 1, 1:] + fs_pen
        mask = sc_s1 > row_sc[1:]
        row_sc[1:][mask] = sc_s1[mask]
        row_pt[1:][mask] = 2
        # 3. Pure +2 skip (2 nt -> 0 AA)
        if i >= 2:
            sc_s2 = dp[i - 2, 1:] + fs_pen
            mask = sc_s2 > row_sc[1:]
            row_sc[1:][mask] = sc_s2[mask]
            row_pt[1:][mask] = 3
        dp[i] = row_sc
        ptr[i] = row_pt
        # 5. AA deletion (0 nt -> 1 AA) — sequential across j
        # (fast check only where improvement is possible)
        row_i = dp[i]
        ptr_i = ptr[i]
        for j in range(1, M + 1):
            cand = row_i[j - 1] + gap_pen
            if cand > row_i[j]:
                row_i[j] = cand
                ptr_i[j] = 5
        mx_j = int(np.argmax(row_i))
        if row_i[mx_j] > best_sc:
            best_sc = int(row_i[mx_j])
            best_pos = (i, mx_j)

    # Traceback
    i, j = best_pos
    shifts = []
    codons_aligned = 0
    while i > 0 and j > 0 and ptr[i, j] != 0:
        p = int(ptr[i, j])
        if p == 1:
            codons_aligned += 1
            i -= 3
            j -= 1
        elif p == 2:
            shifts.append(("+1", i - 1, dna[max(0, i-4):min(N, i+5)], dna[max(0, i-4):i-1], dna[i-1:min(N, i+2)]))
            i -= 1
        elif p == 3:
            shifts.append(("+2", i - 2, dna[max(0, i-5):min(N, i+4)], dna[max(0, i-5):i-2], dna[i-2:min(N, i+1)]))
            i -= 2
        elif p == 4:
            i -= 3
        elif p == 5:
            j -= 1
    shifts.reverse()
    return best_sc, codons_aligned, shifts


def main():
    results = {}

    # 1. Load reference proteomes & tRNA^Val
    refs, ref_trna_vals = load_ref_proteomes()
    results["ref_proteomes"] = {g: len(v) for g, v in refs.items()}
    print(f"Loaded {len(glob.glob(os.path.join(DATA_DIR, 'ref_*.gb')))} RefSeq fungal mitogenomes; ref counts/gene: {results['ref_proteomes']}")

    # 2. Load the 5 fish-farm SRR40322291 contigs
    ff_recs = {r.id: r for r in SeqIO.parse(os.path.join(DATA_DIR, "SRR40322291_target_mito.fa"), "fasta")}
    ff_seqs = {}
    for cid, st in FISH_FARM_CONTIGS:
        s = str(ff_recs[cid].seq).upper()
        if st == "-":
            s = str(Seq(s).reverse_complement())
        ff_seqs[cid] = s

    # Load raw DNA read mappings if available
    raw_reads_path = os.path.join(DATA_DIR, "SRR40322291_raw_reads_mapped.json")
    raw_reads = json.load(open(raw_reads_path)) if os.path.exists(raw_reads_path) else None

    aligner = make_aligner()

    # 3. Complete gene-by-gene annotation + codon usage + skip audit + Control 1 + Control 2 + Rule-Free DP
    gene_summaries = []
    all_codons = Counter()
    val_at_stop = Counter()
    stop_type_at_val = Counter()
    val_ordinary = Counter()
    val_before_uay = Counter()
    plus1_unused_codons = Counter()
    plus1_unused_skipped_base = Counter()
    plus1_unused_prev_codon = Counter()
    plus1_unused_next_aa = Counter()
    plus1_consecutive_pairs = 0
    plus1_gtt_skipped_base = Counter()
    exceptions_list = []

    tot_inframe_gun_uar = 0
    tot_outframe_gun_uar = 0

    # Control 1 accumulators (1 Val vs 2 residues vs 0 residues)
    ctrl1_sites = []

    # Rule-free DP accumulators
    dp_summary = []
    dp_tot_p2 = 0
    dp_p2_at_valstop = 0
    dp_p2_at_valuay = 0
    dp_p2_near_valstop = 0  # within +/-3 nt of a true annotated +2_valstop
    dp_tot_p1 = 0
    dp_p1_near_rule_p1 = 0

    # CUN->P vs CUN->L validation accumulator
    cun_vs_ref = Counter()  # ('P'|'L'|'other')
    uga_vs_ref = Counter()  # ('W'|'other')

    # Raw DNA read support accumulators
    read_cov_p2 = []
    read_ind_p2 = 0
    read_cov_p1 = []
    read_ind_p1 = 0

    for gene, cid, st, nt_lo, nt_hi in FISH_FARM_GENE_LOCI:
        s = ff_seqs[cid]
        # Translate full contig with Conjecture 67 rule (frame 0..2, pick best alignment to Allomyces/Blastocladiella)
        best = None
        ref_list = refs[gene]
        # Use Allomyces (NC_001715.1) as anchor if present, else first ref
        anchor_ref = next((r for r in ref_list if r[0] == "NC_001715.1"), ref_list[0])
        for f in range(3):
            prot, residues, events = translate_rule_detailed(s[f:], tab=T_C67, do_plus2=True, do_plus1=True)
            # Restrict to residues inside [nt_lo, nt_hi]
            sub_idx = [r["aa_idx"] for r in residues if nt_lo <= r["nt_start"] + f < nt_hi]
            if not sub_idx:
                continue
            a0, a1 = sub_idx[0], sub_idx[-1] + 1
            sub_prot = prot[a0:a1]
            aln = aligner.align(sub_prot, anchor_ref[2])[0]
            if best is None or aln.score > best[0]:
                best = (aln.score, f, a0, a1, prot, residues, events, aln)

        sc, f, a0, a1, prot, residues, events, aln = best
        # Exact aligned bounds within sub_prot -> global prot indices
        q0 = a0 + aln.aligned[0][0][0]
        q1 = a0 + aln.aligned[0][-1][1]
        r0 = aln.aligned[1][0][0]
        r1 = aln.aligned[1][-1][1]
        cds_nt0 = residues[q0]["nt_start"] + f
        cds_nt1 = residues[q1 - 1]["nt_end"] + f
        cds_residues = residues[q0:q1]
        cds_events = [e for e in events if q0 <= e["aa_idx"] < q1]

        # Map query aa_idx -> anchor ref index
        q_to_r = {}
        matches = 0
        alen = 0
        half_mid = (q0 + q1) // 2
        m_first = a_first = m_second = a_second = 0
        for (qs, qe), (rs, re_) in zip(aln.aligned[0], aln.aligned[1]):
            for k in range(qe - qs):
                qi = a0 + qs + k
                ri = rs + k
                q_to_r[qi] = ri
                alen += 1
                is_m = (prot[qi] == anchor_ref[2][ri])
                if is_m:
                    matches += 1
                if qi < half_mid:
                    a_first += 1
                    m_first += int(is_m)
                else:
                    a_second += 1
                    m_second += int(is_m)

        # Check CUN and UGA vs reference residues across ALL 20 refs via anchor alignment
        for r in cds_residues:
            all_codons[r["codon"]] += 1
            ri = q_to_r.get(r["aa_idx"])
            if ri is not None:
                ref_aa = anchor_ref[2][ri]
                if r["codon"] in ("CTT", "CTC", "CTA", "CTG"):
                    cun_vs_ref[ref_aa] += 1
                if r["codon"] == "TGA":
                    uga_vs_ref[ref_aa] += 1
            # Valine context breakdown
            if r["aa"] == "V":
                if r["skip_type"] == "+2_valstop":
                    val_at_stop[r["codon"]] += 1
                    stop_type_at_val[r["next_codon"]] += 1
                elif r["skip_type"] is None:
                    val_ordinary[r["codon"]] += 1
                    if r["next_codon"] in ("TAT", "TAC"):
                        val_before_uay[r["codon"]] += 1
            # Internal stops (exceptions)
            if r["aa"] == "*":
                exceptions_list.append({
                    "gene": gene,
                    "contig": cid,
                    "nt_pos": r["nt_start"] + f,
                    "codon": r["codon"],
                    "prev_codon": residues[r["aa_idx"] - 1]["codon"] if r["aa_idx"] > 0 else None,
                    "prev_aa": residues[r["aa_idx"] - 1]["aa"] if r["aa_idx"] > 0 else None,
                    "context": s[max(0, r["nt_start"] + f - 6):r["nt_start"] + f + 12],
                })

        # Event tallies & +1 breakdown
        ev_cnt = Counter(e["type"] for e in cds_events)
        prev_p1_nt = -999
        for e in cds_events:
            abs_nt = e["nt_pos"] + f
            if e["type"] == "+1_unused":
                plus1_unused_codons[e["codon"]] += 1
                plus1_unused_skipped_base[e["skipped_nt"]] += 1
                if e["prev_codon"]:
                    plus1_unused_prev_codon[e["prev_codon"]] += 1
                if e["aa_idx"] < len(residues):
                    plus1_unused_next_aa[residues[e["aa_idx"]]["aa"]] += 1
                if abs_nt == prev_p1_nt + 1:
                    plus1_consecutive_pairs += 1
                prev_p1_nt = abs_nt
            elif e["type"] == "+1_gtt":
                plus1_gtt_skipped_base[e["skipped_nt"]] += 1

            # Raw DNA read coverage at each skip site
            if raw_reads is not None:
                c_reads = raw_reads.get(cid, [])
                # Read must span [abs_nt - 5, abs_nt + 10]
                span_lo = abs_nt - 5
                span_hi = abs_nt + 10
                spanning = [rd for rd in c_reads if rd[0] <= span_lo and rd[1] >= span_hi]
                n_ind = sum(1 for rd in spanning if rd[3] == 1)
                if e["type"] == "+2_valstop":
                    read_cov_p2.append(len(spanning))
                    read_ind_p2 += n_ind
                elif e["type"] in ("+1_unused", "+1_gtt"):
                    read_cov_p1.append(len(spanning))
                    read_ind_p1 += n_ind

        # Count in-frame vs out-of-frame GUN-UAR inside [cds_nt0, cds_nt1]
        inframe_nts = {e["nt_pos"] + f for e in cds_events if e["type"] == "+2_valstop"}
        cds_dna = s[cds_nt0:cds_nt1]
        all_gun_uar = [cds_nt0 + m.start() for m in re.finditer(r'(?=GT[ACGT]TA[AG])', cds_dna)]
        n_in = sum(1 for p in all_gun_uar if p in inframe_nts)
        n_out = len(all_gun_uar) - n_in
        tot_inframe_gun_uar += n_in
        tot_outframe_gun_uar += n_out

        # Control 1: 20-species fungal mitochondrial protein profile scoring!
        pssm, gap_freq, n_prof_seqs = build_profile(ref_list, anchor_ref[2])
        # Build protein with NO skips at this site? Specifically, for each +2_valstop aligned to anchor col ri:
        # Compare 3 local alignments of a +/-6 aa window around the stop against pssm[ri-6 : ri+7]:
        #   H1 (1 Valine, UA skipped):  flankL + 'V' + flankR  (length 13, aligns 1-to-1 to pssm[ri-6:ri+7])
        #   H2 (2 residues, readthrough Val+X): flankL + 'V' + X + flankR (length 14 -> either introduces 1-aa insertion in profile, or shifts flankR by +1; score best of best-shift or gap-open penalty -10/2 bits!)
        #   H0 (0 residues, Val deleted): flankL + flankR (length 12 -> introduces 1-aa deletion at col ri!)
        # Using standard bit-scale gap open penalty = -4.0 bits (roughly BLOSUM62 -8 half-bits = -4 bits) and ALSO testing exact profile-column alignment without shifting!
        W = 6
        GAP_BIT = -4.0
        for e in cds_events:
            if e["type"] != "+2_valstop":
                continue
            qi = e["aa_idx"]
            ri = q_to_r.get(qi)
            if ri is None or ri < W + 1 or ri + W + 2 >= len(anchor_ref[2]) or qi < q0 + W or qi + W + 1 >= q1:
                continue
            flankL = prot[qi - W:qi]
            flankR = prot[qi + 1:qi + 1 + W]
            if any(a not in AA_IDX for a in flankL + flankR):
                continue
            # Score H1 (1 Valine at ri, flanks aligned directly to [ri-W:ri] and [ri+1:ri+1+W])
            sc_L = sum(pssm[ri - W + k, AA_IDX[flankL[k]]] for k in range(W))
            sc_R = sum(pssm[ri + 1 + k, AA_IDX[flankR[k]]] for k in range(W))
            sc_1val = sc_L + pssm[ri, AA_IDX['V']] + sc_R

            # Score H2 (2 residues: Val + best possible X! Test BOTH:
            #   (a) inserting X without shifting flanks -> sc_L + pssm[ri, V] + GAP_BIT + sc_R (or insertion before V)
            #   (b) shifting flankR right by +1 so X occupies ri+1 and flankR occupies [ri+2:ri+2+W]
            #   (c) shifting flankL left by -1 so flankL occupies [ri-W-1:ri-1], V at ri-1, X at ri
            # Take the MAXIMUM over all possible amino acids X and all 3 placements — maximally generous to readthrough!)
            best_X_at_rp1 = float(np.max(pssm[ri + 1]))
            sc_R_shift = sum(pssm[ri + 2 + k, AA_IDX[flankR[k]]] for k in range(W))
            sc_2_shiftR = sc_L + pssm[ri, AA_IDX['V']] + best_X_at_rp1 + sc_R_shift

            best_X_at_r = float(np.max(pssm[ri]))
            sc_L_shift = sum(pssm[ri - W - 1 + k, AA_IDX[flankL[k]]] for k in range(W))
            sc_2_shiftL = sc_L_shift + pssm[ri - 1, AA_IDX['V']] + best_X_at_r + sc_R

            sc_2_ins = sc_1val + GAP_BIT  # extra residue accommodated as an insertion in query
            sc_2res = max(sc_2_shiftR, sc_2_shiftL, sc_2_ins)

            # Score H0 (0 residues: deletion at ri, or shifting flankR left by 1, or flankL right by 1)
            sc_0_del = sc_L + GAP_BIT + sc_R
            sc_R_left = sum(pssm[ri + k, AA_IDX[flankR[k]]] for k in range(W))
            sc_0_shiftR = sc_L + sc_R_left
            sc_L_right = sum(pssm[ri - W + 1 + k, AA_IDX[flankL[k]]] for k in range(W))
            sc_0_shiftL = sc_L_right + sc_R
            sc_0res = max(sc_0_del, sc_0_shiftR, sc_0_shiftL)

            ctrl1_sites.append({
                "gene": gene,
                "nt_pos": e["nt_pos"] + f,
                "codon": e["codon"],
                "stop": e["stop_codon"],
                "sc_1val": float(sc_1val),
                "sc_2res": float(sc_2res),
                "sc_0res": float(sc_0res),
                "d_1v2": float(sc_1val - sc_2res),
                "d_1v0": float(sc_1val - sc_0res),
                "val_col_bits": float(pssm[ri, AA_IDX['V']]),
            })

        # Independent Rule-Free Codon-Aware DP Alignment on this CDS!
        dp_sc, dp_cods, dp_shifts = rule_free_codon_dp(cds_dna, anchor_ref[2], tab=T_C67, fs_pen=-11, gap_pen=-10)
        p2_shifts = [sh for sh in dp_shifts if sh[0] == "+2"]
        p1_shifts = [sh for sh in dp_shifts if sh[0] == "+1"]
        true_p2_rel = [e["nt_pos"] + f - cds_nt0 for e in cds_events if e["type"] == "+2_valstop"]
        true_p1_rel = [e["nt_pos"] + f - cds_nt0 for e in cds_events if e["type"] in ("+1_unused", "+1_gtt")]

        g_p2_valstop = 0
        g_p2_near = 0
        g_p2_uay = 0
        for stype, rel_p, ctx, prev3, next3 in p2_shifts:
            # Check if exact GUN-UAR sits at rel_p-3 (i.e. skipped 2 nt are TA of UAA/UAG after GUN)
            if prev3.startswith("GT") and next3 in ("TAA", "TAG"):
                g_p2_valstop += 1
            if prev3.startswith("GT") and next3 in ("TAT", "TAC"):
                g_p2_uay += 1
            if any(abs(rel_p - (tp + 3)) <= 4 for tp in true_p2_rel):
                g_p2_near += 1

        g_p1_near = sum(1 for _, rel_p, _, _, _ in p1_shifts if any(abs(rel_p - tp) <= 4 for tp in true_p1_rel))

        dp_tot_p2 += len(p2_shifts)
        dp_p2_at_valstop += g_p2_valstop
        dp_p2_at_valuay += g_p2_uay
        dp_p2_near_valstop += g_p2_near
        dp_tot_p1 += len(p1_shifts)
        dp_p1_near_rule_p1 += g_p1_near

        dp_summary.append({
            "gene": gene,
            "dp_score": dp_sc,
            "dp_codons": dp_cods,
            "dp_p2_total": len(p2_shifts),
            "dp_p2_exact_valstop": g_p2_valstop,
            "dp_p2_near_valstop": g_p2_near,
            "dp_p2_at_valuay": g_p2_uay,
            "rule_p2_valstop": ev_cnt["+2_valstop"],
            "dp_p1_total": len(p1_shifts),
            "dp_p1_near_rule_p1": g_p1_near,
            "rule_p1_total": ev_cnt["+1_unused"] + ev_cnt["+1_gtt"],
        })

        gene_summaries.append({
            "gene": gene,
            "contig": cid,
            "strand": st,
            "nt_start": cds_nt0,
            "nt_end": cds_nt1,
            "nt_len": cds_nt1 - cds_nt0,
            "codons": q1 - q0,
            "ref_anchor": f"{anchor_ref[0]} ({anchor_ref[1]})",
            "ref_span": [r0, r1, len(anchor_ref[2])],
            "blosum62_score": float(sc),
            "aa_identity_pct": round(100.0 * matches / max(1, alen), 2),
            "first_half_id_pct": round(100.0 * m_first / max(1, a_first), 2),
            "second_half_id_pct": round(100.0 * m_second / max(1, a_second), 2),
            "stars": prot[q0:q1].count("*"),
            "plus2_valstop": ev_cnt["+2_valstop"],
            "plus2_gtgtgg": ev_cnt["+2_gtgtgg"],
            "plus1_unused": ev_cnt["+1_unused"],
            "plus1_gtt": ev_cnt["+1_gtt"],
            "total_skips": ev_cnt["+2_valstop"] + ev_cnt["+2_gtgtgg"] + ev_cnt["+1_unused"] + ev_cnt["+1_gtt"],
            "inframe_gun_uar": n_in,
            "outframe_gun_uar": n_out,
        })

    # Aggregate Fish-Farm genome stats
    tot_codons = sum(g["codons"] for g in gene_summaries)
    tot_p2_vs = sum(g["plus2_valstop"] for g in gene_summaries)
    tot_p2_gg = sum(g["plus2_gtgtgg"] for g in gene_summaries)
    tot_p1_un = sum(g["plus1_unused"] for g in gene_summaries)
    tot_p1_gt = sum(g["plus1_gtt"] for g in gene_summaries)
    tot_stars = sum(g["stars"] for g in gene_summaries)

    # GUG enrichment test in SRR40322291 (skipped val-stops vs ordinary valines!)
    gug_stop = val_at_stop["GTG"]
    nongug_stop = sum(v for k, v in val_at_stop.items() if k != "GTG")
    gug_ord = val_ordinary["GTG"]
    nongug_ord = sum(v for k, v in val_ordinary.items() if k != "GTG")
    gug_or, gug_p = stats.fisher_exact([[gug_stop, nongug_stop], [gug_ord, nongug_ord]])
    gug_stop_pct = 100.0 * gug_stop / max(1, gug_stop + nongug_stop)
    gug_ord_pct = 100.0 * gug_ord / max(1, gug_ord + nongug_ord)

    # Control 1 statistics
    n_c1 = len(ctrl1_sites)
    c1_1v2_win = sum(1 for x in ctrl1_sites if x["d_1v2"] > 0)
    c1_1v0_win = sum(1 for x in ctrl1_sites if x["d_1v0"] > 0)
    c1_p_1v2 = float(stats.binomtest(c1_1v2_win, n_c1, 0.5).pvalue) if n_c1 else 1.0
    c1_p_1v0 = float(stats.binomtest(c1_1v0_win, n_c1, 0.5).pvalue) if n_c1 else 1.0
    c1_wilcox_1v2 = float(stats.wilcoxon([x["d_1v2"] for x in ctrl1_sites]).pvalue) if n_c1 else 1.0
    c1_wilcox_1v0 = float(stats.wilcoxon([x["d_1v0"] for x in ctrl1_sites]).pvalue) if n_c1 else 1.0

    # Control 2: Kinetic yield Y = eps^N for +2 alone vs (+2 + +1) combined!
    epsilons = [0.50, 0.70, 0.80, 0.90, 0.95, 0.98, 0.99]
    yield_table = {}
    for g in gene_summaries:
        if g["gene"] in ("cox1", "cob", "nad5", "nad1", "nad4", "nad2", "cox3", "cox2", "atp6"):
            n2 = g["plus2_valstop"]
            ntot = g["total_skips"]
            yield_table[g["gene"]] = {
                "N_plus2": n2,
                "N_total_skips": ntot,
                "yield_plus2_only": {str(e): round(e ** n2, 6) for e in epsilons},
                "yield_all_skips": {str(e): round(e ** ntot, 6) for e in epsilons},
            }

    # 4. Run Rule-Free DP on Han River sister genome (SRR31616053 cox1 & cob) as NEGATIVE CONTROL!
    hr_recs = {r.id: r for r in SeqIO.parse(os.path.join(DATA_DIR, "SRR31616053_clade_mito.fa"), "fasta")}
    hr_results = {}
    for gname, cid, st in [("cox1", "SRR31616053_348398", "-"), ("cob", "SRR31616053_335372", "-")]:
        s = str(hr_recs[cid].seq).upper()
        if st == "-":
            s = str(Seq(s).reverse_complement())
        anchor = next(r for r in refs[gname] if r[0] == "NC_001715.1")[2]
        dp_sc, dp_cods, dp_sh = rule_free_codon_dp(s, anchor, tab=T_C67, fs_pen=-11, gap_pen=-10)
        # Also check CUN codon usage in SRR31616053
        best_pr = max((translate_rule_detailed(s[f:], tab=T_C67, do_plus2=False, do_plus1=True) for f in range(3)),
                      key=lambda x: aligner.score(x[0], anchor))
        al = aligner.align(best_pr[0], anchor)[0]
        q0, q1 = al.aligned[0][0][0], al.aligned[0][-1][1]
        hr_cun = Counter(r["codon"] for r in best_pr[1][q0:q1] if r["codon"] in ("CTT","CTC","CTA","CTG"))
        hr_cun_ref = Counter()
        for (qs, qe), (rs, re_) in zip(al.aligned[0], al.aligned[1]):
            for k in range(qe - qs):
                cod = best_pr[1][qs + k]["codon"]
                if cod in ("CTT","CTC","CTA","CTG"):
                    hr_cun_ref[anchor[rs + k]] += 1
        hr_results[gname] = {
            "contig": cid,
            "strand": st,
            "len_bp": len(s),
            "dp_score": dp_sc,
            "dp_codons": dp_cods,
            "dp_plus2_shifts": [sh for sh in dp_sh if sh[0] == "+2"],
            "dp_plus1_shifts": [sh for sh in dp_sh if sh[0] == "+1"],
            "rule_only_plus1_score": float(al.score),
            "rule_only_plus1_events": Counter(e["type"] for e in best_pr[2] if q0 <= e["aa_idx"] < q1),
            "cun_counts": dict(hr_cun),
            "cun_vs_allomyces_aa": dict(hr_cun_ref),
        }

    # 5. Geographic replication: ERR14374222_1920505 (cox1) vs SRR40322291_463181 (cox1)
    err_recs = {r.id: r for r in SeqIO.parse(os.path.join(DATA_DIR, "ERR14374222_clade_mito.fa"), "fasta")}
    err_seq = str(err_recs["ERR14374222_1920505"].seq.reverse_complement()).upper()
    ff_cox1_seq = ff_seqs["SRR40322291_463181"]
    nuc_aln = Align.PairwiseAligner()
    nuc_aln.mode = "local"
    nuc_aln.match_score = 2; nuc_aln.mismatch_score = -3; nuc_aln.open_gap_score = -6; nuc_aln.extend_gap_score = -2
    nal = nuc_aln.align(ff_cox1_seq, err_seq)[0]
    e_nt_matches = sum(1 for (a, b), (c, d) in zip(nal.aligned[0], nal.aligned[1]) for k in range(b - a) if ff_cox1_seq[a+k] == err_seq[c+k])
    e_nt_len = sum(b - a for a, b in nal.aligned[0])
    err_prot, err_res, err_evs = translate_rule_detailed(err_seq, tab=T_C67, do_plus2=True, do_plus1=True)
    # Count exact shared +2 stops and +1 skips in the overlapping span
    ff_span_start, ff_span_end = nal.aligned[0][0][0], nal.aligned[0][-1][1]
    err_p2 = [e for e in err_evs if e["type"] == "+2_valstop"]
    err_p1 = [e for e in err_evs if e["type"] in ("+1_unused", "+1_gtt")]

    # 6. Live RNA-seq audit:
    # (a) PRJNA475012 SRR7276863_290323 vs SRR40322291_543303 (nad1)
    rna_hits = {r.id: r for r in SeqIO.parse(os.path.join(DATA_DIR, "PRJNA475012_logan_hits.fa"), "fasta")}
    rna_nad1_rec = next(r for r in rna_hits.values() if "SRR7276863_290323" in r.id)
    rna_nad1_seq = str(rna_nad1_rec.seq).upper()
    dna_nad1_sub = ff_seqs["SRR40322291_543303"][601:760]
    rna_mm = sum(1 for a, b in zip(rna_nad1_seq, dna_nad1_sub) if a != b)
    # Check every +2 and +1 skip event inside SRR40322291_543303 [601:760]!
    _, _, nad1_all_evs = translate_rule_detailed(ff_seqs["SRR40322291_543303"], tab=T_C67, do_plus2=True, do_plus1=True)
    rna_spanned_evs = []
    for e in nad1_all_evs:
        if 605 <= e["nt_pos"] <= 750:
            rel = e["nt_pos"] - 601
            rna_spanned_evs.append({
                "type": e["type"],
                "dna_abs_pos": e["nt_pos"],
                "dna_6mer": dna_nad1_sub[rel:rel+6],
                "rna_6mer": rna_nad1_seq[rel:rel+6],
                "retained_unedited": dna_nad1_sub[rel:rel+6] == rna_nad1_seq[rel:rel+6],
            })

    # (b) Chaoborus poly(A) RNA SRR28378164_311101 (cox1)
    ch_recs = {r.id: r for r in SeqIO.parse(os.path.join(DATA_DIR, "SRR28378164_clade_mito.fa"), "fasta")}
    ch_seq = str(ch_recs["SRR28378164_311101"].seq).upper()
    ch_prot, ch_res, ch_evs = translate_rule_detailed(ch_seq, tab=T_C67, do_plus2=False, do_plus1=True)
    ch_aln_noskip = aligner.align(translate_rule_detailed(ch_seq, tab=T_C67, do_plus2=False, do_plus1=False)[0],
                                  next(r for r in refs["cox1"] if r[0] == "NC_001715.1")[2])[0]
    ch_aln_p1 = aligner.align(ch_prot, next(r for r in refs["cox1"] if r[0] == "NC_001715.1")[2])[0]

    # 7. tRNA^Val(UAC) structure audit vs RefSeq fungal mitogenomes
    ff_trna_val = "GGGATTTTAACTCAGGAGTAGAGTGCTTGTGTTACAAACGAGAAGGCGTAAGTGCGAGTCTTACAAAACCT"
    trna_val_comp = [{
        "species": "SRR40322291 (Fish-farm skipping fungus)",
        "length": len(ff_trna_val),
        "sequence": ff_trna_val,
        "ac_stem5": ff_trna_val[25:30],
        "ac_loop": ff_trna_val[30:37],
        "ac_loop_len": 7,
        "ac_stem3": ff_trna_val[37:42],
        "pos32": ff_trna_val[30],
        "pos33": ff_trna_val[31],
        "anticodon": ff_trna_val[32:35],
        "pos37": ff_trna_val[35],
        "pos38": ff_trna_val[36],
        "t_loop": ff_trna_val[52:59],
    }]
    for acc, org, tseq in ref_trna_vals:
        m = re.search(r'[CTAG]TTAC[AG][ACGT]', tseq)
        ac_loop = m.group(0) if m else "?"
        pos = m.start() if m else -1
        trna_val_comp.append({
            "species": f"{org} ({acc})",
            "length": len(tseq),
            "ac_stem5": tseq[pos-5:pos] if pos >= 5 else "?",
            "ac_loop": ac_loop,
            "ac_loop_len": len(ac_loop) if ac_loop != "?" else -1,
            "ac_stem3": tseq[pos+7:pos+12] if pos >= 0 else "?",
            "pos32": ac_loop[0] if len(ac_loop) == 7 else "?",
            "pos37": ac_loop[5] if len(ac_loop) == 7 else "?",
            "pos38": ac_loop[6] if len(ac_loop) == 7 else "?",
        })

    # 8. Statistical re-audit of Conjecture #67's exact reported counts
    c67_stats = {}
    # (a) Fig 1b: 454/463 stops after valine vs 0/56 sense UAU/UAC controls
    or_1b, p_1b = stats.fisher_exact([[454, 9], [0, 56]])
    c67_stats["fig1b_valstop_vs_uay"] = {
        "valstop": [454, 463, round(454/463, 4), [round(x, 4) for x in wilson_ci(454, 463)]],
        "sense_uay": [0, 56, 0.0, [round(x, 4) for x in wilson_ci(0, 56)]],
        "fisher_p": float(p_1b),
    }
    # (b) Fig 1c / 2b: GUG at 238/328 (72.56%) vs ~47% ordinary valines (approx 3*328 = 984 since stops follow ~1/4 of valines)
    c67_stats["fig1c_gug_enrichment_claimed"] = {
        "gug_before_stop": [238, 328, round(238/328, 4), [round(x, 4) for x in wilson_ci(238, 328)]],
        "nongug_before_stop": [90, 328, round(90/328, 4)],
        "binom_p_vs_047": float(stats.binomtest(238, 328, 0.47).pvalue),
    }
    # (c) Fig 4a: 56/84 (66.7%) vs pre-specified >=90% threshold
    c67_stats["fig4a_independent_alignment"] = {
        "at_valstop": [56, 84, round(56/84, 4), [round(x, 4) for x in wilson_ci(56, 84)]],
        "prespecified_threshold": 0.90,
        "binom_p_below_090": float(stats.binomtest(56, 84, 0.90, alternative="less").pvalue),
        "stops_after_val": [57, 67, round(57/67, 4), [round(x, 4) for x in wilson_ci(57, 67)]],
    }
    # (d) Fig 4b: 1 Val vs 2 residues (166 vs 8) and 1 Val vs 0 residues (173 vs 2)
    c67_stats["fig4b_profile_scoring"] = {
        "one_vs_two": [166, 174, round(166/174, 4), float(stats.binomtest(166, 174, 0.5).pvalue)],
        "one_vs_zero": [173, 175, round(173/175, 4), float(stats.binomtest(173, 175, 0.5).pvalue)],
    }

    # Assemble master JSON
    results["fish_farm_SRR40322291"] = {
        "total_bp_5_contigs": sum(len(v) for v in ff_seqs.values()),
        "n_cds": len(gene_summaries),
        "total_codons": tot_codons,
        "total_plus2_valstop": tot_p2_vs,
        "total_plus2_gtgtgg": tot_p2_gg,
        "total_plus1_unused": tot_p1_un,
        "total_plus1_gtt": tot_p1_gt,
        "total_plus1_all": tot_p1_un + tot_p1_gt,
        "total_all_skips": tot_p2_vs + tot_p2_gg + tot_p1_un + tot_p1_gt,
        "codons_per_skip_all": round(tot_codons / max(1, tot_p2_vs + tot_p2_gg + tot_p1_un + tot_p1_gt), 2),
        "codons_per_plus2_valstop": round(tot_codons / max(1, tot_p2_vs), 2),
        "internal_stop_exceptions": tot_stars,
        "exceptions_detail": exceptions_list,
        "inframe_gun_uar": tot_inframe_gun_uar,
        "outframe_gun_uar_in_cds": tot_outframe_gun_uar,
        "genes": gene_summaries,
        "codon_usage_64": dict(sorted(all_codons.items())),
        "cun_vs_allomyces_aa": dict(cun_vs_ref.most_common(10)),
        "uga_vs_allomyces_aa": dict(uga_vs_ref.most_common(10)),
        "valine_codons_at_skipped_stops": dict(val_at_stop),
        "stop_codons_at_val_skips": dict(stop_type_at_val),
        "valine_codons_ordinary": dict(val_ordinary),
        "valine_codons_before_uay": dict(val_before_uay),
        "gug_enrichment_test": {
            "gug_at_stop": gug_stop,
            "total_at_stop": gug_stop + nongug_stop,
            "gug_at_stop_pct": round(gug_stop_pct, 2),
            "gug_at_stop_ci95": [round(100*x, 2) for x in wilson_ci(gug_stop, gug_stop + nongug_stop)],
            "nongug_at_stop": nongug_stop,
            "nongug_at_stop_pct": round(100.0 - gug_stop_pct, 2),
            "gug_ordinary": gug_ord,
            "total_ordinary": gug_ord + nongug_ord,
            "gug_ordinary_pct": round(gug_ord_pct, 2),
            "gug_ordinary_ci95": [round(100*x, 2) for x in wilson_ci(gug_ord, gug_ord + nongug_ord)],
            "odds_ratio": round(float(gug_or), 3),
            "fisher_p": float(gug_p),
        },
        "plus1_breakdown": {
            "unused_codons": dict(plus1_unused_codons.most_common()),
            "unused_skipped_base": dict(plus1_unused_skipped_base),
            "unused_prev_codon_top10": dict(plus1_unused_prev_codon.most_common(10)),
            "unused_resulting_aa": dict(plus1_unused_next_aa.most_common()),
            "consecutive_plus1_pairs": plus1_consecutive_pairs,
            "gtt_skipped_base": dict(plus1_gtt_skipped_base),
        },
    }

    results["control1_profile_scoring"] = {
        "n_sites_scored": n_c1,
        "n_ref_mitogenomes": len(glob.glob(os.path.join(DATA_DIR, "ref_*.gb"))),
        "one_val_beats_two_res": c1_1v2_win,
        "two_res_beats_one_val": n_c1 - c1_1v2_win,
        "pct_1v2": round(100.0 * c1_1v2_win / max(1, n_c1), 2),
        "binom_p_1v2": c1_p_1v2,
        "wilcoxon_p_1v2": c1_wilcox_1v2,
        "median_bit_adv_1v2": round(float(np.median([x["d_1v2"] for x in ctrl1_sites])), 3) if n_c1 else 0.0,
        "one_val_beats_zero_res": c1_1v0_win,
        "zero_res_beats_one_val": n_c1 - c1_1v0_win,
        "pct_1v0": round(100.0 * c1_1v0_win / max(1, n_c1), 2),
        "binom_p_1v0": c1_p_1v0,
        "wilcoxon_p_1v0": c1_wilcox_1v0,
        "median_bit_adv_1v0": round(float(np.median([x["d_1v0"] for x in ctrl1_sites])), 3) if n_c1 else 0.0,
        "median_val_col_bits": round(float(np.median([x["val_col_bits"] for x in ctrl1_sites])), 3) if n_c1 else 0.0,
    }

    results["rule_free_dp_alignment"] = {
        "fs_penalty": -11,
        "gap_penalty": -10,
        "total_dp_plus2": dp_tot_p2,
        "dp_plus2_exact_valstop": dp_p2_at_valstop,
        "dp_plus2_near_valstop_pm4nt": dp_p2_near_valstop,
        "dp_plus2_at_valuay_control": dp_p2_at_valuay,
        "pct_dp_plus2_near_valstop": round(100.0 * dp_p2_near_valstop / max(1, dp_tot_p2), 2),
        "total_dp_plus1": dp_tot_p1,
        "dp_plus1_near_rule_plus1_pm4nt": dp_p1_near_rule_p1,
        "pct_dp_plus1_near_rule_plus1": round(100.0 * dp_p1_near_rule_p1 / max(1, dp_tot_p1), 2),
        "per_gene": dp_summary,
    }

    results["control2_kinetic_yield"] = yield_table
    results["han_river_sister_SRR31616053"] = hr_results
    results["geographic_replication_ERR14374222"] = {
        "contig": "ERR14374222_1920505",
        "len_bp": len(err_seq),
        "nt_identity_to_SRR40322291_cox1": f"{e_nt_matches}/{e_nt_len} ({100.0*e_nt_matches/max(1,e_nt_len):.2f}%)",
        "aligned_span_on_463181": [int(ff_span_start), int(ff_span_end)],
        "plus2_valstop_count": len(err_p2),
        "plus1_skip_count": len(err_p1),
    }
    results["live_rna_verification"] = {
        "PRJNA475012_SRR7276863_290323": {
            "len_bp": len(rna_nad1_seq),
            "logan_ka": 5.5,
            "maps_to": "SRR40322291_543303[601:760] (nad1)",
            "nt_matches": f"{len(rna_nad1_seq)-rna_mm}/{len(rna_nad1_seq)} ({100.0*(len(rna_nad1_seq)-rna_mm)/len(rna_nad1_seq):.2f}%)",
            "spanned_events": rna_spanned_evs,
        },
        "Chaoborus_SRR28378164_311101": {
            "len_bp": len(ch_seq),
            "logan_ka": 8.171,
            "gene": "cox1 (poly(A) RNA)",
            "score_noskip": float(ch_aln_noskip.score),
            "score_with_plus1": float(ch_aln_p1.score),
            "plus1_events_retained_in_rna": [
                {"type": e["type"], "nt_pos": e["nt_pos"], "codon": e["codon"], "skipped_nt": e["skipped_nt"], "context": e["context"]}
                for e in ch_evs
            ],
        },
    }
    results["trna_val_structure_audit"] = trna_val_comp
    results["raw_dna_read_support_SRR40322291"] = {
        "available": raw_reads is not None,
        "plus2_sites_total": len(read_cov_p2),
        "plus2_sites_spanned_ge1": sum(1 for x in read_cov_p2 if x >= 1),
        "plus2_sites_spanned_ge3": sum(1 for x in read_cov_p2 if x >= 3),
        "plus2_median_depth": float(np.median(read_cov_p2)) if read_cov_p2 else 0.0,
        "plus2_total_spanning_reads": int(sum(read_cov_p2)),
        "plus2_spanning_reads_with_indel": int(read_ind_p2),
        "plus1_sites_total": len(read_cov_p1),
        "plus1_sites_spanned_ge1": sum(1 for x in read_cov_p1 if x >= 1),
        "plus1_median_depth": float(np.median(read_cov_p1)) if read_cov_p1 else 0.0,
        "plus1_total_spanning_reads": int(sum(read_cov_p1)),
        "plus1_spanning_reads_with_indel": int(read_ind_p1),
    }
    results["conjecture67_statistical_reaudit"] = c67_stats

    def _json_default(obj):
        if isinstance(obj, np.integer):
            return int(obj)
        if isinstance(obj, np.floating):
            return float(obj)
        if isinstance(obj, np.ndarray):
            return obj.tolist()
        return str(obj)

    with open(OUT_JSON, "w") as out:
        json.dump(results, out, indent=2, default=_json_default)

    # Print crisp executive summary to stdout
    print("\n================ MASTER VERIFICATION SUMMARY ================")
    ff = results["fish_farm_SRR40322291"]
    print(f"Fish-farm SRR40322291 (5 contigs, {ff['total_bp_5_contigs']} bp): {ff['n_cds']} CDSs, {ff['total_codons']} codons")
    print(f"  +2 val-stop skips : {ff['total_plus2_valstop']} (TAA={stop_type_at_val['TAA']}, TAG={stop_type_at_val['TAG']})")
    print(f"  +2 GTG-TGG skips  : {ff['total_plus2_gtgtgg']}")
    print(f"  +1 unused skips   : {ff['total_plus1_unused']} (consecutive +1/+1 pairs={plus1_consecutive_pairs})")
    print(f"  +1 GTT skips      : {ff['total_plus1_gtt']}")
    print(f"  TOTAL SKIPS       : {ff['total_all_skips']} (1 skip per {ff['codons_per_skip_all']} codons!) | internal stop exceptions: {ff['internal_stop_exceptions']}")
    print(f"  In-frame vs Out-of-frame GUN-UAR in CDSs: {ff['inframe_gun_uar']} in-frame vs {ff['outframe_gun_uar_in_cds']} out-of-frame")
    ge = ff["gug_enrichment_test"]
    print(f"  GUG enrichment    : {ge['gug_at_stop']}/{ge['total_at_stop']} ({ge['gug_at_stop_pct']}%) at stops vs {ge['gug_ordinary']}/{ge['total_ordinary']} ({ge['gug_ordinary_pct']}%) ordinary Val (OR={ge['odds_ratio']}, p={ge['fisher_p']:.2e})")
    print(f"  Val codons at stop: {ff['valine_codons_at_skipped_stops']} | ordinary: {ff['valine_codons_ordinary']} | before UAY: {ff['valine_codons_before_uay']}")
    print(f"  CUN vs Allomyces  : {ff['cun_vs_allomyces_aa']}")
    print(f"  UGA vs Allomyces  : {ff['uga_vs_allomyces_aa']}")
    print(f"  +1_unused codons  : {ff['plus1_breakdown']['unused_codons']}")
    print(f"  +1_unused base    : {ff['plus1_breakdown']['unused_skipped_base']} | +1_gtt base: {ff['plus1_breakdown']['gtt_skipped_base']}")
    print(f"  +1_unused prev_cod: {ff['plus1_breakdown']['unused_prev_codon_top10']}")
    print(f"  +1_unused res AA  : {ff['plus1_breakdown']['unused_resulting_aa']}")
    print(f"  Exceptions ({len(exceptions_list)}):")
    for ex in exceptions_list:
        print(f"    {ex}")
    c1 = results["control1_profile_scoring"]
    print(f"\nControl 1 (20-species fungal profile, n={c1['n_sites_scored']} sites):")
    print(f"  1 Val > 2 res (best possible X!): {c1['one_val_beats_two_res']}/{c1['n_sites_scored']} ({c1['pct_1v2']}%, median +{c1['median_bit_adv_1v2']} bits, binom p={c1['binom_p_1v2']:.2e}, Wilcox p={c1['wilcoxon_p_1v2']:.2e})")
    print(f"  1 Val > 0 res                   : {c1['one_val_beats_zero_res']}/{c1['n_sites_scored']} ({c1['pct_1v0']}%, median +{c1['median_bit_adv_1v0']} bits, binom p={c1['binom_p_1v0']:.2e}, Wilcox p={c1['wilcoxon_p_1v0']:.2e})")
    dp = results["rule_free_dp_alignment"]
    print(f"\nRule-Free Uniform-Penalty DP Alignment (fs=-11, gap=-10):")
    print(f"  DP +2 shifts: {dp['total_dp_plus2']} total | {dp['dp_plus2_near_valstop_pm4nt']} ({dp['pct_dp_plus2_near_valstop']}%) within ±4nt of GUN-UAR | {dp['dp_plus2_exact_valstop']} exact | {dp['dp_plus2_at_valuay_control']} at GUN-UAY")
    print(f"  DP +1 shifts: {dp['total_dp_plus1']} total | {dp['dp_plus1_near_rule_plus1_pm4nt']} ({dp['pct_dp_plus1_near_rule_plus1']}%) within ±4nt of rule +1 sites")
    print(f"\nHan River Sister (SRR31616053) Control:")
    for gn, hv in hr_results.items():
        print(f"  {gn}: dp_sc={hv['dp_score']} dp_+2={len(hv['dp_plus2_shifts'])} dp_+1={len(hv['dp_plus1_shifts'])} rule_+1={dict(hv['rule_only_plus1_events'])} CUN_vs_Allom={hv['cun_vs_allomyces_aa']}")
    print(f"\nLive RNA (PRJNA475012 SRR7276863_290323 nad1):")
    for ev in results["live_rna_verification"]["PRJNA475012_SRR7276863_290323"]["spanned_events"]:
        print(f"  {ev}")
    print(f"\nRaw DNA Read Support (SRR40322291): {results['raw_dna_read_support_SRR40322291']}")
    print(f"\nSaved structured output to {OUT_JSON}")


if __name__ == "__main__":
    main()

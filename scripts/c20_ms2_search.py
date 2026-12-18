#!/usr/bin/env python3
"""
Independent Proteogenomic MS2 Search & Red-Team Verification Engine for Conjecture #20.

Searches real Q Exactive HF (PXD008622 testis, PXD040344 caecum) and LTQ Orbitrap Elite
(PXD001002 ovary) MGF spectra directly against GHDA01.1:
  - Pass 1: Exhaustive search of ALL non-repetitive stop-rich TAA/TAG contigs (>=180aa, >=3 stops)
            using Q at stops + exact reversed decoys + ordinary terminal-stop controls (2,504 genes)
            + ordinary internal positive-control peptides (mass calibration & sensitivity).
  - Pass 2: Global Standard-Code Paralog Check across ALL 344,409 contigs of GHDA01.1 (6 frames,
            I=L, Q/K, GA/AG) to expose any stop-crossing peptide already encoded without a stop!
  - Pass 3: Unbiased ALL-19-AA substitution + Gly+Ala / Ala+Gly diagnostic cleavage ion +
            K-tryptic-cleavage + exact fragment-ion mass gap (b_i - b_{i-1} and y_{n-i+1} - y_{n-i})
            measurement directly on raw MS2 spectra!
"""

import gzip
import json
import math
import re
import time
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np

DATA_DIR = Path("/Users/andrewrobinson/research/claude-conjectures-verifications/data/c20")
MGF_DIR = DATA_DIR / "mgf"
GHDA_PATH = DATA_DIR / "GHDA01.1.fsa_nt.gz"

# Exact monoisotopic residue masses (with fixed Carbamidomethyl-C = +57.021464)
AA_MASS = {
    'G': 57.02146372, 'A': 71.03711379, 'S': 87.03202841, 'P': 97.05276385,
    'V': 99.06841391, 'T': 101.04767847, 'C': 160.03064867,  # C + 57.021464 (CAM)
    'I': 113.08406398, 'L': 113.08406398, 'N': 114.04292745, 'D': 115.02694303,
    'Q': 128.05857751, 'K': 128.09496302, 'E': 129.04259309, 'M': 131.04048465,
    'H': 137.05891186, 'F': 147.06841391, 'R': 156.10111103, 'Y': 163.06332853,
    'W': 186.07931295,
    'm': 147.03539925,  # Oxidized Met (M + 15.9949146)
    'q': 129.04259309,  # Deamidated Gln (Q + 0.9840156 = E)
}
H2O = 18.01056468
PROTON = 1.00727647

# 19 distinct monoisotopic standard AA codes (I=L merged as L)
DISTINCT_19_AA = ['G','A','S','P','V','T','C','L','N','D','Q','K','E','M','H','F','R','Y','W']

STD_TABLE = {
    'TTT':'F','TTC':'F','TTA':'L','TTG':'L','CTT':'L','CTC':'L','CTA':'L','CTG':'L',
    'ATT':'I','ATC':'I','ATA':'I','ATG':'M','GTT':'V','GTC':'V','GTA':'V','GTG':'V',
    'TCT':'S','TCC':'S','TCA':'S','TCG':'S','CCT':'P','CCC':'P','CCA':'P','CCG':'P',
    'ACT':'T','ACC':'T','ACA':'T','ACG':'T','GCT':'A','GCC':'A','GCA':'A','GCG':'A',
    'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','CAT':'H','CAC':'H','CAA':'Q','CAG':'Q',
    'AAT':'N','AAC':'N','AAA':'K','AAG':'K','GAT':'D','GAC':'D','GAA':'E','GAG':'E',
    'TGT':'C','TGC':'C','TGA':'*','TGG':'W','CGT':'R','CGC':'R','CGA':'R','CGG':'R',
    'AGT':'S','AGC':'S','AGA':'R','AGG':'R','GGT':'G','GGC':'G','GGA':'G','GGG':'G',
}
RC_TRANS = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def pep_neutral_mass(seq):
    return sum(AA_MASS[c] for c in seq) + H2O


def reverse_tryptic(seq):
    # Reverse everything before C-terminal K/R (or full seq if no C-term K/R)
    if seq[-1] in ("K", "R"):
        return seq[:-1][::-1] + seq[-1]
    return seq[::-1]


def theoretical_by_ions(seq, max_z=2):
    """Return sorted arrays of b1, y1 (and optionally b2, y2) m/z values."""
    n = len(seq)
    masses = [AA_MASS[c] for c in seq]
    b1 = []
    cur = PROTON
    for i in range(n - 1):
        cur += masses[i]
        b1.append(cur)
    y1 = []
    cur = H2O + PROTON
    for i in range(n - 1, 0, -1):
        cur += masses[i]
        y1.append(cur)
    if max_z >= 2:
        b2 = [(m + PROTON) / 2.0 for m in b1]
        y2 = [(m + PROTON) / 2.0 for m in y1]
        return b1, y1, b2, y2
    return b1, y1, [], []


def score_spectrum_vs_peptide(mz_arr, int_arr, seq, charge, frag_tol=0.015, stop_positions=None):
    """
    Fast high-resolution HCD hyperscore + stop-flanking annotation.
    Uses binary search on sorted peak m/z array.
    """
    max_z = 2 if charge >= 3 else 1
    b1, y1, b2, y2 = theoretical_by_ions(seq, max_z=max_z)
    n_peaks = len(mz_arr)
    if n_peaks == 0:
        return None

    max_int = float(int_arr.max()) if n_peaks else 1.0
    if max_int <= 0:
        return None

    def match_series(ions):
        matched = []
        sum_rel = 0.0
        for idx, theo in enumerate(ions):
            j = int(np.searchsorted(mz_arr, theo))
            best_err = frag_tol + 1.0
            best_i = -1
            for k in (j - 1, j):
                if 0 <= k < n_peaks:
                    err = abs(mz_arr[k] - theo)
                    if err <= frag_tol and err < best_err:
                        best_err = err
                        best_i = k
            if best_i >= 0:
                rel = float(int_arr[best_i]) / max_int
                matched.append((idx + 1, float(mz_arr[best_i]), theo, float(mz_arr[best_i] - theo), rel))
                sum_rel += math.sqrt(rel)
        return matched, sum_rel

    mb1, sb1 = match_series(b1)
    my1, sy1 = match_series(y1)
    mb2, sb2 = match_series(b2) if b2 else ([], 0.0)
    my2, sy2 = match_series(y2) if y2 else ([], 0.0)

    nb = len({m[0] for m in mb1} | {m[0] for m in mb2})
    ny = len({m[0] for m in my1} | {m[0] for m in my2})
    total_ions = nb + ny
    if total_ions < 5:
        return None

    # Hyperscore: log(nb! * ny! * (1 + 100 * sum_sqrt_rel_intensity))
    # Plus bonus for consecutive ion ladders!
    b_idx = sorted({m[0] for m in mb1} | {m[0] for m in mb2})
    y_idx = sorted({m[0] for m in my1} | {m[0] for m in my2})
    consec_b = sum(1 for a, b in zip(b_idx, b_idx[1:]) if b == a + 1)
    consec_y = sum(1 for a, b in zip(y_idx, y_idx[1:]) if b == a + 1)

    sum_int = sb1 + sy1 + 0.5 * (sb2 + sy2)
    hscore = (
        math.lgamma(nb + 1)
        + math.lgamma(ny + 1)
        + math.log1p(50.0 * sum_int)
        + 0.7 * (consec_b + consec_y)
    )

    # Check stop-flanking direct mass gap if stop_positions given
    stop_audit = []
    if stop_positions:
        b1_map = {m[0]: m[1] for m in mb1}
        y1_map = {m[0]: m[1] for m in my1}
        L = len(seq)
        for sp in stop_positions:
            # sp is 0-indexed residue position of stop (1-indexed is sp+1)
            # b_{sp} ends just before stop; b_{sp+1} includes stop!
            # y_{L-sp-1} ends just after stop (C-term side); y_{L-sp} includes stop!
            b_before = b1_map.get(sp)
            b_after = b1_map.get(sp + 1)
            y_before = y1_map.get(L - sp - 1)
            y_after = y1_map.get(L - sp)
            # Also check boundary (sp == 0 -> b1 is N-term + stop; y_{L-1} and precursor)
            b_gap = (b_after - b_before) if (b_before is not None and b_after is not None) else None
            y_gap = (y_after - y_before) if (y_before is not None and y_after is not None) else None
            # Check broader flanking coverage (any b <= sp or y >= L-sp, AND any b >= sp+1 or y <= L-sp-1)
            has_n_flank = any(i <= sp for i in b_idx) or any(i >= L - sp for i in y_idx)
            has_c_flank = any(i >= sp + 1 for i in b_idx) or any(i <= L - sp - 1 for i in y_idx)

            # Check Gly+Ala / Ala+Gly diagnostic internal cleavage ions!
            # If Q (128.05858) were actually GA (57.02146 + 71.03711) or AG (71.03711 + 57.02146):
            ga_hits = []
            if b_before is not None:
                for label, dm in (("b+G", 57.02146372), ("b+A", 71.03711379)):
                    theo = b_before + dm
                    j = int(np.searchsorted(mz_arr, theo))
                    for k in (j - 1, j):
                        if 0 <= k < n_peaks and abs(mz_arr[k] - theo) <= frag_tol:
                            ga_hits.append((label, float(mz_arr[k]), float(mz_arr[k] - theo), float(int_arr[k] / max_int)))
            if y_before is not None:
                for label, dm in (("y+G", 57.02146372), ("y+A", 71.03711379)):
                    theo = y_before + dm
                    j = int(np.searchsorted(mz_arr, theo))
                    for k in (j - 1, j):
                        if 0 <= k < n_peaks and abs(mz_arr[k] - theo) <= frag_tol:
                            ga_hits.append((label, float(mz_arr[k]), float(mz_arr[k] - theo), float(int_arr[k] / max_int)))

            stop_audit.append({
                "pos0": sp,
                "b_gap": round(b_gap, 5) if b_gap is not None else None,
                "y_gap": round(y_gap, 5) if y_gap is not None else None,
                "has_n_flank": has_n_flank,
                "has_c_flank": has_c_flank,
                "ga_diag_ions": ga_hits,
            })

    return {
        "hscore": round(hscore, 3),
        "nb": nb,
        "ny": ny,
        "total_ions": total_ions,
        "consec": consec_b + consec_y,
        "frag_cov": round((nb + ny) / (2.0 * (len(seq) - 1)), 3),
        "median_frag_err": round(float(np.median([abs(m[3]) for m in (mb1 + my1)])), 5) if (mb1 or my1) else None,
        "stop_audit": stop_audit,
    }


def iter_mgf(path):
    """Stream spectra from an MGF file as (title, scans, pepmass, charge, mz_arr, int_arr)."""
    title = ""
    scans = ""
    pepmass = 0.0
    charge = 2
    mzs = []
    ints = []
    in_ions = False
    with open(path, "r") as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            if s == "BEGIN IONS":
                in_ions = True
                title = ""
                scans = ""
                pepmass = 0.0
                charge = 2
                mzs = []
                ints = []
            elif s == "END IONS":
                in_ions = False
                if pepmass > 0 and len(mzs) >= 8:
                    mz_a = np.array(mzs, dtype=np.float64)
                    in_a = np.array(ints, dtype=np.float64)
                    # Keep top 120 most intense peaks for speed & noise suppression
                    if len(mz_a) > 120:
                        top_idx = np.argpartition(in_a, -120)[-120:]
                        mz_a = mz_a[top_idx]
                        in_a = in_a[top_idx]
                    order = np.argsort(mz_a)
                    yield title, scans, pepmass, charge, mz_a[order], in_a[order]
            elif in_ions:
                c0 = s[0]
                if c0.isdigit():
                    parts = s.split()
                    if len(parts) >= 2:
                        mzs.append(float(parts[0]))
                        ints.append(float(parts[1]))
                elif s.startswith("PEPMASS="):
                    pepmass = float(s[8:].split()[0])
                elif s.startswith("CHARGE="):
                    ch = s[7:].strip().rstrip("+").rstrip("-")
                    try:
                        charge = int(ch)
                    except ValueError:
                        charge = 2
                elif s.startswith("TITLE="):
                    title = s[6:]
                elif s.startswith("SCANS="):
                    scans = s[6:]


def build_pass1_database():
    """
    Build Pass 1 search index:
      - TARGET_STOP: stop-crossing tryptic peptides (0+1 MC) from all non-repetitive stop-rich contigs (>=200aa, >=3 stops)
      - DECOY_STOP: exact reversed tryptic decoys of TARGET_STOP
      - CTRL_ORD_STOP: terminal-stop-crossing peptides (TAA/TAG -> Q) from 2,504 ordinary amphipod genes
      - CTRL_ORD_INT: internal tryptic peptides from 400 ordinary amphipod genes (sensitivity & mass accuracy benchmark)
    """
    sr = json.load(open(DATA_DIR / "ghda_stop_rich_taatag.json"))
    ord_genes = json.load(open(DATA_DIR / "ghda_ordinary_controls.json"))

    def is_real(x):
        aa = x["aa_q"]
        c = Counter(aa)
        kmers = len({aa[i:i+6] for i in range(len(aa)-5)}) / max(1, len(aa)-5)
        return c.most_common(1)[0][1]/len(aa) < 0.22 and sum(v for _, v in c.most_common(3))/len(aa) < 0.45 and kmers > 0.70

    real_sr = [x for x in sr if x["orf_len"] >= 200 and x["n_stops"] >= 3 and is_real(x)]
    print(f"Pass 1 stop-rich contigs (>=200aa, >=3 stops, non-repetitive): {len(real_sr):,}")

    # Map peptide -> list of metadata entries
    # Each entry: (neutral_mass, seq, category, stop_positions_tuple, meta_contig)
    entries = []
    seen_target = {}  # (seq, stop_tuple) -> [contigs]

    for x in real_sr:
        aa = x["aa_q"]
        cid = x["contig"]
        stop_map = {p: (cod, p4) for p, cod, p4 in x["stops"]}
        stop_pos = set(stop_map.keys())
        cuts = sorted(set([0] + [m.end() for m in re.finditer(r"[KR](?!P)", aa)] + [len(aa)]))
        for i in range(len(cuts) - 1):
            for mc in (1, 2):
                if i + mc >= len(cuts):
                    continue
                s, e = cuts[i], cuts[i + mc]
                if not (7 <= e - s <= 26):
                    continue
                sub = aa[s:e]
                if "X" in sub:
                    continue
                st = tuple(p - s for p in sorted(stop_pos) if s <= p < e)
                if not st:
                    continue
                # Avoid peptides where stop is at very first or last residue? Keep all, we record pos!
                key = (sub, st)
                if key not in seen_target:
                    seen_target[key] = []
                if len(seen_target[key]) < 5:
                    cods = tuple(stop_map[s + p][0] for p in st)
                    p4s = tuple(stop_map[s + p][1] for p in st)
                    seen_target[key].append((cid, s, cods, p4s, x["gc"], x["n_stops"], x["orf_len"]))

    for (seq, st), meta in seen_target.items():
        # Unmodified + optionally 1 oxidized M
        m0 = pep_neutral_mass(seq)
        entries.append((m0, seq, "TARGET_STOP", st, meta[0]))
        dseq = reverse_tryptic(seq)
        entries.append((m0, dseq, "DECOY_STOP", st, meta[0]))
        if "M" in seq and seq.count("M") <= 2:
            # First M oxidized
            idx = seq.index("M")
            mseq = seq[:idx] + "m" + seq[idx+1:]
            m1 = pep_neutral_mass(mseq)
            entries.append((m1, mseq, "TARGET_STOP", st, meta[0]))
            entries.append((m1, reverse_tryptic(mseq), "DECOY_STOP", st, meta[0]))

    # Ordinary terminal-stop readthrough control (2,504 genes)
    seen_ctrl_stop = set()
    for g in ord_genes:
        # Join last 30 aa + Q + first 30 aa of 3'UTR
        pref = g["aa_prefix"]
        suff = g["aa_suffix"]
        if not pref or not suff:
            continue
        joined = pref + "Q" + suff
        sp = len(pref)
        cuts = sorted(set([0] + [m.end() for m in re.finditer(r"[KR](?!P)", joined)] + [len(joined)]))
        for i in range(len(cuts) - 1):
            for mc in (1, 2):
                if i + mc >= len(cuts):
                    continue
                s, e = cuts[i], cuts[i + mc]
                if not (7 <= e - s <= 26):
                    continue
                if s <= sp < e:
                    sub = joined[s:e]
                    if "X" in sub or sub in seen_ctrl_stop:
                        continue
                    seen_ctrl_stop.add(sub)
                    st = (sp - s,)
                    m0 = pep_neutral_mass(sub)
                    entries.append((m0, sub, "CTRL_ORD_STOP", st, (g["contig"], 0, (g["stop_codon"],), (g["plus4"],), g["gc"], 1, g["orf_len"])))

    # Ordinary internal positive-control peptides (400 ordinary genes, 0 MC, to benchmark mass accuracy & score scale)
    seen_pos = set()
    for g in ord_genes[:500]:
        aa = g["aa_prefix"]
        cuts = sorted(set([0] + [m.end() for m in re.finditer(r"[KR](?!P)", aa)] + [len(aa)]))
        for i in range(len(cuts) - 1):
            s, e = cuts[i], cuts[i + 1]
            if 8 <= e - s <= 24:
                sub = aa[s:e]
                if "X" not in sub and sub not in seen_pos:
                    seen_pos.add(sub)
                    m0 = pep_neutral_mass(sub)
                    entries.append((m0, sub, "CTRL_ORD_POS", (), (g["contig"], 0, (), (), g["gc"], 0, g["orf_len"])))

    entries.sort(key=lambda x: x[0])
    masses = np.array([e[0] for e in entries], dtype=np.float64)
    cats = Counter(e[2] for e in entries)
    print("Pass 1 indexed peptide entries:", dict(cats))
    return entries, masses, seen_target


def search_mgf_files(mgf_paths, entries, masses, ppm_tol=6.0, frag_tol=0.015, min_hscore=20.0):
    all_hits = []
    pos_ppm_errors = []
    pos_frag_errors = []
    spec_counts = {}

    for mp in mgf_paths:
        t0 = time.time()
        n_spec = 0
        n_hits = 0
        fname = mp.name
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
                        "file": fname,
                        "title": title,
                        "scans": scans,
                        "pepmass": pepmass,
                        "charge": charge,
                        "obs_mass": round(neutral_obs, 5),
                        "theo_mass": round(m_theo, 5),
                        "ppm_err": round(ppm_err, 3),
                        "seq": seq,
                        "cat": cat,
                        "stop_pos": list(st),
                        "contig": meta[0],
                        "codons": list(meta[2]),
                        "plus4": list(meta[3]),
                        "gc": meta[4],
                        "n_stops_gene": meta[5],
                        "orf_len": meta[6],
                        **sc,
                    }
                    if best is None or cand["hscore"] > best["hscore"]:
                        best = cand
            if best is not None:
                if best["cat"] == "CTRL_ORD_POS":
                    pos_ppm_errors.append(best["ppm_err"])
                    if best["median_frag_err"] is not None:
                        pos_frag_errors.append(best["median_frag_err"])
                all_hits.append(best)
                n_hits += 1
        spec_counts[fname] = n_spec
        print(f"  {fname}: {n_spec:,} spectra searched in {time.time()-t0:.1f}s -> {n_hits} hits (hscore>={min_hscore})", flush=True)

    return all_hits, spec_counts, pos_ppm_errors, pos_frag_errors


def global_paralog_check(target_peptides):
    """
    Check EVERY discovered stop-crossing peptide against ALL 6 frames of ALL 344,409 contigs
    of GHDA01.1 under Standard Genetic Code 1 (checking exact match with I=L normalization,
    AND Q->K, AND Q->GA / Q->AG substitutions!).
    """
    # Build lookup sets normalized with I->L
    norm_exact = {}
    norm_variants = defaultdict(list)
    for p in target_peptides:
        clean = p.upper().replace("I", "L")
        norm_exact[clean] = p
        norm_variants[clean].append((p, "EXACT_Q"))
        # Also test K, GA, AG at every Q position
        for i, ch in enumerate(clean):
            if ch == "Q":
                norm_variants[clean[:i] + "K" + clean[i+1:]].append((p, f"PARALOG_K@{i}"))
                norm_variants[clean[:i] + "GA" + clean[i+1:]].append((p, f"PARALOG_GA@{i}"))
                norm_variants[clean[:i] + "AG" + clean[i+1:]].append((p, f"PARALOG_AG@{i}"))

    # Use Aho-Corasick-like fixed-length prefix filter (first 6 aa) for speed
    prefix6 = defaultdict(list)
    for v in norm_variants:
        prefix6[v[:6]].append(v)
    p6_set = set(prefix6.keys())

    found = defaultdict(list)
    name, chunks = None, []

    def check_seq(cid, seq):
        rc = seq.translate(RC_TRANS)[::-1]
        for strand, s in (("+", seq), ("-", rc)):
            L = len(s)
            for frame in (0, 1, 2):
                n = ((L - frame) // 3) * 3
                if n < 21:
                    continue
                aa = "".join(STD_TABLE.get(s[i:i+3], "*") for i in range(frame, frame + n, 3)).replace("I", "L")
                # Split by * so ONLY standard-code uninterrupted ORFs are checked!
                for seg in aa.split("*"):
                    if len(seg) < 7:
                        continue
                    for j in range(len(seg) - 6):
                        k6 = seg[j:j+6]
                        if k6 in p6_set:
                            for v in prefix6[k6]:
                                if seg.startswith(v, j):
                                    for orig_p, kind in norm_variants[v]:
                                        if len(found[orig_p]) < 10:
                                            found[orig_p].append((cid, strand, frame, kind, v))

    with gzip.open(GHDA_PATH, "rt") as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    check_seq(name, "".join(chunks).upper())
                name = line[1:].strip().split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
        if name is not None:
            check_seq(name, "".join(chunks).upper())

    return dict(found)


def run_all_aa_audit(testis_mgfs, top_contigs, ppm_tol=6.0, frag_tol=0.015):
    """
    Unbiased Pass 3: For every stop-rich contig that had high-scoring hits,
    test ALL 19 distinct standard amino acids at EVERY internal stop codon
    + reversed decoys + tryptic K-cleavage peptides terminating at the stop!
    """
    sr = json.load(open(DATA_DIR / "ghda_stop_rich_taatag.json"))
    by_cid = {x["contig"]: x for x in sr}

    entries = []
    seen = set()
    for cid in top_contigs:
        x = by_cid.get(cid)
        if not x:
            continue
        aa = x["aa_q"]
        stop_map = {p: (cod, p4) for p, cod, p4 in x["stops"]}
        stop_pos = set(stop_map.keys())
        cuts = sorted(set([0] + [m.end() for m in re.finditer(r"[KR](?!P)", aa)] + [len(aa)]))
        for i in range(len(cuts) - 1):
            for mc in (1, 2):
                if i + mc >= len(cuts):
                    continue
                s, e = cuts[i], cuts[i + mc]
                if not (7 <= e - s <= 26):
                    continue
                sub = aa[s:e]
                if "X" in sub:
                    continue
                st = [p - s for p in sorted(stop_pos) if s <= p < e]
                if len(st) != 1:
                    continue
                sp = st[0]
                cod, p4 = stop_map[s + sp]
                # Test all 19 distinct AAs at sp!
                for aa_sub in DISTINCT_19_AA:
                    mut = sub[:sp] + aa_sub + sub[sp+1:]
                    key = (mut, aa_sub, "SPAN")
                    if key in seen:
                        continue
                    seen.add(key)
                    m0 = pep_neutral_mass(mut)
                    entries.append((m0, mut, f"AA_{aa_sub}", (sp,), (cid, s, (cod,), (p4,), x["gc"], x["n_stops"], x["orf_len"])))
                    entries.append((m0, reverse_tryptic(mut), f"DECOY_{aa_sub}", (sp,), (cid, s, (cod,), (p4,), x["gc"], x["n_stops"], x["orf_len"])))

                # Also test tryptic cleavage AT THE STOP if stop were K or R!
                # N-term fragment ending at stop (sub[:sp] + 'K' or 'R')
                for kr in ("K", "R"):
                    nterm = sub[:sp] + kr
                    if 7 <= len(nterm) <= 26 and ("X" not in nterm):
                        key = (nterm, kr, "CLEAVE_N")
                        if key not in seen:
                            seen.add(key)
                            m0 = pep_neutral_mass(nterm)
                            entries.append((m0, nterm, f"CLEAVE_{kr}", (sp,), (cid, s, (cod,), (p4,), x["gc"], x["n_stops"], x["orf_len"])))
                    # C-term fragment starting right after stop (sub[sp+1:])
                    cterm = sub[sp+1:]
                    if 7 <= len(cterm) <= 26 and ("X" not in cterm):
                        key = (cterm, kr, "CLEAVE_C")
                        if key not in seen:
                            seen.add(key)
                            m0 = pep_neutral_mass(cterm)
                            entries.append((m0, cterm, "CLEAVE_AFTER_STOP", (), (cid, s, (cod,), (p4,), x["gc"], x["n_stops"], x["orf_len"])))

    entries.sort(key=lambda z: z[0])
    masses = np.array([e[0] for e in entries], dtype=np.float64)
    print(f"\nPass 3 All-19-AA + K/R-cleavage indexed entries: {len(entries):,} across {len(top_contigs)} contigs")
    hits, _, _, _ = search_mgf_files(testis_mgfs, entries, masses, ppm_tol=ppm_tol, frag_tol=frag_tol, min_hscore=20.0)
    return hits


def is_complete_mgf(path):
    try:
        with open(path, "rb") as f:
            f.seek(max(0, path.stat().st_size - 64))
            tail = f.read().decode("ascii", errors="ignore")
        return "END IONS" in tail
    except Exception:
        return False


def main():
    import sys
    if len(sys.argv) > 1:
        all_mgfs = [Path(p) for p in sys.argv[1:] if is_complete_mgf(Path(p))]
    else:
        all_mgfs = [p for p in sorted(MGF_DIR.glob("*.mgf")) if is_complete_mgf(p)]
    testis_mgfs = [p for p in all_mgfs if p.name.startswith("Q")]
    ctrl_mgfs = [p for p in all_mgfs if not p.name.startswith("Q")]
    all_mgfs = testis_mgfs + ctrl_mgfs
    print(f"Found {len(testis_mgfs)} complete testis MGFs ({[p.name for p in testis_mgfs]}) and {len(ctrl_mgfs)} somatic/ovary control MGFs ({[p.name for p in ctrl_mgfs]})")

    entries, masses, seen_target = build_pass1_database()
    hits, spec_counts, pos_ppm, pos_frag = search_mgf_files(all_mgfs, entries, masses, ppm_tol=6.0, frag_tol=0.015, min_hscore=20.0)

    # Compute decoy max score and empirical thresholds!
    decoy_hits = [h for h in hits if h["cat"] == "DECOY_STOP"]
    max_decoy = max((h["hscore"] for h in decoy_hits), default=0.0)
    # Also compute 99th / top-5 decoy scores
    decoy_scores = sorted([h["hscore"] for h in decoy_hits], reverse=True)
    print(f"\n=== PASS 1 SUMMARY ===")
    print(f"Total spectra searched: {sum(spec_counts.values()):,} ({spec_counts})")
    if pos_ppm:
        print(f"Positive-control ordinary peptides: n={len(pos_ppm)}, median ppm={np.median(pos_ppm):.3f} (IQR {np.percentile(pos_ppm,25):.3f} to {np.percentile(pos_ppm,75):.3f}), median frag err={np.median(pos_frag):.5f} Da")
    print(f"Top 10 DECOY_STOP hscores: {decoy_scores[:10]} (max_decoy={max_decoy})")

    # Count hits above max_decoy (strict 0-decoy threshold, just like Conjecture #20!) and above 35.0
    for thresh_name, thr in [("above_max_decoy", max_decoy), ("hscore>=35", 35.0), ("hscore>=30", 30.0)]:
        by_cat = Counter(h["cat"] for h in hits if h["hscore"] > thr)
        by_cat_testis = Counter(h["cat"] for h in hits if h["hscore"] > thr and h["file"].startswith("Q"))
        by_cat_ctrl = Counter(h["cat"] for h in hits if h["hscore"] > thr and not h["file"].startswith("Q"))
        print(f"  Threshold {thresh_name} (>{thr:.2f}): ALL={dict(by_cat)} | TESTIS={dict(by_cat_testis)} | SOMATIC/OVARY={dict(by_cat_ctrl)}")

    # Extract high-confidence stop-crossing hits (hscore > max_decoy AND hscore >= 30)
    thr_strict = max(max_decoy, 30.0)
    strict_targets = [h for h in hits if h["cat"] == "TARGET_STOP" and h["hscore"] > thr_strict]
    uniq_peps = sorted({h["seq"].upper() for h in strict_targets})
    uniq_contigs = sorted({h["contig"] for h in strict_targets})
    print(f"\nStrict TARGET_STOP hits (hscore > {thr_strict:.2f}): {len(strict_targets)} PSMs, {len(uniq_peps)} unique peptides, {len(uniq_contigs)} contigs")

    # Run Pass 2: Global Standard-Code Paralog Check on ALL strict + borderline (>28) target peptides
    cand_peps = sorted({h["seq"].upper() for h in hits if h["cat"] == "TARGET_STOP" and h["hscore"] >= 28.0})
    print(f"\nRunning Pass 2 Global Standard-Code Paralog Check across all 344,409 GHDA01.1 contigs for {len(cand_peps)} peptides...")
    t0 = time.time()
    paralogs = global_paralog_check(cand_peps)
    print(f"  Done in {time.time()-t0:.1f}s. Peptides with Standard-Code paralog/match in GHDA01.1: {len(paralogs)} / {len(cand_peps)}")
    for p, matches in list(paralogs.items())[:15]:
        print(f"    PARALOG HIT: {p} -> {matches[:3]}")

    # Run Pass 3: Unbiased ALL-19-AA + K/R-cleavage audit on top contigs (all strict contigs + top 40 contigs by max hscore)
    contig_best = {}
    for h in hits:
        if h["cat"] == "TARGET_STOP":
            c = h["contig"]
            if c not in contig_best or h["hscore"] > contig_best[c]:
                contig_best[c] = h["hscore"]
    top_contigs = [c for c, _ in sorted(contig_best.items(), key=lambda z: z[1], reverse=True)[:50]]
    all_aa_hits = run_all_aa_audit(testis_mgfs, top_contigs, ppm_tol=6.0, frag_tol=0.015)

    # Summarize Pass 3 AA specificity
    p3_decoy_max = max((h["hscore"] for h in all_aa_hits if h["cat"].startswith("DECOY_")), default=0.0)
    p3_thr = max(p3_decoy_max, 30.0)
    p3_counts = Counter(h["cat"] for h in all_aa_hits if h["hscore"] > p3_thr and not h["cat"].startswith("DECOY_"))
    p3_counts_30 = Counter(h["cat"] for h in all_aa_hits if h["hscore"] > 30.0 and not h["cat"].startswith("DECOY_"))
    p3_decoy_30 = Counter(h["cat"] for h in all_aa_hits if h["hscore"] > 30.0 and h["cat"].startswith("DECOY_"))
    print(f"\n=== PASS 3 ALL-19-AA & TRYPTIC-K-CLEAVAGE AUDIT ===")
    print(f"Pass 3 max decoy hscore: {p3_decoy_max:.2f}")
    print(f"Above max decoy (>{p3_thr:.2f}): {dict(p3_counts)}")
    print(f"Above hscore 30.0: TARGET={dict(p3_counts_30)} | DECOY={dict(p3_decoy_30)}")

    # Save full structured outputs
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
        "pass1_hits": [h for h in hits if h["cat"] != "CTRL_ORD_POS" and h["hscore"] >= 25.0],
        "pass2_paralogs": paralogs,
        "pass3_max_decoy": p3_decoy_max,
        "pass3_hits": [h for h in all_aa_hits if h["hscore"] >= 26.0],
    }
    out_path = DATA_DIR / "ms2_search_results.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved full MS2 search results to {out_path}")


if __name__ == "__main__":
    main()

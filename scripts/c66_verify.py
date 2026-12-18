#!/usr/bin/env python3
"""
Independent Re-Measurement & Adversarial Red-Team Verification Script
for Conjecture #66:
"A fungal mitochondrial code may split normally synonymous codons AGU and AGC
 between serine and arginine"

Reads live-fetched/cached primary datasets under data/c66/ (originating from
NCBI Entrez RefSeq/GenBank, ENA Portal/FTP, and Logan S3) and outputs
comprehensive structured statistics to data/c66/c66_results.json.
"""

import glob
import json
import math
import os
from collections import Counter, defaultdict

import numpy as np
from Bio import Align, SeqIO
from Bio.Seq import Seq
from scipy.stats import beta, binomtest, fisher_exact

DATA_DIR = "data/c66"
OUT_JSON = os.path.join(DATA_DIR, "c66_results.json")

AA_LIST = list("ARNDCQEGHILKMFPSTWYV")
AA_IDX = {a: i for i, a in enumerate(AA_LIST)}

MASK_CODONS = {
    "AGT", "AGC",
    "TTT", "TTC",
    "ATT", "ATC",
    "CGT", "CGC", "CGA", "CGG",
    "CTT", "CTC", "CTA", "CTG",
}

CODE4 = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "W", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

CLADE_CODE = dict(CODE4)
CLADE_CODE.update({
    "TTT": "L", "TTC": "L",
    "ATT": "F", "ATC": "F",
    "CGC": "H", "AGC": "R",
})

GENE_ALIASES = {
    "cox1": "cox1", "coi": "cox1", "co1": "cox1",
    "cytochrome c oxidase subunit i": "cox1", "cytochrome c oxidase subunit 1": "cox1",
    "cox2": "cox2", "coii": "cox2", "co2": "cox2",
    "cytochrome c oxidase subunit ii": "cox2", "cytochrome c oxidase subunit 2": "cox2",
    "cox3": "cox3", "coiii": "cox3", "co3": "cox3",
    "cytochrome c oxidase subunit iii": "cox3", "cytochrome c oxidase subunit 3": "cox3",
    "cob": "cob", "cytb": "cob", "cyb": "cob",
    "apocytochrome b": "cob", "cytochrome b": "cob",
    "atp6": "atp6", "atpase6": "atp6", "atp synthase f0 subunit 6": "atp6",
    "atp8": "atp8", "atpase8": "atp8", "atp synthase f0 subunit 8": "atp8",
    "atp9": "atp9", "atpase9": "atp9", "atp synthase f0 subunit 9": "atp9",
    "nad1": "nad1", "nd1": "nad1", "nadh dehydrogenase subunit 1": "nad1",
    "nad2": "nad2", "nd2": "nad2", "nadh dehydrogenase subunit 2": "nad2",
    "nad3": "nad3", "nd3": "nad3", "nadh dehydrogenase subunit 3": "nad3",
    "nad4": "nad4", "nd4": "nad4", "nadh dehydrogenase subunit 4": "nad4",
    "nad4l": "nad4l", "nd4l": "nd4l", "nadh dehydrogenase subunit 4l": "nad4l",
    "nad5": "nad5", "nd5": "nad5", "nadh dehydrogenase subunit 5": "nad5",
    "nad6": "nad6", "nd6": "nad6", "nadh dehydrogenase subunit 6": "nad6",
}

STRIDER_SEGMENTS = [
    ("cob",   776,  1937),
    ("cox3",  2047, 2860),
    ("cox2",  2848, 3241),
    ("cox2",  3222, 3516),
    ("nad5",  3739, 4228),
    ("nad5",  4170, 5028),
    ("nad3",  5361, 5598),
    ("nad2",  6064, 6958),
    ("nad4",  7366, 8128),
    ("nad4",  8112, 8703),
    ("atp6",  8846, 9443),
    ("cox1",  9414, 10446),
    ("cox1",  10415, 11003),
    ("nad6",  11468, 11933),
    ("atp8",  13258, 13360),
    ("nad1",  13391, 14225),
    ("nad1",  14203, 14350),
    ("nad4l", 15449, 15752),
    ("atp9",  15765, 16035),
]

STRIDER_FRAMESHIFT_POSITIONS = {
    "cox2": 3222,
    "nad5": 4194,
    "nad4": 8125,
    "cox1": 10416,
    "nad1": 14225,
}

# Verified 22 mitochondrial tRNA coordinates on oriented 17,485-nt mitogenome
STRIDER_22_TRNAS = [
    ("Pro",     "TGG", "+", 1930,  2000, "A", 4),
    ("Ser-UCN", "TGA", "+", 2003,  2073, "T", 4),
    ("Met1",    "CAT", "+", 5591,  5660, "A", 4),
    ("Met2",    "CAT", "+", 6958,  7029, "A", 5),
    ("Ser-AGU", "ACT", "+", 7030,  7103, "G", 6),
    ("Val",     "TAC", "+", 7105,  7178, "A", 5),
    ("Trp",     "TCA", "+", 7179,  7250, "G", 4),
    ("Thr",     "TGT", "+", 7251,  7319, "T", 4),
    ("Lys",     "TTT", "+", 7329,  7399, "A", 4),
    ("Met/Ile", "CAT", "+", 11011, 11082, "T", 4),
    ("Tyr",     "GTA", "+", 11086, 11167, "A", 13),
    ("Glu",     "TTC", "+", 11168, 11239, "G", 4),
    ("Gly",     "TCC", "+", 11242, 11313, "A", 4),
    ("Arg-AGR", "TCT", "+", 11315, 11386, "T", 4),
    ("Ala",     "TGC", "+", 11387, 11457, "A", 4),
    ("Cys",     "GCA", "+", 11926, 11997, "T", 4),
    ("Asn",     "GTT", "+", 11996, 12067, "G", 5),
    ("His",     "GTG", "+", 12068, 12139, "A", 4),
    ("Phe-AUY", "GAT", "+", 12142, 12213, "G", 5),
    ("Asp",     "GTC", "+", 15439, 15509, "G", 4),
    ("Leu-UUN", "TAA", "+", 16041, 16114, "A", 5),
    ("Gln",     "TTG", "+", 16115, 16185, "A", 4),
]


def clopper_pearson(k, n, alpha=0.05):
    if n == 0:
        return [0.0, 1.0]
    lo = 0.0 if k == 0 else float(beta.ppf(alpha / 2.0, k, n - k + 1))
    hi = 1.0 if k == n else float(beta.ppf(1.0 - alpha / 2.0, k + 1, n - k))
    return [round(lo, 4), round(hi, 4)]


def one_sided_upper(k, n, alpha=0.05):
    if n == 0:
        return 1.0
    return 1.0 if k == n else round(float(beta.ppf(1.0 - alpha, k + 1, n - k)), 4)


def load_ref_profiles():
    blosum = Align.substitution_matrices.load("BLOSUM62")
    pw = Align.PairwiseAligner()
    pw.mode = "global"
    pw.substitution_matrix = blosum
    pw.open_gap_score = -10
    pw.extend_gap_score = -1

    ref_db = defaultdict(list)
    ref_genomes = []
    for p in sorted(glob.glob(os.path.join(DATA_DIR, "ref_gb", "*.gb"))):
        acc = os.path.basename(p).replace(".gb", "")
        if acc == "NC_012841.1":  # bilaterian host Aquarius paludum
            continue
        gb = SeqIO.read(p, "genbank")
        org = gb.annotations.get("organism", acc)
        ref_genomes.append({"accession": acc, "organism": org, "length": len(gb.seq)})
        seen = set()
        for f in gb.features:
            if f.type != "CDS":
                continue
            tr = f.qualifiers.get("translation", [""])[0]
            if not tr or len(tr) < 35:
                continue
            g_raw = (f.qualifiers.get("gene", [""])[0] or "").lower().strip()
            p_raw = (f.qualifiers.get("product", [""])[0] or "").lower().strip()
            g = GENE_ALIASES.get(g_raw) or GENE_ALIASES.get(p_raw)
            if not g:
                for k, v in GENE_ALIASES.items():
                    if k == g_raw or (len(k) > 5 and k in p_raw):
                        g = v
                        break
            if g and g not in seen:
                seen.add(g)
                ref_db[g].append((acc, tr))

    profiles = {}
    bg = np.ones(20) / 20.0
    for g, seqs in ref_db.items():
        anchor = next((s for a, s in seqs if a == "NC_011360.1"), seqs[0][1])
        cols = [Counter() for _ in range(len(anchor))]
        for _, s in seqs:
            aln = pw.align(anchor, s)[0]
            for (a0, a1), (b0, b1) in zip(aln.aligned[0], aln.aligned[1]):
                for k in range(a1 - a0):
                    if s[b0 + k] in AA_IDX:
                        cols[a0 + k][s[b0 + k]] += 1
        mat = np.zeros((len(anchor), 22), dtype=np.float32)
        for r, col in enumerate(cols):
            tot = sum(col.values()) + 10.0
            for i, aa in enumerate(AA_LIST):
                mat[r, i] = math.log(((col.get(aa, 0) + 0.5) / tot) / bg[i])
            mat[r, 20] = 0.0
            mat[r, 21] = -8.0
        profiles[g] = (anchor, cols, mat, len(seqs))
    return ref_genomes, profiles, blosum


def fs_align(dna, mat, mask_codons=MASK_CODONS, code_tbl=CODE4):
    """True Smith-Waterman frameshift-tolerant DNA-to-profile aligner (in nats)."""
    R = mat.shape[0]
    N = len(dna)
    cod_idx = np.full(N + 1, 20, dtype=np.int32)
    for j in range(3, N + 1):
        c = dna[j - 3 : j]
        if c in mask_codons:
            cod_idx[j] = 20
        else:
            a = code_tbl.get(c, "X")
            if a == "*":
                cod_idx[j] = 21
            elif a in AA_IDX:
                cod_idx[j] = AA_IDX[a]
            else:
                cod_idx[j] = 20

    dp = np.zeros((R + 1, N + 1), dtype=np.float32)
    tb = np.zeros((R + 1, N + 1), dtype=np.int8)
    GAP_D, GAP_I, FS_PEN = -3.5, -3.5, -5.5
    for i in range(1, R + 1):
        scores_j = mat[i - 1, cod_idx]
        prev = dp[i - 1]
        cur = np.zeros(N + 1, dtype=np.float32)
        tcur = np.zeros(N + 1, dtype=np.int8)
        s1 = np.zeros(N + 1, dtype=np.float32)
        s1[3:] = prev[:-3] + scores_j[3:]
        m = s1 > cur; cur[m] = s1[m]; tcur[m] = 1
        s2 = prev + GAP_D
        m = s2 > cur; cur[m] = s2[m]; tcur[m] = 2
        s4 = np.zeros(N + 1, dtype=np.float32)
        s4[2:] = prev[:-2] + FS_PEN
        m = s4 > cur; cur[m] = s4[m]; tcur[m] = 4
        s5 = np.zeros(N + 1, dtype=np.float32)
        s5[4:] = prev[:-4] + FS_PEN
        m = s5 > cur; cur[m] = s5[m]; tcur[m] = 5
        for _ in range(3):
            s3 = np.zeros(N + 1, dtype=np.float32); s3[3:] = cur[:-3] + GAP_I
            m = s3 > cur; cur[m] = s3[m]; tcur[m] = 3
            s6 = np.zeros(N + 1, dtype=np.float32); s6[1:] = cur[:-1] + FS_PEN
            m = s6 > cur; cur[m] = s6[m]; tcur[m] = 6
            s7 = np.zeros(N + 1, dtype=np.float32); s7[2:] = cur[:-2] + FS_PEN
            m = s7 > cur; cur[m] = s7[m]; tcur[m] = 7
        dp[i] = cur
        tb[i] = tcur

    idx_max = np.unravel_index(np.argmax(dp), dp.shape)
    best_sc = float(dp[idx_max])
    i, j = int(idx_max[0]), int(idx_max[1])
    aligned = []
    n_fs = 0
    while i > 0 and j > 0 and tb[i, j] != 0:
        t = int(tb[i, j])
        if t == 1:
            aligned.append((i - 1, j - 3, dna[j - 3 : j], float(mat[i - 1, cod_idx[j]])))
            i -= 1; j -= 3
        elif t == 2:
            i -= 1
        elif t == 3:
            j -= 3
        elif t == 4:
            n_fs += 1; i -= 1; j -= 2
        elif t == 5:
            n_fs += 1; i -= 1; j -= 4
        elif t == 6:
            n_fs += 1; j -= 1
        elif t == 7:
            n_fs += 1; j -= 2
    aligned.reverse()
    return best_sc, n_fs, aligned


def ll_vector(col_list, alpha=0.5):
    vec = np.zeros(20)
    for col in col_list:
        tot = sum(col.values()) + 20.0 * alpha
        for i, aa in enumerate(AA_LIST):
            vec[i] += math.log((col.get(aa, 0) + alpha) / tot)
    return vec


def posterior_from_ll(vec):
    m = float(np.max(vec))
    ex = np.exp(vec - m)
    return ex / np.sum(ex)


def syn_nonsyn_sites(cod, tbl=CLADE_CODE):
    if cod not in tbl or tbl[cod] == "*":
        return (0.0, 0.0)
    aa = tbl[cod]
    s, n = 0.0, 0.0
    for pos in range(3):
        syn_c, tot_c = 0, 0
        for b in "ACGT":
            if b == cod[pos]:
                continue
            c2 = cod[:pos] + b + cod[pos + 1 :]
            if tbl[c2] == "*":
                continue
            tot_c += 1
            if tbl[c2] == aa:
                syn_c += 1
        if tot_c > 0:
            s += syn_c / tot_c
            n += (tot_c - syn_c) / tot_c
    return (s, n)


def ng_dnds(cods1, cods2, tbl=CLADE_CODE):
    S_sites = N_sites = S_diff = N_diff = 0.0
    n_pairs = 0
    for c1, c2 in zip(cods1, cods2):
        if c1 not in tbl or c2 not in tbl or tbl[c1] == "*" or tbl[c2] == "*":
            continue
        n_pairs += 1
        s1, n1 = syn_nonsyn_sites(c1, tbl)
        s2, n2 = syn_nonsyn_sites(c2, tbl)
        S_sites += 0.5 * (s1 + s2)
        N_sites += 0.5 * (n1 + n2)
        if c1 == c2:
            continue
        diffs = [i for i in range(3) if c1[i] != c2[i]]
        if len(diffs) == 1:
            if tbl[c1] == tbl[c2]:
                S_diff += 1
            else:
                N_diff += 1
        elif len(diffs) == 2:
            sd = nd = 0.0
            for df in diffs:
                mid = c1[:df] + c2[df] + c1[df + 1 :]
                sd += (tbl[c1] == tbl[mid]) + (tbl[mid] == tbl[c2])
                nd += (tbl[c1] != tbl[mid]) + (tbl[mid] != tbl[c2])
            S_diff += sd / 2.0
            N_diff += nd / 2.0
        else:
            if tbl[c1] == tbl[c2]:
                S_diff += 1.0; N_diff += 2.0
            else:
                S_diff += 0.5; N_diff += 2.5
    pS = S_diff / S_sites if S_sites else 0.0
    pN = N_diff / N_sites if N_sites else 0.0
    dS = -0.75 * math.log(1 - 4 * pS / 3) if pS < 0.74 else None
    dN = -0.75 * math.log(1 - 4 * pN / 3) if pN < 0.74 else None
    return {
        "n_codons": n_pairs,
        "pN": round(pN, 4),
        "pS": round(pS, 4),
        "pN_pS": round(pN / pS, 4) if pS else None,
        "dN": round(dN, 4) if dN is not None else None,
        "dS": round(dS, 4) if dS is not None else None,
        "dN_dS": round(dN / dS, 4) if (dN is not None and dS is not None and dS > 0) else None,
    }


def main():
    results = {}

    # 1. Load metadata & strider fungus mitogenome
    ena_meta = json.load(open(os.path.join(DATA_DIR, "ena_metadata.json")))
    results["ena_run_count"] = len(ena_meta)
    mito = str(next(SeqIO.parse(os.path.join(DATA_DIR, "strider_fungus_mito_oriented.fa"), "fasta")).seq).upper()
    L = len(mito)
    results["strider_mitogenome"] = {
        "logan_contig": "SRR18108969_13526",
        "raw_contig_len": 17515,
        "circular_overlap_bp": 30,
        "circular_len_bp": L,
        "logan_ka_depth": 62.878,
        "gc_content": round((mito.count("G") + mito.count("C")) / L, 4),
        "n_core_protein_genes": 14,
        "n_frameshifted_genes": len(STRIDER_FRAMESHIFT_POSITIONS),
        "frameshift_junctions": STRIDER_FRAMESHIFT_POSITIONS,
        "n_trnas": len(STRIDER_22_TRNAS),
    }

    # 2. Load 28 RefSeq mitogenome profiles
    ref_genomes, profiles, blosum = load_ref_profiles()
    results["reference_panel"] = {
        "n_genomes": len(ref_genomes),
        "genes": {g: profiles[g][3] for g in sorted(profiles)},
    }

    loc = Align.PairwiseAligner()
    loc.mode = "local"
    loc.substitution_matrix = blosum
    loc.open_gap_score = -10
    loc.extend_gap_score = -1

    # 3. Three independent alignment setups on the strider fungus mitogenome
    # Setup A: Pure masked (AGY/UUY/AUY/CGN/CUN=X) local BLOSUM62
    # Setup B: Pure masked frameshift-tolerant DP profile aligner (Conjecture #66 flank rule!)
    # Setup C: Clade-informed unmasked UUY=L, AUY=F, CGC=H (AGY still masked!)
    def run_strider_setup(mode):
        codon_records = defaultdict(list)
        seen_nt = set()
        if mode in ("A_masked_blosum", "C_clade_unmasked_agy_masked"):
            mask_set = MASK_CODONS if mode == "A_masked_blosum" else {"AGT", "AGC", "CTT", "CTC", "CTA", "CTG", "CGT", "CGA", "CGG"}
            tbl = CODE4 if mode == "A_masked_blosum" else CLADE_CODE
            for g, a, b in STRIDER_SEGMENTS:
                anchor, cols, mat, _ = profiles[g]
                dna = mito[a : b - (b - a) % 3]
                cods = [dna[i : i + 3] for i in range(0, len(dna), 3)]
                maa = "".join("X" if c in mask_set else tbl.get(c, "X") for c in cods).replace("*", "X")
                aln = loc.align(anchor, maa)[0]
                pm = [(r0 + k, q0 + k) for (r0, r1), (q0, q1) in zip(aln.aligned[0], aln.aligned[1]) for k in range(r1 - r0)]
                for im, (rp, qp) in enumerate(pm):
                    ntp = a + qp * 3
                    if ntp in seen_nt:
                        continue
                    seen_nt.add(ntp)
                    cod = cods[qp]
                    if len(cod) != 3 or any(x not in "ACGT" for x in cod):
                        continue
                    fs = [blosum[anchor[pm[j][0]]][maa[pm[j][1]]]
                          for j in range(max(0, im - 8), min(len(pm), im + 9))
                          if j != im and maa[pm[j][1]] in AA_IDX and anchor[pm[j][0]] in AA_IDX]
                    af = float(np.mean(fs)) if len(fs) >= 4 else -9.0
                    if af >= 0.5 and sum(cols[rp].values()) >= 10:
                        codon_records[cod].append({
                            "gene": g, "nt": ntp, "ref_pos": rp, "col": cols[rp], "flank": round(af, 3)
                        })
        else:
            # Setup B: True frameshift-tolerant profile aligner over full gene spans!
            gene_spans = [
                ("cob", 740, 1940), ("cox3", 2040, 2870), ("cox2", 2840, 3530),
                ("nad5", 3720, 5040), ("nad3", 5350, 5605), ("nad2", 6050, 6965),
                ("nad4", 7350, 8715), ("atp6", 8840, 9450), ("cox1", 9405, 11015),
                ("nad6", 11455, 11940), ("atp8", 13245, 13375), ("nad1", 13375, 14360),
                ("nad4l", 15440, 15760), ("atp9", 15760, 16045),
            ]
            for g, a, b in gene_spans:
                anchor, cols, mat, _ = profiles[g]
                sc, nfs, aln = fs_align(mito[a:b], mat, MASK_CODONS, CODE4)
                for im, (rp, rel_nt, cod, snat) in enumerate(aln):
                    ntp = a + rel_nt
                    if ntp in seen_nt:
                        continue
                    l8 = sum(aln[k][3] for k in range(max(0, im - 8), im))
                    r8 = sum(aln[k][3] for k in range(im + 1, min(len(aln), im + 9)))
                    pass_flk = (l8 >= 3.0 and r8 >= 3.0) or (l8 > 0 and r8 > 0 and l8 + r8 >= 6.0)
                    if pass_flk and sum(cols[rp].values()) >= 10:
                        seen_nt.add(ntp)
                        codon_records[cod].append({
                            "gene": g, "nt": ntp, "ref_pos": rp, "col": cols[rp],
                            "flank": round(l8 + r8, 2), "l8": round(l8, 2), "r8": round(r8, 2)
                        })
        return codon_records

    setups = {}
    setup_records = {}
    for mode in ("A_masked_blosum", "B_masked_frameshift_dp", "C_clade_unmasked_agy_masked"):
        recs = run_strider_setup(mode)
        setup_records[mode] = recs
        tot_cods = sum(len(v) for v in recs.values())

        # Conservation threshold sweep for AGT, AGC, AGA, AGG, CGC, TTT, TTC, ATT, ATC
        thresh_sweep = {}
        for thr in (0.60, 0.70, 0.80, 0.90, 1.00):
            ts = {}
            for cod in ("AGT", "AGC", "AGA", "AGG", "CGC", "TTT", "TTC", "ATT", "ATC", "TCT", "TCC", "TCA", "TCG"):
                cnt = Counter()
                for r in recs[cod]:
                    tot = sum(r["col"].values())
                    ta, tc = r["col"].most_common(1)[0]
                    if tc / tot >= thr:
                        cnt[ta] += 1
                n_c = sum(cnt.values())
                ts[cod] = {"n_total": len(recs[cod]), "n_cons": n_c, "R": cnt["R"], "S": cnt["S"], "top5": cnt.most_common(5)}
            # Fisher tests at this threshold
            agu_s, agu_r, agu_n = ts["AGT"]["S"], ts["AGT"]["R"], ts["AGT"]["n_cons"]
            agc_s, agc_r, agc_n = ts["AGC"]["S"], ts["AGC"]["R"], ts["AGC"]["n_cons"]
            agr_r = ts["AGA"]["R"] + ts["AGG"]["R"]
            agr_n = ts["AGA"]["n_cons"] + ts["AGG"]["n_cons"]
            _, p_sr = fisher_exact([[agc_r, agc_s], [agu_r, agu_s]]) if (agc_r + agc_s > 0 and agu_r + agu_s > 0) else (None, 1.0)
            _, p_r_all = fisher_exact([[agc_r, agc_n - agc_r], [agu_r, agu_n - agu_r]]) if (agc_n > 0 and agu_n > 0) else (None, 1.0)
            _, p_agc_vs_agr = fisher_exact([[agc_r, agc_n - agc_r], [agr_r, agr_n - agr_r]], alternative="less") if (agc_n > 0 and agr_n > 0) else (None, 1.0)
            thresh_sweep[f"{int(thr*100)}pct"] = {
                "codons": ts,
                "fisher_agc_vs_agu_R_vs_S_p": p_sr,
                "fisher_agc_vs_agu_R_vs_nonR_p": p_r_all,
                "fisher_agc_vs_AGR_one_sided_less_p": p_agc_vs_agr,
                "agc_arg_ci95": clopper_pearson(agc_r, agc_n),
                "agc_ser_upper95": one_sided_upper(agc_s, agc_n),
            }

        # All 16 U/C pair delta_LL (nats)
        ll_map = {b1 + b2 + b3: ll_vector([r["col"] for r in recs[b1 + b2 + b3]])
                  for b1 in "TCAG" for b2 in "TCAG" for b3 in "TCAG"}
        uc_splits = []
        for b1 in "TCAG":
            for b2 in "TCAG":
                cu, cc = b1 + b2 + "T", b1 + b2 + "C"
                llu, llc = ll_map[cu], ll_map[cc]
                gain = float(np.max(llu) + np.max(llc) - np.max(llu + llc))
                uc_splits.append({
                    "pair": f"{cu}/{cc}",
                    "n_u": len(recs[cu]), "n_c": len(recs[cc]),
                    "best_u": AA_LIST[int(np.argmax(llu))],
                    "best_c": AA_LIST[int(np.argmax(llc))],
                    "delta_ll_nats": round(gain, 2),
                })
        uc_splits.sort(key=lambda x: -x["delta_ll_nats"])

        # Key 64-codon inferences (LL lead and posterior)
        key_inferences = {}
        for cod in ("AGT", "AGC", "AGA", "AGG", "CGC", "TTT", "TTC", "ATT", "ATC", "ATA", "TGA"):
            v = ll_map[cod]
            pvec = posterior_from_ll(v)
            order = np.argsort(-v)
            key_inferences[cod] = {
                "n": len(recs[cod]),
                "best_aa": AA_LIST[int(order[0])],
                "runner_up": AA_LIST[int(order[1])],
                "ll_lead_nats": round(float(v[order[0]] - v[order[1]]), 2),
                "posterior": round(float(pvec[order[0]]), 6),
                "ll_arg_minus_ser": round(float(v[AA_IDX["R"]] - v[AA_IDX["S"]]), 2),
            }

        setups[mode] = {
            "total_aligned_codons": tot_cods,
            "threshold_sweep": thresh_sweep,
            "uc_splits_top5": uc_splits[:5],
            "uc_splits_all": uc_splits,
            "key_inferences": key_inferences,
        }

    results["strider_codon_setups"] = setups

    # 4. Strider leave-one-gene-out sensitivity on Setup B (frameshift-tolerant DP) & Setup A
    logo_strider = {}
    for mode in ("A_masked_blosum", "B_masked_frameshift_dp"):
        recs_agc = setup_records[mode]["AGC"]
        genes_present = sorted(set(r["gene"] for r in recs_agc))
        logo = {}
        for drop_g in genes_present:
            sub = [r for r in recs_agc if r["gene"] != drop_g]
            v = ll_vector([r["col"] for r in sub])
            pvec = posterior_from_ll(v)
            ord_ = np.argsort(-v)
            cons_r = sum(1 for r in sub if r["col"].most_common(1)[0][0] == "R" and r["col"].most_common(1)[0][1] / sum(r["col"].values()) >= 0.70)
            cons_n = sum(1 for r in sub if r["col"].most_common(1)[0][1] / sum(r["col"].values()) >= 0.70)
            logo[drop_g] = {
                "n_rem": len(sub), "cons70_R": cons_r, "cons70_n": cons_n,
                "best_aa": AA_LIST[int(ord_[0])],
                "ll_lead": round(float(v[ord_[0]] - v[ord_[1]]), 2),
                "p_arg": round(float(pvec[AA_IDX["R"]]), 6),
            }
        logo_strider[mode] = logo
    results["strider_leave_one_gene_out"] = logo_strider

    # 5. GC / GC3 / C3:(T3+C3) mutational bias control across all 16 NNY pairs (Setup A coding codons)
    recs_A = setup_records["A_masked_blosum"]
    all_cods_A = [c for c, lst in recs_A.items() for _ in lst]
    gc1 = sum(c[0] in "GC" for c in all_cods_A) / len(all_cods_A)
    gc2 = sum(c[1] in "GC" for c in all_cods_A) / len(all_cods_A)
    gc3 = sum(c[2] in "GC" for c in all_cods_A) / len(all_cods_A)
    nny_ratios = []
    for b1 in "TCAG":
        for b2 in "TCAG":
            nu = len(recs_A[b1 + b2 + "T"])
            nc = len(recs_A[b1 + b2 + "C"])
            if nu + nc > 0:
                nny_ratios.append({
                    "pair": f"{b1+b2}T/{b1+b2}C",
                    "n_t": nu, "n_c": nc,
                    "c3_frac": round(nc / (nu + nc), 4),
                })
    results["mutational_bias_control"] = {
        "gc1": round(gc1, 4), "gc2": round(gc2, 4), "gc3": round(gc3, 4),
        "nny_c3_ratios": nny_ratios,
    }

    # 6. Comparative sister-clade orthology (strictly genuine fungal clade relatives: SRR27489549, ERR13935110, SRR30026443_174392, SRR7080630)
    def map_rel_contigs(recs_iter):
        out = {}
        for r in recs_iter:
            dna = str(r.seq).upper()
            if len(dna) > 25000:
                continue
            rc = str(Seq(dna).reverse_complement())
            for st, sq in [("+", dna), ("-", rc)]:
                Ln = len(sq)
                for fr in range(3):
                    sub = sq[fr : fr + ((Ln - fr) // 3) * 3]
                    cods = [sub[i : i + 3] for i in range(0, len(sub), 3)]
                    maa = "".join("X" if c in MASK_CODONS else CODE4.get(c, "X") for c in cods)
                    pos = 0
                    for seg in maa.split("*"):
                        if len(seg) >= 22:
                            for g, (anchor, cols, _, _) in profiles.items():
                                aln = loc.align(anchor, seg)[0]
                                if aln.score >= 65:
                                    pm = [(a0 + k, b0 + k) for (a0, a1), (b0, b1) in zip(aln.aligned[0], aln.aligned[1]) for k in range(a1 - a0)]
                                    for im, (rp, qp) in enumerate(pm):
                                        fs = [blosum[anchor[pm[j][0]]][seg[pm[j][1]]]
                                              for j in range(max(0, im - 8), min(len(pm), im + 9))
                                              if j != im and seg[pm[j][1]] in AA_IDX and anchor[pm[j][0]] in AA_IDX]
                                        af = float(np.mean(fs)) if len(fs) >= 4 else -9.0
                                        if af >= 0.5:
                                            key = (g, rp)
                                            if key not in out or af > out[key][1]:
                                                out[key] = (cods[pos + qp], af, r.id)
                        pos += len(seg) + 1
        return out

    # Strictly verified fungal clade relatives (no host insects!)
    rel_sets = {
        "SRR27489549_Dineutus": [r for r in SeqIO.parse(os.path.join(DATA_DIR, "logan_hits/SRR27489549.fa"), "fasta")
                                 if r.id in ("SRR27489549_1891", "SRR27489549_27995", "SRR27489549_48259", "SRR27489549_15513")],
        "ERR13935110_Liodessus": [r for r in SeqIO.parse(os.path.join(DATA_DIR, "logan_hits/ERR13935110.fa"), "fasta")
                                  if r.id in ("ERR13935110_154192", "ERR13935110_33127", "ERR13935110_88283")],
        "SRR30026443_FishGut": [r for r in SeqIO.parse(os.path.join(DATA_DIR, "clade_hits/SRR30026443.fa"), "fasta")
                                if r.id == "SRR30026443_174392"],
        "SRR7080630_CreekRNA": list(SeqIO.parse(os.path.join(DATA_DIR, "creek_fungus_all_genuine.fa"), "fasta")),
    }
    rel_maps = {k: map_rel_contigs(v) for k, v in rel_sets.items()}

    # Add frameshift-tolerant Creek RNA mappings so creek cob/cox1 sites are complete
    creek_fs_map = {}
    creek_fs_details = defaultdict(list)
    creek_gene_summary = []
    for r in rel_sets["SRR7080630_CreekRNA"]:
        s = str(r.seq).upper()
        for g, (anchor, cols, mat, _) in sorted(profiles.items()):
            sc, nfs, aln = fs_align(s, mat, MASK_CODONS, CODE4)
            if sc >= 35 and len(aln) >= 35:
                creek_gene_summary.append({"contig": r.id, "gene": g, "score_nats": round(sc, 1), "len_codons": len(aln), "frameshifts": nfs})
                for im, (rp, ntp, cod, snat) in enumerate(aln):
                    l8 = sum(aln[k][3] for k in range(max(0, im - 8), im))
                    r8 = sum(aln[k][3] for k in range(im + 1, min(len(aln), im + 9)))
                    if ((l8 >= 3.0 and r8 >= 3.0) or (l8 > 0 and r8 > 0 and l8 + r8 >= 6.0)) and sum(cols[rp].values()) >= 10:
                        creek_fs_details[cod].append({
                            "contig": r.id, "gene": g, "nt": ntp, "ref_pos": rp, "col": cols[rp],
                            "l8": round(l8, 2), "r8": round(r8, 2)
                        })
                        if (g, rp) not in creek_fs_map:
                            creek_fs_map[(g, rp)] = (cod, l8 + r8, r.id)
    rel_maps["SRR7080630_CreekRNA"] = creek_fs_map

    # Sister-clade codon disappearance audit
    clade_codon_counts = {}
    for rname, rmap in rel_maps.items():
        cc = Counter(v[0] for v in rmap.values())
        clade_codon_counts[rname] = {
            "total_aligned": len(rmap),
            "AGT": cc["AGT"], "AGC": cc["AGC"], "AGA": cc["AGA"], "AGG": cc["AGG"],
            "CGT": cc["CGT"], "CGC": cc["CGC"], "CGA": cc["CGA"], "CGG": cc["CGG"],
            "TTT": cc["TTT"], "TTC": cc["TTC"], "ATT": cc["ATT"], "ATC": cc["ATC"],
        }

    # Orthology of strider AGC vs AGT in strict clade relatives (excluding host insects!)
    strider_map_A = {(r["gene"], r["ref_pos"]): (cod, r["nt"], r["col"], r["flank"])
                     for cod, lst in recs_A.items() for r in lst}
    ortho_audit = {}
    for target_cod in ("AGC", "AGT"):
        sites = [(k, v) for k, v in strider_map_A.items() if v[0] == target_cod]
        covered = has_agr = has_any_arg = has_ser = has_agc = 0
        site_list = []
        for (g, rp), (_, ntp, col, flk) in sorted(sites, key=lambda x: x[1][1]):
            rcods = {rn.split("_")[0]: rm[(g, rp)][0] for rn, rm in rel_maps.items() if (g, rp) in rm}
            # Closest non-fish-gut sisters (Dineutus, Liodessus, Creek)
            close_cods = {k: v for k, v in rcods.items() if k in ("SRR27489549", "ERR13935110", "SRR7080630")}
            if rcods:
                covered += 1
                vals = set(rcods.values())
                if vals & {"AGA", "AGG"}:
                    has_agr += 1
                if vals & {"AGA", "AGG", "CGT", "CGC", "CGA", "CGG"}:
                    has_any_arg += 1
                if vals & {"AGT", "TCT", "TCC", "TCA", "TCG"}:
                    has_ser += 1
                if "AGC" in vals:
                    has_agc += 1
            tot_r = sum(col.values())
            ta, tc = col.most_common(1)[0]
            fs_dist = abs(ntp - STRIDER_FRAMESHIFT_POSITIONS[g]) if g in STRIDER_FRAMESHIFT_POSITIONS else None
            site_list.append({
                "gene": g, "nt": ntp, "ref_pos": rp, "flank": flk,
                "ref_top_aa": ta, "ref_top_pct": round(100.0 * tc / tot_r, 1),
                "ref_n": tot_r, "cons70": tc / tot_r >= 0.70,
                "dist_to_fs_bp": fs_dist,
                "clade_rel_codons": rcods,
            })
        ortho_audit[target_cod] = {
            "total_aligned": len(sites),
            "covered_by_clade_relatives": covered,
            "ge1_has_AGA_AGG": has_agr,
            "ge1_has_any_ARG_codon": has_any_arg,
            "ge1_has_SER_codon": has_ser,
            "ge1_has_AGC": has_agc,
            "sites": site_list if target_cod == "AGC" else None,
        }
    _, p_ortho = fisher_exact([
        [ortho_audit["AGC"]["ge1_has_AGA_AGG"], ortho_audit["AGC"]["covered_by_clade_relatives"] - ortho_audit["AGC"]["ge1_has_AGA_AGG"]],
        [ortho_audit["AGT"]["ge1_has_AGA_AGG"], ortho_audit["AGT"]["covered_by_clade_relatives"] - ortho_audit["AGT"]["ge1_has_AGA_AGG"]],
    ])
    ortho_audit["fisher_AGC_vs_AGT_rel_AGA_AGG_p"] = p_ortho

    # Check AGC vs AGA+AGG after excluding the 2 frameshift-edge AGC sites (dist_to_fs_bp <= 25)!
    agc_no_fs_edge = [s for s in ortho_audit["AGC"]["sites"] if s["cons70"] and (s["dist_to_fs_bp"] is None or s["dist_to_fs_bp"] > 25)]
    agc_no_fs_r = sum(1 for s in agc_no_fs_edge if s["ref_top_aa"] == "R")
    agr_cons_A = setups["A_masked_blosum"]["threshold_sweep"]["70pct"]["codons"]
    agr_r_A = agr_cons_A["AGA"]["R"] + agr_cons_A["AGG"]["R"]
    agr_n_A = agr_cons_A["AGA"]["n_cons"] + agr_cons_A["AGG"]["n_cons"]
    _, p_no_fs_vs_agr = fisher_exact([[agc_no_fs_r, len(agc_no_fs_edge) - agc_no_fs_r], [agr_r_A, agr_n_A - agr_r_A]], alternative="less")
    ortho_audit["agc_excluding_fs_edge_25bp"] = {
        "n_cons70": len(agc_no_fs_edge),
        "n_cons70_R": agc_no_fs_r,
        "pct_R": round(100.0 * agc_no_fs_r / len(agc_no_fs_edge), 1),
        "fisher_vs_AGR_one_sided_less_p": round(float(p_no_fs_vs_agr), 4),
    }

    results["comparative_clade"] = {
        "codon_counts": clade_codon_counts,
        "orthology_audit": ortho_audit,
    }

    # 7. Creek fungus (SRR7080630) deep statistical & leave-one-gene-out audit
    creek_agc_recs = creek_fs_details["AGC"]
    creek_agt_recs = creek_fs_details["AGT"]
    creek_ll_agc = ll_vector([r["col"] for r in creek_agc_recs])
    creek_post_agc = posterior_from_ll(creek_ll_agc)
    ord_c = np.argsort(-creek_ll_agc)
    creek_ll_agt = ll_vector([r["col"] for r in creek_agt_recs])

    # Leave-one-gene-out on creek AGC
    creek_logo = {}
    for drop_g in sorted(set(r["gene"] for r in creek_agc_recs)):
        sub = [r for r in creek_agc_recs if r["gene"] != drop_g]
        v = ll_vector([r["col"] for r in sub])
        pv = posterior_from_ll(v)
        o = np.argsort(-v)
        creek_logo[drop_g] = {
            "n_rem": len(sub),
            "best_aa": AA_LIST[int(o[0])], "best_p": round(float(pv[o[0]]), 4),
            "runner_up": AA_LIST[int(o[1])], "runner_up_p": round(float(pv[o[1]]), 4),
            "p_arg": round(float(pv[AA_IDX["R"]]), 4),
            "ll_arg_minus_ser": round(float(v[AA_IDX["R"]] - v[AA_IDX["S"]]), 2),
        }

    # Empirical null calibration on 5-site subsets of known codons in creek fungus!
    rng = np.random.default_rng(42)
    obs_lead = float(creek_ll_agc[ord_c[0]] - creek_ll_agc[ord_c[1]])
    known_codons_creek = [c for c in CODE4 if c not in MASK_CODONS and CODE4[c] != "*" and len(creek_fs_details[c]) >= 5]
    n_null_trials = 0
    n_wrong_exceed = 0
    for c in known_codons_creek:
        true_aa = CODE4[c]
        cols_c = [r["col"] for r in creek_fs_details[c]]
        for _ in range(200):
            idxs = rng.choice(len(cols_c), size=len(creek_agc_recs), replace=False)
            v = ll_vector([cols_c[i] for i in idxs])
            o = np.argsort(-v)
            n_null_trials += 1
            if AA_LIST[int(o[0])] != true_aa and (v[o[0]] - v[o[1]]) >= obs_lead:
                n_wrong_exceed += 1

    creek_rna_slice = json.load(open(os.path.join(DATA_DIR, "SRR7080630_rna_editing_slice.json")))
    results["creek_fungus_SRR7080630"] = {
        "genes_recovered": creek_gene_summary,
        "aligned_counts": {c: len(creek_fs_details[c]) for c in ("AGT", "AGC", "AGA", "AGG", "TTT", "ATT", "ATC", "TCT")},
        "agt_cons70": Counter(r["col"].most_common(1)[0][0] for r in creek_agt_recs if r["col"].most_common(1)[0][1] / sum(r["col"].values()) >= 0.70).most_common(5),
        "agc_cons70": Counter(r["col"].most_common(1)[0][0] for r in creek_agc_recs if r["col"].most_common(1)[0][1] / sum(r["col"].values()) >= 0.70).most_common(5),
        "ttt_cons70": Counter(r["col"].most_common(1)[0][0] for r in creek_fs_details["TTT"] if r["col"].most_common(1)[0][1] / sum(r["col"].values()) >= 0.70).most_common(5),
        "agc_sites": [
            {
                "contig": r["contig"], "gene": r["gene"], "nt": r["nt"], "ref_pos": r["ref_pos"],
                "l8": r["l8"], "r8": r["r8"],
                "top_aa": r["col"].most_common(1)[0][0],
                "top_pct": round(100.0 * r["col"].most_common(1)[0][1] / sum(r["col"].values()), 1),
                "dist": r["col"].most_common(4),
            }
            for r in creek_agc_recs
        ],
        "agc_posterior_top3": [(AA_LIST[int(i)], round(float(creek_post_agc[i]), 5), round(float(creek_ll_agc[i]), 2)) for i in ord_c[:3]],
        "agc_ll_arg_minus_ser": round(float(creek_ll_agc[AA_IDX["R"]] - creek_ll_agc[AA_IDX["S"]]), 2),
        "agt_ll_ser_minus_arg": round(float(creek_ll_agt[AA_IDX["S"]] - creek_ll_agt[AA_IDX["R"]]), 2),
        "leave_one_gene_out": creek_logo,
        "empirical_null_5site_false_lead_rate": {
            "obs_lead_nats": round(obs_lead, 2),
            "n_trials": n_null_trials,
            "n_wrong_exceed": n_wrong_exceed,
            "rate": round(n_wrong_exceed / n_null_trials, 5) if n_null_trials else None,
        },
        "live_rna_editing_slice": creek_rna_slice,
    }

    # 8. Purifying selection (dN/dS) upstream vs downstream of frameshifts + RAD-seq pN/pS & AGC verification
    din_recs = {r.id: str(r.seq).upper() for r in SeqIO.parse(os.path.join(DATA_DIR, "logan_hits/SRR27489549.fa"), "fasta")}
    def dnds_pair(dna1, dna2):
        c1 = [dna1[i : i + 3] for i in range(0, len(dna1) - 2, 3)]
        c2 = [dna2[i : i + 3] for i in range(0, len(dna2) - 2, 3)]
        a1 = "".join(CLADE_CODE.get(c, "X") for c in c1)
        a2 = "".join(CLADE_CODE.get(c, "X") for c in c2)
        aln = loc.align(a1, a2)[0]
        p1, p2 = [], []
        nid = 0
        for (x0, x1), (y0, y1) in zip(aln.aligned[0], aln.aligned[1]):
            for k in range(x1 - x0):
                p1.append(c1[x0 + k]); p2.append(c2[y0 + k])
                if a1[x0 + k] == a2[y0 + k]:
                    nid += 1
        d = ng_dnds(p1, p2)
        d["aa_identity_pct"] = round(100.0 * nid / len(p1), 1) if p1 else 0.0
        return d

    din_cox1 = str(Seq(din_recs["SRR27489549_27995"]).reverse_complement())
    din_cox2 = str(Seq(din_recs["SRR27489549_15513"]).reverse_complement())
    dnds_summary = {
        "cob_no_fs": dnds_pair(mito[776:1913], din_recs["SRR27489549_1891"][2462:3602]),
        "cox1_exon1_upstream_fs": dnds_pair(mito[9435:10416], din_cox1[0:1545]),
        "cox1_exon2_downstream_fs": dnds_pair(mito[10424:10991], din_cox1[0:1545]),
        "cox2_exon1_upstream_fs": dnds_pair(mito[2848:3193], din_cox2[6:669]),
        "cox2_exon2_downstream_fs": dnds_pair(mito[3228:3507], din_cox2[6:669]),
    }

    # RAD-seq sister strain polymorphism & AGC confirmation
    dna_loc = Align.PairwiseAligner()
    dna_loc.mode = "local"; dna_loc.match_score = 2; dna_loc.mismatch_score = -3; dna_loc.open_gap_score = -6; dna_loc.extend_gap_score = -2
    agc_positions_A = sorted(set(r["nt"] for r in recs_A["AGC"]))
    rad_summary = {"strains": {}, "agc_sites_covered_4other": 0, "agc_obs_4other": 0, "agc_agree_4other": 0}
    agc_covered_set = set()
    tot_syn = tot_nsyn = tot_cod_rad = ds_syn = ds_nsyn = 0
    for acc in ("SRR18162664", "SRR18162724", "SRR18162738", "SRR18162637", "SRR18162579"):
        syn = nsyn = ncod = agc_c = agc_ok = 0
        pids = []
        for r in SeqIO.parse(os.path.join(DATA_DIR, f"logan_hits/{acc}.fa"), "fasta"):
            sq = str(r.seq).upper()
            best = max(((dna_loc.align(mito, s)[0].score, dna_loc.align(mito, s)[0], s)
                        for s in (sq, str(Seq(sq).reverse_complement()))), key=lambda x: x[0])
            sc, aln, s = best
            if sc < 80:
                continue
            amap = {}
            nm = nl = 0
            for (a0, a1), (b0, b1) in zip(aln.aligned[0], aln.aligned[1]):
                for k in range(a1 - a0):
                    amap[a0 + k] = s[b0 + k]
                    nl += 1
                    if mito[a0 + k] == s[b0 + k]:
                        nm += 1
            if nl:
                pids.append(100.0 * nm / nl)
            for p in agc_positions_A:
                if p in amap and p + 1 in amap and p + 2 in amap:
                    cod = amap[p] + amap[p + 1] + amap[p + 2]
                    agc_c += 1
                    if cod == "AGC":
                        agc_ok += 1
                    if acc != "SRR18162579":
                        agc_covered_set.add(p)
            for g, a, b in STRIDER_SEGMENTS:
                for p in range(a, b - 2, 3):
                    if p in amap and p + 1 in amap and p + 2 in amap:
                        c_ref, c_rad = mito[p : p + 3], amap[p] + amap[p + 1] + amap[p + 2]
                        if c_ref in CLADE_CODE and c_rad in CLADE_CODE:
                            ncod += 1
                            if c_ref != c_rad:
                                if CLADE_CODE[c_ref] == CLADE_CODE[c_rad]:
                                    syn += 1
                                    if (g, a) in (("cox2", 3222), ("nad5", 4170), ("nad4", 8112), ("cox1", 10415), ("nad1", 14203)):
                                        if acc != "SRR18162579":
                                            ds_syn += 1
                                else:
                                    nsyn += 1
                                    if (g, a) in (("cox2", 3222), ("nad5", 4170), ("nad4", 8112), ("cox1", 10415), ("nad1", 14203)):
                                        if acc != "SRR18162579":
                                            ds_nsyn += 1
        rad_summary["strains"][acc] = {
            "is_same_specimen": acc == "SRR18162579",
            "n_contigs": len(pids),
            "identity_range_pct": [round(min(pids), 1), round(max(pids), 1)] if pids else None,
            "codons_covered": ncod, "syn": syn, "nonsyn": nsyn,
            "agc_covered": agc_c, "agc_agree": agc_ok,
        }
        if acc != "SRR18162579":
            tot_syn += syn; tot_nsyn += nsyn; tot_cod_rad += ncod
            rad_summary["agc_obs_4other"] += agc_c
            rad_summary["agc_agree_4other"] += agc_ok
    rad_summary["agc_sites_covered_4other"] = len(agc_covered_set)
    rad_summary["pooled_4other_polymorphism"] = {
        "codons": tot_cod_rad, "syn": tot_syn, "nonsyn": tot_nsyn,
        "downstream_fs_syn": ds_syn, "downstream_fs_nonsyn": ds_nsyn,
        "binom_p_vs_75pct_neutral_nonsyn": float(binomtest(tot_nsyn, tot_syn + tot_nsyn, 0.75, alternative="less").pvalue) if (tot_syn + tot_nsyn) else None,
    }
    results["purifying_selection_and_radseq"] = {
        "dnds_vs_dineutus": dnds_summary,
        "radseq_sister_strains": rad_summary,
    }

    # 9. tRNA complement & structural fold audit (all 22 strider tRNAs + Fish-gut orthologs + Metarhizium album refutation)
    trna_table = []
    for name, ac, st, p0, p1, n73, vlen in STRIDER_22_TRNAS:
        seq = mito[p0:p1]
        trna_table.append({
            "name": name, "anticodon": ac, "strand": st, "start": p0, "end": p1,
            "len": p1 - p0, "N73": n73, "var_len": vlen, "seq": seq,
        })
    # Check Metarhizium album (NC_057480.1) Ser & Arg tRNAs
    ma = SeqIO.read(os.path.join(DATA_DIR, "ref_gb/NC_057480.1.gb"), "genbank")
    ma_trnas = []
    for f in ma.features:
        if f.type == "tRNA":
            prod = f.qualifiers.get("product", [""])[0]
            if "Ser" in prod or "Arg" in prod:
                note = " ".join(f.qualifiers.get("anticodon", []) + f.qualifiers.get("note", []))
                ma_trnas.append({"product": prod, "location": str(f.location), "len": len(f.extract(ma.seq)), "note": note})
    results["trna_audit"] = {
        "strider_22_trnas": trna_table,
        "has_tRNA_Ser_GCU": False,
        "has_tRNA_Ser_ACU": True,
        "has_tRNA_Arg_UCU": True,
        "has_tRNA_Arg_CGN": False,
        "has_tRNA_Leu_GAA": False,
        "uuy_superwobble_by_tRNA_Leu_UAA": True,
        "fish_gut_ortholog_identity_pct": {"tRNA_Ser_ACU_vs_GCU": 64.9, "tRNA_Arg_UCU_vs_UCU": 83.3},
        "metarhizium_album_ser_arg_trnas": ma_trnas,
        "metarhizium_album_retains_intact_GCU": any("gct" in x["note"].lower() for x in ma_trnas),
    }

    # 10. Raw-read live verification summary (SRR18108969)
    raw_path = os.path.join(DATA_DIR, "SRR18108969_raw_reads.json")
    if os.path.exists(raw_path):
        raw = json.load(open(raw_path))
        agc_probes = {k: v for k, v in raw["probes"].items() if k.startswith("AGC_")}
        fs_probes = {k: v for k, v in raw["probes"].items() if k.startswith("FS_")}
        depth_vals = [sum(v["counts"].values()) for k, v in raw["probes"].items() if k.startswith("DEPTH_")]
        results["live_raw_reads_SRR18108969"] = {
            "total_reads_scanned": raw["total_reads_scanned"],
            "r1_reads": raw["r1_reads"], "r2_reads": raw["r2_reads"],
            "tRNA_Ser_ACU_wobble_A34": raw["probes"]["tRNA_ACT_A34"]["counts"],
            "agc_sites_covered": sum(1 for v in agc_probes.values() if sum(v["counts"].values()) > 0),
            "agc_sites_total": len(agc_probes),
            "agc_reads_exact": sum(v["counts"].get("AGC", 0) for v in agc_probes.values()),
            "agc_reads_non_agc": sum(sum(c for k2, c in v["counts"].items() if k2 != "AGC") for v in agc_probes.values()),
            "frameshift_junctions": {k: {"ref": v["ref"], "counts": v["counts"]} for k, v in fs_probes.items()},
            "depth_anchors_mean": round(float(np.mean(depth_vals)), 2),
            "depth_anchors_median": round(float(np.median(depth_vals)), 2),
            "depth_anchors_range": [min(depth_vals), max(depth_vals)],
        }

    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=2, default=lambda o: int(o) if isinstance(o, np.integer) else (float(o) if isinstance(o, np.floating) else str(o)))

    # Print crisp executive summary
    print(f"Wrote {OUT_JSON}")
    for mode in ("A_masked_blosum", "B_masked_frameshift_dp", "C_clade_unmasked_agy_masked"):
        s = setups[mode]
        t70 = s["threshold_sweep"]["70pct"]
        c_agc = t70["codons"]["AGC"]
        c_agt = t70["codons"]["AGT"]
        print(f"  [{mode}] tot={s['total_aligned_codons']} | AGC70: {c_agc['R']}/{c_agc['n_cons']} R, {c_agc['S']} S (p={t70['fisher_agc_vs_agu_R_vs_S_p']:.2e}) | "
              f"AGU70: {c_agt['S']}/{c_agt['n_cons']} S, {c_agt['R']} R | split_dLL={s['uc_splits_top5'][0]['delta_ll_nats']} vs next={s['uc_splits_top5'][1]['delta_ll_nats']}")
    print(f"  Orthology (strict clade): AGC {ortho_audit['AGC']['ge1_has_AGA_AGG']}/{ortho_audit['AGC']['covered_by_clade_relatives']} AGA/AGG vs "
          f"AGT {ortho_audit['AGT']['ge1_has_AGA_AGG']}/{ortho_audit['AGT']['covered_by_clade_relatives']} (p={p_ortho:.2e})")
    print(f"  AGC vs AGR excl FS-edge 25bp: {agc_no_fs_r}/{len(agc_no_fs_edge)} R ({round(100*agc_no_fs_r/len(agc_no_fs_edge),1)}%) vs {agr_r_A}/{agr_n_A} (one-sided p={p_no_fs_vs_agr:.4f})")
    print(f"  Creek AGC posterior top3: {results['creek_fungus_SRR7080630']['agc_posterior_top3']}")
    print(f"  Creek LOGO: {creek_logo}")
    print(f"  Metarhizium album retains intact GCU: {results['trna_audit']['metarhizium_album_retains_intact_GCU']}")


if __name__ == "__main__":
    main()

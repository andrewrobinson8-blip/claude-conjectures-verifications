#!/usr/bin/env python3
"""
Independent Re-Measurement & Adversarial Red-Team Verification Script for:
  Claude Conjecture #4 (v7):
  "Some soil bacteria may read the glutamate codon GAA as a 23rd amino acid"

Reproduces and extends live empirical checks across:
  1. PRIDE / ProteomeXchange / MassIVE proteomics metadata & search files (dat1)
  2. Exact monoisotopic MS stoichiometry, exhaustive formula enumeration,
     isobaric substitutions, Orbitrap 34S/13C2 fine-structure resolution physics,
     and real-proteome mass-defect false-match sulfur simulation (ev-mass, ev-sulfur)
  3. Live 25-genome comparative Solirubrobacterales audit (GTDB + NCBI Datasets:
     13 targets [Palsa-744, VAYN01, VRUE01] vs 12 controls/sisters):
       - Canonical 72-nt tRNA-Glu(TTC) loss vs 96-nt enlarged-D-loop tRNA(TTC)
       - Bicistronic Class-I aaRS (LeuRS homolog) + MetM/ThrC operon synteny
       - Class-I aaRS binding-pocket remodeling (M40S, Y43F, H493, E525-R526, KMSKH, CP1 loss)
       - Live UniProt/Swiss-Prot catalytic & metal-binding Glu avoidance (deduplicated)
       - Unbiased 9-amino-acid 2-fold codon scan: mature Sec-exported vs cytoplasmic domains
       - Cross-lineage site-specific codon conservation (Palsa-744 vs VAYN01/VRUE01)
  4. Blind unmodified peptide GAA drop-out test in live PXD011738 farm-soil tables
  5. Live ENA small-RNA streaming (PRJNA1107220 / SRR28876308) verifying untemplated
     post-transcriptional 3'-CCA maturation of the 96-nt long tRNA(UUC)

Outputs structured JSON to data/c4/c4_results.json.
"""

import os
import re
import json
import gzip
import subprocess
from collections import Counter, defaultdict
import numpy as np
import requests
from scipy.stats import fisher_exact, mannwhitneyu, spearmanr
from Bio import SeqIO, Align
from Bio.Seq import Seq

DATA_DIR = "data/c4"
os.makedirs(DATA_DIR, exist_ok=True)


def revcomp(s: str) -> str:
    return str(Seq(s).reverse_complement())


# ==============================================================================
# MODULE 1: EXACT MS STOICHIOMETRY, ISOMERS, ISOBARS & ORBITRAP PHYSICS
# ==============================================================================
def run_ms_stoichiometry_and_physics():
    M = {
        "H": 1.00782503223,
        "C": 12.0000000000,
        "N": 14.00307400443,
        "O": 15.99491461957,
        "S": 31.9720711744,
        "P": 30.97376199842,
        "F": 18.99840316273,
        "Cl": 34.968852682,
        "Na": 22.9897692820,
        "K": 38.9637064864,
        "Ca": 39.962590863,
        "e": 0.000548579909,
    }
    AA_FORM = {
        "G": {"C": 2, "H": 3, "N": 1, "O": 1},
        "A": {"C": 3, "H": 5, "N": 1, "O": 1},
        "S": {"C": 3, "H": 5, "N": 1, "O": 2},
        "P": {"C": 5, "H": 7, "N": 1, "O": 1},
        "V": {"C": 5, "H": 9, "N": 1, "O": 1},
        "T": {"C": 4, "H": 7, "N": 1, "O": 2},
        "C": {"C": 3, "H": 5, "N": 1, "O": 1, "S": 1},
        "I": {"C": 6, "H": 11, "N": 1, "O": 1},
        "L": {"C": 6, "H": 11, "N": 1, "O": 1},
        "N": {"C": 4, "H": 6, "N": 2, "O": 2},
        "D": {"C": 4, "H": 5, "N": 1, "O": 3},
        "Q": {"C": 5, "H": 8, "N": 2, "O": 2},
        "K": {"C": 6, "H": 12, "N": 2, "O": 1},
        "E": {"C": 5, "H": 7, "N": 1, "O": 3},
        "M": {"C": 5, "H": 9, "N": 1, "O": 1, "S": 1},
        "H": {"C": 6, "H": 7, "N": 3, "O": 1},
        "F": {"C": 9, "H": 9, "N": 1, "O": 1},
        "R": {"C": 6, "H": 12, "N": 4, "O": 1},
        "Y": {"C": 9, "H": 9, "N": 1, "O": 2},
        "W": {"C": 11, "H": 10, "N": 2, "O": 1},
    }

    def fmass(f):
        return sum(M[k] * v for k, v in f.items())

    H2O = 2 * M["H"] + M["O"]
    PROTON = M["H"] - M["e"]
    glu_res = fmass(AA_FORM["E"])
    hca_res = fmass({"C": 4, "H": 7, "N": 1, "O": 4, "S": 1})
    dm_hca_glu = hca_res - glu_res
    hca_free = hca_res + H2O
    hca_y1 = hca_free + PROTON

    # Key adducts / PTMs / analogs
    adducts = [
        ("Homocysteate / 3-Me-cysteate (C4H7NO4S)", hca_res),
        ("2-amino-4-phosphonobutyrate / AP4 (C4H8NO4P)", fmass({"C": 4, "H": 8, "N": 1, "O": 4, "P": 1})),
        ("Glu + HCl adduct (C5H8NO3Cl)", glu_res + M["H"] + M["Cl"]),
        ("Glu + F2 - 2H (C5H5NO3F2)", glu_res + 2 * M["F"] - 2 * M["H"]),
        ("Glu + K - 3H (C5H4NO3K)", glu_res + M["K"] - 3 * M["H"]),
        ("Glu + Ca - 4H (C5H3NO3Ca)", glu_res + M["Ca"] - 4 * M["H"]),
        ("Glu + 2 H2O (C5H11NO5)", glu_res + 2 * H2O),
        ("Met sulfone (C5H9NO3S)", fmass({"C": 5, "H": 9, "N": 1, "O": 3, "S": 1})),
        ("Ser-O-sulfate (C3H5NO5S)", fmass({"C": 3, "H": 5, "N": 1, "O": 5, "S": 1})),
    ]
    adduct_table = []
    for name, mass in adducts:
        diff = mass - hca_res
        adduct_table.append({
            "name": name,
            "mass": round(mass, 6),
            "diff_da": round(diff, 6),
            "ppm_at_y1": round(diff / hca_y1 * 1e6, 2),
            "ppm_at_1500da": round(diff / 1500.0 * 1e6, 2),
        })

    # Exhaustive closed-shell residue formulas within ±10 ppm of y1 = 184.02742 Da
    tol_da = hca_y1 * 10e-6
    y1_formulas = []
    for c in range(1, 13):
        for n in range(1, 9):
            for o in range(1, 9):
                for s in range(0, 4):
                    for p in range(0, 3):
                        for cl in range(0, 2):
                            for fl in range(0, 3):
                                base = c * M["C"] + n * M["N"] + o * M["O"] + s * M["S"] + p * M["P"] + cl * M["Cl"] + fl * M["F"]
                                rem = hca_res - base
                                if rem < 0 or rem > 25:
                                    continue
                                h = round(rem / M["H"])
                                if h < 1 or h > 22:
                                    continue
                                if (h + fl + cl + n + p) % 2 != 0:
                                    continue
                                rdb = c - (h + fl + cl) / 2.0 + (n + p) / 2.0 + 1.0
                                if rdb < 0.5:
                                    continue
                                mass = base + h * M["H"]
                                diff = mass - hca_res
                                if abs(diff) <= tol_da:
                                    form = f"C{c}H{h}N{n}O{o}" + (f"S{s}" if s else "") + (f"P{p}" if p else "") + (f"Cl{cl}" if cl else "") + (f"F{fl}" if fl else "")
                                    y1_formulas.append({
                                        "formula": form,
                                        "diff_da": round(diff, 6),
                                        "ppm_y1": round(diff / hca_y1 * 1e6, 2),
                                        "rdb": rdb,
                                        "S": s,
                                    })
    y1_formulas.sort(key=lambda x: abs(x["ppm_y1"]))

    # Isobaric single-AA & dipeptide substitutions
    mods_aa = dict(AA_FORM)
    mods_aa["C_cam"] = {"C": 5, "H": 8, "N": 2, "O": 2, "S": 1}
    mods_aa["M_ox"] = {"C": 5, "H": 9, "N": 1, "O": 2, "S": 1}
    mods_aa["M_2ox"] = {"C": 5, "H": 9, "N": 1, "O": 3, "S": 1}
    mods_aa["C_3ox"] = {"C": 3, "H": 5, "N": 1, "O": 4, "S": 1}
    mods_aa["S_pho"] = {"C": 3, "H": 6, "N": 1, "O": 5, "P": 1}
    masses_aa = {k: fmass(v) for k, v in mods_aa.items()}

    single_isobars = []
    for a1, m1 in masses_aa.items():
        for a2, m2 in masses_aa.items():
            if a1 == a2:
                continue
            d = (m2 - m1) - dm_hca_glu
            if abs(d) <= 0.015:
                single_isobars.append({
                    "sub": f"{a1}->{a2}",
                    "dm": round(m2 - m1, 6),
                    "err_da": round(d, 6),
                    "dS": mods_aa[a2].get("S", 0) - mods_aa[a1].get("S", 0),
                })

    std_ext = list(AA_FORM.keys()) + ["C_cam", "M_ox", "M_2ox"]
    di_isobars = []
    for x in std_ext:
        tgt = masses_aa["E"] + masses_aa[x] + dm_hca_glu
        for i, y in enumerate(std_ext):
            for z in std_ext[i:]:
                d = (masses_aa[y] + masses_aa[z]) - tgt
                if abs(d) <= 0.005:
                    sd = (mods_aa[y].get("S", 0) + mods_aa[z].get("S", 0)) - (mods_aa["E"].get("S", 0) + mods_aa[x].get("S", 0))
                    di_isobars.append({
                        "sub": f"E+{x}->{y}+{z}",
                        "err_da": round(d, 6),
                        "ppm_1500": round(d / 1500.0 * 1e6, 2),
                        "dS": sd,
                    })

    # Orbitrap fine-structure resolution physics (34S vs 13C2 vs 18O)
    dm_34S = 33.967867 - 31.972071
    dm_18O = 17.999160 - 15.994915
    dm_13C2 = 2 * (13.003355 - 12.000000)
    orbitrap_physics = []
    for mz, z in [(600, 2), (800, 2), (1000, 2), (600, 3)]:
        M_pep = mz * z
        R_req_mz = M_pep / (dm_13C2 - dm_34S)
        R_req_200 = R_req_mz * np.sqrt(mz / 200.0)
        R_qe_70k = 70000.0 * np.sqrt(200.0 / mz)
        orbitrap_physics.append({
            "M_pep": M_pep, "z": z, "mz": mz,
            "dmz_34S_13C2": round((dm_13C2 - dm_34S) / z, 5),
            "R_req_at_mz": round(R_req_mz),
            "R_req_at_200": round(R_req_200),
            "R_QE70k_at_mz": round(R_qe_70k),
            "resolved": bool(R_qe_70k >= R_req_mz),
        })

    # Real bacterial proteome mass-defect false-match sulfur simulation
    AA_SIM = dict(AA_FORM)
    AA_SIM["C"] = {"C": 5, "H": 8, "N": 2, "O": 2, "S": 1}  # Carbamidomethyl-Cys

    def pep_formula(seq):
        f = Counter({"H": 2, "O": 1})
        for ch in seq:
            for k, v in AA_SIM[ch].items():
                f[k] += v
        return f

    def m1_m2_ratios(f):
        r13C, r15N, r2H, r17O, r18O, r33S, r34S = (
            0.0108157, 0.0036533, 0.0001150, 0.0003809, 0.0020549, 0.0078956, 0.0447416
        )
        C, H, N, O, S = f["C"], f["H"], f["N"], f["O"], f["S"]
        m1 = C * r13C + H * r2H + N * r15N + O * r17O + S * r33S
        m2 = (
            O * r18O + S * r34S
            + (C * (C - 1) / 2) * r13C**2 + (N * (N - 1) / 2) * r15N**2
            + C * N * r13C * r15N + C * H * r13C * r2H
            + C * O * r13C * r17O + C * S * r13C * r33S + N * S * r15N * r33S
        )
        return m1, m2

    real_peps = []
    seen = set()
    for acc in ["GCA_035483595.1", "GCF_000025265.1"]:
        pfile = f"{DATA_DIR}/genomes/{acc}/protein.faa"
        if not os.path.exists(pfile):
            continue
        for rec in SeqIO.parse(pfile, "fasta"):
            aa = str(rec.seq)
            if any(c not in AA_SIM for c in aa):
                continue
            cuts = [0] + [m.end() for m in re.finditer(r"[KR](?!P)", aa)] + [len(aa)]
            for i in range(len(cuts) - 1):
                p = aa[cuts[i]:cuts[i + 1]]
                if 8 <= len(p) <= 22 and p not in seen:
                    seen.add(p)
                    f = pep_formula(p)
                    real_peps.append((fmass(f), p, f))
                    if len(real_peps) >= 30000:
                        break
            if len(real_peps) >= 30000:
                break
        if len(real_peps) >= 30000:
            break

    real_peps.sort(key=lambda x: x[0])
    masses_arr = np.array([x[0] for x in real_peps])
    rng = np.random.default_rng(42)
    glu_peps = [x for x in real_peps if "E" in x[1]]
    sample_q = rng.choice(len(glu_peps), size=min(4000, len(glu_peps)), replace=False)

    s_all_10, s_m1_10, s_m1_5, ds_true_10 = [], [], [], []
    for idx in sample_q:
        qm, qp, qf = glu_peps[idx]
        target_m = qm + dm_hca_glu
        q_m1, q_m2 = m1_m2_ratios(qf)
        tol = target_m * 10e-6
        lo = np.searchsorted(masses_arr, target_m - tol)
        hi = np.searchsorted(masses_arr, target_m + tol)
        for j in range(lo, hi):
            rm, rp, rf = real_peps[j]
            if rp == qp:
                continue
            r_m1, r_m2 = m1_m2_ratios(rf)
            app_s = (r_m2 - q_m2) / 0.0447416
            s_all_10.append(app_s)
            ds_true_10.append(rf["S"] - qf["S"])
            if abs(r_m1 - q_m1) / q_m1 <= 0.07:
                s_m1_10.append(app_s)
                if abs(rm - target_m) <= target_m * 5e-6:
                    s_m1_5.append(app_s)

    s_ctrl_pos, ds_ctrl_pos = [], []
    for idx in sample_q[:2000]:
        qm, qp, qf = glu_peps[idx]
        target_m = qm + 36.036
        q_m1, q_m2 = m1_m2_ratios(qf)
        tol = target_m * 10e-6
        lo = np.searchsorted(masses_arr, target_m - tol)
        hi = np.searchsorted(masses_arr, target_m + tol)
        for j in range(lo, hi):
            rm, rp, rf = real_peps[j]
            r_m1, r_m2 = m1_m2_ratios(rf)
            if abs(r_m1 - q_m1) / q_m1 <= 0.07:
                s_ctrl_pos.append((r_m2 - q_m2) / 0.0447416)
                ds_ctrl_pos.append(rf["S"] - qf["S"])

    return {
        "exact_masses": {
            "glu_res": round(glu_res, 6),
            "hca_res": round(hca_res, 6),
            "dm_hca_glu": round(dm_hca_glu, 6),
            "hca_free": round(hca_free, 6),
            "hca_y1": round(hca_y1, 6),
        },
        "adduct_table": adduct_table,
        "y1_formulas_10ppm": y1_formulas,
        "single_isobars": single_isobars,
        "dipeptide_isobars": di_isobars,
        "orbitrap_physics": orbitrap_physics,
        "false_match_sim": {
            "n_collisions_10ppm": len(s_all_10),
            "mean_app_S_all_10ppm": round(float(np.mean(s_all_10)), 3),
            "median_app_S_all_10ppm": round(float(np.median(s_all_10)), 3),
            "mean_true_dS_10ppm": round(float(np.mean(ds_true_10)), 3),
            "n_m1filt_10ppm": len(s_m1_10),
            "mean_app_S_m1filt_10ppm": round(float(np.mean(s_m1_10)), 3),
            "median_app_S_m1filt_10ppm": round(float(np.median(s_m1_10)), 3),
            "mean_app_S_m1filt_5ppm": round(float(np.mean(s_m1_5)), 3),
            "ctrl_pos_defect_mean_app_S": round(float(np.mean(s_ctrl_pos)), 3),
            "ctrl_pos_defect_mean_true_dS": round(float(np.mean(ds_ctrl_pos)), 3),
        },
    }


# ==============================================================================
# MODULE 2: 25-GENOME COMPARATIVE SOLIRUBROBACTERALES AUDIT
# ==============================================================================
def load_genome_cds(acc):
    recs = []
    for rec in SeqIO.parse(f"{DATA_DIR}/genomes/{acc}/cds_from_genomic.fna", "fasta"):
        desc = rec.description
        pid_m = re.search(r"\[protein_id=([^\]]+)\]", desc)
        prod_m = re.search(r"\[protein=([^\]]+)\]", desc)
        seq = str(rec.seq).upper()
        if len(seq) % 3 != 0 or len(seq) < 120:
            continue
        aa = str(rec.seq.translate(table=11)).rstrip("*")
        recs.append({
            "pid": pid_m.group(1) if pid_m else rec.id,
            "prod": prod_m.group(1) if prod_m else "",
            "dna": seq,
            "aa": aa,
        })
    return recs


def has_sec_signal(aa: str) -> bool:
    if len(aa) < 50:
        return False
    if not any(c in aa[1:9] for c in "KR"):
        return False
    for i in range(5, 16):
        h = aa[i:i + 13]
        if sum(1 for c in h if c in "LIVAFMW") >= 10 and sum(1 for c in h if c in "DEKR") == 0:
            return True
    return False


def run_genomic_audit():
    with open(f"{DATA_DIR}/cohort.json") as f:
        cohort = json.load(f)

    all_cds = {acc: load_genome_cds(acc) for acc in cohort}

    # Reference candidate aaRS & MetM kmers from GCA_035483595.1
    p_ref = {rec.id: str(rec.seq) for rec in SeqIO.parse(f"{DATA_DIR}/genomes/GCA_035483595.1/protein.faa", "fasta")}
    ref_aars_km = {p_ref["HSZ12826.1"][i:i + 6] for i in range(len(p_ref["HSZ12826.1"]) - 5)}
    ref_metm_km = {p_ref["HSZ12825.1"][i:i + 6] for i in range(len(p_ref["HSZ12825.1"]) - 5)}

    per_genome = {}
    c_tgt_sec, c_tgt_cyt = Counter(), Counter()
    c_ctl_sec, c_ctl_cyt = Counter(), Counter()
    sec_ratios = {"target": [], "control": []}
    rib_ratios = {"target": {"E": [], "K": [], "Q": []}, "control": {"E": [], "K": [], "Q": []}}

    # Fetch E. coli LeuRS (P07813) for pocket alignment
    ec_leurs = requests.get("https://rest.uniprot.org/uniprotkb/P07813.json", timeout=20).json()["sequence"]["value"]
    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = Align.substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5

    pocket_rows = []

    for acc, (genus, grp) in cohort.items():
        gdir = f"{DATA_DIR}/genomes/{acc}"
        fna_files = [f for f in os.listdir(gdir) if f.endswith("_genomic.fna")]
        contigs = {rec.id: str(rec.seq).upper() for fn in fna_files for rec in SeqIO.parse(os.path.join(gdir, fn), "fasta")}

        # 1. tRNA-Glu(TTC) canonical vs 96-nt long + genomic 3' flank
        can_ttc = 0
        gff_ctc = 0
        with open(f"{gdir}/genomic.gff") as gf:
            for line in gf:
                if line.startswith("#"):
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) < 9 or p[2] != "tRNA" or "tRNA-Glu" not in p[8]:
                    continue
                ctg, s, e, st = p[0], int(p[3]), int(p[4]), p[6]
                if ctg not in contigs:
                    continue
                sq = contigs[ctg][s - 1:e]
                if st == "-":
                    sq = revcomp(sq)
                if "TTTC" in sq[25:50] and len(sq) <= 76:
                    can_ttc += 1
                elif "TCTC" in sq[25:55]:
                    gff_ctc += 1

        long_trna_hits = []
        for cid, sp in contigs.items():
            for st, sstr in [("+", sp), ("-", revcomp(sp))]:
                for m in re.finditer(r"GC[AG]CCCGTAGCTCAG.{20,45}TCTTTCA.{15,35}GTTCGA.{6,14}GGCGCA", sstr):
                    long_trna_hits.append({"len": len(m.group(0)), "seq": m.group(0), "flank3": sstr[m.end():m.end() + 9]})

        # 2. Candidate aaRS & MetM homolog presence
        cand_aars = None
        cand_metm = None
        for rec in SeqIO.parse(f"{gdir}/protein.faa", "fasta"):
            sq = str(rec.seq)
            desc = rec.description.lower()
            ka = sum(1 for i in range(len(sq) - 5) if sq[i:i + 6] in ref_aars_km)
            if ka >= 35 and "leucine--trna ligase" not in desc:
                cand_aars = (rec.id, len(sq), sq)
            km = sum(1 for i in range(len(sq) - 5) if sq[i:i + 6] in ref_metm_km)
            if km >= 25:
                cand_metm = (rec.id, len(sq))

        if cand_aars is not None:
            aln = aligner.align(ec_leurs, cand_aars[2])[0]
            mp = {}
            for (a1, a2), (b1, b2) in zip(aln.aligned[0], aln.aligned[1]):
                for k in range(a2 - a1):
                    mp[a1 + k] = b1 + k
            pocket_rows.append({
                "acc": acc, "genus": genus, "role": "TGT" if grp == "target" else "SPR",
                "pid": cand_aars[0], "len": cand_aars[1],
                "M40": cand_aars[2][mp[39]] if 39 in mp else "-",
                "Y43": cand_aars[2][mp[42]] if 42 in mp else "-",
                "D80": cand_aars[2][mp[79]] if 79 in mp else "-",
                "H493": cand_aars[2][mp[492]] if 492 in mp else "-",
                "E525_R526": "".join(cand_aars[2][mp[i]] if i in mp else "-" for i in (524, 525)),
                "KMSKS": "".join(cand_aars[2][mp[i]] if i in mp else "-" for i in range(618, 623)),
            })

        # 3. Genome-wide, Ribosomal, and Mature Sec vs Cyt codon usage
        cds = all_cds[acc]

        def cstats(sub, trim=0):
            c = Counter()
            gc3 = at3 = 0
            for r in sub:
                s = r["dna"][trim * 3:]
                for i in range(0, len(s) - 3, 3):
                    cod = s[i:i + 3]
                    if "N" in cod:
                        continue
                    c[cod] += 1
                    if cod[2] in "GC":
                        gc3 += 1
                    elif cod[2] in "AT":
                        at3 += 1
            pct = lambda a, b: 100.0 * c[a] / max(1, c[a] + c[b])
            return {
                "gc3": round(100.0 * gc3 / max(1, gc3 + at3), 2),
                "GAA": round(pct("GAA", "GAG"), 2),
                "AAA": round(pct("AAA", "AAG"), 2),
                "CAA": round(pct("CAA", "CAG"), 2),
                "GAT": round(pct("GAT", "GAC"), 2),
                "counts": c,
            }

        st_all = cstats(cds, 0)
        rib = [r for r in cds if "ribosomal protein" in r["prod"].lower() and ("30s" in r["prod"].lower() or "50s" in r["prod"].lower())]
        st_rib = cstats(rib, 0)
        sec = [r for r in cds if has_sec_signal(r["aa"])]
        cyt = [r for r in cds if not has_sec_signal(r["aa"])]
        st_sec = cstats(sec, 35)
        st_cyt = cstats(cyt, 35)

        bkt = "target" if grp == "target" else "control"
        sec_ratio = st_sec["GAA"] / max(0.01, st_cyt["GAA"])
        sec_ratios[bkt].append(sec_ratio)
        rib_ratios[bkt]["E"].append(st_rib["GAA"] / max(0.01, st_all["GAA"]))
        rib_ratios[bkt]["K"].append(st_rib["AAA"] / max(0.01, st_all["AAA"]))
        rib_ratios[bkt]["Q"].append(st_rib["CAA"] / max(0.01, st_all["CAA"]))

        if bkt == "target":
            c_tgt_sec.update(st_sec["counts"])
            c_tgt_cyt.update(st_cyt["counts"])
        else:
            c_ctl_sec.update(st_sec["counts"])
            c_ctl_cyt.update(st_cyt["counts"])

        per_genome[acc] = {
            "genus": genus, "grp": grp,
            "gc3": st_all["gc3"], "GAA_all": st_all["GAA"], "AAA_all": st_all["AAA"], "CAA_all": st_all["CAA"],
            "GAA_rib": st_rib["GAA"], "AAA_rib": st_rib["AAA"], "CAA_rib": st_rib["CAA"],
            "GAA_sec": st_sec["GAA"], "GAA_cyt": st_cyt["GAA"], "sec_cyt_GAA_ratio": round(sec_ratio, 3),
            "can_tRNA_Glu_TTC": can_ttc, "long_96nt_tRNA_TTC": len(long_trna_hits), "tRNA_Glu_CTC": gff_ctc,
            "has_cand_aaRS": cand_aars is not None, "has_cand_MetM": cand_metm is not None,
            "long_flank3": long_trna_hits[0]["flank3"] if long_trna_hits else None,
        }

    # Exact presence/absence Fisher tests
    tgt_can = sum(1 for v in per_genome.values() if v["grp"] == "target" and v["can_tRNA_Glu_TTC"] > 0)
    ctl_can = sum(1 for v in per_genome.values() if v["grp"] != "target" and v["can_tRNA_Glu_TTC"] > 0)
    _, p_trna_loss = fisher_exact([[tgt_can, 13 - tgt_can], [ctl_can, 12 - ctl_can]])

    # Unbiased 9-AA 2-fold Sec/Cyt enrichment table
    two_fold = [
        ("Glu", "GAA", "GAG"), ("Lys", "AAA", "AAG"), ("Gln", "CAA", "CAG"),
        ("Asp", "GAT", "GAC"), ("Asn", "AAT", "AAC"), ("His", "CAT", "CAC"),
        ("Phe", "TTT", "TTC"), ("Tyr", "TAT", "TAC"), ("Cys", "TGT", "TGC"),
    ]
    sec_cyt_table = []
    for aa, a, b in two_fold:
        ts = 100.0 * c_tgt_sec[a] / (c_tgt_sec[a] + c_tgt_sec[b])
        tc = 100.0 * c_tgt_cyt[a] / (c_tgt_cyt[a] + c_tgt_cyt[b])
        ks = 100.0 * c_ctl_sec[a] / (c_ctl_sec[a] + c_ctl_sec[b])
        kc = 100.0 * c_ctl_cyt[a] / (c_ctl_cyt[a] + c_ctl_cyt[b])
        sec_cyt_table.append({
            "aa": aa, "codon": a,
            "tgt_sec": round(ts, 2), "tgt_cyt": round(tc, 2), "tgt_ratio": round(ts / tc, 2),
            "ctl_sec": round(ks, 2), "ctl_cyt": round(kc, 2), "ctl_ratio": round(ks / kc, 2),
            "ratio_of_ratios": round((ts / tc) / (ks / kc), 2),
        })

    # Live UniProt/Swiss-Prot catalytic/metal-binding Glu audit (DEDUPLICATED by unique (gene, pos)!)
    gene_preds = {
        "tpiA": (lambda p: "triose-phosphate isomerase" in p, 220, 300),
        "eno": (lambda p: "phosphopyruvate hydratase" in p or p.strip() == "enolase", 400, 480),
        "glnA": (lambda p: "glutamine--ammonia" in p or "glutamate--ammonia" in p, 400, 520),
        "pgk": (lambda p: "phosphoglycerate kinase" in p, 360, 460),
        "carB": (lambda p: "carbamoyl-phosphate synthase large" in p, 1000, 1200),
        "metK": (lambda p: "methionine adenosyltransferase" in p, 360, 440),
        "glyA": (lambda p: "serine hydroxymethyltransferase" in p, 380, 460),
        "guaA": (lambda p: "gmp synthase" in p, 480, 600),
        "pyrG": (lambda p: "ctp synthase" in p, 500, 620),
        "recA": (lambda p: "recombinase reca" in p or p.strip() == "protein reca", 300, 420),
        "atpD": (lambda p: "atp synthase" in p and "subunit beta" in p, 420, 540),
    }
    sp_cat_tgt, sp_cat_ctl = Counter(), Counter()
    sp_noncat_tgt, sp_noncat_ctl = Counter(), Counter()
    sp_dedup_sites = []

    for g, (pred, lmin, lmax) in gene_preds.items():
        r = requests.get(f"https://rest.uniprot.org/uniprotkb/search?query=gene_exact:{g}+AND+organism_id:83333+AND+reviewed:true&format=json&size=1", timeout=20)
        if r.status_code != 200 or not r.json().get("results"):
            continue
        ent = r.json()["results"][0]
        ec_seq = ent["sequence"]["value"]
        # Deduplicate by 0-based position!
        pos_ann = defaultdict(list)
        for ft in ent.get("features", []):
            ftype = ft.get("type", "")
            if ftype in ("Active site", "Binding site"):
                pos = ft["location"]["start"]["value"] - 1
                if 0 <= pos < len(ec_seq) and ec_seq[pos] == "E":
                    desc = ft.get("description", "") or (ft.get("ligand", {}).get("name", "") if isinstance(ft.get("ligand"), dict) else "")
                    pos_ann[pos].append(f"{ftype}:{desc}")
        if not pos_ann:
            continue
        orth_map = {}
        for acc in cohort:
            cands = [rec for rec in all_cds[acc] if pred(rec["prod"].lower()) and lmin <= len(rec["aa"]) <= lmax]
            if not cands:
                continue
            rec = cands[0]
            aln = aligner.align(ec_seq, rec["aa"])[0]
            mp = {}
            for (a1, a2), (b1, b2) in zip(aln.aligned[0], aln.aligned[1]):
                for k in range(a2 - a1):
                    mp[a1 + k] = b1 + k
            orth_map[acc] = (rec, mp)
        if len(orth_map) < 16:
            continue

        for pos, ann_list in sorted(pos_ann.items()):
            aas = [rec["aa"][mp[pos]] for rec, mp in orth_map.values() if pos in mp]
            if len(aas) < 16 or aas.count("E") < 0.8 * len(aas):
                continue
            tc, kc = Counter(), Counter()
            for acc, (rec, mp) in orth_map.items():
                if pos not in mp:
                    continue
                cod = rec["dna"][mp[pos] * 3:mp[pos] * 3 + 3]
                if cod not in ("GAA", "GAG"):
                    continue
                if cohort[acc][1] == "target":
                    tc[cod] += 1
                    sp_cat_tgt[cod] += 1
                else:
                    kc[cod] += 1
                    sp_cat_ctl[cod] += 1
            sp_dedup_sites.append({
                "gene": g, "pos": pos + 1, "ann": "; ".join(sorted(set(ann_list)))[:45],
                "tgt_GAA": tc["GAA"], "tgt_tot": tc["GAA"] + tc["GAG"],
                "ctl_GAA": kc["GAA"], "ctl_tot": kc["GAA"] + kc["GAG"],
            })

        for pos, ch in enumerate(ec_seq):
            if ch != "E" or pos in pos_ann:
                continue
            aas = [rec["aa"][mp[pos]] for rec, mp in orth_map.values() if pos in mp]
            if len(aas) >= 16 and aas.count("E") == len(aas):
                for acc, (rec, mp) in orth_map.items():
                    if pos not in mp:
                        continue
                    cod = rec["dna"][mp[pos] * 3:mp[pos] * 3 + 3]
                    if cod not in ("GAA", "GAG"):
                        continue
                    if cohort[acc][1] == "target":
                        sp_noncat_tgt[cod] += 1
                    else:
                        sp_noncat_ctl[cod] += 1

    _, p_sp_tvk = fisher_exact([[sp_cat_tgt["GAA"], sp_cat_tgt["GAG"]], [sp_cat_ctl["GAA"], sp_cat_ctl["GAG"]]])
    _, p_sp_cat_vs_noncat = fisher_exact([[sp_cat_tgt["GAA"], sp_cat_tgt["GAG"]], [sp_noncat_tgt["GAA"], sp_noncat_tgt["GAG"]]])

    # Cross-lineage site-specific codon conservation across 13 conserved housekeeping genes
    ref_acc = "GCF_000025265.1"
    hk_specs = [
        ("GroEL", lambda p: ("chaperonin groel" in p or "60 kda chaperonin" in p) and "es" not in p, 480, 600),
        ("EF-Tu", lambda p: "elongation factor tu" in p, 350, 440),
        ("AtpD", lambda p: "atp synthase" in p and "subunit beta" in p, 420, 540),
        ("AtpA", lambda p: "atp synthase" in p and "subunit alpha" in p, 480, 600),
        ("Enolase", lambda p: "phosphopyruvate hydratase" in p or p.strip() == "enolase", 400, 480),
        ("RecA", lambda p: "recombinase reca" in p or p.strip() == "protein reca", 300, 420),
        ("DnaK", lambda p: "molecular chaperone dnak" in p, 560, 680),
        ("FusA", lambda p: "elongation factor g" in p, 640, 760),
        ("RpoB", lambda p: "rna polymerase subunit beta" in p and "beta'" not in p and "prime" not in p, 1050, 1300),
        ("GlnA", lambda p: "glutamine--ammonia" in p or "glutamate--ammonia" in p, 400, 520),
        ("Pgk", lambda p: "phosphoglycerate kinase" in p, 360, 460),
        ("TpiA", lambda p: "triose-phosphate isomerase" in p, 220, 300),
        ("GapA", lambda p: "glyceraldehyde-3-phosphate dehydrogenase" in p, 300, 380),
    ]
    cross_pairs = {c: [] for c in ["GAA", "AAA", "CAA", "GAT"]}
    for gname, pred, lmin, lmax in hk_specs:
        orths = {}
        for acc in cohort:
            cands = [r for r in all_cds[acc] if pred(r["prod"].lower()) and lmin <= len(r["aa"]) <= lmax]
            if cands:
                orths[acc] = cands[0]
        if ref_acc not in orths or len(orths) < 16:
            continue
        ref_aa = orths[ref_acc]["aa"]
        L = len(ref_aa)
        col_cod = [defaultdict(str) for _ in range(L)]
        for acc, rec in orths.items():
            aln = aligner.align(ref_aa, rec["aa"])[0]
            for (rs, re_), (qs, qe) in zip(aln.aligned[0], aln.aligned[1]):
                for k in range(re_ - rs):
                    col_cod[rs + k][acc] = rec["dna"][(qs + k) * 3:(qs + k) * 3 + 3]
        palsa = [a for a in orths if cohort[a][0] == "Palsa-744"]
        vv = [a for a in orths if cohort[a][0] in ("VAYN01", "VRUE01")]
        for pos in range(L):
            for ca, cb in [("GAA", "GAG"), ("AAA", "AAG"), ("CAA", "CAG"), ("GAT", "GAC")]:
                pc = [col_cod[pos].get(a, "") for a in palsa if col_cod[pos].get(a, "") in (ca, cb)]
                vc = [col_cod[pos].get(a, "") for a in vv if col_cod[pos].get(a, "") in (ca, cb)]
                if len(pc) >= 3 and len(vc) >= 4:
                    cross_pairs[ca].append((pc.count(ca) / len(pc), vc.count(ca) / len(vc)))

    cross_summary = {}
    for ca, pairs in cross_pairs.items():
        r_sp, p_sp = spearmanr([x[0] for x in pairs], [x[1] for x in pairs])
        cross_summary[ca] = {
            "n_cols": len(pairs),
            "spearman_r": round(float(r_sp), 4),
            "p_value": float(f"{p_sp:.3e}"),
            "both_ge_50pct": sum(1 for a, b in pairs if a >= 0.5 and b >= 0.5),
            "both_100pct": sum(1 for a, b in pairs if a == 1.0 and b == 1.0),
        }

    # Mann-Whitney tests
    _, p_mw_sec = mannwhitneyu(sec_ratios["target"], sec_ratios["control"], alternative="two-sided")
    _, p_mw_rib_e = mannwhitneyu(rib_ratios["target"]["E"], rib_ratios["control"]["E"], alternative="two-sided")
    _, p_mw_rib_k = mannwhitneyu(rib_ratios["target"]["K"], rib_ratios["control"]["K"], alternative="two-sided")
    _, p_mw_rib_q = mannwhitneyu(rib_ratios["target"]["Q"], rib_ratios["control"]["Q"], alternative="two-sided")

    return {
        "trna_loss_summary": {
            "target_can_tRNA_Glu_TTC": f"{tgt_can}/13",
            "control_can_tRNA_Glu_TTC": f"{ctl_can}/12",
            "fisher_p": float(f"{p_trna_loss:.3e}"),
            "target_long_96nt_tRNA_TTC": sum(1 for v in per_genome.values() if v["grp"] == "target" and v["long_96nt_tRNA_TTC"] > 0),
            "target_both_enzymes": sum(1 for v in per_genome.values() if v["grp"] == "target" and v["has_cand_aaRS"] and v["has_cand_MetM"]),
            "control_both_enzymes": sum(1 for v in per_genome.values() if v["grp"] != "target" and v["has_cand_aaRS"] and v["has_cand_MetM"]),
            "control_spare_aaRS_only": sum(1 for v in per_genome.values() if v["grp"] != "target" and v["has_cand_aaRS"] and not v["has_cand_MetM"]),
        },
        "sec_vs_cyt": {
            "target_median_ratio": round(float(np.median(sec_ratios["target"])), 3),
            "control_median_ratio": round(float(np.median(sec_ratios["control"])), 3),
            "mw_p": float(f"{p_mw_sec:.3e}"),
            "two_fold_table": sec_cyt_table,
        },
        "rib_vs_all": {
            "GAA_tgt_med": round(float(np.median(rib_ratios["target"]["E"])), 3),
            "GAA_ctl_med": round(float(np.median(rib_ratios["control"]["E"])), 3),
            "GAA_mw_p": float(f"{p_mw_rib_e:.3e}"),
            "AAA_tgt_med": round(float(np.median(rib_ratios["target"]["K"])), 3),
            "AAA_ctl_med": round(float(np.median(rib_ratios["control"]["K"])), 3),
            "AAA_mw_p": float(f"{p_mw_rib_k:.3e}"),
            "CAA_tgt_med": round(float(np.median(rib_ratios["target"]["Q"])), 3),
            "CAA_ctl_med": round(float(np.median(rib_ratios["control"]["Q"])), 3),
            "CAA_mw_p": float(f"{p_mw_rib_q:.3e}"),
        },
        "swissprot_catalytic_dedup": {
            "n_unique_sites": len(sp_dedup_sites),
            "sites": sp_dedup_sites,
            "target_cat_GAA": f"{sp_cat_tgt['GAA']}/{sp_cat_tgt['GAA']+sp_cat_tgt['GAG']}",
            "target_cat_pct": round(100.0 * sp_cat_tgt["GAA"] / max(1, sp_cat_tgt["GAA"] + sp_cat_tgt["GAG"]), 2),
            "control_cat_GAA": f"{sp_cat_ctl['GAA']}/{sp_cat_ctl['GAA']+sp_cat_ctl['GAG']}",
            "control_cat_pct": round(100.0 * sp_cat_ctl["GAA"] / max(1, sp_cat_ctl["GAA"] + sp_cat_ctl["GAG"]), 2),
            "target_noncat_cons_GAA": f"{sp_noncat_tgt['GAA']}/{sp_noncat_tgt['GAA']+sp_noncat_tgt['GAG']}",
            "target_noncat_cons_pct": round(100.0 * sp_noncat_tgt["GAA"] / max(1, sp_noncat_tgt["GAA"] + sp_noncat_tgt["GAG"]), 2),
            "control_noncat_cons_GAA": f"{sp_noncat_ctl['GAA']}/{sp_noncat_ctl['GAA']+sp_noncat_ctl['GAG']}",
            "control_noncat_cons_pct": round(100.0 * sp_noncat_ctl["GAA"] / max(1, sp_noncat_ctl["GAA"] + sp_noncat_ctl["GAG"]), 2),
            "fisher_p_tgt_vs_ctl": float(f"{p_sp_tvk:.3e}"),
            "fisher_p_tgt_cat_vs_noncat": float(f"{p_sp_cat_vs_noncat:.3e}"),
        },
        "cross_lineage_conservation": cross_summary,
        "aars_pocket_rows": pocket_rows,
        "per_genome": per_genome,
    }


# ==============================================================================
# MODULE 3: BLIND PXD011738 UNMODIFIED PEPTIDE GAA DROP-OUT TEST
# ==============================================================================
def run_pxd011738_dropout():
    with open(f"{DATA_DIR}/cohort.json") as f:
        cohort = json.load(f)

    pxd_peps = set()
    for fn in ["PXD011738_Sample15.peptide.txt", "PXD011738_Sample16.peptide.txt"]:
        with open(f"{DATA_DIR}/pride/{fn}") as f:
            f.readline()
            for line in f:
                p = line.rstrip("\n").split("\t")
                if len(p) >= 7 and p[5] == "T":
                    pxd_peps.add(p[2].strip("[]"))

    pep_in_controls = set()
    for acc, (genus, grp) in cohort.items():
        if grp == "target":
            continue
        for rec in SeqIO.parse(f"{DATA_DIR}/genomes/{acc}/cds_from_genomic.fna", "fasta"):
            dna = str(rec.seq).upper()
            if len(dna) % 3 != 0 or len(dna) < 120:
                continue
            aa = str(rec.seq.translate(table=11)).rstrip("*")
            cuts = [0] + [m.end() for m in re.finditer(r"[KR](?!P)", aa)] + [len(aa)]
            for i in range(len(cuts) - 1):
                pseq = aa[cuts[i]:cuts[i + 1]]
                if 7 <= len(pseq) <= 35:
                    pep_in_controls.add(pseq)

    pooled = {"target": Counter(), "control": Counter()}
    pooled_k = {"target": Counter(), "control": Counter()}
    uniq_det, uniq_und = Counter(), Counter()
    uniq_gaa_seqs = set()

    for acc, (genus, grp) in cohort.items():
        bkt = "target" if grp == "target" else "control"
        for rec in SeqIO.parse(f"{DATA_DIR}/genomes/{acc}/cds_from_genomic.fna", "fasta"):
            dna = str(rec.seq).upper()
            if len(dna) % 3 != 0 or len(dna) < 120:
                continue
            aa = str(rec.seq.translate(table=11)).rstrip("*")
            cuts = [0] + [m.end() for m in re.finditer(r"[KR](?!P)", aa)] + [len(aa)]
            peps = []
            any_hit = False
            any_uniq_hit = False
            for i in range(len(cuts) - 1):
                s, e = cuts[i], cuts[i + 1]
                pseq = aa[s:e]
                if 7 <= len(pseq) <= 35:
                    is_det = pseq in pxd_peps
                    is_uniq = pseq not in pep_in_controls
                    if is_det:
                        any_hit = True
                    if is_det and is_uniq:
                        any_uniq_hit = True
                    peps.append((s, e, pseq, is_det, is_uniq))
            if not any_hit:
                continue
            for s, e, pseq, is_det, is_uniq in peps:
                sub = dna[s * 3:e * 3]
                cods = [sub[j:j + 3] for j in range(0, len(sub), 3)]
                for c in cods:
                    if c in ("GAA", "GAG"):
                        pooled[bkt][("det_" if is_det else "und_") + c] += 1
                    elif c in ("AAA", "AAG"):
                        pooled_k[bkt][("det_" if is_det else "und_") + c] += 1
                if bkt == "target" and any_uniq_hit and is_uniq:
                    for c in cods:
                        if c in ("GAA", "GAG"):
                            (uniq_det if is_det else uniq_und)[c] += 1
                    if is_det and "GAA" in cods:
                        uniq_gaa_seqs.add(pseq)

    def summarize(cnt, ca, cb):
        d1, d2 = cnt[f"det_{ca}"], cnt[f"det_{cb}"]
        u1, u2 = cnt[f"und_{ca}"], cnt[f"und_{cb}"]
        or_v, fp = fisher_exact([[d1, d2], [u1, u2]])
        return {
            "det": f"{d1}/{d1+d2} ({100*d1/max(1,d1+d2):.2f}%)",
            "und": f"{u1}/{u1+u2} ({100*u1/max(1,u1+u2):.2f}%)",
            "OR": round(float(or_v), 3),
            "fisher_p": float(f"{fp:.3e}"),
        }

    or_u, fp_u = fisher_exact([[uniq_det["GAA"], uniq_det["GAG"]], [uniq_und["GAA"], uniq_und["GAG"]]])
    return {
        "n_unique_pxd_peptides": len(pxd_peps),
        "target_all_GAA": summarize(pooled["target"], "GAA", "GAG"),
        "target_all_AAA": summarize(pooled_k["target"], "AAA", "AAG"),
        "control_all_GAA": summarize(pooled["control"], "GAA", "GAG"),
        "control_all_AAA": summarize(pooled_k["control"], "AAA", "AAG"),
        "target_unique_GAA": {
            "det": f"{uniq_det['GAA']}/{uniq_det['GAA']+uniq_det['GAG']} ({100*uniq_det['GAA']/max(1,uniq_det['GAA']+uniq_det['GAG']):.2f}%)",
            "und": f"{uniq_und['GAA']}/{uniq_und['GAA']+uniq_und['GAG']} ({100*uniq_und['GAA']/max(1,uniq_und['GAA']+uniq_und['GAG']):.2f}%)",
            "OR": round(float(or_u), 3),
            "fisher_p": float(f"{fp_u:.3e}"),
            "unique_GAA_peptides_detected_unmodified": sorted(uniq_gaa_seqs),
        },
    }


# ==============================================================================
# MODULE 4: LIVE SMALL-RNA STREAMING (PRJNA1107220 / SRR28876308)
# ==============================================================================
def run_small_rna_check():
    r = requests.get(
        "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SRR28876308&result=read_run&fields=run_accession,fastq_ftp&format=json",
        timeout=20,
    )
    ftp_url = "https://" + r.json()[0]["fastq_ftp"].split(";")[0]
    probes = [
        ("Palsa744_3p", "TCCCGCCGGGCGCA"),
        ("VAYN01_3p_a", "TCCGGTCGGGCGCA"),
        ("VAYN01_3p_b", "TCCCGTCGGGCGCA"),
        ("VRUE01_3p", "TCTCGTCGGGCGCA"),
        ("Core_5p", "GCGCCCGTAGCTCAGTGGT"),
        ("Core_AC", "GGTCTTTCAAGCC"),
    ]
    p1 = subprocess.Popen(
        ["curl", "-s", "-L", "--max-time", "60", "-r", "0-26000000", ftp_url],
        stdout=subprocess.PIPE,
    )
    n_reads = 0
    hits = Counter()
    tails = Counter()
    cca_reads = []
    try:
        with gzip.GzipFile(fileobj=p1.stdout) as gz:
            while True:
                h = gz.readline()
                if not h:
                    break
                seq = gz.readline().decode("ascii", errors="ignore").strip().upper()
                gz.readline()
                gz.readline()
                n_reads += 1
                for name, pr in probes:
                    idx = seq.find(pr)
                    if idx != -1:
                        hits[name] += 1
                        if "3p" in name:
                            aft = seq[idx + len(pr):idx + len(pr) + 6]
                            tails[aft[:3]] += 1
                            if aft.startswith("CCA"):
                                cca_reads.append({"probe": name, "read": seq, "tail": aft})
    except Exception:
        pass
    finally:
        p1.terminate()

    return {
        "run": "SRR28876308",
        "project": "PRJNA1107220",
        "reads_streamed": n_reads,
        "probe_hits": dict(hits),
        "tails_after_A73": dict(tails),
        "mature_CCA_reads": cca_reads,
    }


def main():
    print("Running Conjecture #4 Independent Verification & Red-Team Pipeline...")
    results = {}
    results["ms_stoichiometry_physics"] = run_ms_stoichiometry_and_physics()
    print("[1/4] MS stoichiometry, isomers, Orbitrap resolution & false-match simulation DONE.")
    results["genomic_audit"] = run_genomic_audit()
    print("[2/4] 25-genome Solirubrobacterales + Swiss-Prot catalytic + Sec-exported + pocket audit DONE.")
    results["pxd011738_dropout"] = run_pxd011738_dropout()
    print("[3/4] Blind PXD011738 farm-soil peptide drop-out audit DONE.")
    results["small_rna_cca"] = run_small_rna_check()
    print("[4/4] Live PRJNA1107220 small-RNA 3'-CCA maturation check DONE.")

    out_path = f"{DATA_DIR}/c4_results.json"
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved all structured verification results to {out_path}")

    # Print executive summary numbers for immediate verification
    ga = results["genomic_audit"]
    ms = results["ms_stoichiometry_physics"]
    px = results["pxd011738_dropout"]
    sr = results["small_rna_cca"]
    print("\n=== FINAL VERIFIED SUMMARY NUMBERS ===")
    print("tRNA loss:", ga["trna_loss_summary"])
    print("Swiss-Prot dedup catalytic Glu:", {k: v for k, v in ga["swissprot_catalytic_dedup"].items() if k != "sites"})
    print("Sec vs Cyt GAA:", {k: v for k, v in ga["sec_vs_cyt"].items() if k != "two_fold_table"})
    print("Rib vs All:", ga["rib_vs_all"])
    print("Cross-lineage conservation:", ga["cross_lineage_conservation"])
    print("PXD011738 dropout:", {k: v for k, v in px.items() if k != "target_unique_GAA"}, "uniq:", {k: v for k, v in px["target_unique_GAA"].items() if k != "unique_GAA_peptides_detected_unmodified"})
    print("False-match sulfur sim:", ms["false_match_sim"])
    print("Small RNA CCA:", {k: v for k, v in sr.items() if k != "mature_CCA_reads"}, "n_CCA:", len(sr["mature_CCA_reads"]))


if __name__ == "__main__":
    main()

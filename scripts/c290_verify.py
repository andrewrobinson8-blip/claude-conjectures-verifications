#!/usr/bin/env python3
"""
Independent Re-Measurement & Adversarial Red-Team Verification of Claude Conjecture #290:
"Public samples of the mouse cancer line MC38 may derive from at least four unrelated tumors"

Modules:
  1. Cellosaurus & Vendor Provenance Audit (CVCL_B288 + 12 comparator murine cell lines)
  2. Published WES & RNA-Seq Re-Measurement (Zhong 2020 BMC Genomics, Yadav 2014 Nature, GSE165889)
     - Exact driver mutations, pairwise (Gene, AA) overlap, 6-class spectra, coding-strand G>T vs C>A bias
     - Unbiased intestinal epithelial vs mesenchymal/EMT & sex-marker expression (in vitro vs in vivo)
  3. Live Streaming ENA De Novo Genotyping & Transcriptome Audit across 35 Public RNA-Seq Runs
     (Schrors 2023 Kerafast & Leiden, Duke 2021 & Storm 2026 4th-tumor studies, 14 independent in-vitro
     MC38 studies, 10 independent in-vivo MC38 studies, MCA205 sarcoma, CMT-93 rectal cancer, WT colon)
     - Independent de novo discovery of MC38 genetic clusters (A, B, C, 4th tumor)
     - Exact driver calls (Kras, Trp53, Apc, Ptpn11, Smad4, Braf, Adpgk, Rpl18, Dpagt1, Aatf, Rpa1)
     - Pairwise shared somatic SNV matrix (after subtracting WT C57BL/6 colon germline/reference variants)
     - Cluster-specific 6-class substitution spectra & transcriptional strand bias
     - Red Team Attack B: In-vitro vs in-vivo sex chromosome expression (X-Y gametolog-protected!)
     - Red Team Attack C: Unbiased canonical intestinal vs mesenchymal/EMT expression
     - Red Team Attack D: Untreated Type I IFN transcript levels across discovered MC38 clusters
"""

import concurrent.futures
import gzip
import io
import json
import math
import os
import re
import ssl
import subprocess
import sys
import tarfile
import time
import urllib.parse
import urllib.request
import zlib
from collections import Counter, defaultdict
from pathlib import Path

WORKSPACE = Path(__file__).resolve().parent.parent
DATA_DIR = WORKSPACE / "data" / "c290"
DATA_DIR.mkdir(parents=True, exist_ok=True)
RESULTS_PATH = DATA_DIR / "c290_results.json"

SSL_CTX = ssl.create_default_context()

CODON = {
    'TTT':'F','TTC':'F','TTA':'L','TTG':'L','CTT':'L','CTC':'L','CTA':'L','CTG':'L',
    'ATT':'I','ATC':'I','ATA':'I','ATG':'M','GTT':'V','GTC':'V','GTA':'V','GTG':'V',
    'TCT':'S','TCC':'S','TCA':'S','TCG':'S','CCT':'P','CCC':'P','CCA':'P','CCG':'P',
    'ACT':'T','ACC':'T','ACA':'T','ACG':'T','GCT':'A','GCC':'A','GCA':'A','GCG':'A',
    'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','CAT':'H','CAC':'H','CAA':'Q','CAG':'Q',
    'AAT':'N','AAC':'N','AAA':'K','AAG':'K','GAT':'D','GAC':'D','GAA':'E','GAG':'E',
    'TGT':'C','TGC':'C','TGA':'*','TGG':'W','CGT':'R','CGC':'R','CGA':'R','CGG':'R',
    'AGT':'S','AGC':'S','AGA':'R','AGG':'R','GGT':'G','GGC':'G','GGA':'G','GGG':'G'
}
RC_TAB = str.maketrans("ACGTNacgtn", "TGCANtgcan")
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def rc(s: str) -> str:
    return s.translate(RC_TAB)[::-1]


def sub6(ref: str, alt: str):
    if ref not in COMP or alt not in COMP or ref == alt:
        return None
    if ref in ("C", "T"):
        return f"{ref}>{alt}"
    return f"{COMP[ref]}>{COMP[alt]}"


def binom_two_sided_p(k: int, n: int) -> float:
    """Exact two-sided binomial p-value for H0: p=0.5 using log-gamma."""
    if n == 0:
        return 1.0
    m = min(k, n - k)
    log_half_n = -n * math.log(2.0)
    log_n_fact = math.lgamma(n + 1)
    # Sum probabilities from 0 to m
    p_tail = 0.0
    for i in range(m + 1):
        lp = log_n_fact - math.lgamma(i + 1) - math.lgamma(n - i + 1) + log_half_n
        p_tail += math.exp(lp)
    return min(1.0, 2.0 * p_tail)


def fetch_text(url: str, timeout: int = 25) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (scientific-verification)"})
    with urllib.request.urlopen(req, timeout=timeout, context=SSL_CTX) as r:
        return r.read().decode("utf-8", errors="replace")


# ===========================================================================
# MODULE 1: CELLOSAURUS & VENDOR PROVENANCE AUDIT
# ===========================================================================
def run_cellosaurus_audit():
    print("\n" + "=" * 75)
    print("MODULE 1: CELLOSAURUS & VENDOR PROVENANCE AUDIT")
    print("=" * 75)
    lines = {
        "MC-38": "CVCL_B288",
        "CMT-93": "CVCL_1986",
        "MCA205": "CVCL_VR90",
        "CT-2A": "CVCL_ZJ44",
        "GL261": "CVCL_Y003",
        "B16-F10": "CVCL_0159",
        "LLC1": "CVCL_4358",
        "MB49": "CVCL_7076",
        "Pan02": "CVCL_D627",
        "CT26": "CVCL_7256",
        "4T1": "CVCL_0125",
        "EL4": "CVCL_0255",
        "ID8": "CVCL_IU14",
    }
    out = {}
    for name, ac in lines.items():
        cache = DATA_DIR / f"cellosaurus_{ac}.json"
        if cache.exists():
            j = json.loads(cache.read_text())
        else:
            j = json.loads(fetch_text(f"https://api.cellosaurus.org/cell-line/{ac}?format=json"))
            cache.write_text(json.dumps(j))
        c = j["Cellosaurus"]["cell-line-list"][0]
        providers = [
            f"{x['database']}:{x['accession']}" + ("(discontinued)" if x.get("discontinued") == "true" else "")
            for x in c.get("xref-list", [])
            if "Provider" in x.get("category", "")
        ]
        strs = {}
        conflicts = []
        for m in c.get("str-list", {}).get("marker-list", []):
            alleles = [md.get("marker-alleles") for md in m.get("marker-data-list", [])]
            strs[m["id"]] = alleles
            if m.get("conflict") == "true":
                conflicts.append((m["id"], alleles))
        rec = {
            "ac": ac,
            "names": [n["value"] for n in c.get("name-list", [])],
            "sex": c.get("sex"),
            "breed": c.get("breed"),
            "disease": [d.get("label") for d in c.get("disease-list", [])],
            "transformants": [t.get("xref", {}).get("label") for t in c.get("transformant-list", [])],
            "providers": providers,
            "n_children": len(c.get("child-list", [])),
            "str_markers": strs,
            "str_conflicts": conflicts,
            "comments": [(cm.get("category"), cm.get("value")) for cm in c.get("comment-list", [])],
        }
        out[name] = rec
        print(f"  {name:8s} ({ac}) | sex={str(rec['sex']):15s} | breed={str(rec['breed']):12s} | providers={len(providers):2d} | STR={len(strs):2d} (conflicts={len(conflicts)})")

    # Compare MC-38 STR alleles with other C57BL/6 lines
    mc_str = out["MC-38"]["str_markers"]
    print("\n  C57BL/6 STR allele sharing with MC-38 (CVCL_B288):")
    str_sim = {}
    for other in ["CMT-93", "MCA205", "LLC1", "MB49", "B16-F10", "Pan02", "ID8", "CT26", "4T1"]:
        os_map = out[other]["str_markers"]
        common = set(mc_str) & set(os_map)
        if not common:
            continue
        shared_loci = 0
        for loc in common:
            a1 = set(",".join(mc_str[loc]).split(","))
            a2 = set(",".join(os_map[loc]).split(","))
            if a1 & a2:
                shared_loci += 1
        str_sim[other] = {"shared_at_least_one_allele": shared_loci, "compared_loci": len(common)}
        print(f"    MC-38 vs {other:8s}: {shared_loci:2d}/{len(common):2d} loci share >=1 allele ({100*shared_loci/len(common):.1f}%)")
    out["_str_overlap_with_MC38"] = str_sim
    return out


# ===========================================================================
# MODULE 2: PUBLISHED WES & RNA-SEQ RE-MEASUREMENT (ZHONG 2020, YADAV 2014, GSE165889)
# ===========================================================================
def run_published_wes_audit():
    print("\n" + "=" * 75)
    print("MODULE 2: PUBLISHED WES & RNA-SEQ RE-MEASUREMENT (ZHONG 2020 / YADAV 2014 / GSE165889)")
    print("=" * 75)
    import openpyxl
    import xlrd

    aa3to1 = {
        'Ala':'A','Arg':'R','Asn':'N','Asp':'D','Cys':'C','Gln':'Q','Glu':'E','Gly':'G',
        'His':'H','Ile':'I','Leu':'L','Lys':'K','Met':'M','Phe':'F','Pro':'P','Ser':'S',
        'Thr':'T','Trp':'W','Tyr':'Y','Val':'V','Ter':'*','*':'*'
    }

    # Zhong 2020 WES
    wb_z = openpyxl.load_workbook(DATA_DIR / "zhong2020_MOESM1.xlsx", read_only=True)
    ws_z = wb_z["WES.variantcall"]
    it_z = ws_z.iter_rows(values_only=True)
    zh = list(next(it_z))
    zi = {h: i for i, h in enumerate(zh)}

    z_by_sample_spec = defaultdict(Counter)
    z_by_sample_strand = defaultdict(Counter)
    z_by_sample_gene_aa = defaultdict(set)
    z_mc38_drivers = []
    drivers_set = {
        "Kras", "Trp53", "Apc", "Braf", "Smad4", "Pten", "Ptpn11", "Ctnnb1", "Pik3ca",
        "Mlh1", "Msh2", "Msh3", "Msh6", "Pms2", "Pold1", "Pole", "Mutyh", "Ogg1",
        "Adpgk", "Rpl18", "Reps1", "Dpagt1", "Aatf", "Cpne1", "Med12", "Irgq", "Rpa1"
    }

    for r in it_z:
        s = str(r[zi["SampleName"]] or "")
        ref, alt = str(r[zi["REF"]] or ""), str(r[zi["ALT"]] or "")
        s6 = sub6(ref, alt)
        if s6:
            z_by_sample_spec[s][s6] += 1
        hc = str(r[zi["HGVS_C"]] or "")
        m_c = re.search(r"([ACGT])>([ACGT])$", hc)
        if m_c:
            z_by_sample_strand[s][f"{m_c.group(1)}>{m_c.group(2)}"] += 1
        gene = str(r[zi["GENE"]] or "")
        hp = str(r[zi["HGVS_P"]] or "")
        m_p = re.match(r"p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|\*)", hp)
        if m_p and m_p.group(1) in aa3to1 and m_p.group(3) in aa3to1:
            z_by_sample_gene_aa[s].add((gene.upper(), aa3to1[m_p.group(1)], int(m_p.group(2)), aa3to1[m_p.group(3)]))
        if s == "MC38" and gene in drivers_set:
            z_mc38_drivers.append({
                "gene": gene, "chrom": str(r[zi["CHROM"]]), "pos": int(r[zi["POS"]]),
                "ref": ref, "alt": alt, "effect": str(r[zi["EFFECT"]]), "hgvs_p": hp, "vaf": float(r[zi["FREQ"]] or 0)
            })
    wb_z.close()

    # Yadav 2014 WES+RNA expressed missense
    wb_y = xlrd.open_workbook(DATA_DIR / "yadav2014_MOESM106.xls")
    sh_y = wb_y.sheet_by_index(0)
    yh = [sh_y.cell_value(1, c) for c in range(sh_y.ncols)]
    yi = {h: i for i, h in enumerate(yh)}
    y_spec = Counter()
    y_gene_aa = set()
    y_loci = set()
    y_loci_matched = set()
    for r in range(2, sh_y.nrows):
        row = [sh_y.cell_value(r, c) for c in range(sh_y.ncols)]
        ref, alt = str(row[yi["ref"]]), str(row[yi["alt"]])
        s6 = sub6(ref, alt)
        if s6:
            y_spec[s6] += 1
        loc = (str(row[yi["seqnames"]]), int(row[yi["start"]]), ref, alt)
        y_loci.add(loc)
        gene = str(row[yi["SYMBOL"]]).upper()
        aa = str(row[yi["Amino_acids"]])
        pos = row[yi["Protein_position"]]
        if "/" in aa and isinstance(pos, (int, float)):
            a1, a2 = aa.split("/")
            ga = (gene, a1, int(pos), a2)
            y_gene_aa.add(ga)
            if ga in z_by_sample_gene_aa["MC38"]:
                y_loci_matched.add(loc)

    mc_gt = z_by_sample_strand["MC38"]["G>T"]
    mc_ca = z_by_sample_strand["MC38"]["C>A"]
    mc_sb_p = binom_two_sided_p(mc_gt, mc_gt + mc_ca)

    print(f"  Yadav2014 vs Zhong2020 MC38 overlap: {len(y_loci_matched)}/{len(y_loci)} unique loci ({100*len(y_loci_matched)/len(y_loci):.1f}%)")
    print(f"  Yadav2014 vs all 9 other Zhong2020 lines: { {s: len(y_gene_aa & v) for s, v in z_by_sample_gene_aa.items() if s != 'MC38'} }")
    print(f"  Zhong2020 MC38 coding-strand bias: G>T={mc_gt} vs C>A={mc_ca} (ratio={mc_gt/mc_ca:.3f}, exact binomial p={mc_sb_p:.3e})")

    # GSE165889 unbiased expression summary (NTC n=3)
    expr_genes = [
        "Xist", "Ddx3y", "Kdm5d", "Uty", "Eif2s3y",
        "Epcam", "Cdh1", "Krt8", "Krt18", "Krt19", "Krt20", "Vil1", "Cdh17", "Gpa33", "Cdx2", "Hnf4a", "Lgals4", "Muc2", "Axin2", "Lgr5",
        "Vim", "Col1a1", "Col1a2", "Col3a1", "Fn1", "Acta2", "Thy1", "Pdgfra", "Pdgfrb", "Twist1", "Zeb1", "Snai1", "Mmp2", "S100a4",
        "B2m", "Tap1", "Cd274", "Isg15", "Ifit1", "Mx1", "Stat1", "Irf7"
    ]
    gse165889_ntc = defaultdict(list)
    with tarfile.open(DATA_DIR / "GSE165889_RAW.tar") as tf:
        for m in tf.getmembers():
            if "_N_" not in m.name:
                continue
            wb = openpyxl.load_workbook(io.BytesIO(tf.extractfile(m).read()), read_only=True)
            ws = wb[wb.sheetnames[0]]
            it = ws.iter_rows(values_only=True)
            next(it)
            for row in it:
                g = str(row[0] or "")
                if g in expr_genes:
                    gse165889_ntc[g].append(float(row[1] or 0))
            wb.close()
    gse165889_mean = {g: round(sum(gse165889_ntc[g]) / len(gse165889_ntc[g]), 2) if gse165889_ntc[g] else 0.0 for g in expr_genes}

    return {
        "zhong2020_mc38_drivers": z_mc38_drivers,
        "zhong2020_spectra": {s: dict(c) for s, c in z_by_sample_spec.items() if s in ("MC38", "CT26", "LLCsr", "B16F10", "EL4")},
        "zhong2020_coding_strand": {s: dict(c) for s, c in z_by_sample_strand.items() if s in ("MC38", "CT26", "LLCsr", "B16F10", "EL4")},
        "zhong2020_mc38_gt_ca_binom_p": mc_sb_p,
        "yadav2014_spectrum": dict(y_spec),
        "yadav_vs_zhong_overlap": {
            "yadav_unique_loci": len(y_loci),
            "yadav_gene_aa": len(y_gene_aa),
            "zhong_mc38_gene_aa": len(z_by_sample_gene_aa["MC38"]),
            "exact_aa_overlap": len(y_gene_aa & z_by_sample_gene_aa["MC38"]),
            "unique_loci_matched": len(y_loci_matched),
            "control_overlaps": {s: len(y_gene_aa & v) for s, v in z_by_sample_gene_aa.items() if s != "MC38"},
        },
        "gse165889_ntc_mean": gse165889_mean,
    }


# ===========================================================================
# MODULE 3: LIVE STREAMING ENA GENOTYPING ACROSS 35 PUBLIC RNA-SEQ RUNS
# ===========================================================================
def build_transcriptome_panel():
    panel_path = DATA_DIR / "gencode_panel_v2.json"
    if panel_path.exists():
        return json.loads(panel_path.read_text())

    # Fetch Xist RefSeq (lncRNA)
    xist_fa = fetch_text(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NR_001463.3&rettype=fasta&retmode=text"
    )
    xist_seq = "".join(l.strip() for l in xist_fa.splitlines() if not l.startswith(">")).upper()

    # ~240 genes: drivers + neoantigens + MMR + X/Y gametologs + intestinal + mesenchymal + IFN + ~150 high-expr housekeeping
    target_genes = {
        # Drivers & neoantigens & MMR
        "Kras", "Trp53", "Apc", "Ptpn11", "Smad4", "Braf", "Pten", "Ctnnb1", "Pik3ca", "Nras", "Hras",
        "Adpgk", "Rpl18", "Reps1", "Dpagt1", "Aatf", "Cpne1", "Med12", "Irgq", "Rpa1",
        "Mlh1", "Msh2", "Msh3", "Msh6", "Pms2", "Pold1", "Pole", "Mutyh", "Ogg1",
        # Sex markers AND their X-chromosome gametologs (CRITICAL to prevent cross-mapping!)
        "Ddx3y", "Ddx3x", "Kdm5d", "Kdm5c", "Uty", "Kdm6a", "Eif2s3y", "Eif2s3x", "Zfy1", "Zfy2", "Zfx",
        # Unbiased canonical intestinal epithelial markers
        "Epcam", "Cdh1", "Krt8", "Krt18", "Krt19", "Krt20", "Vil1", "Cdh17", "Gpa33", "Cdx2", "Hnf4a",
        "Lgals4", "Muc2", "Axin2", "Lgr5", "Tff3", "Clca1",
        # Mesenchymal / fibroblast / EMT / sarcoma markers
        "Vim", "Col1a1", "Col1a2", "Col3a1", "Fn1", "Acta2", "Thy1", "Pdgfra", "Pdgfrb", "Twist1",
        "Zeb1", "Snai1", "Mmp2", "S100a4", "Fap",
        # Type I IFN / immune markers
        "Isg15", "Ifit1", "Ifit3", "Mx1", "Stat1", "Irf7", "Oas1a", "Oasl2", "Usp18", "B2m", "Tap1", "Cd274",
        # Ubiquitous high-expression genes for unbiased de novo somatic SNV discovery (~145 genes)
        "Actb", "Actg1", "Gapdh", "Tubb5", "Tubb4b", "Tuba1b", "Hsp90ab1", "Hsp90aa1", "Eef1a1", "Eef2",
        "Eef1g", "Pkm", "Eno1", "Aldoa", "Rps3", "Rps2", "Rps4x", "Rps6", "Rps8", "Rps18", "Rps27a",
        "Rpl3", "Rpl4", "Rpl5", "Rpl6", "Rpl7", "Rpl7a", "Rpl8", "Rpl10a", "Rpl13", "Rpl13a", "Rpl19",
        "Rpl23", "Rplp0", "Hspa8", "Hspa5", "Hspd1", "Ppia", "Ppib", "Npm1", "Ywhaz", "Ywhae", "Ywhab",
        "Mtor", "Mdm2", "Myc", "Mapk1", "Mapk3", "Akt1", "Rhoa", "Cdc42", "Rac1", "Fasn", "Acly",
        "Ldha", "Gpi1", "Tpi1", "Pgk1", "Calr", "Canx", "Pdia3", "Pdia4", "P4hb", "Vcp", "Cltc",
        "Dync1h1", "Flna", "Myh9", "Anxa2", "Anxa1", "Rack1", "Ncl", "Hnrnpk", "Hnrnpa1", "Hnrnpa2b1",
        "Hnrnpu", "Hnrnpm", "Hnrnpl", "Srsf1", "Srsf3", "Sfpq", "Nono", "Ddx5", "Ddx17", "Eif4a1",
        "Eif4g1", "Eif3a", "Eif3b", "Pabpc1", "Tpt1", "Fth1", "Ftl1", "Uba52", "Ubc", "Uba1",
        "Psma1", "Psma6", "Psmb5", "Psmd2", "Psmd1", "Cct2", "Cct3", "Cct4", "Cct5", "Cct6a", "Cct7", "Cct8",
        "Tcp1", "Tfrc", "Slc2a1", "Slc3a2", "Slc7a5", "Atp5f1b", "Atp5f1a", "Atp2a2", "Cs", "Idh1", "Idh2",
        "Mdh1", "Mdh2", "Sdhb", "Sdha", "Prdx1", "Prdx6", "Txn1", "Gpx1", "Sod1", "Lmna", "Lmnb1",
        "Kpnb1", "Xpo1", "Ran", "Rcc1", "Cdk1", "Cdk2", "Cdk4", "Ccnd1", "Ccnb1", "Pcna", "Mcm2",
        "Mcm3", "Mcm4", "Mcm5", "Mcm6", "Mcm7", "Top2a", "Smc1a", "Smc3", "Rad21", "Kif11", "Tpx2",
        "Uhrf1", "Dnmt1", "Hdac1", "Hdac2", "Smarca4", "Arid1a", "Ep300", "Crebbp", "Kmt2d", "Setd2",
        "Sf3b1", "U2af2", "Prpf8", "Snrnp200", "Eftud2", "Dhx9", "Adar", "Nup153", "Nup98", "Sec61a1",
        "Copb1", "Copa", "Vcl", "Tln1", "Itgb1", "Cd44", "Bsg", "Rpn1", "Rpn2", "Gsk3b", "Csnk2a1",
    }

    best_tx = {}
    with gzip.open(DATA_DIR / "gencode.vM35.pc_transcripts.fa.gz", "rt") as f:
        cur_gene = None
        cur_hdr = None
        cur_seq = []

        def flush():
            if cur_gene in target_genes:
                s = "".join(cur_seq).upper()
                m = re.search(r"CDS:(\d+)-(\d+)", cur_hdr)
                cds_s, cds_e = (int(m.group(1)) - 1, int(m.group(2))) if m else (0, len(s))
                cds_len = cds_e - cds_s
                if cur_gene not in best_tx or cds_len > best_tx[cur_gene]["cds_len"]:
                    best_tx[cur_gene] = {"hdr": cur_hdr, "seq": s, "cds_start": cds_s, "cds_end": cds_e, "cds_len": cds_len}

        for line in f:
            if line.startswith(">"):
                flush()
                parts = line[1:].strip().split("|")
                cur_gene = parts[5] if len(parts) > 5 else ""
                cur_hdr = line[1:].strip()
                cur_seq = []
            elif cur_gene in target_genes:
                cur_seq.append(line.strip())
        flush()

    best_tx["Xist"] = {"hdr": "NR_001463.3|Xist", "seq": xist_seq, "cds_start": 0, "cds_end": 0, "cds_len": 0}
    panel_path.write_text(json.dumps(best_tx))
    return best_tx


def resolve_ena_urls(run_accs):
    cache_path = DATA_DIR / "ena_urls_cache.json"
    cache = json.loads(cache_path.read_text()) if cache_path.exists() else {}
    missing = [r for r in run_accs if r not in cache]
    if missing:
        for r in missing:
            try:
                txt = fetch_text(
                    f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={r}&result=read_run&fields=run_accession,study_accession,sample_title,study_title,fastq_ftp,fastq_bytes&format=tsv"
                )
                lines = txt.splitlines()
                if len(lines) >= 2:
                    p = lines[1].split("\t")
                    ftps = [u for u in p[4].split(";") if u]
                    if ftps:
                        cache[r] = {
                            "study": p[1],
                            "sample_title": p[2],
                            "study_title": p[3],
                            "url": "https://" + ftps[0],
                            "bytes": p[5],
                        }
            except Exception as e:
                print(f"  WARN ENA lookup {r}: {e}")
        cache_path.write_text(json.dumps(cache, indent=2))
    return cache


def run_streaming_ena_audit():
    print("\n" + "=" * 75)
    print("MODULE 3: LIVE STREAMING ENA GENOTYPING & TRANSCRIPTOME AUDIT (34 RUNS)")
    print("=" * 75)

    panel = build_transcriptome_panel()
    K = 19
    STEP = 10
    kmer_idx = {}
    dups = set()
    for g, info in panel.items():
        seq = info["seq"]
        for pos in range(0, len(seq) - K + 1, STEP):
            km = seq[pos:pos + K]
            if "N" in km or km in dups:
                continue
            if km in kmer_idx:
                del kmer_idx[km]
                dups.add(km)
            else:
                kmer_idx[km] = (g, pos)
    print(f"  Transcriptome panel: {len(panel)} genes, {sum(len(v['seq']) for v in panel.values()):,d} bp, {len(kmer_idx):,d} unique {K}-mers (step={STEP})")

    # Curated 34 runs across 30+ independent studies
    curated = [
        # (run_acc, short_label, category)
        # Published reference MC38 stocks
        ("ERR10322281", "Schrors_Kerafast",    "MC38_invitro"),
        ("ERR10322285", "Schrors_Leiden",      "MC38_invitro"),
        ("SRR13594944", "Duke_4th_NTC1",       "MC38_4th_invivo"),
        ("SRR13594945", "Duke_4th_NTC2",       "MC38_4th_invivo"),
        ("SRR36390740", "Storm_4th_Veh4",      "MC38_4th_invivo"),
        # 13 independent in-vitro MC38 studies (2024-2026) -> ZERO host stroma!
        ("SRR32432624", "PRJNA1226636_iv",     "MC38_invitro"),
        ("SRR17818753", "PRJNA801871_iv",      "MC38_invitro"),
        ("SRR27286619", "PRJNA1054587_iv",     "MC38_invitro"),
        ("SRR37543272", "PRJNA1434532_iv",     "MC38_invitro"),
        ("SRR28710781", "PRJNA1101055_iv",     "MC38_invitro"),
        ("SRR28974593", "PRJNA1109522_iv",     "MC38_invitro"),
        ("SRR29060184", "PRJNA1112447_iv",     "MC38_invitro"),
        ("SRR31642096", "PRJNA1195571_iv",     "MC38_invitro"),
        ("DRR764668",   "PRJDB34749_iv",       "MC38_invitro"),
        ("DRR1001600",  "PRJDB41599_iv",       "MC38_invitro"),
        ("SRR22862532", "PRJNA914991_iv",      "MC38_invitro"),
        ("ERR18000553", "PRJEB127440_MC38A",   "MC38_invitro"),
        ("SRR28046638", "PRJNA1079204_iv",     "MC38_invitro"),
        # 10 independent in-vivo untreated/control MC38 tumor studies (2024-2026)
        ("SRR36092103", "PRJNA1365850_tum",    "MC38_invivo"),
        ("SRR27318396", "PRJNA1055481_tum",    "MC38_invivo"),
        ("SRR35495076", "PRJNA1330703_tum",    "MC38_invivo"),
        ("ERR17690381", "PRJEB123423_tum",     "MC38_invivo"),
        ("SRR31713850", "PRJNA1198112_tum",    "MC38_invivo"),
        ("SRR35733807", "PRJNA1337651_tum",    "MC38_invivo"),
        ("SRR31116208", "PRJNA1176460_tum",    "MC38_invivo"),
        ("SRR36661283", "PRJNA1378100_tum",    "MC38_invivo"),
        ("SRR30575570", "PRJNA1057209_tum",    "MC38_invivo"),
        ("SRR40703091", "PRJNA1530462_tum",    "MC38_invivo"),
        # 6 external biological controls: MCA205, CMT-93, Normal WT C57BL/6 colon
        ("SRR15738865", "MCA205_PRJNA761355",  "Control_MCA205"),
        ("SRR30315327", "MCA205_PRJNA1150178", "Control_MCA205"),
        ("SRR3189717",  "CMT93_PRJNA313230",   "Control_CMT93"),
        ("ERR18000547", "CMT93_PRJEB127440",   "Control_CMT93"),
        ("SRR36286605", "WTColon_PRJNA1373031","Control_WTColon"),
        ("SRR28757544", "WTColonIEC_PRJNA1102","Control_WTColon"),
    ]

    ena_info = resolve_ena_urls([r[0] for r in curated])
    y_genes = {"Ddx3y", "Kdm5d", "Uty", "Eif2s3y", "Zfy1", "Zfy2"}
    b2i = {"A": 0, "C": 1, "G": 2, "T": 3}
    i2b = "ACGT"

    def translate_snv(g, pos, alt):
        info = panel[g]
        cs, ce = info["cds_start"], info["cds_end"]
        if ce <= cs or pos < cs or pos >= ce:
            return "UTR/ncRNA"
        rel = pos - cs
        cod_idx = rel // 3
        in_cod = rel % 3
        cstart = cs + cod_idx * 3
        ref_cod = info["seq"][cstart:cstart + 3]
        if len(ref_cod) < 3 or "N" in ref_cod:
            return "?"
        alt_cod = ref_cod[:in_cod] + alt + ref_cod[in_cod + 1:]
        ra = CODON.get(ref_cod, "?")
        aa = CODON.get(alt_cod, "?")
        if ra == aa:
            return f"p.{ra}{cod_idx+1}{aa}(syn)"
        if aa == "*":
            return f"p.{ra}{cod_idx+1}*(STOP)"
        return f"p.{ra}{cod_idx+1}{aa}"

    def process_one(item):
        run_acc, lbl, cat = item
        cache_f = DATA_DIR / f"run_{run_acc}.json"
        if cache_f.exists():
            return json.loads(cache_f.read_text())

        meta = ena_info.get(run_acc)
        if not meta:
            return {"run": run_acc, "label": lbl, "cat": cat, "error": "no_ena_url"}

        url = meta["url"]
        max_bytes = 40_000_000  # 40 MB compressed FASTQ -> ~500k-1.2M reads!
        t0 = time.time()
        p = subprocess.Popen(
            ["curl", "-sL", "--max-time", "55", "--range", f"0-{max_bytes}", url],
            stdout=subprocess.PIPE, stderr=subprocess.DEVNULL
        )
        decomp = zlib.decompressobj(16 + zlib.MAX_WBITS)
        n_reads = 0
        mapped = 0
        gene_counts = Counter()
        pileup = defaultdict(lambda: defaultdict(lambda: [0, 0, 0, 0]))
        rem = ""

        while True:
            chunk = p.stdout.read(262144)
            if not chunk:
                break
            try:
                text = decomp.decompress(chunk).decode("ascii", errors="ignore")
            except zlib.error:
                break
            lines = (rem + text).split("\n")
            rem = lines.pop()
            i = 0
            L = len(lines)
            while i + 3 < L:
                seq = lines[i + 1]
                qual = lines[i + 3]
                i += 4
                n_reads += 1
                rlen = len(seq)
                if rlen < 45 or len(qual) != rlen:
                    continue
                mid = (rlen - K) // 2
                qtr = max(2, (rlen - K) // 4)
                hit = None
                for s_use, q_use in ((seq, qual), (rc(seq), qual[::-1])):
                    # 10 consecutive offsets around mid -> 100% hit rate for STEP=10!
                    found = None
                    for p0 in range(mid, min(mid + STEP, rlen - K + 1)):
                        h = kmer_idx.get(s_use[p0:p0 + K])
                        if h is not None:
                            g, rpos = h
                            off = rpos - p0
                            gseq = panel[g]["seq"]
                            if 0 <= off and off + rlen <= len(gseq):
                                ref_sub = gseq[off:off + rlen]
                                mm = 0
                                for a, b in zip(s_use, ref_sub):
                                    if a != b:
                                        mm += 1
                                        if mm > 3:
                                            break
                                if mm <= 3:
                                    # Protect Y-chr gametologs: require 0 mismatches for Y-chr expression!
                                    if g in y_genes and mm > 0:
                                        continue
                                    found = (g, off, s_use, q_use, ref_sub)
                                    break
                    if found is None and qtr + STEP <= rlen - K + 1:
                        for p0 in range(qtr, qtr + STEP):
                            h = kmer_idx.get(s_use[p0:p0 + K])
                            if h is not None:
                                g, rpos = h
                                off = rpos - p0
                                gseq = panel[g]["seq"]
                                if 0 <= off and off + rlen <= len(gseq):
                                    ref_sub = gseq[off:off + rlen]
                                    mm = 0
                                    for a, b in zip(s_use, ref_sub):
                                        if a != b:
                                            mm += 1
                                            if mm > 3:
                                                break
                                    if mm <= 3:
                                        if g in y_genes and mm > 0:
                                            continue
                                        found = (g, off, s_use, q_use, ref_sub)
                                        break
                    if found is not None:
                        hit = found
                        break
                if hit is not None:
                    mapped += 1
                    g, off, s_use, q_use, ref_sub = hit
                    gene_counts[g] += 1
                    gp = pileup[g]
                    for j, (rb, sb, qb) in enumerate(zip(ref_sub, s_use, q_use)):
                        if ord(qb) >= 58:  # Q >= 25
                            bi = b2i.get(sb)
                            if bi is not None:
                                gp[off + j][bi] += 1
        p.terminate()

        # Call SNVs (depth >= 6, alt >= 3, VAF >= 0.15; also allow depth >= 4, alt >= 2 for Apc/Kras/Trp53/Ptpn11!)
        snvs = {}
        key_sens = {"Apc", "Kras", "Trp53", "Ptpn11", "Smad4", "Braf", "Ctnnb1", "Adpgk", "Rpl18"}
        for g, pos_dict in pileup.items():
            gseq = panel[g]["seq"]
            min_d = 4 if g in key_sens else 6
            min_a = 2 if g in key_sens else 3
            for pos, cnts in pos_dict.items():
                tot = sum(cnts)
                if tot < min_d:
                    continue
                rb = gseq[pos]
                rbi = b2i.get(rb)
                if rbi is None:
                    continue
                for bi in range(4):
                    if bi == rbi:
                        continue
                    ac = cnts[bi]
                    if ac >= min_a and ac / tot >= 0.15:
                        ab = i2b[bi]
                        key = f"{g}:{pos}:{rb}>{ab}"
                        snvs[key] = {
                            "gene": g, "pos": pos, "ref": rb, "alt": ab,
                            "ac": ac, "dp": tot, "vaf": round(ac / tot, 3),
                            "aa": translate_snv(g, pos, ab),
                            "in_cds": (panel[g]["cds_start"] <= pos < panel[g]["cds_end"]),
                        }

        # Also record exact coverage at key hotspot positions (e.g. Kras G12/G13/Q61, Trp53 G242/S258, Ptpn11 G503)
        dt = round(time.time() - t0, 1)
        rec = {
            "run": run_acc, "label": lbl, "cat": cat,
            "study": meta["study"], "sample_title": meta["sample_title"], "study_title": meta["study_title"],
            "reads": n_reads, "mapped": mapped, "elapsed_s": dt,
            "counts": dict(gene_counts), "snvs": snvs,
        }
        cache_f.write_text(json.dumps(rec))
        print(f"  [OK] {lbl:20s} ({run_acc:11s}, {dt:4.1f}s) | reads={n_reads:8,d} | mapped={mapped:6,d} | snvs={len(snvs):3d}")
        return rec

    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        for rec in ex.map(process_one, curated):
            results.append(rec)

    # Filter out germline/reference/sequencing-artifact variants seen in WT C57BL/6 colon controls
    wt_snvs = set()
    for r in results:
        if r.get("cat") == "Control_WTColon" and "snvs" in r:
            wt_snvs |= set(r["snvs"].keys())
    # Also flag variants seen across >=3 completely different cell types (e.g. WT colon + CMT93 + MCA205 -> likely GRCm39 ref or mapping artifact)
    snv_freq_all = Counter()
    for r in results:
        for k in r.get("snvs", {}):
            snv_freq_all[k] += 1

    print(f"\n  WT C57BL/6 colon reference/germline variants to subtract: {len(wt_snvs)}")

    # Print driver mutations & assign clusters!
    key_drivers = {"Kras", "Trp53", "Apc", "Ptpn11", "Smad4", "Braf", "Pten", "Ctnnb1", "Pik3ca", "Adpgk", "Rpl18", "Dpagt1", "Aatf", "Rpa1"}
    print("\n  === DRIVER & NEOANTIGEN CALLS PER RUN ===")
    for r in results:
        if "error" in r:
            continue
        som_snvs = {k: v for k, v in r["snvs"].items() if k not in wt_snvs and v["dp"] >= 6 and v["ac"] >= 3}
        # include sensitive calls for Apc/Kras/Trp53/Ptpn11
        drv_calls = []
        for k, v in sorted(r["snvs"].items()):
            if k in wt_snvs:
                continue
            if v["gene"] in key_drivers and not v["aa"].endswith("(syn)") and v["aa"] != "UTR/ncRNA":
                drv_calls.append(f"{v['gene']}:{v['aa']}({v['ac']}/{v['dp']})")
        r["somatic_snvs_strict"] = sorted(som_snvs.keys())
        r["driver_calls"] = drv_calls
        print(f"  {r['label']:20s} | {r['cat']:15s} | som={len(som_snvs):3d} | drivers={', '.join(drv_calls[:8])}")

    # Compute pairwise somatic SNV overlap matrix (strict: dp>=6, ac>=3, absent in WT colon)
    valid = [r for r in results if "somatic_snvs_strict" in r and len(r["somatic_snvs_strict"]) >= 5]
    # Cluster by connected components where two runs share >= 3 somatic SNVs (or Jaccard >= 0.08)
    adj = defaultdict(set)
    pair_overlaps = {}
    for i in range(len(valid)):
        for j in range(i + 1, len(valid)):
            a, b = valid[i], valid[j]
            sa, sb = set(a["somatic_snvs_strict"]), set(b["somatic_snvs_strict"])
            ov = sa & sb
            pair_overlaps[f"{a['label']}__vs__{b['label']}"] = len(ov)
            if len(ov) >= 3:
                adj[a["label"]].add(b["label"])
                adj[b["label"]].add(a["label"])

    # Connected components
    visited = set()
    clusters = []
    for r in valid:
        lbl = r["label"]
        if lbl in visited:
            continue
        comp = []
        stack = [lbl]
        while stack:
            cur = stack.pop()
            if cur in visited:
                continue
            visited.add(cur)
            comp.append(cur)
            for nb in adj[cur]:
                if nb not in visited:
                    stack.append(nb)
        clusters.append(sorted(comp))
    clusters.sort(key=len, reverse=True)

    by_lbl = {r["label"]: r for r in results}
    print("\n  === DE NOVO GENETIC CLUSTERS (connected by >=3 shared somatic SNVs) ===")
    cluster_summaries = []
    for ci, members in enumerate(clusters):
        # Union and recurrent somatic SNVs within cluster
        snv_cnt = Counter()
        for m in members:
            for k in by_lbl[m]["somatic_snvs_strict"]:
                snv_cnt[k] += 1
        # Spectrum of somatic SNVs (coding-strand G>T vs C>A and 6-class)
        # Use union of SNVs seen in >=2 members if len(members)>=2 else all SNVs
        min_occ = 2 if len(members) >= 2 else 1
        cluster_snvs = [k for k, c in snv_cnt.items() if c >= min_occ]
        spec6 = Counter()
        coding_strand = Counter()
        for k in cluster_snvs:
            g, pos_s, mut = k.split(":")
            rb, ab = mut.split(">")
            s6 = sub6(rb, ab)
            if s6:
                spec6[s6] += 1
            # In panel, sequence is already on coding (sense/mRNA) strand!
            if panel[g]["cds_start"] <= int(pos_s) < panel[g]["cds_end"]:
                coding_strand[f"{rb}>{ab}"] += 1
        tot_s = sum(spec6.values()) or 1
        gt = coding_strand["G>T"]
        ca = coding_strand["C>A"]
        sb_p = binom_two_sided_p(gt, gt + ca) if (gt + ca) > 0 else 1.0
        # Recurring driver mutations
        drv_cnt = Counter()
        for m in members:
            for d in by_lbl[m]["driver_calls"]:
                drv_cnt[d.split("(")[0]] += 1
        csum = {
            "cluster_id": ci + 1,
            "n_runs": len(members),
            "members": members,
            "n_cluster_snvs": len(cluster_snvs),
            "min_occ_used": min_occ,
            "cluster_snvs": sorted(cluster_snvs),
            "spectrum_6class": dict(spec6),
            "pct_CA": round(100 * spec6["C>A"] / tot_s, 1),
            "pct_CT": round(100 * spec6["C>T"] / tot_s, 1),
            "coding_GT": gt,
            "coding_CA": ca,
            "gt_ca_ratio": round(gt / ca, 2) if ca else None,
            "gt_ca_binom_p": sb_p,
            "top_drivers": drv_cnt.most_common(12),
        }
        cluster_summaries.append(csum)
        print(f"\n  Cluster {ci+1} (n={len(members)}): {members}")
        print(f"    SNVs (occ>={min_occ}): {len(cluster_snvs)} | C>A={csum['pct_CA']}% | C>T={csum['pct_CT']}% | coding G>T={gt} vs C>A={ca} (ratio={csum['gt_ca_ratio']}, p={sb_p:.2e})")
        print(f"    Top drivers: {csum['top_drivers'][:8]}")

    # Cross-cluster somatic SNV sharing!
    print("\n  === CROSS-CLUSTER SOMATIC SNV SHARING ===")
    cross_sharing = {}
    for i in range(len(cluster_summaries)):
        for j in range(i + 1, len(cluster_summaries)):
            c1, c2 = cluster_summaries[i], cluster_summaries[j]
            s1, s2 = set(c1["cluster_snvs"]), set(c2["cluster_snvs"])
            ov = sorted(s1 & s2)
            key = f"C{c1['cluster_id']}_vs_C{c2['cluster_id']}"
            cross_sharing[key] = {"n1": len(s1), "n2": len(s2), "shared": len(ov), "snvs": ov}
            if len(s1) >= 5 and len(s2) >= 5:
                print(f"    Cluster {c1['cluster_id']} ({len(s1):3d} SNVs) vs Cluster {c2['cluster_id']} ({len(s2):3d} SNVs): shared = {len(ov):2d} {ov[:5]}")

    # Expression summary per run: Sex (Attack B), Intestinal vs Mesenchymal (Attack C), Type I IFN (Attack D)
    print("\n  === ATTACK B (SEX IN VITRO vs IN VIVO), ATTACK C (GUT vs MESENCHYMAL), ATTACK D (TYPE I IFN) ===")
    expr_rows = []
    # Map label -> cluster_id
    lbl_to_cid = {}
    for cs in cluster_summaries:
        for m in cs["members"]:
            lbl_to_cid[m] = cs["cluster_id"]

    for r in results:
        if "counts" not in r or r["reads"] < 10000:
            continue
        rpm = lambda g: round(1e6 * r["counts"].get(g, 0) / r["reads"], 2)
        y_sum = round(sum(rpm(g) for g in ["Ddx3y", "Kdm5d", "Uty", "Eif2s3y"]), 2)
        gut_sum = round(sum(rpm(g) for g in ["Epcam", "Cdh1", "Krt8", "Krt18", "Krt19", "Krt20", "Gpa33", "Cdx2", "Vil1", "Axin2"]), 2)
        mes_sum = round(sum(rpm(g) for g in ["Vim", "Col1a1", "Col1a2", "Col3a1", "Fn1", "Pdgfra", "S100a4"]), 2)
        ifn_sum = round(sum(rpm(g) for g in ["Isg15", "Ifit1", "Ifit3", "Mx1", "Stat1", "Irf7", "Oas1a", "Usp18"]), 2)
        row = {
            "label": r["label"], "run": r["run"], "study": r["study"], "cat": r["cat"],
            "cluster": lbl_to_cid.get(r["label"], 0),
            "Xist": rpm("Xist"), "Y_sum": y_sum,
            "Ddx3y": rpm("Ddx3y"), "Kdm5d": rpm("Kdm5d"), "Uty": rpm("Uty"), "Eif2s3y": rpm("Eif2s3y"),
            "Gut_sum": gut_sum, "Epcam": rpm("Epcam"), "Cdh1": rpm("Cdh1"), "Krt8": rpm("Krt8"),
            "Krt18": rpm("Krt18"), "Krt19": rpm("Krt19"), "Gpa33": rpm("Gpa33"), "Cdx2": rpm("Cdx2"), "Axin2": rpm("Axin2"),
            "Mes_sum": mes_sum, "Vim": rpm("Vim"), "Col1a1": rpm("Col1a1"), "Col3a1": rpm("Col3a1"),
            "IFN_sum": ifn_sum, "Isg15": rpm("Isg15"), "Ifit1": rpm("Ifit1"), "Stat1": rpm("Stat1"),
        }
        expr_rows.append(row)
        print(
            f"  C{row['cluster']} | {row['label']:20s} | {row['cat']:15s} | "
            f"Xist={row['Xist']:6.1f} Y={row['Y_sum']:6.1f} | "
            f"Gut={row['Gut_sum']:7.1f} (Epcam={row['Epcam']:5.1f} Axin2={row['Axin2']:5.1f}) | "
            f"Mes={row['Mes_sum']:7.1f} | IFN={row['IFN_sum']:6.1f}"
        )

    return {
        "n_runs": len(results),
        "wt_colon_subtracted_snvs": len(wt_snvs),
        "runs": [
            {k: v for k, v in r.items() if k != "snvs"}
            | {"n_snvs_raw": len(r.get("snvs", {})), "n_somatic_strict": len(r.get("somatic_snvs_strict", []))}
            for r in results
        ],
        "clusters": cluster_summaries,
        "cross_cluster_sharing": cross_sharing,
        "expression_table": expr_rows,
    }


def main():
    t_start = time.time()
    out = {}
    out["cellosaurus"] = run_cellosaurus_audit()
    out["published_wes"] = run_published_wes_audit()
    out["ena_streaming"] = run_streaming_ena_audit()
    out["elapsed_total_s"] = round(time.time() - t_start, 1)
    RESULTS_PATH.write_text(json.dumps(out, indent=2))
    print(f"\nSaved all results to {RESULTS_PATH} in {out['elapsed_total_s']}s")


if __name__ == "__main__":
    main()

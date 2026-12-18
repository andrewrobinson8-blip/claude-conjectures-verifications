#!/usr/bin/env python3
"""
Independent Computational Re-Measurement & Adversarial Red-Team Audit
for Conjecture #28:
"A landfill virus, and perhaps its clade, may replace most DNA adenine
 with an unidentified modified adenine"

Reproducible, cached live-data pipeline connecting directly to:
  - Logan S3 (https://logan-pub.s3.amazonaws.com/c/{acc}/{acc}.contigs.fa.zst)
  - ENA Portal API & ENA FTP (streaming raw Nanopore & Illumina FASTQs)
  - NCBI Entrez E-utilities (RefSeq viral & archaeal host genomes)
  - UniProt REST API (E. coli PurA, S-2L PurZ, Methanoculleus PurA, phage DpdA)
  - EBI HMMER v1 / InterPro Pfam API (domain annotations)

Outputs:
  - data/c28/c28_results.json (complete structured numerical results)
"""

import argparse
import gzip
import json
import math
import os
import re
import subprocess
import sys
import time
import zlib
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed

import numpy as np
import requests
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.Seq import Seq
from scipy import stats

DATA_DIR = "data/c28"
os.makedirs(DATA_DIR, exist_ok=True)


def revcomp(s: str) -> str:
    return s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def fetch_url_stream(url_ftp: str, timeout=60):
    """Open streaming HTTP/HTTPS connection to ENA FTP with retry & protocol fallback."""
    urls = []
    if url_ftp.startswith("http"):
        urls.append(url_ftp)
    else:
        urls.append("http://" + url_ftp)
        urls.append("https://" + url_ftp)
    last_err = None
    for attempt in range(4):
        for u in urls:
            try:
                r = requests.get(u, stream=True, timeout=timeout)
                if r.status_code == 200:
                    return r
                r.close()
            except Exception as e:
                last_err = e
        time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"Failed to stream {url_ftp}: {last_err}")


def fetch_logan_zst(acc: str) -> str:
    out_path = os.path.join(DATA_DIR, f"{acc}.contigs.fa.zst")
    if not os.path.exists(out_path):
        url = f"https://logan-pub.s3.amazonaws.com/c/{acc}/{acc}.contigs.fa.zst"
        print(f"  [Logan] Downloading {url}...")
        r = requests.get(url, stream=True, timeout=120)
        r.raise_for_status()
        tmp = out_path + ".part"
        with open(tmp, "wb") as f:
            for chunk in r.iter_content(1024 * 1024):
                f.write(chunk)
        os.rename(tmp, out_path)
    return out_path


def fetch_ncbi_fasta(acc: str, out_name: str) -> str:
    out_path = os.path.join(DATA_DIR, out_name)
    if not os.path.exists(out_path):
        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={acc}&rettype=fasta&retmode=text"
        r = requests.get(url, timeout=60)
        r.raise_for_status()
        with open(out_path, "w") as f:
            f.write(r.text)
    with open(out_path) as f:
        return "".join(l.strip() for l in f if not l.startswith(">")).upper()


def load_closed_virus() -> str:
    path = os.path.join(DATA_DIR, "landfill_virus_closed.fa")
    if not os.path.exists(path):
        zst = fetch_logan_zst("SRR32546282")
        p = subprocess.Popen(["/opt/homebrew/bin/zstd", "-dc", zst], stdout=subprocess.PIPE, text=True)
        hdr, seq = None, []
        target = None
        for line in p.stdout:
            if line.startswith(">"):
                if hdr and hdr.startswith("SRR32546282_51426 "):
                    target = "".join(seq).upper()
                    break
                hdr = line.strip()[1:]
                seq = []
            elif hdr and hdr.startswith("SRR32546282_51426 "):
                seq.append(line.strip())
        p.terminate()
        if target is None:
            raise RuntimeError("Could not find SRR32546282_51426 in Logan assembly")
        assert target[:25] == target[-25:], "Expected 25-bp circular terminal overlap"
        closed = target[:-25]
        with open(path, "w") as f:
            f.write(f">SRR32546282_51426_closed len={len(closed)}\n{closed}\n")
    with open(path) as f:
        return "".join(l.strip() for l in f if not l.startswith(">")).upper()


def load_ena_meta() -> dict:
    path = os.path.join(DATA_DIR, "ena_probe.json")
    if os.path.exists(path):
        with open(path) as f:
            meta = json.load(f)
    else:
        meta = {}
    # Ensure all 20 PRJEB34573 runs and key comparators are present
    extra = [
        "SRR30208876", "SRR30208877", "SRR30208878", "SRR30208879", "SRR30208880", "SRR30208881",
        "SRR30208882", "SRR30208883", "SRR30208884", "SRR30208885",
        "SRR28714048", "ERR7256374", "ERR12982444",
        "SRR23448856", "SRR23448857", "SRR20999485", "ERR12767470", "SRR10765860",
        "SRR31066035", "SRR31066036", "SRR31066037", "SRR32546282", "SRR21487925", "SRR29792792", "ERR14847235",
        "ERR3561495", "ERR3662306", "ERR3662307", "ERR3662308", "ERR3662309", "ERR3662310",
        "ERR3662311", "ERR3662312", "ERR3662313", "ERR3662314", "ERR3662316", "ERR3662317",
        "ERR3662318", "ERR3662319", "ERR3662320", "ERR3662321", "ERR3662322", "ERR3662323", "ERR3662324", "ERR3662325",
        "SRR15129121", "SRR16688521", "SRR26136573", "SRR11615158",
        "SRR35914368", "SRR35914179", "ERR3094301", "SRR39964086",
    ]
    missing = [a for a in extra if a not in meta or meta[a] is None]
    if missing:
        fields = "run_accession,study_accession,sample_accession,instrument_platform,instrument_model,library_strategy,library_selection,library_layout,read_count,base_count,fastq_ftp,fastq_bytes,sample_title,experiment_title"
        for acc in missing:
            url = f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={acc}&result=read_run&fields={fields}&format=json"
            r = requests.get(url, timeout=20)
            if r.status_code == 200 and r.text.strip():
                rows = r.json()
                meta[acc] = rows[0] if rows else None
            else:
                meta[acc] = None
        with open(path, "w") as f:
            json.dump(meta, f, indent=2)
    return meta


# =============================================================================
# STAGE A: Provenance, Enzymology, Sister Clade Recovery & Restriction Sites
# =============================================================================
def run_stage_a():
    print("\n================ STAGE A: Provenance, Enzymology, Sister Clade & Restriction Sites ================")
    ena = load_ena_meta()
    vseq = load_closed_virus()
    n_v = len(vseq)
    base_counts = Counter(vseq)
    gc_v = (base_counts["G"] + base_counts["C"]) / n_v

    # 1. Provenance summary
    prov = {
        "total_runs_checked": len(ena),
        "found_in_ena": sum(1 for v in ena.values() if v is not None),
        "missing_in_ena": [k for k, v in ena.items() if v is None],
        "empty_reads_in_ena": [k for k, v in ena.items() if v and int(v.get("read_count") or 0) == 0],
        "closed_genome": {
            "source_logan_contig": "SRR32546282_51426",
            "raw_contig_len": 46567,
            "terminal_repeat_bp": 25,
            "terminal_repeat_seq": vseq[:25],
            "closed_len_bp": n_v,
            "gc_frac": round(gc_v, 5),
            "base_fracs": {b: round(base_counts[b] / n_v, 5) for b in "ATCG"},
            "a_over_t_ratio_plus_strand": round(base_counts["A"] / base_counts["T"], 4),
        },
    }
    print(f"Provenance: {prov['found_in_ena']}/{prov['total_runs_checked']} runs verified in ENA; empty={prov['empty_reads_in_ena']}")
    print(f"Closed genome: {n_v} bp, GC={gc_v*100:.2f}%, A={base_counts['A']/n_v*100:.2f}%, T={base_counts['T']/n_v*100:.2f}%")

    # 2. Enzymology deep audit: PurA (Q224H), MTase (PF01555), DpdA/QueC/DatZ checks
    # Call clean high-GC3 ORFs on + strand (plus check - strand for non-overlapping)
    def call_high_gc3_orfs(dna, min_aa=60):
        starts, stops = {"ATG", "GTG", "TTG"}, {"TAA", "TAG", "TGA"}
        n = len(dna)
        out = []
        for strand, s in [("+", dna), ("-", revcomp(dna))]:
            for fr in range(3):
                stop_pos = [fr - 3]
                for pos in range(fr, n - 2, 3):
                    if s[pos:pos+3] in stops:
                        stop_pos.append(pos)
                for i in range(len(stop_pos) - 1):
                    lo, hi = stop_pos[i] + 3, stop_pos[i+1]
                    for p in range(lo, hi, 3):
                        if s[p:p+3] in starts:
                            if (hi - p) // 3 >= min_aa:
                                cod = s[p:hi]
                                gc3 = sum(1 for k in range(2, len(cod), 3) if cod[k] in "GC") / (len(cod) // 3)
                                gs, ge = (p + 1, hi + 3) if strand == "+" else (n - (hi + 3) + 1, n - p)
                                if gc3 >= 0.72:
                                    out.append((gs, ge, strand, (hi - p) // 3, round(gc3, 3), s[p:p+3], str(Seq(cod).translate())))
                            break
        return out

    all_orfs = call_high_gc3_orfs(vseq, min_aa=60)

    # Fetch reference proteins from UniProt for direct active-site alignments
    def fetch_uniprot_seq(acc_or_query, is_acc=True):
        cache = os.path.join(DATA_DIR, f"uniprot_{re.sub(r'[^A-Za-z0-9_]', '_', acc_or_query)}.fa")
        if not os.path.exists(cache):
            if is_acc:
                url = f"https://rest.uniprot.org/uniprotkb/{acc_or_query}.fasta"
            else:
                url = f"https://rest.uniprot.org/uniprotkb/search?query={acc_or_query}&format=fasta&size=1"
            r = requests.get(url, timeout=30)
            r.raise_for_status()
            with open(cache, "w") as f:
                f.write(r.text)
        with open(cache) as f:
            lines = [l.strip() for l in f if l.strip()]
        hdr = lines[0] if lines else ""
        seq = "".join(l for l in lines[1:] if not l.startswith(">"))
        return hdr, seq

    _, ec_pura = fetch_uniprot_seq("P0A7D4", True)
    _, s2l_purz = fetch_uniprot_seq("A0A7U3TBV6", True)
    mc_hdr, mc_pura = fetch_uniprot_seq("gene:purA+AND+organism_name:Methanoculleus", False)
    dpda_hdr, phage_dpda = fetch_uniprot_seq("gene:dpdA+AND+taxonomy_id:10239", False)
    quec_hdr, phage_quec = fetch_uniprot_seq("gene:queC+AND+taxonomy_id:10239", False)
    ecogii_hdr, ecogii_seq = fetch_uniprot_seq("P0AEE8", True) # E. coli Dam
    datz_hdr, s2l_datz = fetch_uniprot_seq("datZ+AND+S-2L", False)

    # Locate viral PurA (28674-30017) & trim to conserved start (MAASLVMGLQWGDEGKG...)
    pura_orf = [o for o in all_orfs if o[0] == 28674 and o[2] == "+"][0]
    vpura_full = pura_orf[6]
    m_start = vpura_full.find("MAASLVM")
    vpura = vpura_full[m_start:] if m_start >= 0 else vpura_full

    # Align E. coli PurA vs viral PurA, Methanoculleus PurA, and S-2L PurZ
    p_aln = PairwiseAligner()
    p_aln.substitution_matrix = substitution_matrices.load("BLOSUM62")
    p_aln.open_gap_score = -10
    p_aln.extend_gap_score = -0.5
    p_aln.mode = "global"

    def map_ec_residues(ref_ec, query_seq):
        aln = p_aln.align(ref_ec, query_seq)[0]
        # Mature E. coli PurA numbering (PDB 1ADE/1GIM): Met1 cleaved, so index i == mature pos i!
        # Verify: ref_ec[224] == 'Q', ref_ec[13] == 'D', ref_ec[41] == 'H', ref_ec[303] == 'R', ref_ec[305] == 'R'
        mapping = {}
        ec_i, q_i = 0, 0
        matches, aln_len = 0, 0
        for (e0, e1), (q0, q1) in zip(aln.aligned[0], aln.aligned[1]):
            while ec_i < e0:
                mapping[ec_i] = ("-", None)
                ec_i += 1
            while q_i < q0:
                q_i += 1
            for k in range(e1 - e0):
                mapping[ec_i] = (query_seq[q_i], q_i + 1)
                if ref_ec[ec_i] == query_seq[q_i]:
                    matches += 1
                aln_len += 1
                ec_i += 1
                q_i += 1
        while ec_i < len(ref_ec):
            mapping[ec_i] = ("-", None)
            ec_i += 1
        pid = matches / len(ref_ec) * 100
        return pid, mapping

    pid_v, map_v = map_ec_residues(ec_pura, vpura)
    pid_mc, map_mc = map_ec_residues(ec_pura, mc_pura) if mc_pura else (0, {})
    pid_z, map_z = map_ec_residues(ec_pura, s2l_purz)

    key_sites = [
        (13, "Asp13_catalytic"),
        (15, "Gly15_Ploop"),
        (16, "Lys16_Ploop"),
        (41, "His41_catalytic"),
        (42, "Thr42_catalytic"),
        (128, "Thr128_GTP"),
        (129, "Thr129_GTP"),
        (131, "Arg131_GTP"),
        (224, "Gln224_IMP_O6_N7"),
        (231, "Asp231_Mg"),
        (300, "Thr300_Asp"),
        (303, "Arg303_Asp"),
        (305, "Arg305_Asp"),
        (331, "Lys331_GTP"),
        (333, "Asp333_GTP_spec"),
    ]
    pura_table = []
    print(f"\nPurA Active-Site Comparison (ident to E.coli: Virus={pid_v:.1f}%, Methanoculleus={pid_mc:.1f}%, S-2L PurZ={pid_z:.1f}%):")
    for pos, role in key_sites:
        ec_r = ec_pura[pos]
        v_r, v_p = map_v.get(pos, ("-", None))
        mc_r, _ = map_mc.get(pos, ("-", None))
        z_r, _ = map_z.get(pos, ("-", None))
        pura_table.append({"ec_mature_pos": pos, "role": role, "ecoli": ec_r, "methanoculleus": mc_r, "landfill_virus": v_r, "virus_pos": v_p, "s2l_purz": z_r})
        print(f"  {role:18s} (E.coli {ec_r}{pos:3d}): Methanoculleus={mc_r} | LandfillVirus={v_r} | S2L_PurZ={z_r}")

    # Check ALL ORFs in the genome for DpdA, QueC, DatZ, and ALL methyltransferases!
    loc_aln = PairwiseAligner()
    loc_aln.substitution_matrix = substitution_matrices.load("BLOSUM62")
    loc_aln.open_gap_score = -10
    loc_aln.extend_gap_score = -0.5
    loc_aln.mode = "local"

    dpda_hits, quec_hits, mtase_hits = [], [], []
    for gs, ge, st, ln, gc3, sc, aa in all_orfs:
        if phage_dpda:
            s_d = loc_aln.score(phage_dpda, aa)
            if s_d >= 55:
                dpda_hits.append((round(s_d, 1), gs, ge, st, ln))
        if phage_quec:
            s_q = loc_aln.score(phage_quec, aa)
            if s_q >= 55:
                quec_hits.append((round(s_q, 1), gs, ge, st, ln))
        # Check for canonical N6-adenine/N4-cytosine MTase motifs (DPPY/NPPY/SPPY/DPPF + FxGxG)
        m_cat = re.findall(r"[DNSC]PP[YFW]", aa)
        m_sam = re.findall(r"[DNE][ILV][YF][AG][CG][GS]G|[FY]XGXG|G[A-Z]G[A-Z]G", aa)
        if m_cat and ln >= 100:
            mtase_hits.append({"coords": f"{gs}-{ge}({st})", "aa_len": ln, "gc3": gc3, "cat_motifs": m_cat, "sam_motifs": m_sam[:3]})
    dpda_hits.sort(reverse=True)
    quec_hits.sort(reverse=True)
    print(f"Phage DpdA local alignment hits (>=55 BLOSUM62): {dpda_hits[:5]}")
    print(f"Phage QueC local alignment hits (>=55 BLOSUM62): {quec_hits[:5]}")
    print(f"MTase motif-bearing ORFs: {mtase_hits}")

    # Inspect G50 (42963-44297 +, PF01555 N6_N4_Mtase) motifs specifically
    g50 = [o for o in all_orfs if o[0] == 42963 and o[2] == "+"][0]
    g50_aa = g50[6]
    g50_dppy = [(m.start()+1, m.group(0)) for m in re.finditer(r"[DNSC]PP[YFW]", g50_aa)]
    g50_fxgxg = [(m.start()+1, m.group(0)) for m in re.finditer(r"[DN][LVIFM][YF][ACST][GS]G[STAG]|F[A-Z]G[A-Z]G|[IVL][A-Z][DN][PA][PA][YFW]", g50_aa)]
    print(f"G50 (PF01555 N6_N4_Mtase, 444aa) motifs: DPPY-like={g50_dppy}, SAM-like={g50_fxgxg}")

    # 3. Search sister-clade contigs in SRR26136573, SRR11615158, ERR3561495 (Logan S3)
    # Using exact/near matches to landfill virus PurA or k-mers!
    sister_contigs = []
    for acc in ["SRR26136573", "SRR11615158"]:
        zst = fetch_logan_zst(acc)
        p = subprocess.Popen(["/opt/homebrew/bin/zstd", "-dc", zst], stdout=subprocess.PIPE, text=True)
        hdr, seq = None, []
        def chk_sis(h, s):
            if len(s) >= 8000:
                # check if contains PurA P-loop GDEGKG + FE[CA]AH or Q224H or matches landfill virus
                s_obj = Seq(s)
                for st, dna_s in [("+", s_obj), ("-", s_obj.reverse_complement())]:
                    for fr in range(3):
                        aa = str(dna_s[fr:len(dna_s)-(len(dna_s)-fr)%3].translate())
                        m = re.search(r"FE[A-Z]AH[A-Z]{2,4}LD[ILV]DHG", aa)
                        if m:
                            gc = (s.count("G") + s.count("C")) / len(s)
                            sister_contigs.append({"src": acc, "contig": h.split()[0], "len": len(s), "gc": round(gc, 4), "pura_h224_motif": m.group(0), "seq": s})
                            return
        for line in p.stdout:
            if line.startswith(">"):
                if hdr: chk_sis(hdr, "".join(seq).upper())
                hdr = line.strip()[1:]
                seq = []
            else:
                seq.append(line.strip())
        if hdr: chk_sis(hdr, "".join(seq).upper())
        p.wait()
    print(f"Sister/homolog PurA(Q224H) contigs (>=8kb) in SRR26136573 + SRR11615158: {len(sister_contigs)}")
    for sc in sister_contigs:
        print(f"  {sc['src']} {sc['contig']} len={sc['len']} gc={sc['gc']} motif={sc['pura_h224_motif']}")
    if sister_contigs:
        with open(os.path.join(DATA_DIR, "sister_clade_contigs.fa"), "w") as f:
            for sc in sister_contigs:
                f.write(f">{sc['contig']} src={sc['src']} len={sc['len']} gc={sc['gc']}\n{sc['seq']}\n")

    # 4. Exact Maximal-Order Markov Restriction-Site Elimination Audit (ev-sites)
    # Standard palindromic Type II 4-bp and 6-bp restriction sites
    gc_only_sites = [
        ("HaeIII", "GGCC"), ("HpaII", "CCGG"), ("BstUI", "CGCG"), ("HhaI", "GCGC"),
        ("SmaI", "CCCGGG"), ("NarI", "GGCGCC"), ("NaeI", "GCCGGC"), ("EagI", "CGGCCG"),
        ("SacII", "CCGCGG"), ("BssHII", "GCGCGC"), ("ApaI", "GGGCCC"), ("BglI_core", "GCCGGC"),
        ("SrfI_6", "GCCCGG"), # wait keep strict palindromes!
    ]
    gc_only_sites = [
        ("HaeIII", "GGCC"), ("HpaII/MspI", "CCGG"), ("BstUI", "CGCG"), ("HhaI", "GCGC"),
        ("SmaI", "CCCGGG"), ("NarI", "GGCGCC"), ("NaeI", "GCCGGC"), ("EagI", "CGGCCG"),
        ("SacII", "CCGCGG"), ("BssHII", "GCGCGC"), ("ApaI", "GGGCCC"), ("KasI/EheI", "GGCGCC"),
    ]
    # Deduplicate by sequence
    seen = set()
    gc_only_pal = []
    for nm, sq in gc_only_sites:
        if sq not in seen:
            seen.add(sq)
            gc_only_pal.append((nm, sq))

    a_cont_pal = [
        ("PstI", "CTGCAG"), ("EcoRI", "GAATTC"), ("HindIII", "AAGCTT"), ("BamHI", "GGATCC"),
        ("SalI", "GTCGAC"), ("BglII", "AGATCT"), ("NdeI", "CATATG"), ("NheI", "GCTAGC"),
        ("XbaI", "TCTAGA"), ("XhoI", "CTCGAG"), ("NcoI", "CCATGG"), ("SphI", "GCATGC"),
        ("KpnI", "GGTACC"), ("SacI", "GAGCTC"), ("MluI", "ACGCGT"), ("BspEI", "TCCGGA"),
        ("PvuII", "CAGCTG"), ("EcoRV", "GATATC"), ("StuI", "AGGCCT"), ("ApaLI", "GTGCAC"),
        ("ClaI", "ATCGAT"), ("AvrII", "CCTAGG"), ("SpeI", "ACTAGT"), ("AflII", "CTTAAG"),
        ("NruI", "TCGCGA"), ("SnaBI", "TACGTA"), ("BspHI", "TCATGA"), ("PciI", "ACATGT"),
        ("DpnI/MboI", "GATC"), ("TaqI", "TCGA"), ("AluI", "AGCT"), ("RsaI", "GTAC"),
        ("MseI", "TTAA"), ("NlaIII", "CATG"), ("FatI", "CATG"), ("CviQI", "GTAC"),
    ]
    seen_a = set()
    a_pal = []
    for nm, sq in a_cont_pal:
        if sq not in seen_a:
            seen_a.add(sq)
            a_pal.append((nm, sq))

    def markov_site_eval(dna, site):
        k = len(site)
        # Count overlapping occurrences of site, left (k-1), right (k-1), mid (k-2)
        def cnt_ov(sub):
            c, start = 0, 0
            while True:
                i = dna.find(sub, start)
                if i == -1:
                    break
                c += 1
                start = i + 1
            return c
        obs = cnt_ov(site)
        n_l = cnt_ov(site[:-1])
        n_r = cnt_ov(site[1:])
        n_m = cnt_ov(site[1:-1])
        exp = (n_l * n_r / n_m) if n_m > 0 else 0.0
        oe = (obs / exp) if exp > 0 else float("nan")
        pval = float(stats.poisson.cdf(obs, exp)) if exp > 0 else 1.0
        eliminated = (exp >= 6.0) and (obs <= exp / 5.0) and (pval < 0.002)
        return {"obs": obs, "exp": round(exp, 2), "oe": round(oe, 4) if not math.isnan(oe) else None, "p": float(f"{pval:.3e}"), "eliminated": eliminated, "testable": exp >= 6.0}

    gc_site_res = {}
    for nm, sq in gc_only_pal:
        gc_site_res[f"{nm}({sq})"] = markov_site_eval(vseq, sq)
    a_site_res = {}
    for nm, sq in a_pal:
        a_site_res[f"{nm}({sq})"] = markov_site_eval(vseq, sq)

    gc_testable = [v for v in gc_site_res.values() if v["testable"]]
    gc_elim = [k for k, v in gc_site_res.items() if v["eliminated"]]
    a_testable = [v for v in a_site_res.values() if v["testable"]]
    a_elim = [k for k, v in a_site_res.items() if v["eliminated"]]

    # Also test GC-matched (64-73% GC, >=15 kb) control contigs from SRR32546282
    zst = fetch_logan_zst("SRR32546282")
    p = subprocess.Popen(["/opt/homebrew/bin/zstd", "-dc", zst], stdout=subprocess.PIPE, text=True)
    gc_ctrls_325 = []
    hdr, seq = None, []
    def chk_325(h, s):
        if len(s) >= 15000 and not h.startswith("SRR32546282_51426 "):
            gc = (s.count("G") + s.count("C")) / len(s)
            if 0.64 <= gc <= 0.73:
                gc_ctrls_325.append((len(s), gc, h.split()[0], s))
    for line in p.stdout:
        if line.startswith(">"):
            if hdr: chk_325(hdr, "".join(seq).upper())
            hdr = line.strip()[1:]
            seq = []
        else:
            seq.append(line.strip())
    if hdr: chk_325(hdr, "".join(seq).upper())
    p.wait()
    gc_ctrls_325.sort(reverse=True)
    # Save top 25 GC-matched SRR32546282 contigs for Illumina read-start controls too!
    with open(os.path.join(DATA_DIR, "srr32546282_gc_matched_controls.fa"), "w") as f:
        for ln, gc, cid, s in gc_ctrls_325[:25]:
            f.write(f">{cid} len={ln} gc={gc:.4f}\n{s}\n")

    ctrl_gc_test, ctrl_gc_elim = 0, 0
    ctrl_a_test, ctrl_a_elim = 0, 0
    for ln, gc, cid, s in gc_ctrls_325[:20]:
        for nm, sq in gc_only_pal:
            r = markov_site_eval(s, sq)
            if r["testable"]:
                ctrl_gc_test += 1
                if r["eliminated"]: ctrl_gc_elim += 1
        for nm, sq in a_pal:
            r = markov_site_eval(s, sq)
            if r["testable"]:
                ctrl_a_test += 1
                if r["eliminated"]: ctrl_a_elim += 1

    # Recompute Conjecture #28's exact Fisher test on 12/77 vs 0/233
    _, conj_fisher_p = stats.fisher_exact([[12, 77 - 12], [0, 233]])
    # Also compute conservative genome-level Fisher test (if all 12 hits occurred across e.g. 5–9 of 9 clade genomes vs 0/30 control phages)
    _, gen_level_p_min = stats.fisher_exact([[5, 4], [0, 30]])
    _, gen_level_p_all = stats.fisher_exact([[9, 0], [0, 30]])

    print(f"\nRestriction-Site Maximal-Order Markov Audit (46,542 bp closed landfill virus):")
    print(f"  G/C-only sites eliminated: {len(gc_elim)}/{len(gc_testable)} -> {gc_elim}")
    for k, v in gc_site_res.items():
        print(f"    {k:18s}: obs={v['obs']:3d}, exp={v['exp']:6.1f}, O/E={str(v['oe']):6s}, p={v['p']:.2e} {'[ELIM]' if v['eliminated'] else ''}")
    print(f"  A-containing sites eliminated: {len(a_elim)}/{len(a_testable)} -> {a_elim}")
    print(f"  PstI (CTGCAG): {a_site_res['PstI(CTGCAG)']}")
    print(f"  GC-matched SRR32546282 controls (n={min(20,len(gc_ctrls_325))}): G/C-only elim={ctrl_gc_elim}/{ctrl_gc_test}, A-cont elim={ctrl_a_elim}/{ctrl_a_test}")
    print(f"  Conjecture #28 Fisher exact (12/77 vs 0/233): p = {conj_fisher_p:.3e} (claimed 3e-8)")

    out = {
        "provenance": prov,
        "pura_active_site": {
            "ident_to_ecoli_pct": {"landfill_virus": round(pid_v, 2), "methanoculleus": round(pid_mc, 2), "s2l_purz": round(pid_z, 2)},
            "methanoculleus_ref": mc_hdr[:80],
            "residues": pura_table,
        },
        "gene_cluster_checks": {
            "dpda_local_hits": dpda_hits[:5],
            "quec_local_hits": quec_hits[:5],
            "mtase_motif_orfs": mtase_hits,
            "g50_pf01555_motifs": {"dppy": g50_dppy, "sam": g50_fxgxg},
        },
        "sister_clade_recovered": [{k: v for k, v in sc.items() if k != "seq"} for sc in sister_contigs],
        "restriction_sites": {
            "gc_only": gc_site_res,
            "gc_only_summary": {"eliminated": len(gc_elim), "testable": len(gc_testable), "sites": gc_elim},
            "a_containing": a_site_res,
            "a_containing_summary": {"eliminated": len(a_elim), "testable": len(a_testable), "sites": a_elim},
            "srr32546282_gc_controls": {"n_contigs": min(20, len(gc_ctrls_325)), "gc_only_elim": ctrl_gc_elim, "gc_only_testable": ctrl_gc_test, "a_elim": ctrl_a_elim, "a_testable": ctrl_a_test},
            "conjecture_fisher_p": conj_fisher_p,
            "genome_level_sensitivity_p": {"if_5_of_9_genomes": gen_level_p_min, "if_9_of_9_genomes": gen_level_p_all},
        },
    }
    with open(os.path.join(DATA_DIR, "stage_a.json"), "w") as f:
        json.dump(out, f, indent=2)
    return out


# =============================================================================
# SHARED NANOPORE ALIGNMENT & MODIFICATION ANALYZER
# =============================================================================
def make_ont_aligner():
    a = PairwiseAligner()
    a.mode = "local"
    a.match_score = 2.0
    a.mismatch_score = -3.0
    a.open_gap_score = -4.0
    a.extend_gap_score = -2.0
    return a


def build_aless_index(ref_seq: str, k: int = 11):
    idx_p = {}
    for m in re.finditer(r"[CGT]{" + str(k) + r",}", ref_seq):
        s, e = m.start(), m.end()
        for i in range(s, e - k + 1):
            idx_p.setdefault(ref_seq[i:i+k], []).append(i)
    rc = revcomp(ref_seq)
    idx_m = {}
    for m in re.finditer(r"[CGT]{" + str(k) + r",}", rc):
        s, e = m.start(), m.end()
        for i in range(s, e - k + 1):
            idx_m.setdefault(rc[i:i+k], []).append(i)
    return idx_p, idx_m, rc


def align_and_score_read(read_seq, ref_plus, ref_minus, idx_p, idx_m, aligner, k=11, min_chain=6, max_span=3500, track_sites=False, ref_len_true=None):
    """
    Aligns a Nanopore read in PHYSICAL SEQUENCED STRAND orientation:
      - If strand == '+', read aligns to ref_plus (ref A = physical pore A).
      - If strand == '-', read aligns to ref_minus = revcomp(ref_plus) (so ref_minus A = physical pore A = ref_plus T!).
    Returns detailed per-base, trinucleotide, G-near-A, 2-kb window, and optional per-site metrics.
    """
    islands = [(m.start(), m.group(0)) for m in re.finditer(r"[CGT]{" + str(k) + r",}", read_seq)]
    if not islands:
        return None
    best = None
    for strand, idx in (("+", idx_p), ("-", idx_m)):
        bins = Counter()
        pts = {}
        for istart, iseq in islands:
            for j in range(0, len(iseq) - k + 1):
                km = iseq[j:j+k]
                hits = idx.get(km)
                if hits and len(hits) <= 8:
                    qpos = istart + j
                    for rpos in hits:
                        b = (rpos - qpos) // 160
                        bins[b] += 1
                        pts.setdefault(b, []).append((qpos, rpos))
        if not bins:
            continue
        top_b, _ = bins.most_common(1)[0]
        c_pts = pts.get(top_b, []) + pts.get(top_b - 1, []) + pts.get(top_b + 1, [])
        if len(c_pts) >= min_chain:
            if best is None or len(c_pts) > best[0]:
                qs = [p[0] for p in c_pts]
                rs = [p[1] for p in c_pts]
                best = (len(c_pts), strand, min(qs), max(qs) + k, min(rs), max(rs) + k)
    if best is None:
        return None

    n_chain, strand, q_lo, q_hi, r_lo, r_hi = best
    ref = ref_plus if strand == "+" else ref_minus
    L_true = ref_len_true if ref_len_true else len(ref_plus)
    span = min(q_hi - q_lo, max_span)
    q_s = max(0, q_lo - 60)
    q_e = min(len(read_seq), q_lo + span + 60)
    r_s = max(0, r_lo - 150)
    r_e = min(len(ref), r_lo + span + 220)
    q_sub = read_seq[q_s:q_e]
    r_sub = ref[r_s:r_e]
    if len(q_sub) < 250 or len(r_sub) < 250:
        return None

    aln = aligner.align(r_sub, q_sub)[0]
    blocks_r, blocks_q = aln.aligned
    if len(blocks_r) == 0:
        return None
    r_aln_len = blocks_r[-1][1] - blocks_r[0][0]
    if r_aln_len < 250:
        return None

    base_stats = {b: Counter() for b in "ACGT"}
    nan_stats = defaultdict(Counter)   # 16 NAN trinucleotides around pore-strand A
    g_ctx = defaultdict(Counter)       # G adjacent to A vs isolated from A
    motif_stats = defaultdict(Counter) # MTase motifs (GATC, GANTC, RAATTY, GA, AG, etc.)
    win_stats = defaultdict(lambda: {"A_err": 0, "A_tot": 0, "T_err": 0, "T_tot": 0})
    site_obs = [] if track_sites else None

    tot_match, tot_ref = 0, 0
    for bi in range(len(blocks_r)):
        rs0, rs1 = blocks_r[bi]
        qs0, qs1 = blocks_q[bi]
        for off in range(rs1 - rs0):
            rp = rs0 + off
            rb = r_sub[rp]
            qb = q_sub[qs0 + off]
            if rb not in "ACGT" or qb not in "ACGT":
                continue
            tot_ref += 1
            is_err = (rb != qb)
            if not is_err:
                base_stats[rb]["match"] += 1
                tot_match += 1
            else:
                base_stats[rb]["sub_" + qb] += 1

            # Genomic coordinate (on + strand, 0-based mod L_true)
            g_pos_strand = r_s + rp
            g_coord = (g_pos_strand % L_true) if strand == "+" else ((len(ref_minus) - 1 - g_pos_strand) % L_true)
            w_idx = g_coord // 2000

            if rb == "A":
                win_stats[w_idx]["A_tot"] += 1
                if is_err: win_stats[w_idx]["A_err"] += 1
                if 2 <= rp < len(r_sub) - 3:
                    tri = r_sub[rp - 1:rp + 2]
                    if all(c in "ACGT" for c in tri):
                        nan_stats[tri]["tot"] += 1
                        if is_err:
                            nan_stats[tri]["err"] += 1
                            nan_stats[tri]["sub_" + qb] += 1
                    # Check MTase motifs around A
                    ctx4 = r_sub[rp - 1:rp + 3] # GATC has A at index 1
                    ctx5 = r_sub[rp - 1:rp + 4] # GANTC has A at index 1
                    ctx6 = r_sub[rp - 1:rp + 5] # RAATTY (A at idx 1 or 2)
                    in_gatc = (ctx4 == "GATC")
                    in_gantc = (len(ctx5) == 5 and ctx5[0] == "G" and ctx5[3:] == "TC")
                    in_raatty = (
                        (rp >= 1 and rp + 5 <= len(r_sub) and r_sub[rp-1] in "AG" and r_sub[rp:rp+4] == "AATT" and r_sub[rp+4] in "CT") or
                        (rp >= 2 and rp + 4 <= len(r_sub) and r_sub[rp-2] in "AG" and r_sub[rp-1:rp+3] == "AATT" and r_sub[rp+3] in "CT")
                    )
                    for m_name, flag in [("GATC", in_gatc), ("GANTC", in_gantc), ("RAATTY", in_raatty), ("ANY_CANON_MT", in_gatc or in_gantc or in_raatty), ("NON_CANON_MT", not (in_gatc or in_gantc or in_raatty))]:
                        if flag:
                            motif_stats[m_name]["tot"] += 1
                            if is_err: motif_stats[m_name]["err"] += 1
                if track_sites:
                    site_obs.append((strand, g_coord, 1 if is_err else 0))
            elif rb == "T":
                win_stats[w_idx]["T_tot"] += 1
                if is_err: win_stats[w_idx]["T_err"] += 1
            elif rb == "G" and 2 <= rp < len(r_sub) - 2:
                prev_b, next_b = r_sub[rp - 1], r_sub[rp + 1]
                flank2 = r_sub[rp - 2:rp] + r_sub[rp + 1:rp + 3]
                if prev_b == "A" or next_b == "A":
                    lbl = "G_adj_A"
                elif "A" in flank2:
                    lbl = "G_dist2_A"
                else:
                    lbl = "G_no_A_within_2bp"
                g_ctx[lbl]["tot"] += 1
                if is_err: g_ctx[lbl]["err"] += 1

        # Deletions & insertions between aligned blocks
        if bi + 1 < len(blocks_r):
            dr = blocks_r[bi + 1][0] - rs1
            dq = blocks_q[bi + 1][0] - qs1
            if dr > 0:
                for rp in range(rs1, blocks_r[bi + 1][0]):
                    rb = r_sub[rp]
                    if rb not in "ACGT":
                        continue
                    tot_ref += 1
                    base_stats[rb]["del"] += 1
                    g_pos_strand = r_s + rp
                    g_coord = (g_pos_strand % L_true) if strand == "+" else ((len(ref_minus) - 1 - g_pos_strand) % L_true)
                    w_idx = g_coord // 2000
                    if rb == "A":
                        win_stats[w_idx]["A_tot"] += 1
                        win_stats[w_idx]["A_err"] += 1
                        if 2 <= rp < len(r_sub) - 3:
                            tri = r_sub[rp - 1:rp + 2]
                            if all(c in "ACGT" for c in tri):
                                nan_stats[tri]["tot"] += 1
                                nan_stats[tri]["err"] += 1
                                nan_stats[tri]["del"] += 1
                        if track_sites:
                            site_obs.append((strand, g_coord, 1))
                    elif rb == "T":
                        win_stats[w_idx]["T_tot"] += 1
                        win_stats[w_idx]["T_err"] += 1
                    elif rb == "G" and 2 <= rp < len(r_sub) - 2:
                        prev_b, next_b = r_sub[rp - 1], r_sub[rp + 1]
                        flank2 = r_sub[rp - 2:rp] + r_sub[rp + 1:rp + 3]
                        lbl = "G_adj_A" if (prev_b == "A" or next_b == "A") else ("G_dist2_A" if "A" in flank2 else "G_no_A_within_2bp")
                        g_ctx[lbl]["tot"] += 1
                        g_ctx[lbl]["err"] += 1
            if dq > 0:
                rb = r_sub[rs1 - 1]
                if rb in "ACGT":
                    base_stats[rb]["ins"] += 1

    ident = tot_match / tot_ref if tot_ref else 0.0
    if ident < 0.55:
        return None
    return {
        "strand": strand,
        "ident": ident,
        "aln_ref_bp": tot_ref,
        "base_stats": base_stats,
        "nan_stats": nan_stats,
        "g_ctx": g_ctx,
        "motif_stats": motif_stats,
        "win_stats": win_stats,
        "site_obs": site_obs,
    }


def summarize_base_stats(agg_base):
    out = {}
    for b in "ATCG":
        c = agg_base[b]
        denom = c["match"] + c["del"] + sum(c["sub_" + x] for x in "ACGT" if x != b)
        err = (denom - c["match"]) / denom * 100 if denom else 0.0
        sub_pct = sum(c["sub_" + x] for x in "ACGT" if x != b) / denom * 100 if denom else 0.0
        del_pct = c["del"] / denom * 100 if denom else 0.0
        per1k = {x: round(c["sub_" + x] / denom * 1000, 1) if denom else 0.0 for x in "ACGT" if x != b}
        out[b] = {
            "denom": int(denom),
            "err_pct": round(err, 2),
            "sub_pct": round(sub_pct, 2),
            "del_pct": round(del_pct, 2),
            "sub_per_1k": per1k,
        }
    a_e, t_e, c_e, g_e = out["A"]["err_pct"], out["T"]["err_pct"], out["C"]["err_pct"], out["G"]["err_pct"]
    out["ratios"] = {
        "A_over_T": round(a_e / t_e, 3) if t_e > 0 else None,
        "A_over_C": round(a_e / c_e, 3) if c_e > 0 else None,
        "A_over_G": round(a_e / g_e, 3) if g_e > 0 else None,
        "A_minus_T_pp": round(a_e - t_e, 2),
    }
    return out


def classify_read_conj28(base_stats):
    """Apply Conjecture #28's exact exploratory read-level classification rule."""
    ca, ct = base_stats["A"], base_stats["T"]
    da = ca["match"] + ca["del"] + ca["sub_C"] + ca["sub_G"] + ca["sub_T"]
    dt = ct["match"] + ct["del"] + ct["sub_A"] + ct["sub_C"] + ct["sub_G"]
    if da < 30 or dt < 30:
        return "too_short", 0.0, 0.0
    ea = (da - ca["match"]) / da * 100
    et = (dt - ct["match"]) / dt * 100
    excess = ea - et
    # Net A->C per 1,000 A (subtracting T->G reverse-complement baseline? Wait: report both raw A->C and net A->C minus T->G!)
    ac_1k = ca["sub_C"] / da * 1000
    tg_1k = ct["sub_G"] / dt * 1000
    net_ac = ac_1k - tg_1k
    if excess <= 10.0:
        cls = "unmodified"
    elif excess >= 16.0 and net_ac >= 30.0:
        cls = "modified"
    else:
        cls = "unclear"
    return cls, round(excess, 2), round(net_ac, 1)


# =============================================================================
# STAGE B: Live Nanopore Standards (EcoGII 6mA Lambda, Untreated Lambda, Mu)
# =============================================================================
def run_stage_b():
    print("\n================ STAGE B: Live Nanopore Modified-Adenine Standards (dat3 + Phage Mu) ================")
    ena = load_ena_meta()
    lam_seq = fetch_ncbi_fasta("NC_001416.1", "lambda_NC_001416.fa")
    mu_seq = fetch_ncbi_fasta("NC_000929.1", "mu_NC_000929.fa")
    aligner = make_ont_aligner()

    def eval_std(acc, ref_seq, label, max_reads=150):
        idx_p, idx_m, ref_m = build_aless_index(ref_seq, k=11)
        r = fetch_url_stream(ena[acc]["fastq_ftp"].split(";")[0])
        decomp = zlib.decompressobj(16 + zlib.MAX_WBITS)
        buf = ""
        agg_b = {b: Counter() for b in "ACGT"}
        agg_nan = defaultdict(Counter)
        agg_g = defaultdict(Counter)
        cls_cnt = Counter()
        n_aln, n_seen = 0, 0
        for chunk in r.iter_content(128 * 1024):
            buf += decomp.decompress(chunk).decode("ascii", errors="ignore")
            lines = buf.split("\n")
            buf = lines[-1]
            n_full = (len(lines) - 1) // 4
            for j in range(n_full):
                s = lines[4 * j + 1].upper()
                n_seen += 1
                if len(s) < 600:
                    continue
                res = align_and_score_read(s, ref_seq, ref_m, idx_p, idx_m, aligner, k=11, min_chain=6, max_span=2200)
                if res:
                    for b in "ACGT": agg_b[b].update(res["base_stats"][b])
                    for k2, v2 in res["nan_stats"].items(): agg_nan[k2].update(v2)
                    for k2, v2 in res["g_ctx"].items(): agg_g[k2].update(v2)
                    cls, _, _ = classify_read_conj28(res["base_stats"])
                    cls_cnt[cls] += 1
                    n_aln += 1
                    if n_aln >= max_reads:
                        break
            rem = n_full * 4
            if rem < len(lines) - 1:
                buf = "\n".join(lines[rem:])
            if n_aln >= max_reads or n_seen >= 2500:
                break
        r.close()
        bs = summarize_base_stats(agg_b)
        g_sum = {k: {"tot": int(v["tot"]), "err_pct": round(v["err"] / v["tot"] * 100, 2) if v["tot"] else 0} for k, v in agg_g.items()}
        nan_sum = {k: {"tot": int(v["tot"]), "err_pct": round(v["err"] / v["tot"] * 100, 2) if v["tot"] else 0} for k, v in sorted(agg_nan.items())}
        print(f"  {label} ({acc}): n={n_aln} | A={bs['A']['err_pct']}% T={bs['T']['err_pct']}% C={bs['C']['err_pct']}% G={bs['G']['err_pct']}% | A/T={bs['ratios']['A_over_T']}x | A->C={bs['A']['sub_per_1k']['C']}/1k A->G={bs['A']['sub_per_1k']['G']}/1k | rule={dict(cls_cnt)}")
        return {"acc": acc, "label": label, "n_aligned": n_aln, "bases": bs, "g_context": g_sum, "nan_contexts": nan_sum, "conj28_rule": dict(cls_cnt)}

    out = {
        "lambda_ecogii_6ma": eval_std("SRR23448856", lam_seq, "EcoGII ~90% 6mA Lambda", 150),
        "lambda_untreated": eval_std("SRR23448857", lam_seq, "Untreated Control Lambda", 150),
        "phage_mu_mom": eval_std("SRR20999485", mu_seq, "Phage Mu (Mom-modified A)", 150),
    }
    with open(os.path.join(DATA_DIR, "stage_b_standards.json"), "w") as f:
        json.dump(out, f, indent=2)
    return out


# =============================================================================
# STAGE C: Live Dutch Landfill Nanopore Scan (dat1) + Unselected Controls (Ctrl 2)
# =============================================================================
def run_stage_c(max_mb_per_run=None):
    print("\n================ STAGE C: Live Dutch Landfill Nanopore (PRJNA1147207) + Same-Sample Unselected Controls ================")
    ena = load_ena_meta()
    vseq = load_closed_virus()
    L_v = len(vseq)
    v_plus = vseq + vseq[:4000] # circular wrap
    idx_vp, idx_vm, v_minus = build_aless_index(v_plus, k=11)

    # Load 24 UNSELECTED high-GC (63-74%) co-assembled Dutch landfill control contigs
    ctrl_path = os.path.join(DATA_DIR, "landfill_unselected_highgc_controls.fa")
    ctrls = []
    with open(ctrl_path) as f:
        hdr, seq = None, []
        for line in f:
            if line.startswith(">"):
                if hdr: ctrls.append((hdr.split()[0], "".join(seq).upper()))
                hdr = line.strip()[1:]
                seq = []
            else:
                seq.append(line.strip())
        if hdr: ctrls.append((hdr.split()[0], "".join(seq).upper()))

    # Build combined A-less 11-mer index for all 24 unselected controls
    ctrl_idx = {} # kmer -> list of (ci, strand, pos)
    ctrl_rcs = [revcomp(s) for _, s in ctrls]
    for ci, (cid, cseq) in enumerate(ctrls):
        for m in re.finditer(r"[CGT]{11,}", cseq):
            for i in range(m.start(), m.end() - 10):
                ctrl_idx.setdefault(cseq[i:i+11], []).append((ci, "+", i))
        rc = ctrl_rcs[ci]
        for m in re.finditer(r"[CGT]{11,}", rc):
            for i in range(m.start(), m.end() - 10):
                ctrl_idx.setdefault(rc[i:i+11], []).append((ci, "-", i))
    print(f"Indexed 46,542 bp landfill virus (A-less 11-mers: +={len(idx_vp)}, -={len(idx_vm)}) AND {len(ctrls)} unselected high-GC Dutch landfill controls ({len(ctrl_idx)} A-less 11-mers)")

    # Cache raw matched reads so re-analysis is instantaneous!
    virus_fq = os.path.join(DATA_DIR, "landfill_virus_matched_ont.jsonl")
    ctrl_fq = os.path.join(DATA_DIR, "landfill_ctrl_matched_ont.jsonl")

    runs_to_scan = ["SRR30208879", "SRR30208878", "SRR30208880", "SRR30208881", "SRR30208877", "SRR30208876"]

    if not os.path.exists(virus_fq) or os.path.getsize(virus_fq) < 100:
        def scan_one_run(acc):
            ftp = ena[acc]["fastq_ftp"].split(";")[0]
            total_bytes = int(ena[acc]["fastq_bytes"].split(";")[0])
            t0 = time.time()
            r = fetch_url_stream(ftp, timeout=90)
            decomp = zlib.decompressobj(16 + zlib.MAX_WBITS)
            buf = ""
            n_reads = 0
            bytes_in = 0
            v_matches = []
            c_matches = []
            cap_bytes = int(max_mb_per_run * 1e6) if max_mb_per_run else None
            # Fast A-less 11-mer collinear prefilter
            try:
              for chunk in r.iter_content(256 * 1024):
                bytes_in += len(chunk)
                buf += decomp.decompress(chunk).decode("ascii", errors="ignore")
                lines = buf.split("\n")
                buf = lines[-1]
                n_full = (len(lines) - 1) // 4
                for j in range(n_full):
                    hdr = lines[4 * j]
                    seq = lines[4 * j + 1].upper()
                    qual = lines[4 * j + 3]
                    n_reads += 1
                    if len(seq) < 400:
                        continue
                    islands = [(m.start(), m.group(0)) for m in re.finditer(r"[CGT]{11,}", seq)]
                    if not islands:
                        continue
                    # 1. Check virus (+ and -)
                    v_hit = False
                    for st, idx in (("+", idx_vp), ("-", idx_vm)):
                        bins = Counter()
                        for ist, isq in islands:
                            for jj in range(0, len(isq) - 10):
                                hits = idx.get(isq[jj:jj+11])
                                if hits and len(hits) <= 6:
                                    qp = ist + jj
                                    for rp in hits:
                                        bins[(rp - qp) // 180] += 1
                        if bins:
                            tb, tc = bins.most_common(1)[0]
                            tot_c = tc + bins[tb - 1] + bins[tb + 1]
                            if tot_c >= 7:
                                v_hit = True
                                mean_q = sum(ord(ch) - 33 for ch in qual) / len(qual) if qual else 0.0
                                v_matches.append({"run": acc, "id": hdr.split()[0], "len": len(seq), "mean_q": round(mean_q, 2), "chain": tot_c, "seq": seq})
                                break
                    # 2. Check unselected high-GC controls (cap at 100 per run for speed)
                    if not v_hit and len(c_matches) < 100:
                        cbins = Counter()
                        for ist, isq in islands:
                            for jj in range(0, len(isq) - 10, 2):
                                hits = ctrl_idx.get(isq[jj:jj+11])
                                if hits and len(hits) <= 4:
                                    qp = ist + jj
                                    for ci, st, rp in hits:
                                        cbins[(ci, st, (rp - qp) // 180)] += 1
                        if cbins:
                            (ci, st, tb), tc = cbins.most_common(1)[0]
                            tot_c = tc + cbins[(ci, st, tb - 1)] + cbins[(ci, st, tb + 1)]
                            if tot_c >= 6:
                                mean_q = sum(ord(ch) - 33 for ch in qual) / len(qual) if qual else 0.0
                                c_matches.append({"run": acc, "id": hdr.split()[0], "ctrl_idx": ci, "ctrl_id": ctrls[ci][0], "len": len(seq), "mean_q": round(mean_q, 2), "chain": tot_c, "seq": seq})
                rem = n_full * 4
                if rem < len(lines) - 1:
                    buf = "\n".join(lines[rem:])
                if cap_bytes and bytes_in >= cap_bytes:
                    break
            except Exception as exc:
                print(f"  [Partial {acc}] stopped early after {bytes_in/1e6:.1f} MB ({exc})", flush=True)
            r.close()
            dt = time.time() - t0
            print(f"  [Done {acc}] {n_reads:,} reads ({bytes_in/1e6:.1f}/{total_bytes/1e6:.1f} MB) in {dt:.0f}s -> virus_cand={len(v_matches)}, ctrl_cand={len(c_matches)}", flush=True)
            return acc, n_reads, bytes_in, v_matches, c_matches

        all_v, all_c = [], []
        scan_summary = {}
        with ThreadPoolExecutor(max_workers=3) as ex:
            futs = [ex.submit(scan_one_run, acc) for acc in runs_to_scan]
            for fut in as_completed(futs):
                acc, nr, bi, vm, cm = fut.result()
                scan_summary[acc] = {"reads_scanned": nr, "bytes_streamed": bi, "virus_candidates": len(vm), "ctrl_candidates": len(cm)}
                all_v.extend(vm)
                all_c.extend(cm)
        with open(virus_fq, "w") as f:
            for m in all_v:
                f.write(json.dumps(m) + "\n")
        with open(ctrl_fq, "w") as f:
            for m in all_c:
                f.write(json.dumps(m) + "\n")
        with open(os.path.join(DATA_DIR, "landfill_scan_summary.json"), "w") as f:
            json.dump(scan_summary, f, indent=2)
    else:
        print(f"  Using cached matched Nanopore reads from {virus_fq} and {ctrl_fq}...")
        with open(os.path.join(DATA_DIR, "landfill_scan_summary.json")) as f:
            scan_summary = json.load(f)

    # Exact alignment & comprehensive red-team scoring on all matched landfill virus & control reads
    aligner = make_ont_aligner()
    with open(virus_fq) as f:
        v_cands = [json.loads(l) for l in f if l.strip()]
    with open(ctrl_fq) as f:
        c_cands = [json.loads(l) for l in f if l.strip()]

    # Stratified cap: up to 50 reads per run (300 reads across all 6 landfill runs) for fast, balanced DP alignment
    by_run_cap = defaultdict(list)
    for m in v_cands:
        if len(by_run_cap[m["run"]]) < 50:
            by_run_cap[m["run"]].append(m)
    v_cands = [m for run_list in by_run_cap.values() for m in run_list]

    print(f"Aligning {len(v_cands)} stratified landfill virus candidates (up to 50/run) and {len(c_cands)} unselected control candidates...")
    v_agg_b = {b: Counter() for b in "ACGT"}
    v_by_strand = {"+": {b: Counter() for b in "ACGT"}, "-": {b: Counter() for b in "ACGT"}}
    v_by_run = defaultdict(lambda: {b: Counter() for b in "ACGT"})
    v_by_q = {"low_Q_lt10": {b: Counter() for b in "ACGT"}, "high_Q_ge10": {b: Counter() for b in "ACGT"}}
    v_nan = defaultdict(Counter)
    v_gctx = defaultdict(Counter)
    v_motifs = defaultdict(Counter)
    v_wins = defaultdict(lambda: {"A_err": 0, "A_tot": 0, "T_err": 0, "T_tot": 0})
    v_sites = defaultdict(lambda: [0, 0]) # (strand, g_coord) -> [err, tot]
    v_cls = Counter()
    v_read_excess = []
    v_aligned_reads = 0
    v_run_counts = Counter()

    for m in v_cands:
        res = align_and_score_read(m["seq"], v_plus, v_minus, idx_vp, idx_vm, aligner, k=11, min_chain=6, max_span=2500, track_sites=True, ref_len_true=L_v)
        if not res:
            continue
        v_aligned_reads += 1
        v_run_counts[m["run"]] += 1
        st = res["strand"]
        qbin = "low_Q_lt10" if m["mean_q"] < 10.0 else "high_Q_ge10"
        for b in "ACGT":
            v_agg_b[b].update(res["base_stats"][b])
            v_by_strand[st][b].update(res["base_stats"][b])
            v_by_run[m["run"]][b].update(res["base_stats"][b])
            v_by_q[qbin][b].update(res["base_stats"][b])
        for k2, val in res["nan_stats"].items(): v_nan[k2].update(val)
        for k2, val in res["g_ctx"].items(): v_gctx[k2].update(val)
        for k2, val in res["motif_stats"].items(): v_motifs[k2].update(val)
        for w, wd in res["win_stats"].items():
            for kk in ("A_err", "A_tot", "T_err", "T_tot"):
                v_wins[w][kk] += wd[kk]
        for s_st, s_pos, s_err in res["site_obs"]:
            v_sites[(s_st, s_pos)][0] += s_err
            v_sites[(s_st, s_pos)][1] += 1
        cls, exc, net_ac = classify_read_conj28(res["base_stats"])
        v_cls[cls] += 1
        v_read_excess.append({"run": m["run"], "strand": st, "len": m["len"], "mean_q": m["mean_q"], "ident": round(res["ident"], 4), "excess_pp": exc, "net_ac_1k": net_ac, "cls": cls})

    # Align unselected high-GC Dutch landfill controls
    c_agg_b = {b: Counter() for b in "ACGT"}
    c_by_q = {"low_Q_lt10": {b: Counter() for b in "ACGT"}, "high_Q_ge10": {b: Counter() for b in "ACGT"}}
    c_gctx = defaultdict(Counter)
    c_cls = Counter()
    c_read_excess = []
    c_aligned_reads = 0
    ctrl_indices_built = {}
    for m in c_cands:
        ci = m["ctrl_idx"]
        if ci not in ctrl_indices_built:
            ctrl_indices_built[ci] = build_aless_index(ctrls[ci][1], k=11)
        ip, im, rcm = ctrl_indices_built[ci]
        res = align_and_score_read(m["seq"], ctrls[ci][1], rcm, ip, im, aligner, k=11, min_chain=6, max_span=3000)
        if not res:
            continue
        c_aligned_reads += 1
        qbin = "low_Q_lt10" if m["mean_q"] < 10.0 else "high_Q_ge10"
        for b in "ACGT":
            c_agg_b[b].update(res["base_stats"][b])
            c_by_q[qbin][b].update(res["base_stats"][b])
        for k2, val in res["g_ctx"].items(): c_gctx[k2].update(val)
        cls, exc, net_ac = classify_read_conj28(res["base_stats"])
        c_cls[cls] += 1
        c_read_excess.append({"run": m["run"], "ctrl": m["ctrl_id"], "mean_q": m["mean_q"], "ident": round(res["ident"], 4), "excess_pp": exc, "net_ac_1k": net_ac, "cls": cls})

    # Per-site A error distribution (Control 1: bulk replacement vs localized motif!)
    site_dist = {}
    for min_cov in (3, 5, 8):
        cov_sites = [(e / t) for (e, t) in v_sites.values() if t >= min_cov]
        if cov_sites:
            arr = np.array(cov_sites)
            site_dist[f"cov_ge_{min_cov}"] = {
                "n_sites": len(cov_sites),
                "mean_err_pct": round(float(arr.mean() * 100), 2),
                "median_err_pct": round(float(np.median(arr) * 100), 2),
                "frac_err_gt_0": round(float((arr > 0).mean() * 100), 2),
                "frac_err_ge_20pct": round(float((arr >= 0.20).mean() * 100), 2),
                "frac_err_ge_30pct": round(float((arr >= 0.30).mean() * 100), 2),
                "frac_err_ge_50pct": round(float((arr >= 0.50).mean() * 100), 2),
                "frac_err_lt_10pct": round(float((arr < 0.10).mean() * 100), 2),
            }

    # Window summary (all 24 windows: 0..23)
    win_summary = {}
    n_wins_a_gt_t = 0
    n_wins_cov = 0
    for w in range(24):
        wd = v_wins[w]
        if wd["A_tot"] >= 20 and wd["T_tot"] >= 20:
            n_wins_cov += 1
            ae = wd["A_err"] / wd["A_tot"] * 100
            te = wd["T_err"] / wd["T_tot"] * 100
            if ae > te + 5.0:
                n_wins_a_gt_t += 1
            win_summary[f"W{w+1:02d}_{w*2}kb"] = {"A_tot": wd["A_tot"], "A_err_pct": round(ae, 1), "T_tot": wd["T_tot"], "T_err_pct": round(te, 1), "diff_pp": round(ae - te, 1)}

    # Isolated A (all 9 [CGT]A[CGT] contexts) + all 16 NAN contexts
    nan_summary = {}
    iso_a_contexts = {}
    for tri, cnt in sorted(v_nan.items()):
        t = cnt["tot"]
        e = cnt["err"]
        entry = {
            "tot": int(t),
            "err_pct": round(e / t * 100, 2) if t else 0.0,
            "sub_C_1k": round(cnt["sub_C"] / t * 1000, 1) if t else 0.0,
            "sub_G_1k": round(cnt["sub_G"] / t * 1000, 1) if t else 0.0,
            "del_pct": round(cnt["del"] / t * 100, 2) if t else 0.0,
        }
        nan_summary[tri] = entry
        if tri[0] != "A" and tri[2] != "A":
            iso_a_contexts[tri] = entry

    # Statistical tests (virus vs unselected same-sample high-GC controls)
    v_bs = summarize_base_stats(v_agg_b)
    c_bs = summarize_base_stats(c_agg_b)
    v_exc_vals = [x["excess_pp"] for x in v_read_excess]
    c_exc_vals = [x["excess_pp"] for x in c_read_excess]
    mwu_p = float(stats.mannwhitneyu(v_exc_vals, c_exc_vals, alternative="greater").pvalue) if (v_exc_vals and c_exc_vals) else None
    # Exact Fisher on base-level A error vs T error in virus
    va_e = v_agg_b["A"]["del"] + v_agg_b["A"]["sub_C"] + v_agg_b["A"]["sub_G"] + v_agg_b["A"]["sub_T"]
    vt_e = v_agg_b["T"]["del"] + v_agg_b["T"]["sub_A"] + v_agg_b["T"]["sub_C"] + v_agg_b["T"]["sub_G"]
    _, p_v_a_vs_t = stats.fisher_exact([[va_e, v_agg_b["A"]["match"]], [vt_e, v_agg_b["T"]["match"]]])

    print(f"\n=== DUTCH LANDFILL VIRUS (n={v_aligned_reads} aligned native reads across {dict(v_run_counts)}) ===")
    print(f"  VIRUS  : A={v_bs['A']['err_pct']}% T={v_bs['T']['err_pct']}% C={v_bs['C']['err_pct']}% G={v_bs['G']['err_pct']}% | A/T={v_bs['ratios']['A_over_T']}x A/C={v_bs['ratios']['A_over_C']}x A/G={v_bs['ratios']['A_over_G']}x | A->C={v_bs['A']['sub_per_1k']['C']}/1k A->G={v_bs['A']['sub_per_1k']['G']}/1k | rule={dict(v_cls)}")
    print(f"  CTRL   : (n={c_aligned_reads} unselected high-GC same-sample reads) A={c_bs['A']['err_pct']}% T={c_bs['T']['err_pct']}% C={c_bs['C']['err_pct']}% G={c_bs['G']['err_pct']}% | A/T={c_bs['ratios']['A_over_T']}x | rule={dict(c_cls)}")
    print(f"  Strand symmetry: +strand A={summarize_base_stats(v_by_strand['+'])['A']['err_pct']}% vs T={summarize_base_stats(v_by_strand['+'])['T']['err_pct']}% | -strand pore-A(ref-T)={summarize_base_stats(v_by_strand['-'])['A']['err_pct']}% vs pore-T(ref-A)={summarize_base_stats(v_by_strand['-'])['T']['err_pct']}%")
    print(f"  24 windows: {n_wins_a_gt_t}/{n_wins_cov} covered windows show A > T + 5pp")
    print(f"  G context (virus): { {k: round(v['err']/v['tot']*100,2) for k,v in v_gctx.items() if v['tot']} }")
    print(f"  MTase motif check: { {k: (v['tot'], round(v['err']/v['tot']*100,2)) for k,v in v_motifs.items() if v['tot']} }")
    print(f"  Per-site A distribution: {site_dist}")
    print(f"  Mann-Whitney U (read A-T excess, virus vs unselected same-sample ctrl): p = {mwu_p}")

    out = {
        "scan_summary": scan_summary,
        "virus_n_aligned": v_aligned_reads,
        "virus_by_run_counts": dict(v_run_counts),
        "virus_overall": v_bs,
        "virus_by_strand": {st: summarize_base_stats(d) for st, d in v_by_strand.items()},
        "virus_by_quality": {qb: summarize_base_stats(d) for qb, d in v_by_q.items()},
        "virus_by_run": {rn: summarize_base_stats(d) for rn, d in v_by_run.items()},
        "virus_conj28_rule": dict(v_cls),
        "virus_read_excess_median_pp": round(float(np.median(v_exc_vals)), 2) if v_exc_vals else None,
        "virus_g_context": {k: {"tot": int(v["tot"]), "err_pct": round(v["err"] / v["tot"] * 100, 2) if v["tot"] else 0} for k, v in v_gctx.items()},
        "virus_mtase_motifs": {k: {"tot": int(v["tot"]), "err_pct": round(v["err"] / v["tot"] * 100, 2) if v["tot"] else 0} for k, v in v_motifs.items()},
        "virus_16_nan_contexts": nan_summary,
        "virus_9_isolated_a_contexts": iso_a_contexts,
        "virus_24_windows": {"n_covered": n_wins_cov, "n_elevated_gt_5pp": n_wins_a_gt_t, "windows": win_summary},
        "virus_per_site_a_distribution": site_dist,
        "unselected_same_sample_controls": {
            "n_contigs": len(ctrls),
            "n_aligned_reads": c_aligned_reads,
            "overall": c_bs,
            "by_quality": {qb: summarize_base_stats(d) for qb, d in c_by_q.items()},
            "g_context": {k: {"tot": int(v["tot"]), "err_pct": round(v["err"] / v["tot"] * 100, 2) if v["tot"] else 0} for k, v in c_gctx.items()},
            "conj28_rule": dict(c_cls),
            "read_excess_median_pp": round(float(np.median(c_exc_vals)), 2) if c_exc_vals else None,
        },
        "stats": {
            "virus_A_vs_T_fisher_p": p_v_a_vs_t,
            "virus_vs_unselected_ctrl_mwu_p": mwu_p,
        },
    }
    with open(os.path.join(DATA_DIR, "stage_c_landfill_ont.json"), "w") as f:
        json.dump(out, f, indent=2)
    return out


# =============================================================================
# STAGE D: Independent Biogas/Wastewater Replication (dat7, dat2) + Host Control
# =============================================================================
def run_stage_d(max_mb=120):
    print("\n================ STAGE D: Independent Biogas/Wastewater Replication & Likely Host (Methanoculleus) ================")
    ena = load_ena_meta()
    vseq = load_closed_virus()
    v_plus = vseq + vseq[:4000]
    idx_vp, idx_vm, v_minus = build_aless_index(v_plus, k=11)

    # Fetch Methanoculleus marisnigri JR1 complete genome (NC_009051.1, 2.48 Mb, GC ~62%) as host reference
    # For fast indexing, take first 250 kb of NC_009051.1
    mc_full = fetch_ncbi_fasta("NC_009051.1", "methanoculleus_NC_009051.fa")
    mc_ref = mc_full[:250000]
    idx_mp, idx_mm, mc_minus = build_aless_index(mc_ref, k=12)
    aligner = make_ont_aligner()

    def scan_indep(acc, ref_p, ref_m, ip, im, k, label, cap_mb=120, max_hits=60):
        ftp = ena[acc]["fastq_ftp"].split(";")[0]
        r = fetch_url_stream(ftp, timeout=90)
        decomp = zlib.decompressobj(16 + zlib.MAX_WBITS)
        buf = ""
        n_reads, bytes_in, n_aln = 0, 0, 0
        agg_b = {b: Counter() for b in "ACGT"}
        cls_cnt = Counter()
        exc_vals = []
        pat = re.compile(r"[CGT]{" + str(k) + r",}")
        for chunk in r.iter_content(256 * 1024):
            bytes_in += len(chunk)
            buf += decomp.decompress(chunk).decode("ascii", errors="ignore")
            lines = buf.split("\n")
            buf = lines[-1]
            n_full = (len(lines) - 1) // 4
            for j in range(n_full):
                s = lines[4 * j + 1].upper()
                n_reads += 1
                if len(s) < 500:
                    continue
                islands = [(m.start(), m.group(0)) for m in pat.finditer(s)]
                if not islands:
                    continue
                hit = False
                for st, idx in (("+", ip), ("-", im)):
                    bins = Counter()
                    for ist, isq in islands:
                        for jj in range(0, len(isq) - k + 1, 2):
                            hs = idx.get(isq[jj:jj+k])
                            if hs and len(hs) <= 6:
                                qp = ist + jj
                                for rp in hs:
                                    bins[(rp - qp) // 180] += 1
                    if bins:
                        tb, tc = bins.most_common(1)[0]
                        if tc + bins[tb - 1] + bins[tb + 1] >= 6:
                            hit = True
                            break
                if hit:
                    res = align_and_score_read(s, ref_p, ref_m, ip, im, aligner, k=k, min_chain=6, max_span=2500)
                    if res:
                        for b in "ACGT": agg_b[b].update(res["base_stats"][b])
                        cls, exc, _ = classify_read_conj28(res["base_stats"])
                        cls_cnt[cls] += 1
                        exc_vals.append(exc)
                        n_aln += 1
                        if n_aln >= max_hits:
                            break
            rem = n_full * 4
            if rem < len(lines) - 1:
                buf = "\n".join(lines[rem:])
            if n_aln >= max_hits or bytes_in >= cap_mb * 1e6:
                break
        r.close()
        bs = summarize_base_stats(agg_b)
        print(f"  {label} ({acc}): scanned {n_reads:,} reads ({bytes_in/1e6:.1f} MB) -> aligned={n_aln} | A={bs['A']['err_pct']}% T={bs['T']['err_pct']}% | A/T={bs['ratios']['A_over_T']}x | rule={dict(cls_cnt)}")
        return {"acc": acc, "label": label, "reads_scanned": n_reads, "mb_streamed": round(bytes_in / 1e6, 1), "n_aligned": n_aln, "bases": bs, "conj28_rule": dict(cls_cnt), "median_excess_pp": round(float(np.median(exc_vals)), 2) if exc_vals else None}

    out = {}
    with ThreadPoolExecutor(max_workers=3) as ex:
        f1 = ex.submit(scan_indep, "ERR3561495", v_plus, v_minus, idx_vp, idx_vm, 11, "Biogas/WW Virus (PRJEB34573)", max_mb, 80)
        f2 = ex.submit(scan_indep, "SRR28714048", v_plus, v_minus, idx_vp, idx_vm, 11, "Digester Virus (PRJNA1101514)", max_mb, 80)
        f3 = ex.submit(scan_indep, "SRR28714048", mc_ref, mc_minus, idx_mp, idx_mm, 12, "Digester Host Methanoculleus", max_mb, 100)
        out["biogas_prjb34573_virus"] = f1.result()
        out["digester_srr28714048_virus"] = f2.result()
        out["digester_srr28714048_host_methanoculleus"] = f3.result()

    with open(os.path.join(DATA_DIR, "stage_d_indep_host.json"), "w") as f:
        json.dump(out, f, indent=2)
    return out


# =============================================================================
# STAGE E: Live Illumina Read-Start & Tn5 Fragmentation Bias + PCR-Copy Control
# =============================================================================
def run_stage_e():
    print("\n================ STAGE E: Live Illumina Read-Start Bias & PCR-Copy Control (dat5, dat6) ================")
    ena = load_ena_meta()
    vseq = load_closed_virus()
    L_v = len(vseq)
    v_circ = vseq + vseq[:300]
    v_rc = revcomp(v_circ)

    # Load 25 GC-matched (64-73% GC) unmodified control contigs from SRR32546282
    ctrl_fa = os.path.join(DATA_DIR, "srr32546282_gc_matched_controls.fa")
    ctrls = []
    with open(ctrl_fa) as f:
        hdr, seq = None, []
        for line in f:
            if line.startswith(">"):
                if hdr: ctrls.append((hdr.split()[0], "".join(seq).upper()))
                hdr = line.strip()[1:]
                seq = []
            else:
                seq.append(line.strip())
        if hdr: ctrls.append((hdr.split()[0], "".join(seq).upper()))

    # Build exact 19-mer index for virus and GC-matched controls (offset 10 inside read to be agnostic to read-start base!)
    K = 19
    v_idx = {}
    for pos in range(L_v):
        km = v_circ[pos:pos+K]
        if "N" not in km:
            v_idx[km] = ("+", pos)
        km_r = v_rc[pos:pos+K]
        if "N" not in km_r:
            v_idx[km_r] = ("-", pos)

    c_idx = {}
    c_rcs = [revcomp(s) for _, s in ctrls]
    for ci, (_, cseq) in enumerate(ctrls):
        rc = c_rcs[ci]
        for pos in range(0, len(cseq) - K + 1):
            km = cseq[pos:pos+K]
            if "N" not in km and km not in v_idx:
                c_idx[km] = (ci, "+", pos)
            km_r = rc[pos:pos+K]
            if "N" not in km_r and km_r not in v_idx:
                c_idx[km_r] = (ci, "-", pos)

    def scan_illumina(acc, label, max_mb=45, mate_idx=0):
        ftps = ena[acc]["fastq_ftp"].split(";")
        ftp = ftps[mate_idx] if mate_idx < len(ftps) else ftps[0]
        r = fetch_url_stream(ftp, timeout=60)
        decomp = zlib.decompressobj(16 + zlib.MAX_WBITS)
        buf = ""
        n_reads, bytes_in = 0, 0
        # Distinct read starts (strand, pos) for virus & controls, PLUS whole-library GC-matched reads (>=64% GC)
        v_starts = set()
        c_starts = set()
        v_pos_prof = [Counter() for _ in range(21)] # positions -5 .. +15 relative to read start (index 5 = pos 0 = first base of read!)
        c_pos_prof = [Counter() for _ in range(21)]
        v_first_by_strand = {"+": Counter(), "-": Counter()}
        lib_gc_first = Counter()
        lib_all_first = Counter()
        v_bins200 = Counter() # 200-bp bin start counts (for PCR-copy hotspot detection)

        for chunk in r.iter_content(256 * 1024):
            bytes_in += len(chunk)
            buf += decomp.decompress(chunk).decode("ascii", errors="ignore")
            lines = buf.split("\n")
            buf = lines[-1]
            n_full = (len(lines) - 1) // 4
            for j in range(n_full):
                s = lines[4 * j + 1].upper()
                n_reads += 1
                if len(s) < 60:
                    continue
                b0 = s[0]
                if b0 in "ACGT":
                    lib_all_first[b0] += 1
                    gc_r = (s.count("G") + s.count("C")) / len(s)
                    if 0.65 <= gc_r <= 0.73:
                        lib_gc_first[b0] += 1
                # Seed at offset 15 (completely independent of positions 0..14!)
                seed = s[15:15+K]
                hit_v = v_idx.get(seed)
                if hit_v:
                    st, rpos = hit_v
                    start_p = rpos - 15
                    ref = v_circ if st == "+" else v_rc
                    if 5 <= start_p < L_v and start_p + 50 < len(ref):
                        # verify low mismatch on positions 5..45
                        mm = sum(1 for k in range(5, 45) if s[k] != ref[start_p + k])
                        if mm <= 3:
                            key = (st, start_p % L_v)
                            if key not in v_starts:
                                v_starts.add(key)
                                v_first_by_strand[st][ref[start_p]] += 1
                                g_coord = (start_p % L_v) if st == "+" else ((L_v - 1 - (start_p % L_v)) % L_v)
                                v_bins200[g_coord // 200] += 1
                                for off in range(-5, 16):
                                    b = ref[start_p + off]
                                    if b in "ACGT":
                                        v_pos_prof[off + 5][b] += 1
                    continue
                # Check GC-matched unmodified SRR32546282 contigs
                hit_c = c_idx.get(seed)
                if hit_c:
                    ci, st, rpos = hit_c
                    start_p = rpos - 15
                    ref = ctrls[ci][1] if st == "+" else c_rcs[ci]
                    if 5 <= start_p and start_p + 50 < len(ref):
                        mm = sum(1 for k in range(5, 45) if s[k] != ref[start_p + k])
                        if mm <= 3:
                            key = (ci, st, start_p)
                            if key not in c_starts:
                                c_starts.add(key)
                                for off in range(-5, 16):
                                    b = ref[start_p + off]
                                    if b in "ACGT":
                                        c_pos_prof[off + 5][b] += 1
            rem = n_full * 4
            if rem < len(lines) - 1:
                buf = "\n".join(lines[rem:])
            if bytes_in >= max_mb * 1e6:
                break
        r.close()

        # Compute first-base (pos 0) & positional log2(virus A/T / background A/T)
        n_v = len(v_starts)
        n_c = len(c_starts)
        # Background: use co-assembled GC-matched contigs if >=500 starts, else library GC-matched reads (65-73% GC)
        v_f0 = v_pos_prof[5]
        v_tot0 = sum(v_f0.values())
        lg_tot = sum(lib_gc_first.values())
        c_f0 = c_pos_prof[5]
        c_tot0 = sum(c_f0.values())

        def frac(cnt, b):
            t = sum(cnt.values())
            return cnt[b] / t if t else 0.0

        v_a0, v_t0 = frac(v_f0, "A"), frac(v_f0, "T")
        lg_a0, lg_t0 = frac(lib_gc_first, "A"), frac(lib_gc_first, "T")
        c_a0, c_t0 = frac(c_f0, "A"), frac(c_f0, "T")

        log2_a_vs_libgc = round(math.log2(v_a0 / lg_a0), 3) if (v_a0 > 0 and lg_a0 > 0) else None
        log2_a_vs_ctrl = round(math.log2(v_a0 / c_a0), 3) if (v_a0 > 0 and c_a0 > 0) else None
        # Exact Fisher test on virus pos-0 A vs non-A against library GC-matched reads
        p_a0 = float(stats.fisher_exact([[v_f0["A"], v_tot0 - v_f0["A"]], [lib_gc_first["A"], lg_tot - lib_gc_first["A"]]]).pvalue) if (v_tot0 > 0 and lg_tot > 0) else None

        # Positional A/T log2 ratio normalized to genome composition (or control contigs) across -5..+15
        # Notice: on the virus reference, genome-wide A/(A+T) = 0.553 on + strand and 0.447 on - strand,
        # so pooling + and - starts symmetrically gives baseline A/T ~ 1.000!
        pos_profile = {}
        for off in range(-5, 16):
            vc = v_pos_prof[off + 5]
            cc = c_pos_prof[off + 5]
            va, vt = vc["A"], vc["T"]
            ca, ct = cc["A"], cc["T"]
            r_v = (va / vt) if vt > 0 else None
            r_c = (ca / ct) if ct > 0 else None
            log2_at_v = round(math.log2(r_v), 3) if (r_v and r_v > 0) else None
            log2_at_norm = round(math.log2(r_v / r_c), 3) if (r_v and r_c and r_v > 0 and r_c > 0) else None
            pos_profile[f"pos_{off:+d}"] = {
                "v_A": va, "v_T": vt, "v_A_frac": round(frac(vc, "A"), 4),
                "log2_v_A_over_T": log2_at_v,
                "log2_A_over_T_norm_ctrl": log2_at_norm,
            }

        p_str = f"{p_a0:.2e}" if p_a0 is not None else "NA"
        print(f"  {label:30s} ({acc}): reads={n_reads:,} | v_starts={n_v:5d} (A0={v_a0*100:5.2f}%, T0={v_t0*100:5.2f}%) | libGC A0={lg_a0*100:5.2f}% | ctrl_starts={n_c:5d} (A0={c_a0*100:5.2f}%) | log2(A0/libGC)={log2_a_vs_libgc} (p={p_str}) | pos+2 log2(A/T)={pos_profile['pos_+2']['log2_v_A_over_T']}")
        return {
            "acc": acc,
            "label": label,
            "reads_scanned": n_reads,
            "mb_streamed": round(bytes_in / 1e6, 1),
            "virus_distinct_starts": n_v,
            "ctrl_distinct_starts": n_c,
            "virus_pos0_fracs": {b: round(frac(v_f0, b), 4) for b in "ATCG"},
            "lib_gc_matched_pos0_fracs": {b: round(frac(lib_gc_first, b), 4) for b in "ATCG"},
            "ctrl_contigs_pos0_fracs": {b: round(frac(c_f0, b), 4) for b in "ATCG"},
            "log2_virus_A0_vs_libGC": log2_a_vs_libgc,
            "log2_virus_A0_vs_ctrlContigs": log2_a_vs_ctrl,
            "fisher_p_A0_vs_libGC": p_a0,
            "virus_first_by_strand": {st: dict(cnt) for st, cnt in v_first_by_strand.items()},
            "pos_profile_m5_to_p15": pos_profile,
        }

    # Run 6 key Illumina libraries in parallel!
    targets = [
        ("SRR32546282", "MiSeq Digester (Closed Genome)", 80),
        ("SRR26136573", "Shotgun Bioreactor (dat6)", 80),
        ("SRR11615158", "Shotgun Metagenome (dat6)", 80),
        ("SRR29792792", "Leachate Biofilm (dat5)", 60),
        ("SRR15129121", "Tiling-PCR Wastewater #1 (dat6)", 105),
        ("SRR16688521", "Tiling-PCR Wastewater #2 (dat6)", 80),
    ]
    out = {}
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = {ex.submit(scan_illumina, acc, lbl, mb): acc for acc, lbl, mb in targets}
        for fut in as_completed(futs):
            acc = futs[fut]
            out[acc] = fut.result()

    with open(os.path.join(DATA_DIR, "stage_e_illumina.json"), "w") as f:
        json.dump(out, f, indent=2)
    return out


def merge_all_results():
    merged = {}
    for key, fn in [
        ("stage_a", "stage_a.json"),
        ("stage_b_standards", "stage_b_standards.json"),
        ("stage_c_landfill_ont", "stage_c_landfill_ont.json"),
        ("stage_d_indep_host", "stage_d_indep_host.json"),
        ("stage_e_illumina", "stage_e_illumina.json"),
    ]:
        p = os.path.join(DATA_DIR, fn)
        if os.path.exists(p):
            with open(p) as f:
                merged[key] = json.load(f)
    out_path = os.path.join(DATA_DIR, "c28_results.json")
    with open(out_path, "w") as f:
        json.dump(merged, f, indent=2)
    print(f"\nSaved combined structured results to {out_path}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", default="all", choices=["all", "A", "B", "C", "D", "E", "merge"])
    ap.add_argument("--max-mb-landfill", type=float, default=None, help="Optional MB cap per landfill ONT run")
    ap.add_argument("--max-mb-indep", type=float, default=120.0, help="MB cap for independent ONT runs")
    args = ap.parse_args()

    if args.stage in ("all", "A"):
        run_stage_a()
    if args.stage in ("all", "B"):
        run_stage_b()
    if args.stage in ("all", "C"):
        run_stage_c(max_mb_per_run=args.max_mb_landfill)
    if args.stage in ("all", "D"):
        run_stage_d(max_mb=args.max_mb_indep)
    if args.stage in ("all", "E"):
        run_stage_e()
    merge_all_results()


if __name__ == "__main__":
    main()

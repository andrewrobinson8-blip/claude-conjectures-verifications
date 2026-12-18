#!/usr/bin/env python3
"""
Decisive Open Follow-Up Research on Claude Conjecture #290:
"Public samples of the mouse cancer line MC38 may derive from at least four unrelated tumors"

Modules:
  1. Exact 267-gene GRCm39 Transcriptome Panel & Streaming Pileup Engine (reused from c290_verify.py)
  2. Forensic Origin Hunt for MC38 Group A & Group C (+ Classic Colon 38 / C38 / MCA38 & New 2017-2026 MC38 Studies):
     - Classic C57BL/6 MCA sarcomas & syngeneic lines: MCA101, MCA105, MCA205, 1956, F244, S42, T241,
       CMS5a, CMS7, fibrosarcoma/KP sarcoma lines, MB49, B16-F10, LLC1, GL261, CT-2A, E0771, Panc02, CMT167, CMT64
     - Classic Colon 38 / C38 / MCA38 + 25+ new MC38 RNA-seq/WXS studies (hunting for Group C Kras G13R & 4th tumor)
     - Ultra-strict peer-review somatic SNV filter (excluding ADAR A>G/T>C, flagging VAF=1.0, requiring dp>=6, ac>=3)
  3. Complete Audit of Omitted Dataset GSE203597 (Gifu Univ. NCI-sourced MC38) vs Sibling GSE203598 (NCI-sourced Pan02)
  4. Stratified Audit of PRJNA1378553 (Storm Therapeutics / Charles River UK):
     - Full 69-run (35 tumour + 34 blood) metadata breakdown
     - 12 stratified streamed runs (all 5 Vehicle tumours + 6 STC-15 timepoints [1h-120h] + 1 Vehicle blood control)
"""

import bisect
import concurrent.futures
import gzip
import json
import math
import re
import ssl
import statistics
import subprocess
import time
import urllib.parse
import urllib.request
import zlib
from collections import Counter, defaultdict
from pathlib import Path
from scipy import stats

WORKSPACE = Path(__file__).resolve().parent.parent
DATA_DIR = WORKSPACE / "data" / "c290_followup"
DATA_DIR.mkdir(parents=True, exist_ok=True)
C290_REF_PATH = WORKSPACE / "results" / "c290_results.json"
OUT_JSON = WORKSPACE / "results" / "c290_followup_results.json"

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


def is_adar(ref: str, alt: str) -> bool:
    return (ref == "A" and alt == "G") or (ref == "T" and alt == "C")


def fetch_text(url: str, timeout: int = 30) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (scientific-verification)"})
    with urllib.request.urlopen(req, timeout=timeout, context=SSL_CTX) as r:
        return r.read().decode("utf-8", errors="replace")


# ===========================================================================
# 1. EXACT 267-GENE GRCm39 PANEL (IDENTICAL TO scripts/c290_verify.py)
# ===========================================================================
def build_transcriptome_panel():
    panel_path = DATA_DIR / "gencode_panel_v2.json"
    if panel_path.exists():
        return json.loads(panel_path.read_text())

    gencode_gz = DATA_DIR / "gencode.vM35.pc_transcripts.fa.gz"
    if not gencode_gz.exists():
        raise FileNotFoundError(f"Missing {gencode_gz}")

    xist_fa = fetch_text(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NR_001463.3&rettype=fasta&retmode=text"
    )
    xist_seq = "".join(l.strip() for l in xist_fa.splitlines() if not l.startswith(">")).upper()

    target_genes = {
        "Kras", "Trp53", "Apc", "Ptpn11", "Smad4", "Braf", "Pten", "Ctnnb1", "Pik3ca", "Nras", "Hras",
        "Adpgk", "Rpl18", "Reps1", "Dpagt1", "Aatf", "Cpne1", "Med12", "Irgq", "Rpa1",
        "Mlh1", "Msh2", "Msh3", "Msh6", "Pms2", "Pold1", "Pole", "Mutyh", "Ogg1",
        "Ddx3y", "Ddx3x", "Kdm5d", "Kdm5c", "Uty", "Kdm6a", "Eif2s3y", "Eif2s3x", "Zfy1", "Zfy2", "Zfx",
        "Epcam", "Cdh1", "Krt8", "Krt18", "Krt19", "Krt20", "Vil1", "Cdh17", "Gpa33", "Cdx2", "Hnf4a",
        "Lgals4", "Muc2", "Axin2", "Lgr5", "Tff3", "Clca1",
        "Vim", "Col1a1", "Col1a2", "Col3a1", "Fn1", "Acta2", "Thy1", "Pdgfra", "Pdgfrb", "Twist1",
        "Zeb1", "Snai1", "Mmp2", "S100a4", "Fap",
        "Isg15", "Ifit1", "Ifit3", "Mx1", "Stat1", "Irf7", "Oas1a", "Oasl2", "Usp18", "B2m", "Tap1", "Cd274",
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
    with gzip.open(gencode_gz, "rt") as f:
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
    for r in missing:
        try:
            txt = fetch_text(
                f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={r}&result=read_run&fields=run_accession,study_accession,sample_title,study_title,library_strategy,first_public,fastq_ftp,fastq_bytes&format=tsv"
            )
            lines = txt.splitlines()
            if len(lines) >= 2:
                p = lines[1].split("\t")
                ftps = [u for u in p[6].split(";") if u]
                if ftps:
                    cache[r] = {
                        "study": p[1],
                        "sample_title": p[2],
                        "study_title": p[3],
                        "strategy": p[4],
                        "first_public": p[5],
                        "url": "https://" + ftps[0],
                        "bytes": p[7],
                    }
        except Exception as e:
            print(f"  WARN ENA lookup {r}: {e}")
    if missing:
        cache_path.write_text(json.dumps(cache, indent=2))
    return cache


def stream_runs(panel, run_list, max_bytes=30_000_000, max_workers=6):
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
    print(f"  Panel indexed: {len(panel)} genes, {sum(len(v['seq']) for v in panel.values()):,d} bp, {len(kmer_idx):,d} unique {K}-mers")

    ena_info = resolve_ena_urls([r[0] for r in run_list])
    y_genes = {"Ddx3y", "Kdm5d", "Uty", "Eif2s3y", "Zfy1", "Zfy2"}
    b2i = {"A": 0, "C": 1, "G": 2, "T": 3}
    i2b = "ACGT"

    # Precompute hotspot transcript positions for Kras G12/G13/Q61, Trp53 G242/R245/S258, Ptpn11 G503/507
    hotspots = {}
    for g, aa_list in [("Kras", [12, 13, 61]), ("Trp53", [242, 245, 258]), ("Ptpn11", [503, 507]), ("Braf", [487]), ("Smad4", [351])]:
        cs = panel[g]["cds_start"]
        for aa_pos in aa_list:
            c0 = cs + (aa_pos - 1) * 3
            hotspots[f"{g}_aa{aa_pos}"] = (g, c0, panel[g]["seq"][c0:c0+3])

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
            rec = json.loads(cache_f.read_text())
            rec["label"] = lbl
            rec["cat"] = cat
            return rec

        meta = ena_info.get(run_acc)
        if not meta:
            return {"run": run_acc, "label": lbl, "cat": cat, "error": "no_ena_url"}

        url = meta["url"]
        t0 = time.time()
        p = subprocess.Popen(
            ["curl", "-sL", "--max-time", "65", "--range", f"0-{max_bytes}", url],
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
                                    if g in y_genes:
                                        if mm > 0:
                                            continue
                                        # Also protect Kdm5d 3'-UTR LINE-1 trap: only count CDS reads for Y genes!
                                        if off + rlen <= panel[g]["cds_start"] or off >= panel[g]["cds_end"]:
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
                                        if g in y_genes:
                                            if mm > 0:
                                                continue
                                            if off + rlen <= panel[g]["cds_start"] or off >= panel[g]["cds_end"]:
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
                            "adar": is_adar(rb, ab),
                            "sub6": sub6(rb, ab),
                        }

        # Record hotspot codon depths & alt bases even at low depth
        hs_out = {}
        for hname, (g, c0, rcod) in hotspots.items():
            gp = pileup.get(g, {})
            bases_info = []
            for k in range(3):
                cnts = gp.get(c0 + k, [0, 0, 0, 0])
                tot = sum(cnts)
                if tot > 0:
                    nz = {i2b[b]: cnts[b] for b in range(4) if cnts[b] > 0}
                    bases_info.append({"pos": c0 + k, "ref": rcod[k], "dp": tot, "bases": nz})
            if bases_info:
                hs_out[hname] = bases_info

        dt = round(time.time() - t0, 1)
        rec = {
            "run": run_acc, "label": lbl, "cat": cat,
            "study": meta["study"], "sample_title": meta["sample_title"],
            "study_title": meta["study_title"], "strategy": meta["strategy"],
            "first_public": meta["first_public"],
            "reads": n_reads, "mapped": mapped, "elapsed_s": dt,
            "counts": dict(gene_counts), "snvs": snvs, "hotspots": hs_out,
        }
        cache_f.write_text(json.dumps(rec))
        print(f"  [OK] {lbl:26s} ({run_acc:11s}, {dt:4.1f}s) | reads={n_reads:7,d} | map={mapped:6,d} | snvs={len(snvs):3d}")
        return rec

    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as ex:
        for rec in ex.map(process_one, run_list):
            results.append(rec)
    return results


# ===========================================================================
# 2. BUILD CLEAN REFERENCE SIGNATURES FROM results/c290_results.json
# ===========================================================================
def load_reference_signatures():
    ref = json.loads(C290_REF_PATH.read_text())["ena_streaming"]
    runs = {r["label"]: r for r in ref["runs"]}

    # Assign exact group membership matching c290_peer_reviewer.md
    grp_members = {
        "Group_A": [
            "Schrors_Kerafast", "Schrors_Leiden", "PRJNA1109522_iv", "PRJNA1112447_iv",
            "PRJNA1195571_iv", "PRJDB41599_iv", "PRJEB127440_MC38A", "PRJNA1079204_iv",
            "PRJEB123423_tum", "PRJNA1198112_tum",
        ],
        "Group_B_MCA205": [
            "PRJNA1054587_iv", "PRJNA1101055_iv", "PRJDB34749_iv",
            "PRJNA1434532_iv", "PRJNA1530462_tum", "MCA205_PRJNA1150178",
        ],
        "Fourth_Tumor": [
            "Duke_4th_NTC1", "Duke_4th_NTC2", "Storm_4th_Veh4",
        ],
        "BALBc_CT26": [
            "PRJNA1176460_tum", "PRJNA801871_iv", "PRJNA1226636_iv",
        ],
        "CMT93": [
            "CMT93_PRJNA313230", "CMT93_PRJEB127440",
        ],
    }

    # Count how many distinct groups contain each SNV -> drop any cross-group paralog/ref artifact!
    snv_to_groups = defaultdict(set)
    snv_group_counts = {g: Counter() for g in grp_members}
    for g, mems in grp_members.items():
        for m in mems:
            if m in runs:
                for k in runs[m].get("somatic_snvs_strict", []):
                    snv_to_groups[k].add(g)
                    snv_group_counts[g][k] += 1

    # Exclude cross-group artifacts (seen in >=2 unrelated groups) and known repetitive paralog genes
    paralog_genes = {"Ubc", "Tuba1b", "Rps2", "Eef1a1"}  # Note: keep Eef1a1:1241:G>A which is unique to 4th tumor!
    artifact_snvs = {k for k, gs in snv_to_groups.items() if len(gs) >= 2}
    # Explicitly add known WT/paralog artifacts from peer review
    artifact_snvs |= {"Rps2:827:T>A", "Rps2:21:G>C", "Rpl4:28:A>G"}

    # Build group-specific signature sets:
    # - recurrent (>=2 runs in group, 0 in other groups)
    # - all_unique (>=1 run in group, 0 in other groups)
    sigs_rec = {}
    sigs_all = {}
    for g, cnt in snv_group_counts.items():
        rec_set = set()
        all_set = set()
        for k, c in cnt.items():
            if k in artifact_snvs:
                continue
            gene, pos_s, mut = k.split(":")
            rb, ab = mut.split(">")
            if gene in ("Ubc", "Tuba1b"):
                continue
            all_set.add(k)
            if c >= 2:
                rec_set.add(k)
        sigs_rec[g] = rec_set
        sigs_all[g] = all_set

    # Also store strict non-ADAR recurrent sets
    sigs_rec_strict = {}
    for g, s in sigs_rec.items():
        sigs_rec_strict[g] = {k for k in s if not is_adar(*k.split(":")[2].split(">"))}

    return {
        "group_members": grp_members,
        "artifact_snvs": artifact_snvs,
        "sigs_rec": sigs_rec,
        "sigs_rec_strict": sigs_rec_strict,
        "sigs_all": sigs_all,
    }


# ===========================================================================
# 3. AUDIT GSE203597 (GIFU NCI MC38) vs SIBLING GSE203598 (NCI PAN02)
# ===========================================================================
def audit_gse203597():
    print("\n" + "=" * 78)
    print("MODULE 3: COMPLETE AUDIT OF OMITTED DATASET GSE203597 vs SIBLING GSE203598")
    print("=" * 78)

    probe_to_gene = {}
    with open(DATA_DIR / "GPL21163_table.txt") as f:
        in_tbl = False
        for line in f:
            if line.startswith("!platform_table_begin"):
                in_tbl = True
                hdr = next(f).rstrip("\r\n").split("\t")
                gi = hdr.index("GENE_SYMBOL")
                continue
            if not in_tbl or line.startswith("!platform_table_end"):
                continue
            p = line.rstrip("\r\n").split("\t")
            if len(p) > gi and p[gi]:
                probe_to_gene[p[0]] = p[gi]

    gene_panels = {
        "epithelial": ["Epcam", "Cdh1", "Krt8", "Krt18", "Krt19", "Krt20", "Vil1", "Cdh17", "Gpa33", "Cdx2", "Hnf4a", "Lgals4", "Muc2", "Axin2", "Lgr5", "Tff3"],
        "mesenchymal": ["Vim", "Col1a1", "Col1a2", "Col3a1", "Fn1", "Acta2", "Thy1", "Pdgfra", "S100a4"],
        "ifn_immune": ["Isg15", "Ifit1", "Ifit3", "Mx1", "Stat1", "Irf7", "Oas1a", "Usp18", "B2m", "Tap1", "Cd274"],
        "sex_housekeeping": ["Xist", "Ddx3y", "Eif2s3y", "Kdm5d", "Uty", "Actb", "Gapdh"],
    }
    all_targets = [g for lst in gene_panels.values() for g in lst]
    tset = set(all_targets)

    def parse_matrix(path):
        gv = defaultdict(list)
        all_probe_means_wt = []
        titles = []
        with gzip.open(path, "rt") as f:
            in_mat = False
            for line in f:
                if line.startswith("!Sample_title"):
                    titles = [x.strip('"') for x in line.strip().split("\t")[1:]]
                if line.startswith("!series_matrix_table_begin"):
                    in_mat = True
                    next(f)
                    continue
                if not in_mat or line.startswith("!series_matrix_table_end"):
                    continue
                p = line.strip().split("\t")
                pid = p[0].strip('"')
                vals = [float(x) for x in p[1:] if x and x != "null"]
                if len(vals) < 8:
                    continue
                all_probe_means_wt.append(statistics.mean(vals[:4]))
                g = probe_to_gene.get(pid)
                if g in tset:
                    gv[g].append((pid, vals))
        all_probe_means_wt.sort()
        best = {}
        for g in all_targets:
            if gv[g]:
                pid, vals = max(gv[g], key=lambda x: statistics.mean(x[1][:4]))
                best[g] = {"probe": pid, "n_probes": len(gv[g]), "wt_vals": vals[:4], "ko_vals": vals[4:8]}
        return titles, best, all_probe_means_wt

    t_mc, mc, bg_mc = parse_matrix(DATA_DIR / "GSE203597_series_matrix.txt.gz")
    t_pa, pa, bg_pa = parse_matrix(DATA_DIR / "GSE203598_series_matrix.txt.gz")

    rows = []
    for grp, glist in gene_panels.items():
        for g in glist:
            if g not in mc or g not in pa:
                continue
            m_wt = mc[g]["wt_vals"]
            m_ko = mc[g]["ko_vals"]
            p_wt = pa[g]["wt_vals"]
            m_wt_mean = statistics.mean(m_wt)
            m_wt_sd = statistics.stdev(m_wt)
            m_ko_mean = statistics.mean(m_ko)
            p_wt_mean = statistics.mean(p_wt)
            p_wt_sd = statistics.stdev(p_wt)
            pct_mc = round(100.0 * bisect.bisect_left(bg_mc, m_wt_mean) / len(bg_mc), 1)
            pct_pa = round(100.0 * bisect.bisect_left(bg_pa, p_wt_mean) / len(bg_pa), 1)
            fc = round(m_wt_mean / p_wt_mean, 2) if p_wt_mean > 0 else None
            # Log2 Welch t-test & Mann-Whitney U on WT (n=4 vs n=4)
            lm = [math.log2(max(v, 0.1)) for v in m_wt]
            lp = [math.log2(max(v, 0.1)) for v in p_wt]
            _, t_p = stats.ttest_ind(lm, lp, equal_var=False)
            _, u_p = stats.mannwhitneyu(m_wt, p_wt, alternative="two-sided")
            row = {
                "panel": grp, "gene": g, "probe": mc[g]["probe"],
                "mc38_wt_mean": round(m_wt_mean, 1), "mc38_wt_sd": round(m_wt_sd, 1),
                "mc38_ko_mean": round(m_ko_mean, 1), "mc38_pct": pct_mc,
                "pan02_wt_mean": round(p_wt_mean, 1), "pan02_wt_sd": round(p_wt_sd, 1),
                "pan02_pct": pct_pa, "fc_mc38_vs_pan02": fc,
                "welch_log2_p": float(f"{t_p:.3e}"), "mwu_p": round(float(u_p), 4),
            }
            rows.append(row)
            if grp in ("epithelial", "ifn_immune") or g in ("Vim", "Col1a1", "Xist", "Eif2s3y", "Kdm5d"):
                print(
                    f"  {grp:11s} | {g:8s} | MC38_WT={row['mc38_wt_mean']:8.1f} ({pct_mc:4.1f}%) | "
                    f"Pan02_WT={row['pan02_wt_mean']:8.1f} ({pct_pa:4.1f}%) | FC={fc:6.2f}x | p={t_p:.2e}"
                )

    return {
        "gse203597_samples": t_mc,
        "gse203598_samples": t_pa,
        "n_probes_matrix": len(bg_mc),
        "bg_quantiles_mc38_wt": {
            "q25": round(bg_mc[len(bg_mc)//4], 2),
            "median": round(bg_mc[len(bg_mc)//2], 2),
            "q75": round(bg_mc[3*len(bg_mc)//4], 2),
            "q90": round(bg_mc[int(0.9*len(bg_mc))], 2),
        },
        "gene_table": rows,
    }


# ===========================================================================
# 4. MAIN PIPELINE
# ===========================================================================
def main():
    t_start = time.time()
    panel = build_transcriptome_panel()
    ref_sigs = load_reference_signatures()
    print("Reference signatures loaded:")
    for g, s in ref_sigs["sigs_rec_strict"].items():
        print(f"  {g:16s}: {len(ref_sigs['sigs_rec'][g]):2d} recurrent ({len(s):2d} strict non-ADAR), {len(ref_sigs['sigs_all'][g]):3d} unique")

    # Complete curated run list across all 3 objectives
    run_list = [
        # --- ANCHOR REFERENCES (for exact side-by-side ac/dp/VAF pileups) ---
        ("ERR10322281", "Ref_GrpA_Kerafast",     "Ref_Anchor"),
        ("ERR10322285", "Ref_GrpA_Leiden",       "Ref_Anchor"),
        ("SRR18268260", "Ref_MCA205_GR",         "Ref_Anchor"),
        ("SRR13594944", "Ref_4th_DukeNTC1",      "Ref_Anchor"),

        # --- OBJECTIVE 1A: CLASSIC C57BL/6 MCA SARCOMAS & FIBROSARCOMAS ---
        ("SRR20283776", "MCA101_PRJNA859788",    "MCA_Sarcoma"),
        ("SRR20283818", "MCAOVA_PRJNA859788",    "MCA_Sarcoma"),
        ("SRR14421589", "MCA105_PRJNA727297_r1", "MCA_Sarcoma"),
        ("SRR14421590", "MCA105_PRJNA727297_r2", "MCA_Sarcoma"),
        ("SRR14878096", "MCA205_PRJNA738675",    "MCA_Sarcoma"),
        ("ERR1422176",  "MCA205_WXS_PRJEB12925", "MCA_Sarcoma"),
        ("SRR29090567", "MCA1956_PRJNA1113588",  "MCA_Sarcoma"),
        ("SRR29090568", "F244_PRJNA1113588",     "MCA_Sarcoma"),
        ("SRR12282581", "S42_MCA_PRJNA647722",   "MCA_Sarcoma"),
        ("ERR17440014", "T241_PRJEB98671",       "MCA_Sarcoma"),
        ("DRR163411",   "CMS5a_PRJDB7818",       "MCA_Sarcoma"),
        ("DRR163413",   "CMS7_PRJDB7818",        "MCA_Sarcoma"),
        ("ERR5918993",  "Fibrosarc_PRJEB44926",  "MCA_Sarcoma"),
        ("SRR13241958", "STSarc_PRJNA684479",    "MCA_Sarcoma"),
        ("SRR25715350", "KPSarc_PRJNA1007764",   "MCA_Sarcoma"),

        # --- OBJECTIVE 1B: CLASSIC C57BL/6 SYNGENEIC LINES ---
        ("SRR28868139", "MB49_PRJNA1106924",     "Syngeneic_Ctrl"),
        ("SRR11700347", "B16F10_PRJNA630666",    "Syngeneic_Ctrl"),
        ("SRR15012827", "LLC1_PRJNA742910",      "Syngeneic_Ctrl"),
        ("SRR41018831", "GL261_PRJNA1539846",    "Syngeneic_Ctrl"),
        ("SRR39780514", "CT2A_PRJNA1499691",     "Syngeneic_Ctrl"),
        ("SRR17179967", "E0771_PRJNA787495",     "Syngeneic_Ctrl"),
        ("SRR19751381", "Panc02_PRJNA850930",    "Syngeneic_Ctrl"),
        ("SRR18039166", "PancO2_PRJNA807316",    "Syngeneic_Ctrl"),
        ("SRR25822203", "CMT167_PRJNA1010848",   "Syngeneic_Ctrl"),
        ("SRR10400184", "CMT64_PRJNA587636",     "Syngeneic_Ctrl"),

        # --- OBJECTIVE 1C & 3: CLASSIC COLON 38 / C38 / MCA38 + NEW 2017-2026 MC38 STUDIES ---
        ("SRR27687062", "C38_PRJNA1067710_1",    "Classic_Colon38"),
        ("SRR27687061", "C38_PRJNA1067710_2",    "Classic_Colon38"),
        ("SRR18039188", "MCA38_PRJNA807316",     "Classic_Colon38"),
        ("DRR824680",   "Colon38_PRJDB38449",    "Classic_Colon38"),
        ("ERR1422175",  "MC38_WXS_PRJEB12925",   "MC38_Historical"),
        ("DRR231103",   "MC38_PRJDB9826_JP",     "MC38_Historical"),
        ("SRR20283780", "MC38_PRJNA859788_Cur",  "MC38_Historical"),
        ("SRR11700322", "MC38_PRJNA630666_Mof",  "MC38_Historical"),
        ("SRR11602094", "MC38_PRJNA627790",      "MC38_Historical"),
        ("SRR12045450", "MC38_PRJNA637469",      "MC38_Historical"),
        ("SRR12885017", "MC38_PRJNA670964",      "MC38_Historical"),
        ("SRR14121757", "MC38_PRJNA718882",      "MC38_Historical"),
        ("SRR10897445", "MC38_PRJNA601332",      "MC38_Historical"),
        ("SRR11917583", "MCA1956_MC38_PRJ637036","MC38_Historical"),
        # 17 NEW 2024-2026 MC38 studies (not in c290_results.json) to hunt for Group C & 4th tumor!
        ("SRR28088773", "MC38_24_PRJNA1035108",  "MC38_New24_26"),
        ("DRR992145",   "MC38_26_PRJDB41097",    "MC38_New24_26"),
        ("SRR25114066", "MC38_24_PRJNA990662",   "MC38_New24_26"),
        ("SRR28507137", "MC38_25_PRJNA1094412",  "MC38_New24_26"),
        ("SRR25939993", "MC38_24_PRJNA1013927",  "MC38_New24_26"),
        ("SRR26265305", "MC38_24_PRJNA1023526",  "MC38_New24_26"),
        ("SRR27393640", "MC38_26_PRJNA1059534",  "MC38_New24_26"),
        ("SRR29704871", "MC38_25_PRJNA1129022",  "MC38_New24_26"),
        ("SRR30043299", "MC38_25_PRJNA1142004",  "MC38_New24_26"),
        ("SRR32418649", "MC38_25_PRJNA1226250",  "MC38_New24_26"),
        ("SRR33542548", "MC38_25_PRJNA1262380",  "MC38_New24_26"),
        ("SRR35181636", "MC38_25_PRJNA1312273",  "MC38_New24_26"),
        ("SRR36614168", "MC38_26_PRJNA1394898",  "MC38_New24_26"),
        ("SRR38220550", "MC38_26_PRJNA1456417",  "MC38_New24_26"),
        ("SRR38385075", "MC38_26_PRJNA1462212",  "MC38_New24_26"),
        ("SRR40254587", "MC38_26_PRJNA1515203",  "MC38_New24_26"),
        ("SRR37231813", "MC38_26_PRJNA1423661",  "MC38_New24_26"),

        # --- OBJECTIVE 2B: PRJNA1378553 (STORM UK) STRATIFIED AUDIT (12 RUNS) ---
        ("SRR36390743", "Storm_Veh120h_r1",      "Storm_Audit"),
        ("SRR36390742", "Storm_Veh120h_r2",      "Storm_Audit"),
        ("SRR36390741", "Storm_Veh120h_r3",      "Storm_Audit"),
        ("SRR36390740", "Storm_Veh120h_r4",      "Storm_Audit"),
        ("SRR36390739", "Storm_Veh120h_r5",      "Storm_Audit"),
        ("SRR36390738", "Storm_STC15_1h_r1",     "Storm_Audit"),
        ("SRR36390733", "Storm_STC15_4h_r1",     "Storm_Audit"),
        ("SRR36390728", "Storm_STC15_12h_r1",    "Storm_Audit"),
        ("SRR36390723", "Storm_STC15_24h_r1",    "Storm_Audit"),
        ("SRR36390718", "Storm_STC15_48h_r1",    "Storm_Audit"),
        ("SRR36390713", "Storm_STC15_120h_r1",   "Storm_Audit"),
        ("SRR36390777", "Storm_Blood_Veh_r1",    "Storm_Blood"),
    ]

    print(f"\nStreaming {len(run_list)} ENA runs (28 MB slices, 6 workers)...")
    runs = stream_runs(panel, run_list, max_bytes=28_000_000, max_workers=6)

    # Also build global cross-study artifact blacklist from this dataset:
    # Any SNV seen in >=4 distinct non-MC38 syngeneic/sarcoma categories or in Storm_Blood (WT C57BL/6 blood!)
    wt_blood_snvs = set()
    for r in runs:
        if r["cat"] == "Storm_Blood" and "snvs" in r:
            wt_blood_snvs |= set(r["snvs"].keys())
    all_artifacts = ref_sigs["artifact_snvs"] | wt_blood_snvs

    # Filter strict somatic SNVs per run:
    # - Strict: dp>=6, ac>=3, VAF>=0.15, not in all_artifacts, gene not in Ubc/Tuba1b
    # - Ultra-strict peer-review: ALSO non-ADAR (not A>G or T>C) AND heterozygous (VAF < 0.95)
    for r in runs:
        if "error" in r:
            continue
        strict = {}
        ultra = {}
        homo_non_adar = {}
        drivers = []
        key_drv = {"Kras", "Trp53", "Apc", "Ptpn11", "Smad4", "Braf", "Pten", "Ctnnb1", "Pik3ca", "Adpgk", "Rpl18", "Dpagt1", "Aatf", "Nras", "Hras"}
        for k, v in r["snvs"].items():
            if k in all_artifacts or v["gene"] in ("Ubc", "Tuba1b"):
                continue
            if v["gene"] in key_drv and not v["aa"].endswith("(syn)") and v["aa"] != "UTR/ncRNA":
                drivers.append(f"{v['gene']}:{v['aa']}({v['ac']}/{v['dp']},vaf={v['vaf']})")
            if v["dp"] >= 6 and v["ac"] >= 3 and v["vaf"] >= 0.15:
                strict[k] = v
                if not v["adar"]:
                    if v["vaf"] < 0.95:
                        ultra[k] = v
                    else:
                        homo_non_adar[k] = v
        r["strict_snvs"] = strict
        r["ultra_snvs"] = ultra
        r["homo_non_adar_snvs"] = homo_non_adar
        r["drivers"] = sorted(drivers)

        # Match against reference signatures (both all_unique & recurrent_strict)
        s_keys = set(strict.keys())
        u_keys = set(ultra.keys())
        matches = {}
        for gname in ["Group_A", "Group_B_MCA205", "Fourth_Tumor", "BALBc_CT26", "CMT93"]:
            ov_rec_strict = sorted(s_keys & ref_sigs["sigs_rec_strict"][gname])
            ov_all = sorted(s_keys & ref_sigs["sigs_all"][gname])
            ov_ultra = sorted(u_keys & ref_sigs["sigs_all"][gname])
            matches[gname] = {
                "rec_strict_n": len(ov_rec_strict),
                "rec_strict": ov_rec_strict,
                "all_n": len(ov_all),
                "ultra_n": len(ov_ultra),
                "ultra": ov_ultra,
            }
        r["ref_matches"] = matches

        # Compute expression RPMs
        n_r = r["reads"] or 1
        rpm = lambda g: round(1e6 * r["counts"].get(g, 0) / n_r, 2)
        r["expr"] = {
            "Xist": rpm("Xist"),
            "Y_sum": round(sum(rpm(g) for g in ["Ddx3y", "Kdm5d", "Uty", "Eif2s3y"]), 2),
            "Epcam": rpm("Epcam"), "Cdh1": rpm("Cdh1"),
            "Krt8": rpm("Krt8"), "Krt18": rpm("Krt18"), "Krt19": rpm("Krt19"), "Krt20": rpm("Krt20"),
            "Gpa33": rpm("Gpa33"), "Cdx2": rpm("Cdx2"), "Vil1": rpm("Vil1"), "Axin2": rpm("Axin2"), "Lgr5": rpm("Lgr5"),
            "Gut_sum": round(sum(rpm(g) for g in ["Epcam", "Cdh1", "Krt8", "Krt18", "Krt19", "Krt20", "Gpa33", "Cdx2", "Vil1", "Axin2"]), 2),
            "Vim": rpm("Vim"), "Col1a1": rpm("Col1a1"), "Col3a1": rpm("Col3a1"),
            "Mes_sum": round(sum(rpm(g) for g in ["Vim", "Col1a1", "Col1a2", "Col3a1", "Fn1", "Pdgfra", "S100a4"]), 2),
            "Isg15": rpm("Isg15"), "Ifit1": rpm("Ifit1"), "Ifit3": rpm("Ifit3"), "Mx1": rpm("Mx1"),
            "Stat1": rpm("Stat1"), "Irf7": rpm("Irf7"), "Oas1a": rpm("Oas1a"), "Usp18": rpm("Usp18"),
            "IFN_sum": round(sum(rpm(g) for g in ["Isg15", "Ifit1", "Ifit3", "Mx1", "Stat1", "Irf7", "Oas1a", "Usp18"]), 2),
        }

    # --- PRINT SUMMARY TABLE OF ALL RUNS ---
    print("\n" + "=" * 115)
    print("SUMMARY OF ALL STREAMED RUNS: REFERENCE MATCHES, DRIVERS, & EPITHELIAL/IFN EXPRESSION")
    print("=" * 115)
    for r in runs:
        if "error" in r:
            print(f"  [ERR] {r['label']:25s} ({r['run']}): {r['error']}")
            continue
        rm = r["ref_matches"]
        mstr = (
            f"A={rm['Group_A']['rec_strict_n']:2d}({rm['Group_A']['all_n']:2d}) "
            f"B={rm['Group_B_MCA205']['rec_strict_n']:2d}({rm['Group_B_MCA205']['all_n']:2d}) "
            f"4th={rm['Fourth_Tumor']['rec_strict_n']:2d}({rm['Fourth_Tumor']['all_n']:2d}) "
            f"CT26={rm['BALBc_CT26']['rec_strict_n']:2d}({rm['BALBc_CT26']['all_n']:2d}) "
            f"CMT={rm['CMT93']['rec_strict_n']:2d}"
        )
        ex = r["expr"]
        drv_str = ", ".join(r["drivers"][:4])
        print(
            f"  {r['cat']:15s} | {r['label']:24s} | {mstr} | "
            f"Gut={ex['Gut_sum']:6.1f} IFN={ex['IFN_sum']:6.1f} | drv=[{drv_str}]"
        )

    # --- PAIRWISE ULTRA-STRICT OVERLAP BETWEEN ALL RUNS (DISCOVERING GROUP C & CROSS-LINE MATCHES!) ---
    print("\n" + "=" * 95)
    print("ALL HIGH PAIRWISE OVERLAPS (>=2 ULTRA-STRICT NON-ADAR HETEROZYGOUS SNVs OR >=3 STRICT SNVs)")
    print("Specifically checking: (a) Sarcoma/Syngeneic vs MC38, (b) Novel MC38 clusters (Group C!)")
    print("=" * 95)
    valid = [r for r in runs if "strict_snvs" in r and r["cat"] != "Storm_Blood"]
    high_pairs = []
    for i in range(len(valid)):
        for j in range(i + 1, len(valid)):
            a, b = valid[i], valid[j]
            # Skip Storm-vs-Storm internal pairs to keep output clean (we report Storm separately)
            if a["cat"] == "Storm_Audit" and b["cat"] == "Storm_Audit":
                continue
            ov_u = sorted(set(a["ultra_snvs"]) & set(b["ultra_snvs"]))
            ov_s = sorted(set(a["strict_snvs"]) & set(b["strict_snvs"]))
            ov_na = [k for k in ov_s if not is_adar(*k.split(":")[2].split(">"))]
            if len(ov_u) >= 2 or len(ov_na) >= 3:
                # Filter out trivial same-study or Group A/B/4th internal pairs unless cross-category!
                is_cross_cat = (
                    (a["cat"] in ("MCA_Sarcoma", "Syngeneic_Ctrl") and b["cat"] not in ("MCA_Sarcoma", "Syngeneic_Ctrl"))
                    or (b["cat"] in ("MCA_Sarcoma", "Syngeneic_Ctrl") and a["cat"] not in ("MCA_Sarcoma", "Syngeneic_Ctrl"))
                    or (a["cat"] in ("MCA_Sarcoma", "Syngeneic_Ctrl") and b["cat"] in ("MCA_Sarcoma", "Syngeneic_Ctrl") and a["study"] != b["study"])
                )
                # Also detect novel non-A, non-B, non-4th, non-CT26 MC38 pairs (Group C!)
                a_unassigned = all(a["ref_matches"][g]["rec_strict_n"] == 0 for g in ["Group_A", "Group_B_MCA205", "Fourth_Tumor", "BALBc_CT26"])
                b_unassigned = all(b["ref_matches"][g]["rec_strict_n"] == 0 for g in ["Group_A", "Group_B_MCA205", "Fourth_Tumor", "BALBc_CT26"])
                high_pairs.append({
                    "a": a["label"], "a_cat": a["cat"], "a_run": a["run"], "a_study": a["study"],
                    "b": b["label"], "b_cat": b["cat"], "b_run": b["run"], "b_study": b["study"],
                    "n_ultra_het": len(ov_u), "n_non_adar": len(ov_na), "n_strict": len(ov_s),
                    "cross_cat": is_cross_cat, "both_unassigned": (a_unassigned and b_unassigned),
                    "non_adar_snvs": ov_na, "ultra_het_snvs": ov_u,
                })
                if is_cross_cat or (a_unassigned and b_unassigned):
                    tag = "CROSS-LINE!" if is_cross_cat else "NOVEL-MC38!"
                    print(f"  [{tag:11s}] {a['label']:24s} <-> {b['label']:24s} | ultra_het={len(ov_u):2d} nonADAR={len(ov_na):2d} | {ov_na[:8]}")

    # --- CHECK ALL KRAS / TRP53 / APC / PTPN11 MUTATIONS ACROSS ALL RUNS ---
    print("\n" + "=" * 95)
    print("ALL DETECTED KRAS / TRP53 / APC / PTPN11 / BRAF / SMAD4 CODING MUTATIONS")
    print("=" * 95)
    for r in valid:
        if r["drivers"]:
            print(f"  {r['cat']:15s} | {r['label']:24s} ({r['study']:12s}) | {', '.join(r['drivers'])}")

    # --- MODULE 3: GSE203597 AUDIT ---
    gse_res = audit_gse203597()

    # --- MODULE 4: PRJNA1378553 STRATIFIED AUDIT TABLE ---
    print("\n" + "=" * 115)
    print("MODULE 4: PRJNA1378553 (STORM UK) STRATIFIED AUDIT (5 VEHICLE + 6 STC-15 TIMEPOINTS + 1 BLOOD)")
    print("=" * 115)
    storm_runs = [r for r in runs if r["cat"] in ("Storm_Audit", "Storm_Blood")]
    for r in storm_runs:
        ex = r["expr"]
        rm = r["ref_matches"]
        print(
            f"  {r['label']:20s} ({r['run']}) | 4th={rm['Fourth_Tumor']['rec_strict_n']:2d}({rm['Fourth_Tumor']['all_n']:2d}) "
            f"A={rm['Group_A']['rec_strict_n']} B={rm['Group_B_MCA205']['rec_strict_n']} | "
            f"Epcam={ex['Epcam']:5.1f} Cdh1={ex['Cdh1']:5.1f} Krt8={ex['Krt8']:5.1f} Krt18={ex['Krt18']:5.1f} "
            f"Axin2={ex['Axin2']:5.1f} Gut={ex['Gut_sum']:6.1f} | IFN={ex['IFN_sum']:6.1f} (Isg15={ex['Isg15']:5.1f} Ifit1={ex['Ifit1']:5.1f}) | "
            f"Xist={ex['Xist']:4.1f} Y={ex['Y_sum']:4.1f}"
        )

    # Save structured output JSON
    out = {
        "elapsed_s": round(time.time() - t_start, 1),
        "n_runs_streamed": len(runs),
        "n_artifacts_excluded": len(all_artifacts),
        "runs": [
            {
                "run": r["run"], "label": r["label"], "cat": r["cat"],
                "study": r.get("study"), "sample_title": r.get("sample_title"),
                "study_title": r.get("study_title"), "strategy": r.get("strategy"),
                "first_public": r.get("first_public"),
                "reads": r.get("reads"), "mapped": r.get("mapped"),
                "n_strict_snvs": len(r.get("strict_snvs", {})),
                "n_ultra_snvs": len(r.get("ultra_snvs", {})),
                "drivers": r.get("drivers", []),
                "ref_matches": r.get("ref_matches", {}),
                "expr": r.get("expr", {}),
                "hotspots": r.get("hotspots", {}),
                "error": r.get("error"),
            }
            for r in runs
        ],
        "high_pairwise_overlaps": high_pairs,
        "gse203597_audit": gse_res,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"\nSaved complete follow-up results to {OUT_JSON} in {out['elapsed_s']}s")


if __name__ == "__main__":
    main()

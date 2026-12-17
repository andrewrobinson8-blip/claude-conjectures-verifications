#!/usr/bin/env python3
"""
Independent Re-Measurement & Adversarial Red-Team Verification of Claude Conjecture #281:
"A common human frameshift may reduce and shorten the long form of the muscle protein sarcalumenin"

Modules:
  1. ev-frame: Sequence, reading frame, NMD rule, splice donor motifs, domain/composition, primate/vertebrate orthologs
  2. ev-genotypes: gnomAD v4.1 genomes/exomes/joint AF, homozygotes, HWE (chi2 + exact Wigginton), QC/coverage, exon-wide LoFs, rs201805957, ClinVar/constraint
  3. ev-splicing: GTEx v2 API (v10/v8) tissue expression, junction expression, eQTLs, sQTLs, cross-gene cis-pleiotropy
  4. ev-traits (Red Team): Ensembl LD (EUR/AFR/EAS/SAS), Open Targets v4 credible sets, PIPs, L2G, colocalization, discordant pQTLs, clinical PheWAS, rs201805957 allelic series
"""

import hashlib
import json
import math
import os
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

WORKSPACE = Path(__file__).resolve().parent.parent
CACHE_DIR = WORKSPACE / "data" / "c281_cache"
RESULTS_PATH = WORKSPACE / "data" / "c281_results.json"
CACHE_DIR.mkdir(parents=True, exist_ok=True)


# ---------------------------------------------------------------------------
# HTTP / GraphQL helpers with disk caching
# ---------------------------------------------------------------------------
def _cache_key(prefix: str, payload: str) -> Path:
    h = hashlib.sha256(payload.encode("utf-8")).hexdigest()[:20]
    return CACHE_DIR / f"{prefix}_{h}.json"


def fetch_json(url: str, headers=None, cache_prefix="get", retries=3, timeout=30):
    cp = _cache_key(cache_prefix, url)
    if cp.exists():
        return json.loads(cp.read_text())
    hdrs = {"User-Agent": "Python-c281-audit/1.0", "Accept": "application/json"}
    if headers:
        hdrs.update(headers)
    last_err = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers=hdrs)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                data = json.loads(resp.read().decode("utf-8"))
            cp.write_text(json.dumps(data))
            return data
        except Exception as e:
            last_err = e
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"GET failed for {url}: {last_err}")


def fetch_text(url: str, headers=None, cache_prefix="txt", retries=3, timeout=30):
    cp = _cache_key(cache_prefix, url).with_suffix(".txt")
    if cp.exists():
        return cp.read_text()
    hdrs = {"User-Agent": "Python-c281-audit/1.0"}
    if headers:
        hdrs.update(headers)
    last_err = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers=hdrs)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                text = resp.read().decode("utf-8")
            cp.write_text(text)
            return text
        except Exception as e:
            last_err = e
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"GET text failed for {url}: {last_err}")


def post_graphql(url: str, query: str, variables=None, cache_prefix="gql", retries=3, timeout=40):
    body_obj = {"query": query, "variables": variables or {}}
    body_str = json.dumps(body_obj, sort_keys=True)
    cp = _cache_key(cache_prefix, url + "|" + body_str)
    if cp.exists():
        return json.loads(cp.read_text())
    body = body_str.encode("utf-8")
    hdrs = {
        "Content-Type": "application/json",
        "Accept": "application/json",
        "User-Agent": "Python-c281-audit/1.0",
    }
    last_err = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, data=body, headers=hdrs)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                data = json.loads(resp.read().decode("utf-8"))
            if "errors" in data and not data.get("data"):
                raise RuntimeError(f"GraphQL errors: {data['errors']}")
            cp.write_text(json.dumps(data))
            return data
        except Exception as e:
            last_err = e
            time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"GraphQL failed for {url}: {last_err}")


# ---------------------------------------------------------------------------
# Biology & Statistics utilities
# ---------------------------------------------------------------------------
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


def translate(cds: str, stop_at_first=True) -> str:
    cds = cds.upper()
    aa = []
    for i in range(0, len(cds) - 2, 3):
        c = cds[i : i + 3]
        res = CODON_TABLE.get(c, "X")
        if stop_at_first and res == "*":
            break
        aa.append(res)
    return "".join(aa)


def chi2_df1_p(chi2: float) -> float:
    if chi2 < 0:
        return 1.0
    return math.erfc(math.sqrt(chi2 / 2.0))


def hwe_exact_p(obs_hets: int, obs_hom1: int, obs_hom2: int) -> float:
    """Wigginton et al. (2005) AJHG exact test for Hardy-Weinberg equilibrium."""
    if obs_hom1 < 0 or obs_hom2 < 0 or obs_hets < 0:
        return float("nan")
    obs_homc = max(obs_hom1, obs_hom2)
    obs_homr = min(obs_hom1, obs_hom2)
    rare_copies = 2 * obs_homr + obs_hets
    genotypes = obs_hets + obs_homc + obs_homr
    if genotypes == 0 or rare_copies == 0 or rare_copies == 2 * genotypes:
        return 1.0

    # For very large N (>50,000), exact sum around mode using log-space
    het_probs = [0.0] * (rare_copies + 1)
    mid = int(rare_copies * (2 * genotypes - rare_copies) / (2 * genotypes))
    if (rare_copies % 2) != (mid % 2):
        mid += 1
    curr_hets = mid
    curr_homr = (rare_copies - mid) // 2
    curr_homc = genotypes - curr_hets - curr_homr
    het_probs[mid] = 1.0
    total = 1.0

    # Downward from mid
    c_hets, c_homr, c_homc = curr_hets, curr_homr, curr_homc
    while c_hets > 1:
        nxt = het_probs[c_hets] * c_hets * (c_hets - 1.0) / (4.0 * (c_homr + 1.0) * (c_homc + 1.0))
        het_probs[c_hets - 2] = nxt
        total += nxt
        c_hets -= 2
        c_homr += 1
        c_homc += 1
        if nxt < 1e-300:
            break

    # Upward from mid
    c_hets, c_homr, c_homc = curr_hets, curr_homr, curr_homc
    while c_hets <= rare_copies - 2:
        nxt = het_probs[c_hets] * 4.0 * c_homr * c_homc / ((c_hets + 2.0) * (c_hets + 1.0))
        het_probs[c_hets + 2] = nxt
        total += nxt
        c_hets += 2
        c_homr -= 1
        c_homc -= 1
        if nxt < 1e-300:
            break

    if obs_hets > rare_copies:
        return 0.0
    target = het_probs[obs_hets]
    p_sum = 0.0
    for p in het_probs:
        if p <= target * (1.0 + 1e-12):
            p_sum += p
    return min(1.0, p_sum / total)


def hwe_stats(ac_alt: int, an: int, hom_alt: int) -> dict:
    """Given alt AC, total AN, and alt homozygote count, compute ref/het/alt counts and HWE."""
    n = an // 2
    if n == 0:
        return {}
    het = ac_alt - 2 * hom_alt
    hom_ref = n - het - hom_alt
    p_alt = ac_alt / an
    p_ref = 1.0 - p_alt
    exp_hom_ref = n * (p_ref ** 2)
    exp_het = n * 2.0 * p_ref * p_alt
    exp_hom_alt = n * (p_alt ** 2)
    chi2 = 0.0
    for obs, exp in [(hom_ref, exp_hom_ref), (het, exp_het), (hom_alt, exp_hom_alt)]:
        if exp > 0:
            chi2 += ((obs - exp) ** 2) / exp
    fis = 1.0 - (het / exp_het) if exp_het > 0 else float("nan")
    p_chi2 = chi2_df1_p(chi2)
    p_exact = hwe_exact_p(het, hom_ref, hom_alt) if (hom_ref >= 0 and het >= 0 and hom_alt >= 0) else float("nan")
    return {
        "n_samples": n,
        "an": an,
        "ac_alt": ac_alt,
        "af_alt": round(p_alt, 6),
        "af_ref": round(p_ref, 6),
        "obs_hom_ref": hom_ref,
        "obs_het": het,
        "obs_hom_alt": hom_alt,
        "obs_hom_ref_pct": round(100.0 * hom_ref / n, 4),
        "exp_hom_ref_pct": round(100.0 * (p_ref ** 2), 4),
        "exp_hom_ref": round(exp_hom_ref, 2),
        "exp_het": round(exp_het, 2),
        "exp_hom_alt": round(exp_hom_alt, 2),
        "fis": round(fis, 5),
        "hwe_chi2": round(chi2, 4),
        "hwe_p_chi2": p_chi2,
        "hwe_p_exact": p_exact,
    }


# ---------------------------------------------------------------------------
# MODULE 1: Exact Sequence, Reading Frame, Splicing & Orthologs (ev-frame)
# ---------------------------------------------------------------------------
def run_module1_sequence():
    print("\n" + "=" * 80)
    print("MODULE 1: EXACT SEQUENCE, READING FRAME, SPLICING & ORTHOLOGS (ev-frame)")
    print("=" * 80)
    out = {}

    # 1. Ensembl SRL gene & transcripts
    ens_gene = fetch_json(
        "https://rest.ensembl.org/lookup/id/ENSG00000185739?expand=1",
        cache_prefix="ens_gene",
    )
    out["gene"] = {
        "id": ens_gene["id"],
        "symbol": ens_gene["display_name"],
        "chrom": ens_gene["seq_region_name"],
        "start": ens_gene["start"],
        "end": ens_gene["end"],
        "strand": ens_gene["strand"],
        "canonical_transcript": ens_gene["canonical_transcript"],
    }
    print(f"Gene: {ens_gene['display_name']} ({ens_gene['id']}) chr{ens_gene['seq_region_name']}:{ens_gene['start']}-{ens_gene['end']} strand={ens_gene['strand']}")
    print(f"Canonical transcript: {ens_gene['canonical_transcript']}")

    transcripts_summary = []
    target_txs = {}
    for tx in ens_gene["Transcript"]:
        exons = sorted(tx["Exon"], key=lambda e: e["start"], reverse=(tx["strand"] == -1))
        tr = tx.get("Translation")
        ts = {
            "id": f"{tx['id']}.{tx.get('version', '')}",
            "raw_id": tx["id"],
            "biotype": tx["biotype"],
            "is_canonical": tx.get("is_canonical", 0),
            "start": tx["start"],
            "end": tx["end"],
            "length": tx["length"],
            "n_exons": len(exons),
            "exons": [(e["start"], e["end"], e["end"] - e["start"] + 1) for e in exons],
            "translation_id": tr["id"] if tr else None,
            "translation_start": tr["start"] if tr else None,
            "translation_end": tr["end"] if tr else None,
            "protein_len": tr["length"] if tr else None,
        }
        transcripts_summary.append(ts)
        target_txs[tx["id"]] = ts
        print(f"  {ts['id']:20s} {ts['biotype']:25s} can={ts['is_canonical']} exons={ts['n_exons']} prot={ts['protein_len']}")
        for idx, (s, e, l) in enumerate(ts["exons"], 1):
            mark = " <-- LONG EXON" if (s <= 4206754 <= e or (4206700 <= s <= 4208200)) else ""
            if mark:
                print(f"      exon {idx}: chr16:{s}-{e} (len={l} bp){mark}")
    out["transcripts"] = transcripts_summary

    # 2. Fetch exact GRCh38 genomic DNA spanning SRL (plus strand)
    reg_start, reg_end = 4189000, 4243000
    seq_resp = fetch_json(
        f"https://rest.ensembl.org/sequence/region/human/16:{reg_start}..{reg_end}:1",
        cache_prefix="ens_seq",
    )
    genomic_plus = seq_resp["seq"].upper()
    assert len(genomic_plus) == (reg_end - reg_start + 1)

    def get_plus(s, e):
        return genomic_plus[s - reg_start : e - reg_start + 1]

    def get_minus(s, e):
        return revcomp(get_plus(s, e))

    # Inspect rs58255304 site (chr16:4206754, TC -> T on plus strand)
    site_plus = get_plus(4206744, 4206770)
    site_minus = get_minus(4206744, 4206770)
    ref_at_4206754_plus = get_plus(4206754, 4206755)
    print(f"\nGRCh38 around rs58255304 (chr16:4206754):")
    print(f"  Plus strand  4206744-4206770: {site_plus}  (pos 4206754-4206755 = {ref_at_4206754_plus})")
    print(f"  Minus strand 4206770-4206744: {site_minus}")
    # Locate the exact 5-C run on plus strand (= 5-G run on minus strand)
    c_run_plus = get_plus(4206750, 4206765)
    g_run_minus = get_minus(4206750, 4206765)
    print(f"  Zoom plus  4206750-4206765:   {c_run_plus}")
    print(f"  Zoom minus 4206765-4206750:   {g_run_minus}")
    out["rs58255304_context"] = {
        "plus_4206744_4206770": site_plus,
        "minus_4206770_4206744": site_minus,
        "ref_4206754_4206755_plus": ref_at_4206754_plus,
        "zoom_plus_4206750_4206765": c_run_plus,
        "zoom_minus_4206765_4206750": g_run_minus,
    }

    # 3. Fetch NCBI RefSeq NM_001435440 (and NM_001098814 if exists) & UniProt Q86TD4, Q7TQ48, P13666
    uniprot_human = fetch_json("https://rest.uniprot.org/uniprotkb/Q86TD4.json", cache_prefix="up_human")
    uniprot_mouse = fetch_json("https://rest.uniprot.org/uniprotkb/Q7TQ48.json", cache_prefix="up_mouse")
    uniprot_rabbit = fetch_json("https://rest.uniprot.org/uniprotkb/P13666.json", cache_prefix="up_rabbit")
    human_up_seq = uniprot_human["sequence"]["value"]
    mouse_up_seq = uniprot_mouse["sequence"]["value"]
    rabbit_up_seq = uniprot_rabbit["sequence"]["value"]
    print(f"\nUniProt lengths: Human Q86TD4={len(human_up_seq)} aa, Mouse Q7TQ48={len(mouse_up_seq)} aa, Rabbit P13666={len(rabbit_up_seq)} aa")

    # UniProt comments / features / isoforms / sequence caution
    up_isoforms = []
    up_cautions = []
    for c in uniprot_human.get("comments", []):
        if c.get("commentType") == "ALTERNATIVE PRODUCTS":
            for iso in c.get("isoforms", []):
                up_isoforms.append({
                    "name": iso.get("name", {}).get("value"),
                    "ids": iso.get("isoformIds"),
                    "status": iso.get("isoformSequenceStatus"),
                })
        elif c.get("commentType") == "SEQUENCE CAUTION":
            up_cautions.append(c)
    up_domains = [
        {
            "type": f.get("type"),
            "start": f.get("location", {}).get("start", {}).get("value"),
            "end": f.get("location", {}).get("end", {}).get("value"),
            "description": f.get("description"),
        }
        for f in uniprot_human.get("features", [])
        if f.get("type") in ("Domain", "Region", "Binding site", "Site", "Alternative sequence", "Compositional bias", "Repeat", "Mutagenesis", "Natural variant")
    ]
    print("UniProt isoforms:", up_isoforms)
    print("UniProt sequence cautions:", json.dumps(up_cautions)[:400])
    out["uniprot_human"] = {
        "length": len(human_up_seq),
        "isoforms": up_isoforms,
        "cautions": up_cautions,
        "features": up_domains,
    }

    # Fetch RefSeq NM_001435440 GenBank record to see exact exon coordinates / CDS
    nm_gb = fetch_text(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NM_001435440&rettype=gb&retmode=text",
        cache_prefix="ncbi_nm",
    )
    nm_fasta = fetch_text(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NM_001435440&rettype=fasta&retmode=text",
        cache_prefix="ncbi_nm_fa",
    )
    nm_seq = "".join(line.strip() for line in nm_fasta.splitlines() if not line.startswith(">"))
    # Extract CDS coordinates from GB
    nm_cds_info = [line.strip() for line in nm_gb.splitlines() if "CDS " in line or "/protein_id=" in line or "/note=" in line][:15]
    print(f"\nRefSeq NM_001435440 len={len(nm_seq)} bp; annotations: {nm_cds_info[:5]}")

    # Fetch CAD89901.1 (frameshifted cDNA protein), macaque proteins XP_028697439.1 & XP_073884839.1
    cad_fa = fetch_text(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id=CAD89901.1&rettype=fasta&retmode=text",
        cache_prefix="ncbi_cad",
    )
    cad_seq = "".join(line.strip() for line in cad_fa.splitlines() if not line.startswith(">"))
    mac1_fa = fetch_text(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id=XP_028697439.1&rettype=fasta&retmode=text",
        cache_prefix="ncbi_mac1",
    )
    mac1_seq = "".join(line.strip() for line in mac1_fa.splitlines() if not line.startswith(">"))
    mac2_fa = fetch_text(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id=XP_073884839.1&rettype=fasta&retmode=text",
        cache_prefix="ncbi_mac2",
    )
    mac2_seq = "".join(line.strip() for line in mac2_fa.splitlines() if not line.startswith(">"))
    print(f"CAD89901.1 len={len(cad_seq)} aa; Rhesus XP_028697439.1 len={len(mac1_seq)} aa; Crab-eating XP_073884839.1 len={len(mac2_seq)} aa")

    # 4. Independently reconstruct and translate transcripts from GRCh38 DNA!
    tx_nmd = target_txs.get("ENST00000572111")
    tx_can = target_txs.get("ENST00000399609")
    # Also find any transcript with the upstream bypass splice site in Ensembl
    bypass_txs = [ts for ts in transcripts_summary if any(4206700 <= s <= 4208200 for s, e, l in ts["exons"])]
    print("\nAll Ensembl transcripts overlapping chr16:4206700-4208200:")
    for btx in bypass_txs:
        print(f"  {btx['id']} ({btx['biotype']}, prot={btx['protein_len']}): exons={btx['exons']}")

    def assemble_and_translate(exons_list, cds_start_genomic, del_pos=None):
        """
        exons_list: list of (start, end, len) in 5'->3' transcription order on MINUS strand (start decreasing).
        cds_start_genomic: genomic coordinate of first base of ATG (the 'A' on minus strand = highest genomic coord of CDS).
        del_pos: genomic coordinate of single base deleted on plus strand (for rs58255304, pos 4206755 is the C deleted in TC->T).
        Returns dict with full spliced mRNA, CDS, translation, stop codon genomic/exon/junction distances.
        """
        exon_seqs = []
        exon_coords_map = []  # genomic coord per base in mRNA
        for s, e, _ in exons_list:
            # minus strand goes from e down to s
            seq_bases = []
            coords = []
            for pos in range(e, s - 1, -1):
                if del_pos is not None and pos == del_pos:
                    continue
                b = revcomp(genomic_plus[pos - reg_start])
                seq_bases.append(b)
                coords.append(pos)
            exon_seqs.append("".join(seq_bases))
            exon_coords_map.append(coords)

        mrna = "".join(exon_seqs)
        all_coords = [c for lst in exon_coords_map for c in lst]
        # Exon junction offsets in mRNA (index of last base of each exon)
        junctions = []
        cum = 0
        for es in exon_seqs[:-1]:
            cum += len(es)
            junctions.append(cum)  # 0-based start of next exon

        # Find start codon index in mRNA
        start_idx = all_coords.index(cds_start_genomic)
        assert mrna[start_idx : start_idx + 3] == "ATG", f"Expected ATG at {cds_start_genomic}, got {mrna[start_idx:start_idx+3]}"
        cds = mrna[start_idx:]
        prot = translate(cds, stop_at_first=True)
        stop_cds_offset = len(prot) * 3  # 0-based index of first base of stop codon within CDS
        stop_mrna_idx = start_idx + stop_cds_offset
        stop_codon = cds[stop_cds_offset : stop_cds_offset + 3]
        stop_genomic = all_coords[stop_mrna_idx] if stop_mrna_idx < len(all_coords) else None

        # Determine which exon contains the stop codon and distance to next & last exon-exon junction
        cum = 0
        stop_exon_num = None
        for idx, es in enumerate(exon_seqs, 1):
            if cum <= stop_mrna_idx < cum + len(es):
                stop_exon_num = idx
                break
            cum += len(es)
        last_junction = junctions[-1] if junctions else None
        dist_to_last_junc = (last_junction - stop_mrna_idx) if last_junction is not None else None
        # Distance to immediate downstream junction
        downstream_juncs = [j - stop_mrna_idx for j in junctions if j > stop_mrna_idx]
        dist_to_next_junc = downstream_juncs[0] if downstream_juncs else None
        n_downstream_juncs = len(downstream_juncs)

        return {
            "mrna_len": len(mrna),
            "protein_len": len(prot),
            "protein_seq": prot,
            "stop_codon": stop_codon,
            "stop_mrna_idx": stop_mrna_idx,
            "stop_genomic_coord": stop_genomic,
            "stop_exon_num": stop_exon_num,
            "total_exons": len(exon_seqs),
            "n_downstream_junctions": n_downstream_juncs,
            "dist_to_next_junction_nt": dist_to_next_junc,
            "dist_to_last_junction_nt": dist_to_last_junc,
            "triggers_nmd_55nt_rule": bool(dist_to_last_junc is not None and dist_to_last_junc >= 55),
        }

    # Check ATG start coordinate in ENST00000572111 and ENST00000399609
    cds_start_genomic = tx_nmd["translation_end"]  # on minus strand, translation_end is highest coord = A of ATG
    print(f"\nChecking CDS start genomic coord: {cds_start_genomic} (minus strand 3bp = {get_minus(cds_start_genomic-2, cds_start_genomic)})")

    # (a) Reference allele + full long exon (ENST00000572111)
    res_ref_full = assemble_and_translate(tx_nmd["exons"], cds_start_genomic, del_pos=None)
    # (b) Deletion allele (rs58255304: chr16:4206754 TC -> T means deleting base at 4206755) + full long exon
    res_del_full = assemble_and_translate(tx_nmd["exons"], cds_start_genomic, del_pos=4206755)

    # (c) Find the upstream bypass 5' splice site!
    # Check both NM_001435440 alignment and all other Ensembl transcripts (or GTEx junctions)
    # Let's align NM_001435440 exon boundaries directly against our long exon!
    long_exon_s, long_exon_e, long_exon_l = [e for e in tx_nmd["exons"] if e[0] <= 4206754 <= e[1]][0]
    next_exon_s, next_exon_e, next_exon_l = tx_nmd["exons"][tx_nmd["exons"].index((long_exon_s, long_exon_e, long_exon_l)) + 1]
    next_exon_start_seq = get_minus(next_exon_e - 24, next_exon_e)  # first 25 bp of downstream exon
    print(f"\nLong exon in ENST00000572111: chr16:{long_exon_s}-{long_exon_e} (len={long_exon_l} bp)")
    print(f"Next exon in ENST00000572111: chr16:{next_exon_s}-{next_exon_e} (len={next_exon_l} bp), starts with {next_exon_start_seq}")

    # Find where next_exon_start_seq sits inside NM_001435440 to identify the exact 5' splice site used by NM_001435440!
    idx_in_nm = nm_seq.find(next_exon_start_seq)
    upstream_prefix_nm = nm_seq[idx_in_nm - 25 : idx_in_nm] if idx_in_nm != -1 else ""
    long_exon_full_seq = get_minus(long_exon_s, long_exon_e)
    pos_in_long_exon = long_exon_full_seq.find(upstream_prefix_nm) if upstream_prefix_nm else -1
    if pos_in_long_exon != -1:
        bypass_exon_len = pos_in_long_exon + len(upstream_prefix_nm)
        bypass_exon_s = long_exon_e - bypass_exon_len + 1
        print(f"NM_001435440 upstream bypass 5' splice site FOUND!")
        print(f"  Upstream bypass long exon: chr16:{bypass_exon_s}-{long_exon_e} (len={bypass_exon_len} bp; removes {long_exon_l - bypass_exon_len} bp from 3' end of exon)")
    else:
        bypass_exon_s = None
        print("Could not match NM_001435440 directly in long exon; checking canonical GT donors...")

    # Check the 5' splice donor sequences (3 exonic + 6 intronic on minus strand) for BOTH sites!
    def splice_donor_9mer(exon_3prime_coord):
        # On minus strand, exon ends at exon_3prime_coord; intron starts at exon_3prime_coord - 1
        exonic3 = get_minus(exon_3prime_coord, exon_3prime_coord + 2)
        intronic6 = get_minus(exon_3prime_coord - 6, exon_3prime_coord - 1)
        return exonic3 + "|" + intronic6

    donor_full = splice_donor_9mer(long_exon_s)
    donor_bypass = splice_donor_9mer(bypass_exon_s) if bypass_exon_s else None
    print(f"  Full-exon 5' splice donor (at chr16:{long_exon_s}):     {donor_full}  (canonical consensus: CAG|GTAAGT)")
    print(f"  Bypass    5' splice donor (at chr16:{bypass_exon_s}):     {donor_bypass}  (canonical consensus: CAG|GTAAGT)")
    print(f"  Distance from rs58255304 (4206755) to full-exon donor ({long_exon_s}):   {4206755 - long_exon_s} bp upstream of 5'SS")
    if bypass_exon_s:
        print(f"  Distance from rs58255304 (4206755) to bypass donor ({bypass_exon_s}):    {bypass_exon_s - 4206755} bp DOWNSTREAM of bypass 5'SS (excised into intron!)")

    # Assemble & translate upstream bypass isoform (on reference allele!)
    res_ref_bypass = None
    if bypass_exon_s:
        bypass_exons = [
            (bypass_exon_s, long_exon_e, long_exon_e - bypass_exon_s + 1) if (s == long_exon_s and e == long_exon_e) else (s, e, l)
            for (s, e, l) in tx_nmd["exons"]
        ]
        res_ref_bypass = assemble_and_translate(bypass_exons, cds_start_genomic, del_pos=None)

    # Assemble & translate canonical short isoform (ENST00000399609)
    res_short = assemble_and_translate(tx_can["exons"], tx_can["translation_end"], del_pos=None)

    print("\n--- INDEPENDENT TRANSLATION VERIFICATION ---")
    for label, res in [
        ("Ref allele + full long exon (ENST00000572111)", res_ref_full),
        ("Del allele (rs58255304) + full long exon", res_del_full),
        ("Ref allele + upstream bypass splice site (NM_001435440)", res_ref_bypass),
        ("Short isoform (ENST00000399609, skips long exon)", res_short),
    ]:
        if not res:
            continue
        print(f"  {label}:")
        print(f"    Protein length = {res['protein_len']} aa | stop={res['stop_codon']} at exon {res['stop_exon_num']}/{res['total_exons']} (chr16:{res['stop_genomic_coord']})")
        print(f"    Downstream junctions={res['n_downstream_junctions']} | dist_to_next_junc={res['dist_to_next_junction_nt']} nt | dist_to_last_junc={res['dist_to_last_junction_nt']} nt | NMD_55nt={res['triggers_nmd_55nt_rule']}")

    # Compare our translated proteins to UniProt Q86TD4 and CAD89901.1!
    del_vs_up_diffs = []
    if len(res_del_full["protein_seq"]) == len(human_up_seq):
        for i, (a, b) in enumerate(zip(res_del_full["protein_seq"], human_up_seq), 1):
            if a != b:
                del_vs_up_diffs.append((i, a, b))
    print(f"\nDel-allele full translation vs UniProt Q86TD4 (len {len(res_del_full['protein_seq'])} vs {len(human_up_seq)}): {len(del_vs_up_diffs)} AA diffs -> {del_vs_up_diffs}")

    ref_vs_cad_match = (res_ref_full["protein_seq"] == cad_seq)
    cad_diffs = [(i, a, b) for i, (a, b) in enumerate(zip(res_ref_full["protein_seq"], cad_seq), 1) if a != b]
    print(f"Ref-allele full translation vs CAD89901.1 (len {len(res_ref_full['protein_seq'])} vs {len(cad_seq)}): exact={ref_vs_cad_match}, diffs={cad_diffs[:10]}")

    # 5. Analyze the EXACT 75-aa segment excised by the upstream bypass splice site!
    excised_aa = None
    if res_ref_bypass and res_del_full:
        p_full = res_del_full["protein_seq"]
        p_byp = res_ref_bypass["protein_seq"]
        # Find prefix & suffix match
        pref = 0
        while pref < min(len(p_full), len(p_byp)) and p_full[pref] == p_byp[pref]:
            pref += 1
        suff = 0
        while suff < min(len(p_full) - pref, len(p_byp) - pref) and p_full[len(p_full) - 1 - suff] == p_byp[len(p_byp) - 1 - suff]:
            suff += 1
        excised_aa = p_full[pref : len(p_full) - suff]
        n_acid = sum(1 for c in excised_aa if c in "DE")
        n_basic = sum(1 for c in excised_aa if c in "KR")
        n_pro_gly_ser = sum(1 for c in excised_aa if c in "PGS")
        print(f"\n--- EXCISED INTERNAL SEGMENT (BYPASS ISOFORM vs FULL LONG FORM) ---")
        print(f"  Full length={len(p_full)} aa, Bypass length={len(p_byp)} aa, Removed={len(excised_aa)} aa (residues {pref+1}..{len(p_full)-suff})")
        print(f"  Excised sequence: {excised_aa}")
        print(f"  Composition: D+E (acidic)={n_acid}/{len(excised_aa)} ({100*n_acid/len(excised_aa):.1f}%), K+R={n_basic}/{len(excised_aa)} ({100*n_basic/len(excised_aa):.1f}%), P+G+S={n_pro_gly_ser}/{len(excised_aa)} ({100*n_pro_gly_ser/len(excised_aa):.1f}%)")

        # Compare excised segment against mouse, rabbit, and macaques!
        # Find best substring alignment (simple sliding window identity) in mouse, rabbit, macaque
        def best_match_pct(query, target):
            best = (0.0, -1, "")
            L = len(query)
            for start in range(max(1, len(target) - L + 1)):
                sub = target[start : start + L]
                if len(sub) < L:
                    continue
                ident = sum(1 for a, b in zip(query, sub) if a == b) / L
                if ident > best[0]:
                    best = (ident, start + 1, sub)
            return best

        # Also compare full protein identity (excluding excised segment) for baseline!
        c_term_anchor = p_full[len(p_full) - suff : len(p_full) - suff + 100]  # conserved C-terminal domain (shared with short form)
        orth_comp = {}
        for sp_name, sp_seq in [
            ("Rhesus_macaque_XP_028697439.1", mac1_seq),
            ("Crabeating_macaque_XP_073884839.1", mac2_seq),
            ("Rabbit_P13666", rabbit_up_seq),
            ("Mouse_Q7TQ48", mouse_up_seq),
        ]:
            ex_id, ex_pos, ex_sub = best_match_pct(excised_aa, sp_seq)
            ct_id, ct_pos, _ = best_match_pct(c_term_anchor, sp_seq)
            orth_comp[sp_name] = {
                "protein_len": len(sp_seq),
                "excised_75aa_ungapped_identity_pct": round(100 * ex_id, 1),
                "excised_match_pos": ex_pos,
                "excised_match_seq": ex_sub,
                "cterm_100aa_identity_pct": round(100 * ct_id, 1),
            }
            print(f"  vs {sp_name:35s}: excised_75aa_id={100*ex_id:5.1f}% (at {ex_pos}) | conserved_Cterm_100aa_id={100*ct_id:5.1f}%")
        out["excised_segment"] = {
            "start_aa": pref + 1,
            "end_aa": len(p_full) - suff,
            "length_aa": len(excised_aa),
            "sequence": excised_aa,
            "acidic_DE_pct": round(100 * n_acid / len(excised_aa), 1),
            "basic_KR_pct": round(100 * n_basic / len(excised_aa), 1),
            "ortholog_comparison": orth_comp,
        }

    # 6. Check primate genomic alignment at rs58255304 via Ensembl Compara EPO primates!
    primate_aln = []
    try:
        aln = fetch_json(
            "https://rest.ensembl.org/alignment/region/human/16:4206730-4206775?species_set_group=primates&method=EPO",
            cache_prefix="ens_primates",
        )
        print("\n--- ENSEMBL COMPARA EPO PRIMATE ALIGNMENT AT rs58255304 (plus strand 16:4206730-4206775) ---")
        for block in aln:
            for a in block.get("alignments", []):
                sp = a.get("species")
                sq = a.get("seq")
                primate_aln.append({"species": sp, "region": a.get("seq_region"), "start": a.get("start"), "end": a.get("end"), "strand": a.get("strand"), "seq": sq})
                print(f"  {sp:30s}: {sq}")
    except Exception as e:
        print(f"Ensembl EPO primates fetch note: {e}")
    out["primate_alignment"] = primate_aln

    # 7. Check where rs9924822 and rs201805957 map in the long-form protein!
    extra_vars = {}
    for rs in ["rs58255304", "rs9924822", "rs201805957", "rs13334970", "rs9932378", "rs889807"]:
        v = fetch_json(f"https://rest.ensembl.org/variation/human/{rs}", cache_prefix="ens_var")
        m = [x for x in v.get("mappings", []) if x.get("coord_system") == "chromosome" and x.get("seq_region_name") == "16"]
        m0 = m[0] if m else {}
        pos = m0.get("start")
        in_long_exon = (long_exon_s <= pos <= long_exon_e) if pos else False
        in_bypass_retained = (bypass_exon_s <= pos <= long_exon_e) if (pos and bypass_exon_s) else False
        extra_vars[rs] = {
            "pos": pos,
            "end": m0.get("end"),
            "allele_string": m0.get("allele_string"),
            "ancestral_allele": m0.get("ancestral_allele"),
            "most_severe_consequence": v.get("most_severe_consequence"),
            "in_long_exon": in_long_exon,
            "in_bypass_retained_region": in_bypass_retained,
            "dist_to_bypass_donor": (pos - bypass_exon_s) if (pos and bypass_exon_s) else None,
            "dist_to_full_donor": (pos - long_exon_s) if pos else None,
        }
        print(f"  Variant {rs:12s}: chr16:{pos} ({m0.get('allele_string')}) anc={m0.get('ancestral_allele')} | in_long_exon={in_long_exon} | in_bypass_retained={in_bypass_retained} | dist_bypass_5SS={extra_vars[rs]['dist_to_bypass_donor']} | dist_full_5SS={extra_vars[rs]['dist_to_full_donor']}")

    # Annotate exact amino acid change of rs9924822, rs201805957, rs13334970, rs9932378 on the 932-aa deletion-allele protein!
    # Map genomic coord -> (codon_index_1based, frame_pos, ref_codon, ref_aa) for deletion-allele full protein
    exon_coords_del = []
    for s, e, _ in tx_nmd["exons"]:
        for pos in range(e, s - 1, -1):
            if pos == 4206755:
                continue
            exon_coords_del.append(pos)
    cds_start_idx_del = exon_coords_del.index(cds_start_genomic)
    cds_coords_del = exon_coords_del[cds_start_idx_del:]
    cds_seq_del = "".join(revcomp(genomic_plus[p - reg_start]) for p in cds_coords_del)
    coord_to_cds_idx = {p: i for i, p in enumerate(cds_coords_del)}

    for rs in ["rs9924822", "rs201805957", "rs13334970", "rs9932378"]:
        pos = extra_vars[rs]["pos"]
        if pos in coord_to_cds_idx:
            ci = coord_to_cds_idx[pos]
            codon_num = ci // 3 + 1
            frame = ci % 3
            ref_codon = cds_seq_del[(ci // 3) * 3 : (ci // 3) * 3 + 3]
            ref_aa = CODON_TABLE[ref_codon]
            alleles_plus = extra_vars[rs]["allele_string"].split("/")
            alts_info = []
            for a in alleles_plus[1:]:
                if len(a) == 1:
                    alt_minus = revcomp(a)
                    alt_codon = ref_codon[:frame] + alt_minus + ref_codon[frame + 1 :]
                    alt_aa = CODON_TABLE.get(alt_codon, "X")
                    alts_info.append(f"{ref_codon}({ref_aa})->{alt_codon}({alt_aa}) at aa {codon_num}/932")
            extra_vars[rs]["long_form_coding_effect"] = alts_info
            print(f"    -> {rs} long-form effect: {alts_info} (bypass_retained={extra_vars[rs]['in_bypass_retained_region']})")

    out["key_variants_mapping"] = extra_vars
    out["translations"] = {
        "ref_full": {k: v for k, v in res_ref_full.items() if k != "protein_seq"},
        "del_full": {k: v for k, v in res_del_full.items() if k != "protein_seq"},
        "ref_bypass": {k: v for k, v in res_ref_bypass.items() if k != "protein_seq"} if res_ref_bypass else None,
        "short_canonical": {k: v for k, v in res_short.items() if k != "protein_seq"},
        "del_vs_uniprot_Q86TD4_diffs": del_vs_up_diffs,
        "ref_vs_CAD89901_exact": ref_vs_cad_match,
        "donor_full_9mer": donor_full,
        "donor_bypass_9mer": donor_bypass,
        "long_exon_coords": [long_exon_s, long_exon_e],
        "bypass_exon_coords": [bypass_exon_s, long_exon_e] if bypass_exon_s else None,
    }
    return out, (genomic_plus, reg_start, coord_to_cds_idx, cds_seq_del, long_exon_s, long_exon_e, bypass_exon_s)


# ---------------------------------------------------------------------------
# MODULE 2: gnomAD v4.1 Population Genetics, HWE, QC & Exon-Wide LoFs
# ---------------------------------------------------------------------------
def run_module2_gnomad(seq_ctx):
    print("\n" + "=" * 80)
    print("MODULE 2: GNOMAD v4.1 POPULATION GENETICS, HWE, QC & EXON-WIDE LoFs (ev-genotypes)")
    print("=" * 80)
    genomic_plus, reg_start, coord_to_cds_idx, cds_seq_del, long_exon_s, long_exon_e, bypass_exon_s = seq_ctx
    out = {}

    GNOMAD_URL = "https://gnomad.broadinstitute.org/api"

    # 1. Detailed query for rs58255304 (16-4206754-TC-T) and key variants
    q_var = """
    query VarDetail($vid: String!) {
      variant(variantId: $vid, dataset: gnomad_r4) {
        variant_id
        rsids
        chrom
        pos
        ref
        alt
        flags
        coverage {
          exome { mean median over_1 over_10 over_20 }
          genome { mean median over_1 over_10 over_20 }
        }
        genome {
          ac an homozygote_count filters
          populations { id ac an homozygote_count }
          quality_metrics {
            site_quality_metrics { metric value }
            allele_balance { alt { bin_edges bin_freq } }
          }
        }
        exome {
          ac an homozygote_count filters
          populations { id ac an homozygote_count }
          quality_metrics {
            site_quality_metrics { metric value }
            allele_balance { alt { bin_edges bin_freq } }
          }
        }
        joint {
          ac an homozygote_count filters
          populations { id ac an homozygote_count }
        }
        transcript_consequences {
          gene_symbol transcript_id major_consequence hgvs hgvsp lof lof_flags
        }
      }
    }
    """

    # Query rs58255304
    v_fs = post_graphql(GNOMAD_URL, q_var, {"vid": "16-4206754-TC-T"}, cache_prefix="gnomad_fs")["data"]["variant"]
    out["rs58255304_raw_meta"] = {
        "variant_id": v_fs["variant_id"],
        "rsids": v_fs["rsids"],
        "flags": v_fs["flags"],
        "coverage": v_fs["coverage"],
        "genome_filters": v_fs["genome"]["filters"] if v_fs.get("genome") else None,
        "exome_filters": v_fs["exome"]["filters"] if v_fs.get("exome") else None,
        "joint_filters": v_fs["joint"]["filters"] if v_fs.get("joint") else None,
        "genome_qc": v_fs["genome"]["quality_metrics"]["site_quality_metrics"] if v_fs.get("genome") else None,
        "exome_qc": v_fs["exome"]["quality_metrics"]["site_quality_metrics"] if v_fs.get("exome") else None,
        "transcript_consequences": v_fs["transcript_consequences"],
    }

    print(f"rs58255304 ({v_fs['variant_id']}): flags={v_fs['flags']}")
    print(f"  Coverage genome={v_fs['coverage'].get('genome')} | exome={v_fs['coverage'].get('exome')}")
    print(f"  Filters: genome={v_fs['genome']['filters']} | exome={v_fs['exome']['filters']}")
    print(f"  Genome QC: { {m['metric']: m['value'] for m in v_fs['genome']['quality_metrics']['site_quality_metrics']} }")
    print(f"  Exome  QC: { {m['metric']: m['value'] for m in v_fs['exome']['quality_metrics']['site_quality_metrics']} }")

    # Compute HWE overall & per ancestry for genome, exome, joint!
    hwe_results = {}
    for ds_name in ["genome", "exome", "joint"]:
        ds = v_fs.get(ds_name)
        if not ds:
            continue
        overall = hwe_stats(ds["ac"], ds["an"], ds["homozygote_count"])
        by_pop = {}
        # Aggregate non-sex populations (exclude XX/XY sub-pops like "afr_XX")
        for p in ds["populations"]:
            pid = p["id"]
            if "_" in pid:
                continue
            by_pop[pid] = hwe_stats(p["ac"], p["an"], p["homozygote_count"])
        hwe_results[ds_name] = {"overall": overall, "populations": by_pop}
        print(f"\n  [{ds_name.upper()}] Overall: N={overall['n_samples']}, AF_ref={overall['af_ref']:.4f}, AF_del={overall['af_alt']:.4f}, HomRef={overall['obs_hom_ref']} ({overall['obs_hom_ref_pct']:.2f}% vs exp {overall['exp_hom_ref_pct']:.2f}%), Fis={overall['fis']:.4f}, HWE_p={overall['hwe_p_exact']:.3e}")
        print(f"  {'Pop':8s} {'N':>8s} {'AF_ref':>8s} {'HomRef':>8s} {'Obs%':>7s} {'Exp%':>7s} {'Fis':>8s} {'HWE_chi2':>9s} {'HWE_p_exact':>12s}")
        for pid in sorted(by_pop.keys()):
            s = by_pop[pid]
            if not s:
                continue
            print(f"  {pid:8s} {s['n_samples']:8d} {s['af_ref']:8.4f} {s['obs_hom_ref']:8d} {s['obs_hom_ref_pct']:7.2f} {s['exp_hom_ref_pct']:7.2f} {s['fis']:8.4f} {s['hwe_chi2']:9.3f} {s['hwe_p_exact']:12.3e}")
    out["rs58255304_hwe"] = hwe_results

    # 2. Query ALL variants in the long-form exon (chr16:4206727-4208104) in gnomAD v4!
    q_reg = """
    query RegVars($start: Int!, $stop: Int!) {
      region(chrom: "16", start: $start, stop: $stop, reference_genome: GRCh38) {
        variants(dataset: gnomad_r4) {
          variant_id
          rsids
          pos
          ref
          alt
          flags
          genome { ac an homozygote_count filters }
          exome { ac an homozygote_count filters }
          joint { ac an homozygote_count filters }
        }
        clinvar_variants {
          variant_id clinical_significance gold_stars major_consequence pos ref alt
        }
      }
    }
    """
    reg_data = post_graphql(GNOMAD_URL, q_reg, {"start": long_exon_s, "stop": long_exon_e}, cache_prefix="gnomad_longexon")["data"]["region"]
    variants_in_exon = reg_data["variants"]
    print(f"\nTotal gnomAD v4 variants in long-form exon ({long_exon_s}-{long_exon_e}): {len(variants_in_exon)}")
    print(f"ClinVar variants in long-form exon: {reg_data['clinvar_variants']}")

    # Reclassify EVERY variant in the long-form exon in the 932-aa deletion-allele reading frame!
    reclassified_lofs = []
    common_exon_vars = []
    rs201805957_vid = None
    rs9924822_vid = None

    for v in variants_in_exon:
        pos, ref, alt = v["pos"], v["ref"], v["alt"]
        rsids = v.get("rsids") or []
        if "rs201805957" in rsids:
            rs201805957_vid = v["variant_id"]
        if "rs9924822" in rsids:
            rs9924822_vid = v["variant_id"]

        g = v.get("genome") or {}
        e = v.get("exome") or {}
        j = v.get("joint") or {}
        af_g = (g["ac"] / g["an"]) if g.get("an") else 0.0
        af_e = (e["ac"] / e["an"]) if e.get("an") else 0.0
        af_j = (j["ac"] / j["an"]) if j.get("an") else 0.0

        # Determine consequence in 932-aa long-form frame
        dlen = len(alt) - len(ref)
        conseq = "other"
        aa_detail = ""
        in_bypass_retained = (bypass_exon_s is not None and pos >= bypass_exon_s)
        if dlen != 0:
            if dlen % 3 != 0:
                conseq = "frameshift"
                aa_detail = f"delta_len={dlen:+d}"
            else:
                conseq = "inframe_indel"
                aa_detail = f"delta_len={dlen:+d}"
        elif len(ref) == 1 and len(alt) == 1 and pos in coord_to_cds_idx:
            ci = coord_to_cds_idx[pos]
            codon_num = ci // 3 + 1
            frame = ci % 3
            ref_codon = cds_seq_del[(ci // 3) * 3 : (ci // 3) * 3 + 3]
            alt_minus = revcomp(alt)
            alt_codon = ref_codon[:frame] + alt_minus + ref_codon[frame + 1 :]
            ref_aa = CODON_TABLE.get(ref_codon, "X")
            alt_aa = CODON_TABLE.get(alt_codon, "X")
            if alt_aa == "*" and ref_aa != "*":
                conseq = "nonsense"
            elif alt_aa == ref_aa:
                conseq = "synonymous"
            else:
                conseq = "missense"
            aa_detail = f"p.{ref_aa}{codon_num}{alt_aa}"

        rec = {
            "variant_id": v["variant_id"],
            "rsids": rsids,
            "pos": pos,
            "ref": ref,
            "alt": alt,
            "consequence_long_form": conseq,
            "aa_detail": aa_detail,
            "in_bypass_retained": in_bypass_retained,
            "genome_ac": g.get("ac", 0),
            "genome_an": g.get("an", 0),
            "genome_af": round(af_g, 6),
            "genome_hom": g.get("homozygote_count", 0),
            "genome_filters": g.get("filters"),
            "exome_ac": e.get("ac", 0),
            "exome_an": e.get("an", 0),
            "exome_af": round(af_e, 6),
            "exome_hom": e.get("homozygote_count", 0),
            "joint_ac": j.get("ac", 0),
            "joint_an": j.get("an", 0),
            "joint_af": round(af_j, 6),
            "joint_hom": j.get("homozygote_count", 0),
        }
        if conseq in ("frameshift", "nonsense"):
            reclassified_lofs.append(rec)
        if max(af_g, af_e, af_j) >= 0.01:
            common_exon_vars.append(rec)

    reclassified_lofs.sort(key=lambda x: max(x["genome_af"], x["exome_af"], x["joint_af"]), reverse=True)
    common_exon_vars.sort(key=lambda x: max(x["genome_af"], x["exome_af"], x["joint_af"]), reverse=True)

    print("\n--- TOP RECLASSIFIED LoF VARIANTS (FRAMESHIFT / NONSENSE) IN LONG-FORM EXON ---")
    for r in reclassified_lofs[:15]:
        print(f"  {r['variant_id']:22s} {str(r['rsids']):16s} {r['consequence_long_form']:11s} {r['aa_detail']:12s} bypass_ret={str(r['in_bypass_retained']):5s} | gen_AF={r['genome_af']:.5f} (hom={r['genome_hom']}) | exo_AF={r['exome_af']:.5f} (hom={r['exome_hom']}) | jnt_hom={r['joint_hom']} filt={r['genome_filters']}")

    print("\n--- ALL COMMON VARIANTS (AF >= 1%) IN LONG-FORM EXON ---")
    for r in common_exon_vars:
        print(f"  {r['variant_id']:22s} {str(r['rsids']):16s} {r['consequence_long_form']:11s} {r['aa_detail']:12s} bypass_ret={str(r['in_bypass_retained']):5s} | gen_AF={r['genome_af']:.4f} | exo_AF={r['exome_af']:.4f}")

    # 3. Deep-dive into rs201805957 (nonsense variant) & rs9924822 in gnomAD v4!
    extra_gnomad = {}
    for label, vid in [("rs201805957", rs201805957_vid), ("rs9924822", rs9924822_vid)]:
        if not vid:
            continue
        vd = post_graphql(GNOMAD_URL, q_var, {"vid": vid}, cache_prefix=f"gnomad_{label}")["data"]["variant"]
        info = {"variant_id": vid, "flags": vd["flags"], "coverage": vd["coverage"]}
        for ds in ["genome", "exome", "joint"]:
            if vd.get(ds):
                pops = {p["id"]: hwe_stats(p["ac"], p["an"], p["homozygote_count"]) for p in vd[ds]["populations"] if "_" not in p["id"]}
                info[ds] = {
                    "filters": vd[ds]["filters"],
                    "overall": hwe_stats(vd[ds]["ac"], vd[ds]["an"], vd[ds]["homozygote_count"]),
                    "populations": pops,
                }
        extra_gnomad[label] = info
        print(f"\nDeep dive {label} ({vid}):")
        for ds in ["genome", "exome", "joint"]:
            if ds in info:
                ov = info[ds]["overall"]
                print(f"  {ds:6s}: N={ov['n_samples']} AC={ov['ac_alt']} AF={ov['af_alt']:.5f} HomAlt={ov['obs_hom_alt']} (exp {ov['exp_hom_alt']:.1f}) Fis={ov['fis']:.4f} HWE_p={ov['hwe_p_exact']:.3e} filt={info[ds]['filters']}")
                for pid, ps in sorted(info[ds]["populations"].items()):
                    if ps and ps.get("obs_hom_alt", 0) > 0:
                        print(f"     pop {pid:6s}: N={ps['n_samples']} AF={ps['af_alt']:.4f} HomAlt={ps['obs_hom_alt']} (exp {ps['exp_hom_alt']:.1f}) HWE_p={ps['hwe_p_exact']:.3e}")

    # 4. Query gnomAD gene constraint & whole-gene ClinVar for SRL!
    q_gene_const = """
    {
      gene(gene_id: "ENSG00000185739", reference_genome: GRCh38) {
        gene_id symbol canonical_transcript_id mane_select_transcript { ensembl_id refseq_id }
        gnomad_constraint {
          exp_lof obs_lof oe_lof oe_lof_lower oe_lof_upper pli lof_z
          exp_mis obs_mis oe_mis mis_z
          exp_syn obs_syn oe_syn syn_z
          flags
        }
        clinvar_variants {
          variant_id clinical_significance gold_stars major_consequence pos ref alt
        }
      }
    }
    """
    g_const = post_graphql(GNOMAD_URL, q_gene_const, cache_prefix="gnomad_srl_gene")["data"]["gene"]
    print("\n--- GNOMAD v4 GENE CONSTRAINT & CLINVAR FOR SRL ---")
    print("  MANE Select:", g_const.get("mane_select_transcript"))
    print("  Constraint:", g_const.get("gnomad_constraint"))
    cv_summary = {}
    for cv in g_const.get("clinvar_variants", []):
        cs = cv.get("clinical_significance", "unknown")
        cv_summary[cs] = cv_summary.get(cs, 0) + 1
    print(f"  Whole-gene ClinVar summary ({len(g_const.get('clinvar_variants', []))} total): {cv_summary}")

    out["reclassified_lofs_top20"] = reclassified_lofs[:20]
    out["common_exon_variants"] = common_exon_vars
    out["extra_variants"] = extra_gnomad
    out["gene_constraint"] = g_const.get("gnomad_constraint")
    out["mane_select"] = g_const.get("mane_select_transcript")
    out["clinvar_summary"] = cv_summary
    out["clinvar_pathogenic"] = [
        cv for cv in g_const.get("clinvar_variants", [])
        if "pathogenic" in (cv.get("clinical_significance") or "").lower()
    ]
    return out


# ---------------------------------------------------------------------------
# MODULE 3: GTEx v10 & v8 Expression, Junctions, eQTLs, sQTLs & Cross-Gene Pleiotropy
# ---------------------------------------------------------------------------
def run_module3_gtex():
    print("\n" + "=" * 80)
    print("MODULE 3: GTEx v10/v8 EXPRESSION, JUNCTIONS, eQTLs, sQTLs & PLEIOTROPY (ev-splicing)")
    print("=" * 80)
    out = {}
    gid = "ENSG00000185739.13"

    # 1. Median gene expression across all tissues
    med_expr = fetch_json(
        f"https://gtexportal.org/api/v2/expression/medianGeneExpression?gencodeId={gid}&datasetId=gtex_v10",
        cache_prefix="gtex_medexpr",
    )["data"]
    med_expr_sorted = sorted(med_expr, key=lambda x: x["median"], reverse=True)
    print("Top 8 GTEx v10 tissues by median SRL TPM:")
    for row in med_expr_sorted[:8]:
        print(f"  {row['tissueSiteDetailId']:35s}: {row['median']:8.2f} TPM")
    out["top_tissues_tpm"] = med_expr_sorted[:10]

    # 2. Median junction expression in Heart LV, Heart AA, Muscle Skeletal
    key_tissues = ["Heart_Left_Ventricle", "Heart_Atrial_Appendage", "Muscle_Skeletal"]
    junc_out = {}
    for tis in key_tissues:
        jdata = fetch_json(
            f"https://gtexportal.org/api/v2/expression/medianJunctionExpression?gencodeId={gid}&tissueSiteDetailId={tis}&datasetId=gtex_v10",
            cache_prefix=f"gtex_junc_{tis}",
        )["data"]
        jdata_sorted = sorted(jdata, key=lambda x: x["median"], reverse=True)
        junc_out[tis] = jdata_sorted
        print(f"\nGTEx v10 Median Junction Expression in {tis}:")
        for j in jdata_sorted:
            print(f"  {j['junctionId']:32s}: median={j['median']:8.1f}")
    out["median_junctions"] = junc_out

    # 3. Single-tissue eQTLs for SRL in key tissues (and check rs58255304, rs9924822, rs889807 via dyneqtl!)
    eqtl_out = {}
    for tis in key_tissues:
        edata = fetch_json(
            f"https://gtexportal.org/api/v2/association/singleTissueEqtl?gencodeId={gid}&tissueSiteDetailId={tis}&datasetId=gtex_v10&itemsPerPage=250",
            cache_prefix=f"gtex_eqtl_{tis}",
        )["data"]
        edata_sorted = sorted(edata, key=lambda x: x["pValue"])
        top5 = edata_sorted[:5]
        hits = {r["snpId"]: r for r in edata if r.get("snpId") in ("rs58255304", "rs9924822", "rs889807", "rs13334970", "rs9932378")}
        eqtl_out[tis] = {"n_sig": len(edata), "top5": top5, "key_variants": hits}
        print(f"\nGTEx v10 SRL eQTLs in {tis} (n_sig={len(edata)}):")
        if top5:
            print(f"  Lead eQTL: {top5[0]['snpId']} ({top5[0]['variantId']}) p={top5[0]['pValue']:.3e} NES={top5[0]['nes']:.4f}")
        for k, v in hits.items():
            print(f"  Target {k}: p={v['pValue']:.3e} NES={v['nes']:.4f}")
        # Also query dyneqtl for rs58255304 even if not significant!
        try:
            dyn = fetch_json(
                f"https://gtexportal.org/api/v2/association/dyneqtl?gencodeId={gid}&tissueSiteDetailId={tis}&variantId=chr16_4206754_TC_T_b38&datasetId=gtex_v10",
                cache_prefix=f"gtex_dyneqtl_fs_{tis}",
            )
            eqtl_out[tis]["dyneqtl_rs58255304"] = {
                "pValue": dyn.get("pValue"),
                "nes": dyn.get("nes"),
                "tStatistic": dyn.get("tStatistic"),
                "maf": dyn.get("maf"),
                "numSamples": len(dyn.get("genotypes", [])),
            }
            print(f"  DynEQTL rs58255304 (alt=T del): p={dyn.get('pValue'):.3e} NES={dyn.get('nes'):.4f} t={dyn.get('tStatistic'):.3f} N={len(dyn.get('genotypes', []))}")
        except Exception as e:
            print(f"  DynEQTL rs58255304 note: {e}")
    out["srl_eqtls"] = eqtl_out

    # 4. Single-tissue sQTLs for SRL in key tissues (paginate if needed to get ALL sQTLs)
    sqtl_out = {}
    for tis in key_tissues:
        sdata = fetch_json(
            f"https://gtexportal.org/api/v2/association/singleTissueSqtl?gencodeId={gid}&tissueSiteDetailId={tis}&datasetId=gtex_v10&itemsPerPage=1000",
            cache_prefix=f"gtex_sqtl_{tis}",
        )["data"]
        # Group by phenotypeId (intron cluster!)
        by_pheno = {}
        for r in sdata:
            pid = r["phenotypeId"]
            by_pheno.setdefault(pid, []).append(r)
        tis_summary = {}
        print(f"\nGTEx v10 SRL sQTLs in {tis} (total rows={len(sdata)}, introns={len(by_pheno)}):")
        for pid, rows in sorted(by_pheno.items()):
            rows_s = sorted(rows, key=lambda x: x["pValue"])
            lead = rows_s[0]
            key_hits = {}
            for idx, r in enumerate(rows_s, 1):
                if r.get("snpId") in ("rs58255304", "rs9924822", "rs889807", "rs13334970", "rs9932378"):
                    key_hits[r["snpId"]] = {"rank": idx, "pValue": r["pValue"], "nes": r["nes"], "variantId": r["variantId"]}
            tis_summary[pid] = {
                "n_variants": len(rows_s),
                "lead": {"snpId": lead["snpId"], "variantId": lead["variantId"], "pValue": lead["pValue"], "nes": lead["nes"]},
                "key_variants": key_hits,
                "top5": [{"snpId": r["snpId"], "pValue": r["pValue"], "nes": r["nes"]} for r in rows_s[:5]],
            }
            print(f"  Intron {pid}: n={len(rows_s)} | LEAD={lead['snpId']} (p={lead['pValue']:.2e}, NES={lead['nes']:+.3f})")
            for k, v in key_hits.items():
                print(f"      {k:12s}: rank={v['rank']:3d}/{len(rows_s)} p={v['pValue']:.2e} NES={v['nes']:+.3f}")
        sqtl_out[tis] = tis_summary
    out["srl_sqtls"] = sqtl_out

    # 5. RED TEAM: Cross-gene, all-tissue eQTL & sQTL pleiotropy for rs58255304 (chr16_4206754_TC_T_b38) and rs9924822!
    pleio = {}
    for label, vid in [("rs58255304", "chr16_4206754_TC_T_b38"), ("rs9924822", "chr16_4207379_G_C_b38")]:
        # First verify rs9924822 exact GTEx variantId
        vmeta = fetch_json(f"https://gtexportal.org/api/v2/dataset/variant?snpId={label}&datasetId=gtex_v10", cache_prefix=f"gtex_vmeta_{label}")["data"]
        if vmeta:
            vid = vmeta[0]["variantId"]
        eq_all = fetch_json(
            f"https://gtexportal.org/api/v2/association/singleTissueEqtl?variantId={vid}&datasetId=gtex_v10&itemsPerPage=500",
            cache_prefix=f"gtex_pleio_eqtl_{label}",
        )["data"]
        sq_all = fetch_json(
            f"https://gtexportal.org/api/v2/association/singleTissueSqtl?variantId={vid}&datasetId=gtex_v10&itemsPerPage=500",
            cache_prefix=f"gtex_pleio_sqtl_{label}",
        )["data"]
        eq_genes = {}
        for r in eq_all:
            g = r["geneSymbol"]
            eq_genes.setdefault(g, []).append((r["tissueSiteDetailId"], r["pValue"], r["nes"]))
        sq_genes = {}
        for r in sq_all:
            g = r["geneSymbol"]
            sq_genes.setdefault(g, []).append((r["tissueSiteDetailId"], r["phenotypeId"], r["pValue"], r["nes"]))
        print(f"\nRED TEAM Cross-Gene Pleiotropy in GTEx v10 for {label} ({vid}):")
        print(f"  eQTL genes ({len(eq_genes)}):")
        for g, lst in sorted(eq_genes.items(), key=lambda kv: min(x[1] for x in kv[1])):
            best = min(lst, key=lambda x: x[1])
            print(f"    {g:15s}: {len(lst):2d} tissues | best={best[0]} p={best[1]:.2e} NES={best[2]:+.3f}")
        print(f"  sQTL genes ({len(sq_genes)}):")
        for g, lst in sorted(sq_genes.items(), key=lambda kv: min(x[2] for x in kv[1])):
            best = min(lst, key=lambda x: x[2])
            print(f"    {g:15s}: {len(lst):2d} tissue-introns | best={best[0]} {best[1]} p={best[2]:.2e} NES={best[3]:+.3f}")
        pleio[label] = {
            "variantId": vid,
            "eqtl_by_gene": {g: sorted(lst, key=lambda x: x[1])[:5] for g, lst in eq_genes.items()},
            "sqtl_by_gene": {g: sorted(lst, key=lambda x: x[2])[:5] for g, lst in sq_genes.items()},
        }
    out["cross_gene_pleiotropy"] = pleio
    return out


# ---------------------------------------------------------------------------
# MODULE 4: RED TEAM — LD Structure, Open Targets Credible Sets, Coloc, Discordant pQTLs, PheWAS
# ---------------------------------------------------------------------------
def run_module4_redteam():
    print("\n" + "=" * 80)
    print("MODULE 4: RED TEAM — LD, FINE-MAPPING, COLOC, DISCORDANT pQTLs & PheWAS (ev-traits)")
    print("=" * 80)
    out = {}

    # 1. Ensembl LD for rs58255304 across 1000G EUR, AFR, EAS, SAS!
    ld_out = {}
    pops = ["1000GENOMES:phase_3:EUR", "1000GENOMES:phase_3:AFR", "1000GENOMES:phase_3:EAS", "1000GENOMES:phase_3:SAS"]
    for pop in pops:
        short_pop = pop.split(":")[-1]
        try:
            ld = fetch_json(
                f"https://rest.ensembl.org/ld/human/rs58255304/{pop}?r2=0.5&window_size=200",
                cache_prefix=f"ens_ld_{short_pop}",
            )
            ld_sorted = sorted(ld, key=lambda x: float(x["r2"]), reverse=True)
            high_ld = [x for x in ld_sorted if float(x["r2"]) >= 0.8]
            ld_out[short_pop] = {
                "n_r2_ge_0.5": len(ld_sorted),
                "n_r2_ge_0.8": len(high_ld),
                "n_r2_ge_0.9": sum(1 for x in ld_sorted if float(x["r2"]) >= 0.9),
                "n_r2_ge_0.95": sum(1 for x in ld_sorted if float(x["r2"]) >= 0.95),
                "top25": ld_sorted[:25],
            }
            print(f"\nEnsembl 1000G {short_pop} LD with rs58255304: r2>=0.5: {len(ld_sorted)}, r2>=0.8: {len(high_ld)}, r2>=0.9: {ld_out[short_pop]['n_r2_ge_0.9']}, r2>=0.95: {ld_out[short_pop]['n_r2_ge_0.95']}")
            # Show key proxies
            key_set = {"rs9924822", "rs889807", "rs13334970", "rs9932378", "rs201805957"}
            for x in ld_sorted[:15]:
                tag = " <<<" if x["variation2"] in key_set else ""
                print(f"  {x['variation2']:14s} r2={float(x['r2']):.4f} D'={float(x['d_prime']):.4f}{tag}")
            # Also check any key variants below top 15
            for x in ld_sorted[15:]:
                if x["variation2"] in key_set:
                    print(f"  {x['variation2']:14s} r2={float(x['r2']):.4f} D'={float(x['d_prime']):.4f} <<<")
        except Exception as e:
            print(f"LD error {short_pop}: {e}")

    # Pairwise LD specifically between rs58255304 and key variants (even if r2 < 0.5!)
    pairwise_ld = {}
    for target_rs in ["rs9924822", "rs889807", "rs13334970", "rs9932378", "rs201805957"]:
        pairwise_ld[target_rs] = {}
        try:
            pw = fetch_json(
                f"https://rest.ensembl.org/ld/human/pairwise/rs58255304/{target_rs}",
                cache_prefix=f"ens_ld_pw_{target_rs}",
            )
            for row in pw:
                pn = row["population_name"]
                if pn in pops:
                    pairwise_ld[target_rs][pn.split(":")[-1]] = {"r2": float(row["r2"]), "d_prime": float(row["d_prime"])}
        except Exception as e:
            pairwise_ld[target_rs]["error"] = str(e)
    print("\nPairwise LD (r2 / D') with rs58255304 across 1000G superpopulations:")
    for rs, d in pairwise_ld.items():
        print(f"  {rs:14s}: {d}")
    out["ld_proxies"] = ld_out
    out["pairwise_ld"] = pairwise_ld

    # 2. Open Targets Platform v4 GraphQL: Variant rs58255304, rs9924822, rs889807, rs201805957
    OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"

    q_ot_var = """
    query VarCS($vid: String!) {
      variant(variantId: $vid) {
        id rsIds chromosome position referenceAllele alternateAllele
        mostSevereConsequence { id label }
        transcriptConsequences {
          target { id approvedSymbol }
          transcriptId isEnsemblCanonical
          variantConsequences { label }
          aminoAcidChange
        }
        credibleSets(page: { index: 0, size: 100 }) {
          count
          rows {
            studyLocusId
            studyId
            studyType
            beta
            standardError
            pValueMantissa
            pValueExponent
            effectAlleleFrequencyFromSource
            sampleSize
            finemappingMethod
            confidence
            qtlGeneId
            variant { id rsIds }
            study {
              id
              traitFromSource
              projectId
              publicationFirstAuthor
              publicationDate
              pubmedId
              nSamples
              nCases
              biosample { biosampleId biosampleName }
            }
            locus(page: { index: 0, size: 30 }) {
              count
              rows {
                variant { id rsIds position }
                posteriorProbability
                pValueMantissa
                pValueExponent
                beta
                r2Overall
              }
            }
            l2GPredictions(page: { index: 0, size: 5 }) {
              rows {
                target { id approvedSymbol }
                score
              }
            }
            colocalisation(page: { index: 0, size: 30 }) {
              count
              rows {
                h3 h4 clpp numberColocalisingVariants
                colocalisationMethod
                otherStudyLocus {
                  studyLocusId studyId studyType qtlGeneId
                  variant { id rsIds }
                  study { traitFromSource projectId biosample { biosampleName } }
                }
              }
            }
          }
        }
      }
    }
    """

    ot_vars = {}
    for label, vid in [
        ("rs58255304", "16_4206754_TC_T"),
        ("rs9924822", "16_4207379_G_C"),
        ("rs889807", "16_4215935_G_A"),
    ]:
        # Verify exact OT variant ID via Ensembl coordinates if needed
        try:
            res = post_graphql(OT_URL, q_ot_var, {"vid": vid}, cache_prefix=f"ot_var_{label}")["data"]["variant"]
            if res is None:
                print(f"OT variant {label} ({vid}) returned None!")
                continue
            ot_vars[label] = res
            cs_rows = res["credibleSets"]["rows"]
            print(f"\nOpen Targets v4 for {label} ({vid}): total credible sets = {res['credibleSets']['count']} (fetched {len(cs_rows)})")
            gwas_cs = [r for r in cs_rows if r["studyType"] == "gwas"]
            qtl_cs = [r for r in cs_rows if r["studyType"] != "gwas"]
            print(f"  GWAS credible sets: {len(gwas_cs)} | QTL credible sets: {len(qtl_cs)}")
            for r in gwas_cs[:25]:
                st = r["study"] or {}
                # Find this variant's PIP in the locus
                my_pip = None
                top_v = None
                lrows = sorted(r["locus"]["rows"], key=lambda x: x["posteriorProbability"] or 0, reverse=True)
                if lrows:
                    top_v = f"{lrows[0]['variant']['rsIds']} (PIP={lrows[0]['posteriorProbability']:.3f})"
                for lr in lrows:
                    if lr["variant"]["id"] == vid:
                        my_pip = lr["posteriorProbability"]
                l2g = [(x["target"]["approvedSymbol"], round(x["score"], 3)) for x in r["l2GPredictions"]["rows"]]
                print(f"    [GWAS] {r['studyId']:25s} | {str(st.get('traitFromSource'))[:48]:48s} | beta={r['beta']} p={r['pValueMantissa']}e{r['pValueExponent']} | CS_size={r['locus']['count']} | my_PIP={my_pip} | top={top_v} | L2G={l2g[:3]}")
            # Summarize QTL credible sets (especially pqtl and sqtl/eqtl)
            pqtl_cs = [r for r in qtl_cs if r["studyType"] == "pqtl"]
            print(f"  pQTL credible sets ({len(pqtl_cs)}):")
            for r in pqtl_cs:
                st = r["study"] or {}
                print(f"    [pQTL] {r['studyId']:30s} | proj={st.get('projectId')} | gene={r['qtlGeneId']} | lead={r['variant']['rsIds']} | beta={r['beta']} p={r['pValueMantissa']}e{r['pValueExponent']} | CS_size={r['locus']['count']}")
        except Exception as e:
            print(f"OT error for {label} ({vid}): {e}")

    # Check exact coordinates for rs889807 and rs201805957 and query Open Targets for them!
    for label in ["rs889807", "rs201805957"]:
        ev = fetch_json(f"https://rest.ensembl.org/variation/human/{label}", cache_prefix=f"ens_var_ot_{label}")
        m = [x for x in ev.get("mappings", []) if x.get("coord_system") == "chromosome" and x.get("seq_region_name") == "16"][0]
        alleles = m["allele_string"].split("/")
        # Try both allele orders just in case
        for alt in alleles[1:]:
            vid = f"16_{m['start']}_{alleles[0]}_{alt}"
            if label in ot_vars and ot_vars[label]:
                break
            try:
                res = post_graphql(OT_URL, q_ot_var, {"vid": vid}, cache_prefix=f"ot_var_{label}_{vid}")["data"]["variant"]
                if res:
                    ot_vars[label] = res
                    print(f"\nOpen Targets v4 for {label} ({vid}): total credible sets = {res['credibleSets']['count']}")
                    for r in res["credibleSets"]["rows"][:15]:
                        st = r["study"] or {}
                        print(f"    [{r['studyType']:4s}] {r['studyId']:28s} | {str(st.get('traitFromSource'))[:45]:45s} | beta={r['beta']} p={r['pValueMantissa']}e{r['pValueExponent']} | lead={r['variant']['rsIds']} | CS={r['locus']['count']}")
            except Exception as e:
                print(f"  OT lookup {label} {vid}: {e}")

    # 3. Query Open Targets for TARGET ENSG00000185739 (SRL): ALL GWAS credible sets, pQTLs, associatedDiseases, mousePhenotypes!
    q_ot_target = """
    {
      target(ensemblId: "ENSG00000185739") {
        id approvedSymbol approvedName
        geneticConstraint { constraintType exp obs oe oeLower oeUpper score upperBin }
        mousePhenotypes {
          modelPhenotypeLabel modelPhenotypeClasses { label }
          biologicalModels { allelicComposition geneticBackground }
        }
        associatedDiseases(page: { index: 0, size: 30 }) {
          count
          rows {
            disease { id name }
            score
            datatypeScores { id score }
          }
        }
        credibleSets(page: { index: 0, size: 100 }) {
          count
          rows {
            studyLocusId studyId studyType beta standardError pValueMantissa pValueExponent
            sampleSize finemappingMethod qtlGeneId
            variant { id rsIds position }
            study { id traitFromSource projectId publicationFirstAuthor publicationDate nSamples nCases }
            locus(page: { index: 0, size: 15 }) {
              count
              rows { variant { id rsIds } posteriorProbability beta pValueMantissa pValueExponent }
            }
            l2GPredictions(page: { index: 0, size: 4 }) {
              rows { target { approvedSymbol } score }
            }
          }
        }
      }
    }
    """
    ot_target = post_graphql(OT_URL, q_ot_target, cache_prefix="ot_target_srl")["data"]["target"]
    print(f"\n--- OPEN TARGETS TARGET SUMMARY FOR SRL (ENSG00000185739) ---")
    print(f"  Associated diseases count: {ot_target['associatedDiseases']['count']}")
    for d in ot_target["associatedDiseases"]["rows"][:15]:
        dts = {x["id"]: round(x["score"], 3) for x in d["datatypeScores"]}
        print(f"    {d['disease']['name'][:50]:50s} score={d['score']:.3f} {dts}")
    print(f"\n  SRL Target Credible Sets count: {ot_target['credibleSets']['count']} (fetched {len(ot_target['credibleSets']['rows'])})")
    for r in ot_target["credibleSets"]["rows"]:
        st = r["study"] or {}
        l2g = [(x["target"]["approvedSymbol"], round(x["score"], 3)) for x in r["l2GPredictions"]["rows"]]
        # Check if rs58255304 is in the locus
        fs_pip = None
        for lr in r["locus"]["rows"]:
            if lr["variant"]["id"] == "16_4206754_TC_T":
                fs_pip = lr["posteriorProbability"]
        print(f"    [{r['studyType']:4s}] {r['studyId']:25s} | {str(st.get('traitFromSource'))[:42]:42s} | lead={r['variant']['rsIds']} | beta={r['beta']} p={r['pValueMantissa']}e{r['pValueExponent']} | CS={r['locus']['count']} | fs_PIP={fs_pip} | L2G={l2g[:2]}")

    # 4. Also check ALL pQTLs for SRL directly via Open Targets study search / credibleSets on target!
    # Wait: target.credibleSets only returns GWAS credible sets linked by L2G. To get ALL pQTL/eQTL/sQTL credible sets where qtlGeneId == ENSG00000185739, query credibleSets root!
    q_ot_qtls = """
    {
      credibleSets(
        studyTypes: [pqtl, sqtl, eqtl]
        regions: ["16:4150000-4270000"]
        page: { index: 0, size: 100 }
      ) {
        count
        rows {
          studyLocusId studyId studyType qtlGeneId beta standardError pValueMantissa pValueExponent
          variant { id rsIds position referenceAllele alternateAllele }
          study { id projectId traitFromSource biosample { biosampleName } nSamples }
          locus(page: { index: 0, size: 5 }) { count }
        }
      }
    }
    """
    try:
        ot_region_qtls = post_graphql(OT_URL, q_ot_qtls, cache_prefix="ot_region_qtls")["data"]["credibleSets"]
        print(f"\n--- OPEN TARGETS REGION QTLs (chr16:4.15-4.27Mb): total={ot_region_qtls['count']} ---")
        pqtls = [r for r in ot_region_qtls["rows"] if r["studyType"] == "pqtl" and r["qtlGeneId"] == "ENSG00000185739"]
        print(f"  SRL pQTL credible sets found ({len(pqtls)}):")
        for r in pqtls:
            st = r["study"] or {}
            v = r["variant"]
            print(f"    {r['studyId']:35s} proj={st.get('projectId')} N={st.get('nSamples')} | lead={v['id']} ({v['rsIds']}) | beta={r['beta']} SE={r['standardError']} p={r['pValueMantissa']}e{r['pValueExponent']} | CS={r['locus']['count']}")
        out["ot_srl_pqtls"] = pqtls
    except Exception as e:
        print(f"OT region QTLs query note: {e}")

    # 5. Also query ALL GWAS credible sets in chr16:4.15-4.27Mb (to catch neighboring genes like TFAP4, GLIS2, PAM16, DNAJA3, CORO7!)
    q_ot_gwas_reg = """
    {
      credibleSets(
        studyTypes: [gwas]
        regions: ["16:4180000-4250000"]
        page: { index: 0, size: 100 }
      ) {
        count
        rows {
          studyLocusId studyId studyType beta standardError pValueMantissa pValueExponent sampleSize
          variant { id rsIds position }
          study { id traitFromSource projectId publicationFirstAuthor publicationDate nSamples nCases }
          locus(page: { index: 0, size: 25 }) {
            count
            rows { variant { id rsIds } posteriorProbability r2Overall }
          }
          l2GPredictions(page: { index: 0, size: 4 }) {
            rows { target { approvedSymbol } score }
          }
          colocalisation(page: { index: 0, size: 15 }) {
            count
            rows {
              h4 clpp
              otherStudyLocus {
                studyId studyType qtlGeneId
                variant { id rsIds }
                study { traitFromSource projectId biosample { biosampleName } }
              }
            }
          }
        }
      }
    }
    """
    try:
        ot_reg_gwas = post_graphql(OT_URL, q_ot_gwas_reg, cache_prefix="ot_region_gwas")["data"]["credibleSets"]
        print(f"\n--- OPEN TARGETS REGION GWAS CREDIBLE SETS (chr16:4.18-4.25Mb): total={ot_reg_gwas['count']} ---")
        for r in ot_reg_gwas["rows"]:
            st = r["study"] or {}
            l2g = [(x["target"]["approvedSymbol"], round(x["score"], 3)) for x in r["l2GPredictions"]["rows"]]
            fs_row = [lr for lr in r["locus"]["rows"] if lr["variant"]["id"] == "16_4206754_TC_T"]
            fs_pip = fs_row[0]["posteriorProbability"] if fs_row else None
            # Check top colocalisations with H4 >= 0.5
            colocs = [
                f"{c['otherStudyLocus']['studyType']}:{c['otherStudyLocus'].get('qtlGeneId') or c['otherStudyLocus']['studyId']}({(c['otherStudyLocus']['study'].get('biosample') or {}).get('biosampleName','')[:15]}) H4={c['h4']:.3f}"
                for c in (r.get("colocalisation") or {}).get("rows", [])
                if (c.get("h4") or 0) >= 0.5
            ]
            print(f"  {r['studyId']:25s} | {str(st.get('traitFromSource'))[:40]:40s} | lead={r['variant']['rsIds']} ({r['variant']['position']}) | beta={r['beta']} p={r['pValueMantissa']}e{r['pValueExponent']} | CS={r['locus']['count']} | fs_PIP={fs_pip} | L2G={l2g[:2]}")
            if colocs:
                print(f"      coloc(H4>=0.5): {colocs[:4]}")
        out["ot_region_gwas"] = ot_reg_gwas["rows"]
    except Exception as e:
        print(f"OT region GWAS query note: {e}")

    out["ot_variants"] = {
        k: {
            "id": v["id"],
            "rsIds": v["rsIds"],
            "mostSevereConsequence": v["mostSevereConsequence"],
            "credibleSets_count": v["credibleSets"]["count"],
            "credibleSets": v["credibleSets"]["rows"],
        }
        for k, v in ot_vars.items()
    }
    out["ot_target_srl"] = ot_target
    return out


def main():
    results = {}
    m1, seq_ctx = run_module1_sequence()
    results["module1_sequence"] = m1
    results["module2_gnomad"] = run_module2_gnomad(seq_ctx)
    results["module3_gtex"] = run_module3_gtex()
    results["module4_redteam"] = run_module4_redteam()

    RESULTS_PATH.write_text(json.dumps(results, indent=2, default=str))
    print(f"\n[DONE] Saved full results to {RESULTS_PATH}")


if __name__ == "__main__":
    main()

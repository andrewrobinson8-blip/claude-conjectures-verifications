#!/usr/bin/env python3
"""
Decisive Open Follow-Up Research on Conjecture #281:
"A common human frameshift may reduce and shorten the long form of the muscle protein sarcalumenin"

Modules:
  1. Full SRL Long-Form Allelic Series & Un-Bypassable Knockout (rs201805957 p.Q176*) Audit
     (gnomAD v4.1 GraphQL, GRCh38 independent 932-aa / 857-aa translation, HWE, 1000G LD & SAS phase)
  2. Multi-Database Phenotype, ECG, Clinical & Proteomics Allelic-Series Test + Power Analysis
     (Open Targets v4, GWAS Catalog v2, EBI Harmonised Tabix [Genes & Health WES, AF 2.2M, QT 105k,
      MVP HR, Tadros HCM], Pan-UKB S3 Tabix [EUR/CSA QRS, Pulse Rate, ECG HR, Ventricular Rate, AF, HF, HCM],
      UKB-TOPMed PheWeb, Biobank Japan PheWeb, GTEx v10, analytical power calculations)
  3. Cross-Species Evolutionary Conservation across Vertebrates/Mammals/Primates + Bypass 5'SS Conservation
     (Ensembl Compara orthologs, true long-isoform transcript selection, exact affine-gap NW alignment,
      codon-aligned Nei-Gojobori dN/dS, D+E acidic charge density, Ensembl EPO primate+mammal 5'SS scoring)
  4. Public Tissue Proteomics & Splicing Audit
     (Exact tryptic/Lys-C/chymotryptic digest of all 4 isoform junctions, EBI Proteins Proteomics API
      [PeptideAtlas/MassIVE/PRIDE/MaxQB/CPTAC] for Q86TD4, I3L4D6, A0ACP2B1M9, A0ACP2DBB1, PRIDE Archive,
      GTEx v10 striated muscle / cardiac junction stoichiometry)

All live API responses and Tabix index files are cached under data/c281_followup/.
Structured outputs are written to data/c281_followup/c281_followup_results.json.
"""

import gzip
import hashlib
import json
import math
import re
import struct
import sys
import time
import urllib.parse
from pathlib import Path

import numpy as np
import requests
from Bio.Align import PairwiseAligner, substitution_matrices
from scipy import stats

WORKSPACE = Path(__file__).resolve().parent.parent
CACHE_DIR = WORKSPACE / "data" / "c281_followup"
CACHE_DIR.mkdir(parents=True, exist_ok=True)
OUT_JSON = CACHE_DIR / "c281_followup_results.json"

GNOMAD_URL = "https://gnomad.broadinstitute.org/api"
OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"
ENSEMBL_URL = "https://rest.ensembl.org"
GTEX_URL = "https://gtexportal.org/api/v2"

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "Python-c281-followup/1.0"})

# ---------------------------------------------------------------------------
# Caching HTTP / GraphQL / Tabix Helpers
# ---------------------------------------------------------------------------
def _cache_path(prefix: str, key: str, ext: str = ".json") -> Path:
    h = hashlib.sha256(key.encode("utf-8")).hexdigest()[:20]
    return CACHE_DIR / f"{prefix}_{h}{ext}"


def fetch_json(url: str, headers=None, prefix="get", retries=3, timeout=30, allow_404=False):
    cp = _cache_path(prefix, url, ".json")
    if cp.exists():
        return json.loads(cp.read_text())
    hdrs = {"Accept": "application/json"}
    if headers:
        hdrs.update(headers)
    last_err = None
    for attempt in range(retries):
        try:
            r = SESSION.get(url, headers=hdrs, timeout=timeout)
            if allow_404 and r.status_code in (400, 404):
                obj = {"_status": r.status_code, "_text": r.text[:300]}
                cp.write_text(json.dumps(obj))
                return obj
            if r.status_code == 429:
                wait = float(r.headers.get("Retry-After", 2.0 * (attempt + 1)))
                time.sleep(min(wait, 10.0))
                continue
            r.raise_for_status()
            data = r.json() if r.text.strip() else None
            cp.write_text(json.dumps(data))
            return data
        except Exception as e:
            last_err = e
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"GET JSON failed for {url}: {last_err}")


def fetch_text(url: str, headers=None, prefix="txt", retries=3, timeout=30):
    cp = _cache_path(prefix, url, ".txt")
    if cp.exists():
        return cp.read_text()
    last_err = None
    for attempt in range(retries):
        try:
            r = SESSION.get(url, headers=headers or {}, timeout=timeout)
            if r.status_code == 429:
                time.sleep(min(float(r.headers.get("Retry-After", 3.0)), 10.0))
                continue
            r.raise_for_status()
            cp.write_text(r.text)
            return r.text
        except Exception as e:
            last_err = e
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"GET text failed for {url}: {last_err}")


def post_graphql(url: str, query: str, variables=None, prefix="gql", retries=6, timeout=45):
    payload = {"query": query, "variables": variables or {}}
    key = url + "|" + json.dumps(payload, sort_keys=True)
    cp = _cache_path(prefix, key, ".json")
    if cp.exists():
        return json.loads(cp.read_text())
    last_err = None
    for attempt in range(retries):
        try:
            r = SESSION.post(url, json=payload, timeout=timeout)
            if r.status_code == 429:
                wait = float(r.headers.get("Retry-After", 6.0 * (attempt + 1)))
                last_err = f"HTTP 429 rate-limited (attempt {attempt + 1})"
                time.sleep(min(wait, 35.0))
                continue
            r.raise_for_status()
            data = r.json()
            if "errors" in data and not data.get("data"):
                raise RuntimeError(f"GraphQL error: {data['errors']}")
            cp.write_text(json.dumps(data))
            time.sleep(0.5)
            return data
        except Exception as e:
            last_err = e
            time.sleep(2.5 * (attempt + 1))
    raise RuntimeError(f"GraphQL failed for {url}: {last_err}")


# ---------------------------------------------------------------------------
# Pure-Python HTTP-Range Tabix + BGZF Query Engine
# ---------------------------------------------------------------------------
def parse_tbi(tbi_bytes: bytes):
    raw = gzip.decompress(tbi_bytes)
    pos = 0
    if raw[:4] != b"TBI\x01":
        raise ValueError(f"Invalid TBI magic: {raw[:4]!r}")
    pos += 4
    n_ref, fmt, col_seq, col_beg, col_end, meta, skip, l_nm = struct.unpack_from("<8i", raw, pos)
    pos += 32
    names = [n.decode("utf-8") for n in raw[pos : pos + l_nm].split(b"\x00") if n]
    pos += l_nm
    refs = {}
    for name in names:
        (n_bin,) = struct.unpack_from("<i", raw, pos)
        pos += 4
        bin_map = {}
        for _ in range(n_bin):
            b_id, n_chunk = struct.unpack_from("<Ii", raw, pos)
            pos += 8
            chunks = [struct.unpack_from("<QQ", raw, pos + 16 * j) for j in range(n_chunk)]
            pos += 16 * n_chunk
            bin_map[b_id] = chunks
        (n_intv,) = struct.unpack_from("<i", raw, pos)
        pos += 4
        intvs = struct.unpack_from(f"<{n_intv}Q", raw, pos)
        pos += 8 * n_intv
        refs[name] = (bin_map, intvs)
    return {"col_seq": col_seq, "col_beg": col_beg, "col_end": col_end, "meta": chr(meta), "skip": skip, "refs": refs}


def read_bgzf_window(url: str, start_coff: int, nbytes: int = 262144, retries: int = 4) -> str:
    last_err = None
    for attempt in range(retries):
        try:
            r = requests.get(
                url,
                headers={"Range": f"bytes={start_coff}-{start_coff + nbytes}", "User-Agent": "Python-c281-followup/1.0", "Connection": "close"},
                timeout=45,
            )
            r.raise_for_status()
            data = r.content
            break
        except Exception as e:
            last_err = e
            time.sleep(1.5 * (attempt + 1))
    else:
        raise RuntimeError(f"BGZF range fetch failed for {url}: {last_err}")
    out = bytearray()
    i = 0
    while i + 18 <= len(data):
        if data[i] != 0x1F or data[i + 1] != 0x8B:
            break
        xlen = struct.unpack_from("<H", data, i + 10)[0]
        bsize = None
        sub = i + 12
        while sub + 4 <= i + 12 + xlen:
            si1, si2, slen = struct.unpack_from("<BBH", data, sub)
            if si1 == 66 and si2 == 67 and slen == 2:
                bsize = struct.unpack_from("<H", data, sub + 4)[0] + 1
                break
            sub += 4 + slen
        if not bsize or i + bsize > len(data):
            break
        out.extend(gzip.decompress(data[i : i + bsize]))
        i += bsize
    return out.decode("utf-8", errors="replace")


def query_remote_tabix_region(data_url: str, tbi_url: str, chrom: str, start_1b: int, end_1b: int, tag: str, window_bytes: int = 262144):
    cp_res = CACHE_DIR / f"tabix_res_{tag}_{chrom}_{start_1b}_{end_1b}.json"
    if cp_res.exists():
        d = json.loads(cp_res.read_text())
        return d["header"], d["rows"]
    tbi_path = CACHE_DIR / f"tbi_{tag}.tbi"
    if not tbi_path.exists() or tbi_path.read_bytes()[:2] != b"\x1f\x8b":
        r = SESSION.get(tbi_url, timeout=40)
        r.raise_for_status()
        tbi_path.write_bytes(r.content)
    tbi = parse_tbi(tbi_path.read_bytes())
    hdr_txt = read_bgzf_window(data_url, 0, 65536)
    hdr_lines = [l for l in hdr_txt.splitlines() if l]
    header = hdr_lines[0].split("\t")
    ckey = chrom if chrom in tbi["refs"] else (f"chr{chrom}" if f"chr{chrom}" in tbi["refs"] else chrom.lstrip("chr"))
    if ckey not in tbi["refs"]:
        raise KeyError(f"Chrom {chrom} not in TBI refs {list(tbi['refs'].keys())[:5]}")
    _, intvs = tbi["refs"][ckey]
    idx_i = max(0, (start_1b - 1) >> 14)
    coff = (intvs[idx_i] >> 16) if idx_i < len(intvs) else 0
    txt = read_bgzf_window(data_url, coff, window_bytes)
    c_seq = tbi["col_seq"] - 1
    c_beg = tbi["col_beg"] - 1
    rows = []
    for line in txt.splitlines():
        if not line or line.startswith(tbi["meta"]) or line == hdr_lines[0]:
            continue
        parts = line.split("\t")
        if len(parts) <= max(c_seq, c_beg) or parts[c_seq] != ckey:
            continue
        try:
            bp = int(parts[c_beg])
        except ValueError:
            continue
        if start_1b <= bp <= end_1b:
            rows.append(dict(zip(header, parts)))
    cp_res.write_text(json.dumps({"header": header, "rows": rows}))
    return header, rows


# ---------------------------------------------------------------------------
# Sequence, Translation, HWE & Evolutionary Utilities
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


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def translate_cds(cds: str, stop_at_first: bool = True) -> str:
    cds = cds.upper()
    out = []
    for i in range(0, len(cds) - 2, 3):
        aa = CODON_TABLE.get(cds[i : i + 3], "X")
        if stop_at_first and aa == "*":
            break
        out.append(aa)
    return "".join(out)


def hwe_exact_p(obs_hets: int, obs_hom1: int, obs_hom2: int) -> float:
    """Wigginton et al. (2005) AJHG exact HWE test."""
    if obs_hets < 0 or obs_hom1 < 0 or obs_hom2 < 0:
        return float("nan")
    obs_homc = max(obs_hom1, obs_hom2)
    obs_homr = min(obs_hom1, obs_hom2)
    rare = 2 * obs_homr + obs_hets
    n = obs_hets + obs_homc + obs_homr
    if n == 0 or rare == 0 or rare == 2 * n:
        return 1.0
    probs = [0.0] * (rare + 1)
    mid = int(rare * (2 * n - rare) / (2 * n))
    if (rare % 2) != (mid % 2):
        mid += 1
    probs[mid] = 1.0
    curr_hets = mid
    curr_homr = (rare - mid) // 2
    curr_homc = n - curr_hets - curr_homr
    c_h, c_r, c_c = curr_hets, curr_homr, curr_homc
    while c_h > 1:
        probs[c_h - 2] = probs[c_h] * c_h * (c_h - 1.0) / (4.0 * (c_r + 1.0) * (c_c + 1.0))
        c_h -= 2
        c_r += 1
        c_c += 1
    c_h, c_r, c_c = curr_hets, curr_homr, curr_homc
    while c_h <= rare - 2:
        probs[c_h + 2] = probs[c_h] * 4.0 * c_r * c_c / ((c_h + 2.0) * (c_h + 1.0))
        c_h += 2
        c_r -= 1
        c_c -= 1
    tot = sum(probs)
    p_obs = probs[obs_hets]
    return min(1.0, sum(p for p in probs if p <= p_obs * (1.0 + 1e-12)) / tot)


_B62_MAT = substitution_matrices.load("BLOSUM62")
_ALIGNER = PairwiseAligner()
_ALIGNER.mode = "global"
_ALIGNER.substitution_matrix = _B62_MAT
_ALIGNER.open_gap_score = -10.0
_ALIGNER.extend_gap_score = -1.0


def nw_align_proteins(s1: str, s2: str):
    """Exact C-accelerated Gotoh affine-gap global alignment using BLOSUM62 (Biopython)."""
    # Replace non-standard amino acids (e.g. U/O/B/Z) with X for BLOSUM62 compatibility
    valid = set(_B62_MAT.alphabet)
    c1 = "".join(c if c in valid else "X" for c in s1)
    c2 = "".join(c if c in valid else "X" for c in s2)
    aln = _ALIGNER.align(c1, c2)[0]
    return aln[0], aln[1]


# Precompute Nei-Gojobori synonymous/nonsynonymous site fractions for each sense codon
_NG_SITES = {}
for _c, _aa in CODON_TABLE.items():
    if _aa == "*":
        continue
    s_tot = 0.0
    for _pos in range(3):
        syn = 0
        nonstop = 0
        for _b in "ACGT":
            if _b == _c[_pos]:
                continue
            _nc = _c[:_pos] + _b + _c[_pos + 1 :]
            _naa = CODON_TABLE[_nc]
            if _naa == "*":
                continue
            nonstop += 1
            if _naa == _aa:
                syn += 1
        if nonstop > 0:
            s_tot += syn / nonstop
    _NG_SITES[_c] = (s_tot, 3.0 - s_tot)


def _ng_diff(c1: str, c2: str):
    """Exact Nei-Gojobori (1986) synonymous & nonsynonymous differences between two sense codons."""
    if c1 == c2:
        return 0.0, 0.0
    diffs = [i for i in range(3) if c1[i] != c2[i]]
    if len(diffs) == 1:
        return (1.0, 0.0) if CODON_TABLE[c1] == CODON_TABLE[c2] else (0.0, 1.0)
    # Enumerate all shortest nucleotide paths (2 for 2 diffs, 6 for 3 diffs)
    from itertools import permutations
    s_sum, n_sum, valid_paths = 0.0, 0.0, 0
    for perm in permutations(diffs):
        cur = c1
        ps, pn = 0.0, 0.0
        ok = True
        for p in perm:
            nxt = cur[:p] + c2[p] + cur[p + 1 :]
            if CODON_TABLE[nxt] == "*":
                ok = False
                break
            if CODON_TABLE[nxt] == CODON_TABLE[cur]:
                ps += 1.0
            else:
                pn += 1.0
            cur = nxt
        if ok:
            s_sum += ps
            n_sum += pn
            valid_paths += 1
    if valid_paths == 0:
        return (0.0, float(len(diffs)))
    return s_sum / valid_paths, n_sum / valid_paths


def nei_gojobori_dnds(codon_pairs):
    """Compute Jukes-Cantor corrected Nei-Gojobori dN, dS, and dN/dS over sense codon pairs."""
    S, N, sd, nd = 0.0, 0.0, 0.0, 0.0
    n_codons = 0
    for c1, c2 in codon_pairs:
        if c1 not in _NG_SITES or c2 not in _NG_SITES:
            continue
        s1, n1 = _NG_SITES[c1]
        s2, n2 = _NG_SITES[c2]
        S += 0.5 * (s1 + s2)
        N += 0.5 * (n1 + n2)
        ds, dn = _ng_diff(c1, c2)
        sd += ds
        nd += dn
        n_codons += 1
    if S <= 0 or N <= 0 or n_codons < 10:
        return {"n_codons": n_codons, "pS": None, "pN": None, "dS": None, "dN": None, "dN_dS": None}
    pS = sd / S
    pN = nd / N
    dS = (-0.75 * math.log(1.0 - (4.0 / 3.0) * pS)) if pS < 0.74 else None
    dN = (-0.75 * math.log(1.0 - (4.0 / 3.0) * pN)) if pN < 0.74 else None
    omega = (dN / dS) if (dN is not None and dS is not None and dS > 1e-6) else None
    return {
        "n_codons": n_codons,
        "pS": round(pS, 5),
        "pN": round(pN, 5),
        "dS": round(dS, 5) if dS is not None else None,
        "dN": round(dN, 5) if dN is not None else None,
        "dN_dS": round(omega, 4) if omega is not None else None,
    }


# Shapiro & Senapathy (1987) human 5'SS consensus PWM (-3 to +6: MAG|GTRAGT)
# Rows: A, C, G, T percentages at positions -3,-2,-1,+1,+2,+3,+4,+5,+6
_SS5_FREQ = {
    "A": [33, 60,  8,  0,  0, 57, 71,  8, 16],
    "C": [37, 13,  3,  0,  0,  2,  8,  6, 15],
    "G": [18, 12, 80,100,  0, 39, 12, 81, 20],
    "T": [12, 15,  9,  0,100,  2,  9,  5, 49],
}
_SS5_MIN = sum(min(_SS5_FREQ[b][i] for b in "ACGT") for i in range(9))
_SS5_MAX = sum(max(_SS5_FREQ[b][i] for b in "ACGT") for i in range(9))
_U1_COMP = ["T", "G", "G", "T", "A", "A", "G", "T"]  # -2..+6 canonical complementary to U1 3'-GUCCAUUCA-5' -> 5'-AG|GTAAGT-3' (actually -3 C/A, -2 A, -1 G, +1 G, +2 T, +3 A, +4 A, +5 G, +6 T)


def score_5ss(nine_mer: str):
    """Shapiro-Senapathy PWM score (0-100), log-odds score (bits), and U1 base-pair count for 9-mer (-3..+6)."""
    s = nine_mer.upper().replace("U", "T")
    if len(s) != 9 or any(c not in "ACGT" for c in s):
        return {"seq": s, "is_gt": False, "shapiro_senapathy": None, "log_odds_bits": None, "u1_bp": None}
    raw = sum(_SS5_FREQ[s[i]][i] for i in range(9))
    ss_score = 100.0 * (raw - _SS5_MIN) / (_SS5_MAX - _SS5_MIN)
    # Log2-odds vs uniform 25% with Laplace pseudocount 0.5%
    lo = sum(math.log2((_SS5_FREQ[s[i]][i] + 0.5) / 25.5) for i in range(9))
    # U1 snRNA Watson-Crick matches across 9-mer (consensus C A G G T A A G T; at -3 C or A both common, canonical C)
    u1_cons = "CAGGTAAGT"
    u1_bp = sum(1 for a, b in zip(s, u1_cons) if a == b)
    return {
        "seq": f"{s[:3]}|{s[3:]}",
        "is_gt": s[3:5] == "GT",
        "shapiro_senapathy": round(ss_score, 2),
        "log_odds_bits": round(lo, 2),
        "u1_bp": u1_bp,
    }


# ===========================================================================
# MODULE 1: FULL SRL LONG-FORM ALLELIC SERIES & UN-BYPASSABLE KNOCKOUT AUDIT
# ===========================================================================
def run_module1():
    print("=" * 85)
    print("MODULE 1: FULL SRL LONG-FORM ALLELIC SERIES & UN-BYPASSABLE KNOCKOUT AUDIT")
    print("=" * 85)

    # 1.1 Fetch exact GRCh38 DNA sequence for Exon 1, Exon 2, and Exon 3..7 of ENST00000572111 / Q86TD4-1
    up_iso1_fa = fetch_text("https://rest.uniprot.org/uniprotkb/Q86TD4-1.fasta", prefix="upfa_Q86TD4_1")
    seq_932 = "".join(l.strip() for l in up_iso1_fa.splitlines() if not l.startswith(">"))
    up_iso2_fa = fetch_text("https://rest.uniprot.org/uniprotkb/Q86TD4-2.fasta", prefix="upfa_Q86TD4_2")
    seq_473 = "".join(l.strip() for l in up_iso2_fa.splitlines() if not l.startswith(">"))
    up_nmd_fa = fetch_text("https://rest.uniprot.org/uniprotkb/I3L4D6.fasta", prefix="upfa_I3L4D6")
    seq_486 = "".join(l.strip() for l in up_nmd_fa.splitlines() if not l.startswith(">"))
    ref_857_fa = fetch_text("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id=NP_001422369.1&rettype=fasta&retmode=text", prefix="ncbi_NP_001422369")
    seq_857 = "".join(l.strip() for l in ref_857_fa.splitlines() if not l.startswith(">"))

    # Fetch GRCh38 DNA around Exon 2 (4206600-4208200) and Exon 1 (4241980-4242100)
    dna_ex2_obj = fetch_json(f"{ENSEMBL_URL}/sequence/region/human/16:4206600..4208200:1", prefix="ens_dna_ex2")
    dna_ex2 = dna_ex2_obj["seq"]
    EX2_START = 4206600  # 1-based genomic coordinate of dna_ex2[0]

    dna_ex1_obj = fetch_json(f"{ENSEMBL_URL}/sequence/region/human/16:4241980..4242100:1", prefix="ens_dna_ex1")
    dna_ex1 = dna_ex1_obj["seq"]
    EX1_START = 4241980

    # Exon 1 coding bases: 4242007..4242067 (minus strand, 61 bp)
    ex1_cds = revcomp(dna_ex1[4242007 - EX1_START : 4242067 - EX1_START + 1])
    # Exon 2 full GRCh38 ref (5G): 4206727..4208104 (1378 bp, minus strand)
    ex2_plus_ref = dna_ex2[4206727 - EX2_START : 4208104 - EX2_START + 1]
    # Deletion allele (4G): remove 1 C at 4206755 (index 4206755 - 4206727 = 28)
    assert ex2_plus_ref[27:34] == "TCCCCCT", f"Unexpected rs58255304 motif: {ex2_plus_ref[27:34]}"
    ex2_plus_4g = ex2_plus_ref[:28] + ex2_plus_ref[29:]
    assert len(ex2_plus_4g) == 1377

    # Exon 2 bypass (4206953..4208104, 1152 bp)
    ex2_plus_bypass = dna_ex2[4206953 - EX2_START : 4208104 - EX2_START + 1]
    assert len(ex2_plus_bypass) == 1152

    # Verify translation of Exon 1 + Exon 2 (4G) matches Q86TD4-1 (differing ONLY at common haplotype missense rs9924822 p.N294S & rs9922726 p.S296A)!
    cds_ex1_ex2_4g = ex1_cds + revcomp(ex2_plus_4g)  # 61 + 1377 = 1438 bp -> 479 complete codons + 1 nt ("G")
    aa_ex1_ex2_4g = translate_cds(cds_ex1_ex2_4g, stop_at_first=False)
    diffs_vs_q86td4_1 = [(i + 1, aa_ex1_ex2_4g[i], seq_932[i]) for i in range(len(aa_ex1_ex2_4g)) if aa_ex1_ex2_4g[i] != seq_932[i]]
    assert diffs_vs_q86td4_1 == [(294, "N", "S"), (296, "S", "A")], f"Unexpected 4G diffs vs Q86TD4-1: {diffs_vs_q86td4_1}"
    # Verify bypass translation matches NP_001422369.1 with ZERO differences!
    cds_ex1_ex2_byp = ex1_cds + revcomp(ex2_plus_bypass)  # 61 + 1152 = 1213 bp -> 404 complete codons + 1 nt ("G")
    aa_ex1_ex2_byp = translate_cds(cds_ex1_ex2_byp, stop_at_first=False)
    assert seq_857.startswith(aa_ex1_ex2_byp), "Bypass translation mismatch with NP_001422369.1!"
    assert aa_ex1_ex2_4g[:404] == seq_857[:404]
    assert seq_932[479:] == seq_857[404:]  # Excised segment is EXACTLY seq_932[404:479] (1-based aa 405..479, 75 aa)!
    excised_75 = aa_ex1_ex2_4g[404:479]
    assert excised_75 == seq_932[404:479] and len(excised_75) == 75
    print(f"Verified 932-aa ({len(seq_932)}), 857-aa ({len(seq_857)}), 473-aa ({len(seq_473)}), 486-aa ({len(seq_486)})")
    print(f"  GRCh38-4G vs UniProt Q86TD4-1 diffs: {diffs_vs_q86td4_1} (rs9924822 p.N294S & rs9922726 p.S296A)")
    print(f"  Exact excised 75-aa (aa 405-479): {excised_75}")

    # Helper to classify ANY variant in chr16:4205400-4208600 in the 932-aa (4G) functional reading frame
    # Note: genomic coord g in 4206727..4208104 maps onto 4G-CDS index!
    # Wait: on plus strand, base 4206755 is deleted in 4G.
    # For any pos > 4206755: offset in revcomp(ex2_plus_4g) = 4208104 - pos; CDS_idx (0-based) = 61 + (4208104 - pos)
    # For any pos < 4206755: offset in revcomp(ex2_plus_4g) = (4208104 - pos) - 1; CDS_idx = 61 + (4208104 - pos) - 1
    def classify_in_932_frame(pos: int, ref: str, alt: str):
        # Special case: rs58255304 itself
        if pos == 4206754 and ref == "TC" and alt == "T":
            return ("frameshift_reference_rs58255304", "p.G470fs (GRCh38 5G ref -> 4G functional)", "bypassable", 470, pos - 4206953)
        # Essential splice sites (minus strand):
        # Exon 2 3'SS acceptor AG = chr16:4208105..4208106 (upstream of bypass -> UN-BYPASSABLE!)
        # Bypass 5'SS donor GT = chr16:4206951..4206952 (disrupts bypass only)
        # Full 5'SS donor GT = chr16:4206725..4206726 (downstream of bypass -> BYPASSABLE!)
        end_pos = pos + len(ref) - 1
        if not (end_pos < 4208105 or pos > 4208106):
            return ("splice_acceptor_exon2", "c.62-1/-2 (Exon 2 3'SS)", "un-bypassable", 21, pos - 4206953)
        if not (end_pos < 4206951 or pos > 4206952):
            return ("splice_donor_bypass_5ss", "Bypass 5'SS GT (4206953)", "bypass_site", 404, pos - 4206953)
        if not (end_pos < 4206725 or pos > 4206726):
            return ("splice_donor_full_exon2", "Full Exon 2 5'SS GT (4206727)", "bypassable", 480, pos - 4206953)
        # Inside Exon 2 coding sequence (4206727..4208104)?
        if end_pos < 4206727 or pos > 4208104:
            return ("non_coding_flank", "", "intronic", None, pos - 4206953)

        # Position relative to bypass 5'SS (4206953):
        # Minus strand transcription goes HIGH -> LOW (4208104 -> 4206727).
        # Bypass 5'SS cuts after 4206953, keeping 4206953..4208104 (1152 bp) and excising 4206727..4206952 (226 bp).
        # Therefore variants at pos >= 4206953 are RETAINED in the bypass transcript -> UN-BYPASSABLE!
        # Variants at pos <= 4206952 are EXCISED into the intron by bypass splicing -> BYPASSABLE!
        bypass_class = "un-bypassable" if pos >= 4206953 else "bypassable"
        dist_to_bypass = pos - 4206953  # positive = upstream (retained in bypass), negative = downstream (excised)

        # Indels
        if len(ref) != len(alt):
            delta = len(alt) - len(ref)
            # Compute approximate codon in 932-aa frame
            cds_i = 61 + (4208104 - pos) - (1 if pos < 4206755 else 0)
            aa_num = (cds_i // 3) + 1
            if delta % 3 != 0:
                return ("frameshift", f"p.fs@{aa_num} (delta={delta:+d}bp)", bypass_class, aa_num, dist_to_bypass)
            else:
                return ("inframe_indel", f"p.inframe@{aa_num} (delta={delta:+d}bp)", bypass_class, aa_num, dist_to_bypass)

        # SNVs (len(ref) == len(alt) == 1)
        if len(ref) == 1 and len(alt) == 1:
            if pos == 4206755:
                return ("homopolymer_snv", "p.G470 (at rs58255304 site)", bypass_class, 470, dist_to_bypass)
            cds_i = 61 + (4208104 - pos) - (1 if pos < 4206755 else 0)
            codon_idx = cds_i // 3
            in_codon = cds_i % 3
            if codon_idx * 3 + 3 > len(cds_ex1_ex2_4g):
                return ("coding_boundary_snv", f"aa_boundary@{codon_idx+1}", bypass_class, codon_idx + 1, dist_to_bypass)
            ref_codon = cds_ex1_ex2_4g[codon_idx * 3 : codon_idx * 3 + 3]
            alt_base_coding = revcomp(alt)
            ref_base_coding = revcomp(ref)
            assert ref_codon[in_codon] == ref_base_coding, f"Ref mismatch at {pos}: {ref_codon}[{in_codon}] != {ref_base_coding}"
            alt_codon = ref_codon[:in_codon] + alt_base_coding + ref_codon[in_codon + 1 :]
            ref_aa = CODON_TABLE[ref_codon]
            alt_aa = CODON_TABLE[alt_codon]
            aa_num = codon_idx + 1
            hgvsp = f"p.{ref_aa}{aa_num}{alt_aa}"
            if alt_aa == "*":
                return ("stop_gained", hgvsp, bypass_class, aa_num, dist_to_bypass)
            elif alt_aa != ref_aa:
                return ("missense", hgvsp, bypass_class, aa_num, dist_to_bypass)
            else:
                return ("synonymous", hgvsp, bypass_class, aa_num, dist_to_bypass)
        return ("complex_mnv", "", bypass_class, None, dist_to_bypass)

    # 1.2 Query gnomAD v4.1 GraphQL across chr16:4,205,400–4,208,600
    q_region = """
    query RegionVars($start: Int!, $stop: Int!) {
      region(chrom: "16", start: $start, stop: $stop, reference_genome: GRCh38) {
        variants(dataset: gnomad_r4) {
          variant_id
          pos
          ref
          alt
          rsids
          flags
          exome { ac an af homozygote_count filters }
          genome { ac an af homozygote_count filters }
          joint { ac an homozygote_count filters }
          transcript_consequence { major_consequence hgvsp gene_symbol transcript_id }
        }
      }
    }
    """
    reg_res = post_graphql(GNOMAD_URL, q_region, {"start": 4205400, "stop": 4208600}, prefix="gnomad_reg_4205400_4208600")
    all_vars = reg_res["data"]["region"]["variants"]
    print(f"gnomAD v4.1 total variants in chr16:4,205,400-4,208,600: {len(all_vars)}")

    plofs_unbypass = []
    plofs_bypass = []
    plofs_bypass_site = []
    common_missense = []
    all_exon2_counts = {"total": 0, "stop_gained": 0, "frameshift": 0, "splice_acceptor": 0, "splice_donor_full": 0, "splice_donor_bypass": 0, "missense": 0, "synonymous": 0, "inframe_indel": 0}

    for v in all_vars:
        pos, ref, alt = v["pos"], v["ref"], v["alt"]
        csq, hgvsp, bclass, aa_num, dist_byp = classify_in_932_frame(pos, ref, alt)
        if bclass == "intronic":
            continue
        all_exon2_counts["total"] += 1
        ex = v.get("exome") or {}
        ge = v.get("genome") or {}
        jt = v.get("joint") or {}
        ac_ge = ge.get("ac") or 0
        an_ge = ge.get("an") or 0
        hom_ge = ge.get("homozygote_count") or 0
        ac_ex = ex.get("ac") or 0
        an_ex = ex.get("an") or 0
        hom_ex = ex.get("homozygote_count") or 0
        ac_jt = jt.get("ac") or (ac_ge + ac_ex)
        an_jt = jt.get("an") or (an_ge + an_ex)
        hom_jt = jt.get("homozygote_count") if jt.get("homozygote_count") is not None else (hom_ge + hom_ex)
        af_ge = (ac_ge / an_ge) if an_ge else 0.0
        af_ex = (ac_ex / an_ex) if an_ex else 0.0
        af_jt = (ac_jt / an_jt) if an_jt else 0.0
        ge_pass = (ge.get("filters") == []) if ge else False
        ex_pass = (ex.get("filters") == []) if ex else False

        rec = {
            "variant_id": v["variant_id"],
            "rsid": (v.get("rsids") or [None])[0],
            "pos": pos, "ref": ref, "alt": alt,
            "csq_932": csq, "hgvsp_932": hgvsp,
            "bypass_class": bclass, "aa_pos_932": aa_num, "dist_to_bypass_5ss": dist_byp,
            "ac_genome": ac_ge, "an_genome": an_ge, "af_genome": round(af_ge, 6), "hom_genome": hom_ge, "pass_genome": ge_pass,
            "ac_exome": ac_ex, "an_exome": an_ex, "af_exome": round(af_ex, 6), "hom_exome": hom_ex, "pass_exome": ex_pass,
            "ac_joint": ac_jt, "an_joint": an_jt, "af_joint": round(af_jt, 6), "hom_joint": hom_jt,
            "gnomad_vep_csq": (v.get("transcript_consequence") or {}).get("major_consequence"),
        }
        if csq in ("stop_gained", "frameshift", "frameshift_reference_rs58255304", "splice_acceptor_exon2", "splice_donor_full_exon2", "splice_donor_bypass_5ss"):
            if csq == "stop_gained": all_exon2_counts["stop_gained"] += 1
            elif "frameshift" in csq: all_exon2_counts["frameshift"] += 1
            elif csq == "splice_acceptor_exon2": all_exon2_counts["splice_acceptor"] += 1
            elif csq == "splice_donor_full_exon2": all_exon2_counts["splice_donor_full"] += 1
            elif csq == "splice_donor_bypass_5ss": all_exon2_counts["splice_donor_bypass"] += 1
            if bclass == "un-bypassable":
                plofs_unbypass.append(rec)
            elif bclass == "bypassable":
                plofs_bypass.append(rec)
            else:
                plofs_bypass_site.append(rec)
        elif csq == "missense":
            all_exon2_counts["missense"] += 1
            if max(af_ge, af_ex, af_jt) >= 0.001 or ac_jt >= 200:
                common_missense.append(rec)
        elif csq == "synonymous":
            all_exon2_counts["synonymous"] += 1
        elif csq == "inframe_indel":
            all_exon2_counts["inframe_indel"] += 1

    plofs_unbypass.sort(key=lambda x: x["ac_joint"], reverse=True)
    plofs_bypass.sort(key=lambda x: x["ac_joint"], reverse=True)
    common_missense.sort(key=lambda x: x["af_genome"], reverse=True)

    print(f"Exon 2 coding+splice summary: {all_exon2_counts}")
    print(f"  Un-bypassable pLoFs (pos >= 4,206,953): {len(plofs_unbypass)} variants, total AC_joint={sum(x['ac_joint'] for x in plofs_unbypass)}, total Hom_joint={sum(x['hom_joint'] for x in plofs_unbypass)}")
    for x in plofs_unbypass[:10]:
        print(f"    [UN-BYPASS] {x['variant_id']:22s} {str(x['rsid']):14s} {x['csq_932']:15s} {x['hgvsp_932']:18s} dist={x['dist_to_bypass_5ss']:+5d}bp | AC_jt={x['ac_joint']:5d} AF_ge={x['af_genome']:.5f} Hom={x['hom_joint']:3d}")
    print(f"  Bypassable pLoFs (pos <= 4,206,952, excl. rs58255304): {len([x for x in plofs_bypass if x['rsid']!='rs58255304'])} variants")
    for x in plofs_bypass[:8]:
        print(f"    [BYPASS   ] {x['variant_id']:22s} {str(x['rsid']):14s} {x['csq_932']:20s} {x['hgvsp_932']:18s} dist={x['dist_to_bypass_5ss']:+5d}bp | AC_jt={x['ac_joint']:6d} AF_ge={x['af_genome']:.5f} Hom={x['hom_joint']:5d}")
    print(f"  Common/low-freq Exon 2 missense (AF>=0.1% or AC>=200): {len(common_missense)}")
    for x in common_missense[:12]:
        print(f"    [MISSENSE ] {x['variant_id']:22s} {str(x['rsid']):14s} {x['hgvsp_932']:12s} {x['bypass_class']:14s} | AF_ge={x['af_genome']:.5f} AF_ex={x['af_exome']:.5f} Hom_ge={x['hom_genome']:5d}")

    # 1.3 Detailed per-ancestry gnomAD v4.1 query + HWE + QC for key allelic-series variants
    q_var_detail = """
    query VarDetail($vid: String!) {
      variant(variantId: $vid, dataset: gnomad_r4) {
        variant_id rsids flags
        genome {
          ac an homozygote_count filters
          populations { id ac an homozygote_count }
          quality_metrics { site_quality_metrics { metric value } }
        }
        exome {
          ac an homozygote_count filters
          populations { id ac an homozygote_count }
          quality_metrics { site_quality_metrics { metric value } }
        }
        joint {
          ac an homozygote_count filters
          populations { id ac an homozygote_count }
        }
      }
    }
    """
    key_vids = [
        ("rs201805957", "16-4207640-G-A"),
        ("rs58255304", "16-4206754-TC-T"),
        ("rs9924822", "16-4207285-T-C"),
        ("rs9922726", "16-4207280-A-C"),
        ("rs11640587", "16-4214222-C-G"),
    ]
    # Add top 3 additional un-bypassable pLoFs and top 4 additional common missense variants (AF_ge >= 0.005)
    for x in plofs_unbypass:
        if x["variant_id"] not in {v for _, v in key_vids} and x["ac_joint"] >= 10:
            key_vids.append((x["rsid"] or x["variant_id"], x["variant_id"]))
            if len([k for k in key_vids if k[0] not in {"rs201805957","rs58255304","rs9924822","rs9922726","rs11640587"}]) >= 4:
                break
    for x in common_missense:
        if x["variant_id"] not in {v for _, v in key_vids} and max(x["af_genome"], x["af_exome"]) >= 0.005:
            key_vids.append((x["rsid"] or x["variant_id"], x["variant_id"]))

    gnomad_details = {}
    print("\n  --- Detailed gnomAD v4.1 per-ancestry & HWE audit for key allelic-series variants ---")
    for label, vid in key_vids:
        dv = post_graphql(GNOMAD_URL, q_var_detail, {"vid": vid}, prefix=f"gnomad_det_{label}")["data"]["variant"]
        if not dv:
            continue
        pops_summary = {}
        for src in ("genome", "exome", "joint"):
            s = dv.get(src)
            if not s:
                continue
            p_out = {}
            for p in s.get("populations") or []:
                pid = p["id"]
                if "_" in pid:  # skip sex-stratified XY/XX sub-rows
                    continue
                ac, an, hom = p["ac"], p["an"], p["homozygote_count"]
                n = an // 2
                het = ac - 2 * hom
                hom_ref = n - het - hom
                af = ac / an if an else 0.0
                hwe_p = hwe_exact_p(het, hom, hom_ref) if (n > 0 and het >= 0 and hom_ref >= 0) else None
                p_out[pid] = {
                    "ac": ac, "an": an, "n": n, "af": round(af, 6),
                    "het": het, "hom_alt": hom, "hom_ref": hom_ref,
                    "exp_hom_alt": round(n * af * af, 2),
                    "hwe_p": round(hwe_p, 6) if hwe_p is not None else None,
                }
            # Overall
            ac, an, hom = s["ac"], s["an"], s["homozygote_count"]
            n = an // 2
            het = ac - 2 * hom
            hom_ref = n - het - hom
            af = ac / an if an else 0.0
            pops_summary[src] = {
                "overall": {"ac": ac, "an": an, "n": n, "af": round(af, 6), "het": het, "hom_alt": hom, "hom_ref": hom_ref, "filters": s.get("filters")},
                "pops": p_out,
            }
            if src in ("genome", "exome") and s.get("quality_metrics"):
                qm = {m["metric"]: m["value"] for m in s["quality_metrics"]["site_quality_metrics"]}
                pops_summary[src]["qc"] = {k: qm.get(k) for k in ["AS_VQSLOD", "AS_MQ", "AS_QD", "AS_FS", "AS_SOR", "AS_ReadPosRankSum"]}
        gnomad_details[label] = {"variant_id": vid, "rsids": dv.get("rsids"), "flags": dv.get("flags"), "data": pops_summary}
        # Concise printout
        jt = pops_summary.get("joint", {})
        ge = pops_summary.get("genome", {})
        sas_jt = jt.get("pops", {}).get("sas", {})
        nfe_jt = jt.get("pops", {}).get("nfe", {})
        afr_jt = jt.get("pops", {}).get("afr", {})
        eas_jt = jt.get("pops", {}).get("eas", {})
        print(f"  {label:14s} ({vid:18s}) | Ge_AF={ge.get('overall',{}).get('af')} | Jt_Hom={jt.get('overall',{}).get('hom_alt')} | SAS={sas_jt.get('af')} (hom={sas_jt.get('hom_alt')}, hwe={sas_jt.get('hwe_p')}) | NFE={nfe_jt.get('af')} | AFR={afr_jt.get('af')} | EAS={eas_jt.get('af')}")

    # 1.4 1000G Phase 3 Cross-Ancestry LD & SAS Haplotype Phase of rs201805957
    print("\n  --- 1000G Phase 3 LD & SAS Haplotype Phase for rs201805957 ---")
    ld_pairs = {}
    targets_ld = ["rs58255304", "rs9924822", "rs9922726", "rs11640587"]
    for t_rs in targets_ld:
        by_pop = {}
        for pop_code in ("SAS", "EUR", "AFR", "EAS"):
            pop_name = f"1000GENOMES:phase_3:{pop_code}"
            pw = fetch_json(
                f"{ENSEMBL_URL}/ld/human/pairwise/rs201805957/{t_rs}?population_name={pop_name}&r2=0&d_prime=0",
                prefix=f"ens_ld_q176_{t_rs}_{pop_code}",
                allow_404=True,
            )
            if isinstance(pw, list) and pw:
                by_pop[pop_code] = {"r2": float(pw[0]["r2"]), "d_prime": float(pw[0]["d_prime"])}
        ld_pairs[t_rs] = by_pop
        print(f"  rs201805957 <-> {t_rs:12s}: SAS={by_pop.get('SAS')} | EUR={by_pop.get('EUR')} | AFR={by_pop.get('AFR')} | EAS={by_pop.get('EAS')}")

    # Also get ALL 1000G SAS LD proxies of rs201805957 (window=100kb, r2>=0.2) to check its haplotype background
    sas_proxies = fetch_json(f"{ENSEMBL_URL}/ld/human/rs201805957/1000GENOMES:phase_3:SAS?window_size=100&r2=0.2", prefix="ens_ld_q176_sas_proxies", allow_404=True)
    sas_proxy_top = []
    if isinstance(sas_proxies, list):
        sas_proxies_sorted = sorted(sas_proxies, key=lambda x: float(x["r2"]), reverse=True)
        for p in sas_proxies_sorted[:10]:
            sas_proxy_top.append({"rsid": p["variation2"], "r2": float(p["r2"]), "d_prime": float(p["d_prime"])})
        print(f"  rs201805957 SAS proxies (r2>=0.2, 100kb): {len(sas_proxies)} total; top 5 = {sas_proxy_top[:5]}")

    var_q176_pops = fetch_json(f"{ENSEMBL_URL}/variation/human/rs201805957?pops=1", prefix="ens_pops_q176")
    var_fs_pops = fetch_json(f"{ENSEMBL_URL}/variation/human/rs58255304?pops=1", prefix="ens_pops_fs")
    var_n294s_pops = fetch_json(f"{ENSEMBL_URL}/variation/human/rs9924822?pops=1", prefix="ens_pops_n294s")
    var_s296a_pops = fetch_json(f"{ENSEMBL_URL}/variation/human/rs9922726?pops=1", prefix="ens_pops_s296a")
    def get_1kg_sas_af(vobj, allele):
        for p in vobj.get("populations", []):
            if p.get("population") == "1000GENOMES:phase_3:SAS" and p.get("allele") == allele:
                return float(p["frequency"])
        return None
    pA_sas = get_1kg_sas_af(var_q176_pops, "A")
    p5G_sas = get_1kg_sas_af(var_fs_pops, "CCCCC") or get_1kg_sas_af(var_fs_pops, "TC")
    pT_n294s_sas = get_1kg_sas_af(var_n294s_pops, "T")  # T is ref (linked to 5G), C is alt (linked to 4G)
    pA_s296a_sas = get_1kg_sas_af(var_s296a_pops, "A")  # A is ref (linked to 5G), C is alt (linked to 4G)
    phase_inference = {"pA_q176_1kg_SAS": pA_sas, "p5G_1kg_SAS": p5G_sas, "pT_n294s_1kg_SAS": pT_n294s_sas, "pA_s296a_1kg_SAS": pA_s296a_sas}
    if pA_sas and pT_n294s_sas and "rs9924822" in ld_pairs and "SAS" in ld_pairs["rs9924822"]:
        obs_r2 = ld_pairs["rs9924822"]["SAS"]["r2"]
        obs_dp = ld_pairs["rs9924822"]["SAS"]["d_prime"]
        r2_if_on_5G = (pA_sas * (1.0 - pT_n294s_sas)) / ((1.0 - pA_sas) * pT_n294s_sas)
        r2_if_on_4G = (pA_sas * pT_n294s_sas) / ((1.0 - pA_sas) * (1.0 - pT_n294s_sas))
        inferred_bg = "5G_frameshift_ref_haplotype" if abs(obs_r2 - r2_if_on_5G) < abs(obs_r2 - r2_if_on_4G) else "4G_ancestral_functional_haplotype"
        phase_inference.update({
            "obs_r2_rs9924822_SAS": obs_r2,
            "obs_dprime_rs9924822_SAS": obs_dp,
            "pred_r2_if_A_on_5G_ref": round(r2_if_on_5G, 6),
            "pred_r2_if_A_on_4G_ancestral": round(r2_if_on_4G, 6),
            "inferred_haplotype_background": inferred_bg,
        })
        print(f"  Haplotype phase inference in 1000G SAS (pA={pA_sas:.4f}, p5G/T={pT_n294s_sas:.4f}):")
        print(f"    Observed r2(rs9924822)={obs_r2:.6f}, D'={obs_dp:.6f} | Pred r2 if A on 5G-ref={r2_if_on_5G:.6f} | Pred r2 if A on 4G-anc={r2_if_on_4G:.6f} -> {inferred_bg}")
    if pA_sas and pA_s296a_sas and "rs9922726" in ld_pairs and "SAS" in ld_pairs["rs9922726"]:
        obs_r2_s = ld_pairs["rs9922726"]["SAS"]["r2"]
        obs_dp_s = ld_pairs["rs9922726"]["SAS"]["d_prime"]
        r2_s_on_refA = (pA_sas * (1.0 - pA_s296a_sas)) / ((1.0 - pA_sas) * pA_s296a_sas)
        r2_s_on_altC = (pA_sas * pA_s296a_sas) / ((1.0 - pA_sas) * (1.0 - pA_s296a_sas))
        phase_inference.update({
            "obs_r2_rs9922726_SAS": obs_r2_s,
            "obs_dprime_rs9922726_SAS": obs_dp_s,
            "pred_r2_s296a_if_on_refA": round(r2_s_on_refA, 6),
            "pred_r2_s296a_if_on_altC": round(r2_s_on_altC, 6),
        })
        print(f"    Observed r2(rs9922726)={obs_r2_s:.6f}, D'={obs_dp_s:.6f} | Pred r2 if on ref-A(5G)={r2_s_on_refA:.6f} | Pred r2 if on alt-C(4G)={r2_s_on_altC:.6f}")

    return {
        "protein_lengths": {"Q86TD4_1": len(seq_932), "NP_001422369_1": len(seq_857), "Q86TD4_2": len(seq_473), "I3L4D6": len(seq_486)},
        "excised_75aa": excised_75,
        "gnomad_region_total_variants": len(all_vars),
        "exon2_class_counts": all_exon2_counts,
        "plofs_unbypassable": plofs_unbypass,
        "plofs_bypassable": plofs_bypass,
        "plofs_bypass_site": plofs_bypass_site,
        "common_missense_exon2": common_missense,
        "gnomad_detailed_allelic_series": gnomad_details,
        "ld_1000g_rs201805957": ld_pairs,
        "sas_proxies_rs201805957": sas_proxy_top,
        "sas_haplotype_phase": phase_inference,
    }


# ===========================================================================
# MODULE 2: MULTI-DATABASE PHENOTYPE, ECG, CLINICAL & PROTEOMICS ALLELIC SERIES
# ===========================================================================
def run_module2(mod1):
    print("\n" + "=" * 85)
    print("MODULE 2: MULTI-DATABASE PHENOTYPE, ECG, CLINICAL & PROTEOMICS ALLELIC-SERIES TEST")
    print("=" * 85)

    # Core allelic-series variants (GRCh38 + GRCh37 coordinates)
    series = [
        {"rsid": "rs201805957", "role": "Un-bypassable stop-gained (p.Q176*, SAS AF 3.4%)", "ot_id": "16_4207640_G_A", "b38_pos": 4207640, "b37_pos": 4257641, "ref": "G", "alt": "A", "gtex_id": "chr16_4207640_G_A_b38"},
        {"rsid": "rs58255304",  "role": "Bypassable frameshift (5G->4G del, p.G470fs)",     "ot_id": "16_4206754_TC_T", "b38_pos": 4206754, "b37_pos": 4256755, "ref": "TC", "alt": "T", "gtex_id": "chr16_4206754_TC_T_b38"},
        {"rsid": "rs9924822",   "role": "Missense p.N294S (r2=0.988-1.000 w/ rs58255304)", "ot_id": "16_4207285_T_C", "b38_pos": 4207285, "b37_pos": 4257286, "ref": "T", "alt": "C", "gtex_id": "chr16_4207285_T_C_b38"},
        {"rsid": "rs9922726",   "role": "Missense p.S296A (Fenland SomaScan lead)",        "ot_id": "16_4207280_A_C", "b38_pos": 4207280, "b37_pos": 4257281, "ref": "A", "alt": "C", "gtex_id": "chr16_4207280_A_C_b38"},
        {"rsid": "rs11640587",  "role": "Intron 1 total-SRL eQTL & deCODE SomaScan lead",  "ot_id": "16_4214222_C_G", "b38_pos": 4214222, "b37_pos": 4264223, "ref": "C", "alt": "G", "gtex_id": "chr16_4214222_C_G_b38"},
    ]
    # Add any other common missense (AF_genome >= 0.01) discovered in Exon 2!
    for cm in mod1["common_missense_exon2"]:
        if cm["rsid"] and cm["rsid"] not in {s["rsid"] for s in series} and cm["af_genome"] >= 0.01:
            # Fetch b37 pos from Ensembl GRCh37
            e37 = fetch_json(f"https://grch37.rest.ensembl.org/variation/human/{cm['rsid']}", prefix=f"ens37_{cm['rsid']}", allow_404=True)
            b37p = None
            if isinstance(e37, dict) and e37.get("mappings"):
                m16 = [m for m in e37["mappings"] if m.get("seq_region_name") == "16"]
                if m16:
                    b37p = m16[0]["start"]
            series.append({
                "rsid": cm["rsid"],
                "role": f"Common Exon 2 missense {cm['hgvsp_932']} ({cm['bypass_class']})",
                "ot_id": cm["variant_id"].replace("-", "_"),
                "b38_pos": cm["pos"], "b37_pos": b37p,
                "ref": cm["ref"], "alt": cm["alt"],
                "gtex_id": f"chr16_{cm['pos']}_{cm['ref']}_{cm['alt']}_b38",
            })
    print(f"Allelic series tested ({len(series)} variants): {[s['rsid'] for s in series]}")

    # 2.1 Open Targets Platform v4 GraphQL for every variant + UKB-PPP Olink / pQTL check for SRL
    q_ot_var = """
    query VarCS($vid: String!) {
      variant(variantId: $vid) {
        id rsIds mostSevereConsequence { label }
        credibleSets(page: { index: 0, size: 100 }) {
          count
          rows {
            studyLocusId studyId studyType beta standardError pValueMantissa pValueExponent
            finemappingMethod qtlGeneId sampleSize
            variant { id rsIds }
            study { traitFromSource projectId publicationFirstAuthor publicationDate nSamples nCases biosample { biosampleName } }
            locus(page: { index: 0, size: 50 }) {
              count
              rows { variant { id rsIds } posteriorProbability r2Overall }
            }
          }
        }
      }
    }
    """
    ot_summary = {}
    for s in series:
        res = post_graphql(OT_URL, q_ot_var, {"vid": s["ot_id"]}, prefix=f"ot_cs_{s['rsid']}")["data"]["variant"]
        if not res:
            ot_summary[s["rsid"]] = {"found": False, "total_cs": 0, "gwas": [], "pqtl": [], "sqtl_eqtl_n": 0}
            continue
        rows = res["credibleSets"]["rows"]
        gwas_l, pqtl_l, qtl_n = [], [], 0
        for r in rows:
            st = r.get("study") or {}
            my_pip = next((lr["posteriorProbability"] for lr in (r.get("locus") or {}).get("rows", []) if lr["variant"]["id"] == s["ot_id"]), None)
            item = {
                "studyId": r["studyId"], "projectId": st.get("projectId"),
                "trait": st.get("traitFromSource"), "author": st.get("publicationFirstAuthor"),
                "date": st.get("publicationDate"), "n": r.get("sampleSize") or st.get("nSamples"),
                "nCases": st.get("nCases"), "lead_rs": (r.get("variant") or {}).get("rsIds"),
                "beta": r.get("beta"), "se": r.get("standardError"),
                "p": f"{r['pValueMantissa']}e{r['pValueExponent']}",
                "method": r.get("finemappingMethod"), "cs_size": (r.get("locus") or {}).get("count"),
                "variant_pip": round(my_pip, 4) if my_pip is not None else None,
            }
            if r["studyType"] == "gwas":
                gwas_l.append(item)
            elif r["studyType"] == "pqtl":
                pqtl_l.append(item)
            else:
                qtl_n += 1
        ot_summary[s["rsid"]] = {"found": True, "total_cs": res["credibleSets"]["count"], "gwas": gwas_l, "pqtl": pqtl_l, "sqtl_eqtl_n": qtl_n}
        print(f"  OT {s['rsid']:12s}: total_CS={res['credibleSets']['count']:3d} | GWAS={len(gwas_l):2d} | pQTL={len(pqtl_l):2d} | eQTL/sQTL={qtl_n:2d}")

    # Verify all pQTL studies mapped to SRL (ENSG00000185739) in Open Targets (check if UKB-PPP Olink measures SRL!)
    q_srl_pqtl = """
    {
      target(ensemblId: "ENSG00000185739") {
        approvedSymbol
        geneticConstraint { constraintType score exp obs oe oeLower oeUpper }
      }
      search(queryString: "sarcalumenin", entityNames: ["study"], page: {index: 0, size: 30}) {
        total hits { id name }
      }
    }
    """
    ot_srl_search = post_graphql(OT_URL, q_srl_pqtl, prefix="ot_srl_pqtl_search")["data"]
    # Check UKB-PPP specifically in GWAS Catalog v2 for SRL
    ukbppp_check = fetch_json("https://www.ebi.ac.uk/gwas/rest/api/v2/studies?pubmed_id=37794186&size=10", prefix="gwascat_ukbppp_check", allow_404=True)
    # Check all studies in Open Targets mentioning SRL protein
    srl_pqtl_projects = []
    for h in ot_srl_search["search"]["hits"]:
        st_d = post_graphql(OT_URL, '{ study(studyId: "' + h["id"] + '") { id projectId studyType traitFromSource publicationFirstAuthor publicationDate nSamples } }', prefix=f"ot_st_{h['id']}")["data"]["study"]
        if st_d:
            srl_pqtl_projects.append(st_d)
    print(f"  Open Targets SRL protein studies ({len(srl_pqtl_projects)}): {[(x['id'], x['projectId'], x['publicationFirstAuthor']) for x in srl_pqtl_projects]}")

    # 2.2 EBI GWAS Catalog v2 REST API associations for all allelic-series variants
    gwascat_v2 = {}
    for s in series:
        gc = fetch_json(f"https://www.ebi.ac.uk/gwas/rest/api/v2/associations?rs_id={s['rsid']}&size=50", prefix=f"gwascat2_v2_{s['rsid']}", allow_404=True)
        assocs = (gc.get("_embedded") or {}).get("associations", []) if isinstance(gc, dict) else []
        gwascat_v2[s["rsid"]] = [
            {"pvalue": a.get("pvalue") or f"{a.get('pvalue_mantissa')}e{a.get('pvalue_exponent')}",
             "beta": a.get("beta_num"), "dir": a.get("beta_direction"),
             "unit": a.get("beta_unit"), "or": a.get("or_per_copy_num"),
             "risk_allele": a.get("snp_effect_allele") or a.get("risk_allele"),
             "study_acc": a.get("accession_id"),
             "traits": [t.get("trait") for t in (a.get("efo_traits") or [])]}
            for a in assocs
        ]
        print(f"  GWAS Catalog v2 {s['rsid']:12s}: {len(assocs)} associations" + (f" -> {[(x['traits'][:1], x['pvalue']) for x in gwascat_v2[s['rsid']][:3]]}" if assocs else ""))

    # 2.3 EBI GWAS Catalog Harmonised Tabix Summary Statistics (Exact beta, SE, P even when NULL!)
    print("\n  --- Querying EBI GWAS Catalog Harmonised Tabix Summary Statistics (GRCh38) ---")
    ebi_studies = [
        ("GCST90727326", "GCST90727001-GCST90728000", "GenesHealth_SAS_HR_WES_31k",    "Heart rate (Genes & Health SAS WES, N=31,180)"),
        ("GCST90726889", "GCST90726001-GCST90727000", "GenesHealth_SAS_HCM_WES_44k",   "HCM (Genes & Health SAS WES, 114/43,912)"),
        ("GCST90624411", "GCST90624001-GCST90625000", "MultiAnc_AF_2.2M",              "Atrial fibrillation (Multi-ancestry incl. SAS, >2.2M)"),
        ("GCST90165291", "GCST90165001-GCST90166000", "MultiAnc_QT_105k",              "QT interval (Multi-ancestry, N=105k)"),
        ("GCST90435254", "GCST90435001-GCST90436000", "Tadros_PureHCM_MultiAnc",       "Pure HCM (Tadros 2025 Multi-ancestry, 5,900 cases)"),
        ("GCST90435256", "GCST90435001-GCST90436000", "Tadros_SarcNegHCM_MultiAnc",    "Sarcomere-negative HCM (Tadros 2025, 3,860 cases)"),
        ("GCST90435257", "GCST90435001-GCST90436000", "Tadros_HCM_MTAG_28k",           "HCM MTAG (Tadros 2025, N_eff=28,106)"),
        ("GCST90476338", "GCST90476001-GCST90477000", "MVP_MeanHR_EUR_425k",           "Mean Heart Rate (MVP EUR, N=425,748)"),
        ("GCST90476340", "GCST90476001-GCST90477000", "MVP_MinHR_AFR_119k",            "Min Heart Rate (MVP AFR, N=119,330)"),
        ("GCST90476339", "GCST90476001-GCST90477000", "MVP_MinHR_HIS_58k",             "Min Heart Rate (MVP HIS, N=57,986)"),
        ("GCST90691730", "GCST90691001-GCST90692000", "PanUKB_PulseRate_EUR_397k",     "Pulse rate automated (Pan-UKB EUR, N=396,667)"),
    ]
    target_b38_pos = {s["b38_pos"]: s["rsid"] for s in series}
    ebi_results = {}
    for acc, bucket, tag, desc in ebi_studies:
        base_url = f"https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/{bucket}/{acc}/harmonised/"
        try:
            dir_html = fetch_text(base_url, prefix=f"ebi_dir_{acc}")
            tbi_files = re.findall(r'href="([^"]+\.tbi)"', dir_html)
            if not tbi_files:
                ebi_results[tag] = {"acc": acc, "desc": desc, "available": False}
                continue
            tbi_fn = tbi_files[0]
            gz_fn = tbi_fn[:-4]
            # Query entire SRL gene for Genes & Health WES to document MANE-exon coverage vs long-exon blind spot!
            q_start, q_end = (4189000, 4243000) if "GenesHealth" in tag else (4206700, 4215000)
            hdr, rows = query_remote_tabix_region(base_url + gz_fn, base_url + tbi_fn, "16", q_start, q_end, tag=f"ebi_{acc}", window_bytes=393216)
            exon2_n = sum(1 for r in rows if 4206727 <= int(r["base_pair_location"]) <= 4208104)
            mane_n = sum(1 for r in rows if not (4206727 <= int(r["base_pair_location"]) <= 4208104))
            hits = {}
            for r in rows:
                bp = int(r["base_pair_location"])
                if bp in target_b38_pos:
                    rs = target_b38_pos[bp]
                    hits[rs] = {
                        "bp": bp,
                        "effect_allele": r.get("effect_allele"),
                        "other_allele": r.get("other_allele"),
                        "eaf": r.get("effect_allele_frequency"),
                        "beta": r.get("beta"),
                        "se": r.get("standard_error"),
                        "p": r.get("p_value"),
                        "n": r.get("n"),
                        "hm_code": r.get("hm_code"),
                        "rsid_in_file": r.get("rsid"),
                    }
            ebi_results[tag] = {"acc": acc, "desc": desc, "available": True, "header": hdr, "exon2_variants_in_sumstats": exon2_n, "other_srl_variants": mane_n, "hits": hits}
            q176 = hits.get("rs201805957")
            fs = hits.get("rs58255304")
            print(f"  [{tag:28s}] exon2_n={exon2_n:2d} (other={mane_n:3d}) | rs58255304={('b='+str(fs['beta'])+' p='+str(fs['p'])) if fs else 'ABSENT':28s} | rs201805957={('EA='+str(q176['effect_allele'])+' EAF='+str(q176['eaf'])+' b='+str(q176['beta'])+' se='+str(q176['se'])+' p='+str(q176['p'])) if q176 else 'ABSENT'}")
        except Exception as e:
            print(f"  [{tag:28s}] ERR: {e}")
            ebi_results[tag] = {"acc": acc, "desc": desc, "available": False, "error": str(e)}

    # 2.4 Pan-UKB S3 Tabix Summary Statistics (GRCh37, ancestry-stratified EUR, CSA, AFR, EAS, meta)
    print("\n  --- Querying Pan-UKB S3 Tabix Summary Statistics (EUR + CSA + meta, GRCh37) ---")
    panukb_traits = [
        ("QRS_12340",      "continuous-12340-both_sexes-irnt.tsv.bgz", "QRS duration (UKB 12340; EUR=32,593, CSA=370)"),
        ("VentRate_12336", "continuous-12336-both_sexes-irnt.tsv.bgz", "Ventricular rate (UKB 12336; EUR=32,597, CSA=370)"),
        ("Pdur_12338",     "continuous-12338-both_sexes-irnt.tsv.bgz", "P duration (UKB 12338; EUR=30,796)"),
        ("PulseRate_102",  "continuous-102-both_sexes-irnt.tsv.bgz",   "Pulse rate automated (UKB 102; EUR=396,667, CSA=8,641)"),
        ("ECG_HR_5983",    "continuous-5983-both_sexes-irnt.tsv.bgz",  "ECG heart rate (UKB 5983; EUR=60,974, CSA=2,214)"),
        ("AF_I48",         "icd10-I48-both_sexes.tsv.bgz",             "Atrial fibrillation I48 (EUR=19,218/401,313, CSA=207/8,669)"),
        ("HF_I50",         "icd10-I50-both_sexes.tsv.bgz",             "Heart failure I50 (EUR=7,448/413,083, CSA=245/8,631)"),
        ("HCM_425.12",     "phecode-425.12-both_sexes.tsv.bgz",        "Other HCM 425.12 (EUR=219/416,313)"),
    ]
    target_b37_pos = {s["b37_pos"]: s["rsid"] for s in series if s["b37_pos"]}
    panukb_results = {}
    for tag, fn, desc in panukb_traits:
        base_s3 = f"https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/{fn}"
        try:
            hdr, rows = query_remote_tabix_region(base_s3, base_s3 + ".tbi", "16", 4256700, 4264300, tag=f"panukb_{tag}", window_bytes=262144)
            exon2_n = sum(1 for r in rows if 4256728 <= int(r["pos"]) <= 4258105)
            hits = {}
            for r in rows:
                bp = int(r["pos"])
                if bp in target_b37_pos:
                    rs = target_b37_pos[bp]
                    pop_stats = {}
                    for pop in ("EUR", "CSA", "AFR", "EAS", "meta"):
                        bkey = f"beta_{pop}"
                        if bkey in r and r[bkey] not in ("", "NA", None):
                            nlp = float(r[f"neglog10_pval_{pop}"]) if r.get(f"neglog10_pval_{pop}") not in ("", "NA", None) else None
                            pop_stats[pop] = {
                                "af": float(r[f"af_{pop}"]) if r.get(f"af_{pop}") not in ("", "NA", None) else (float(r[f"af_controls_{pop}"]) if r.get(f"af_controls_{pop}") not in ("", "NA", None) else None),
                                "beta": float(r[bkey]),
                                "se": float(r[f"se_{pop}"]),
                                "neglog10p": nlp,
                                "p": (10.0 ** (-nlp)) if nlp is not None else None,
                            }
                    hits[rs] = {"pos_b37": bp, "ref": r["ref"], "alt": r["alt"], "pops": pop_stats}
            panukb_results[tag] = {"desc": desc, "exon2_variants_in_sumstats": exon2_n, "hits": hits}
            fs = hits.get("rs58255304", {}).get("pops", {})
            q176 = hits.get("rs201805957", {}).get("pops", {})
            eur_s = f"b={fs['EUR']['beta']:+.4f} p={fs['EUR']['p']:.2e}" if "EUR" in fs else "NA"
            csa_s = f"b={fs['CSA']['beta']:+.4f} p={fs['CSA']['p']:.2f}" if "CSA" in fs else "NA"
            print(f"  [PanUKB {tag:14s}] exon2_n={exon2_n:2d} | rs58255304 EUR=({eur_s}) CSA=({csa_s}) | rs201805957={'PRESENT' if q176 else 'ABSENT'}")
        except Exception as e:
            print(f"  [PanUKB {tag:14s}] ERR: {e}")
            panukb_results[tag] = {"desc": desc, "error": str(e)}

    # 2.5 UKB-TOPMed PheWeb & Biobank Japan (BBJ) PheWeb
    print("\n  --- Querying UKB-TOPMed PheWeb (~1,400 traits) & Biobank Japan PheWeb (~316 traits, EAS) ---")
    pheweb_res = {"ukb_topmed": {}, "bbj": {}}
    cardiac_kw = ("qrs", "pr interval", "qt", "heart rate", "pulse", "cardiomyopathy", "atrial fibrillation", "heart failure", "arrhythmia", "conduction", "bundle branch", "ecg", "electrocardiogram")
    for s in series:
        # UKB-TOPMed (GRCh38)
        u_url = f"https://pheweb.org/UKB-TOPMed/api/variant/16-{s['b38_pos']}-{s['ref']}-{s['alt']}"
        ud = fetch_json(u_url, prefix=f"ukbtopmed_{s['rsid']}", allow_404=True)
        if isinstance(ud, dict) and ud.get("phenos"):
            phenos = ud["phenos"]
            top5 = sorted(phenos, key=lambda x: x.get("pval", 1.0))[:5]
            card = [p for p in phenos if any(k in (p.get("phenostring") or "").lower() for k in cardiac_kw)]
            card.sort(key=lambda x: x.get("pval", 1.0))
            pheweb_res["ukb_topmed"][s["rsid"]] = {
                "n_phenos": len(phenos), "af": phenos[0].get("af"),
                "top5": [{"pheno": p.get("phenostring"), "code": p.get("phenocode"), "beta": p.get("beta"), "se": p.get("sebeta"), "pval": p.get("pval"), "cases": p.get("num_cases")} for p in top5],
                "cardiac_top8": [{"pheno": p.get("phenostring"), "code": p.get("phenocode"), "beta": p.get("beta"), "se": p.get("sebeta"), "pval": p.get("pval"), "cases": p.get("num_cases")} for p in card[:8]],
            }
            print(f"  UKB-TOPMed {s['rsid']:12s}: n={len(phenos)} | top={top5[0]['phenostring'][:35]} (p={top5[0]['pval']:.2e}) | best_cardiac={card[0]['phenostring'][:30]} (p={card[0]['pval']:.2e})" if card else f"  UKB-TOPMed {s['rsid']:12s}: n={len(phenos)}")
        else:
            pheweb_res["ukb_topmed"][s["rsid"]] = None
            print(f"  UKB-TOPMed {s['rsid']:12s}: ABSENT")

        # Biobank Japan PheWeb (GRCh37)
        if s["b37_pos"]:
            b_url = f"https://pheweb.jp/api/variant/16-{s['b37_pos']}-{s['ref']}-{s['alt']}"
            bd = fetch_json(b_url, prefix=f"bbj_{s['rsid']}", allow_404=True)
            if isinstance(bd, dict) and bd.get("phenos"):
                phenos = bd["phenos"]
                top5 = sorted(phenos, key=lambda x: x.get("pval", 1.0))[:5]
                card = [p for p in phenos if any(k in (p.get("phenostring") or "").lower() for k in cardiac_kw)]
                card.sort(key=lambda x: x.get("pval", 1.0))
                pheweb_res["bbj"][s["rsid"]] = {
                    "n_phenos": len(phenos), "af": phenos[0].get("af"),
                    "top5": [{"pheno": p.get("phenostring"), "code": p.get("phenocode"), "beta": p.get("beta"), "se": p.get("sebeta"), "pval": p.get("pval"), "cases": p.get("num_cases")} for p in top5],
                    "cardiac_top8": [{"pheno": p.get("phenostring"), "code": p.get("phenocode"), "beta": p.get("beta"), "se": p.get("sebeta"), "pval": p.get("pval"), "cases": p.get("num_cases")} for p in card[:8]],
                }
                print(f"  BBJ PheWeb {s['rsid']:12s}: n={len(phenos)} | top={top5[0]['phenostring'][:35]} (p={top5[0]['pval']:.2e})" + (f" | best_cardiac={card[0]['phenostring'][:30]} (p={card[0]['pval']:.2e})" if card else ""))
            else:
                pheweb_res["bbj"][s["rsid"]] = None
                print(f"  BBJ PheWeb {s['rsid']:12s}: ABSENT")

    # 2.6 GTEx v10 Variant Inclusion, eQTL (dyneqtl), and sQTL for the Allelic Series
    print("\n  --- GTEx v10 Inclusion, eQTL & sQTL across Muscle_Skeletal, Heart_LV, Heart_AA ---")
    gtex_res = {}
    gid = "ENSG00000185739.13"
    tissues = ["Muscle_Skeletal", "Heart_Left_Ventricle", "Heart_Atrial_Appendage"]
    # Fetch singleTissueSqtl once per tissue
    sqtl_by_tis = {}
    for tis in tissues:
        sdata = fetch_json(f"{GTEX_URL}/association/singleTissueSqtl?gencodeId={gid}&tissueSiteDetailId={tis}&datasetId=gtex_v10&itemsPerPage=1000", prefix=f"gtex_sqtl_{tis}")["data"]
        sqtl_by_tis[tis] = sdata

    for s in series:
        vmeta = fetch_json(f"{GTEX_URL}/dataset/variant?snpId={s['rsid']}&datasetId=gtex_v10", prefix=f"gtex_vmeta_{s['rsid']}", allow_404=True)
        vrow = (vmeta.get("data") or [None])[0] if isinstance(vmeta, dict) else None
        maf01 = vrow.get("maf01") if vrow else None
        eqtls = {}
        sqtls = {}
        for tis in tissues:
            if maf01 is False:
                eqtls[tis] = {"status": "excluded_maf_lt_0.01"}
                sqtls[tis] = {}
                continue
            eq = fetch_json(f"{GTEX_URL}/association/dyneqtl?gencodeId={gid}&tissueSiteDetailId={tis}&variantId={s['gtex_id']}&datasetId=gtex_v10", prefix=f"gtex_dyneqtl_{s['rsid']}_{tis}", allow_404=True)
            if isinstance(eq, dict) and "pValue" in eq:
                eqtls[tis] = {"p": eq["pValue"], "nes": round(eq["nes"], 4), "tstat": round(eq.get("tStatistic", 0), 3)}
            else:
                eqtls[tis] = {"status": "unavailable"}
            # Extract key sQTLs for this variant
            sq_hits = {}
            for r in sqtl_by_tis[tis]:
                if r["variantId"] == s["gtex_id"] and any(j in r["phenotypeId"] for j in ["4206727", "4206953", "4206989", "4242007"]):
                    sq_hits[r["phenotypeId"]] = {"p": r["pValue"], "nes": round(r["nes"], 4)}
            sqtls[tis] = sq_hits
        gtex_res[s["rsid"]] = {"variantId": s["gtex_id"], "in_gtex_v10": vrow is not None, "maf01": maf01, "eqtl": eqtls, "sqtl": sqtls}
        m_eq = eqtls["Muscle_Skeletal"]
        m_sq_full = next((v for k, v in sqtls["Muscle_Skeletal"].items() if "4206727" in k), None)
        m_sq_byp = next((v for k, v in sqtls["Muscle_Skeletal"].items() if "4206953" in k), None)
        print(f"  GTEx v10 {s['rsid']:12s}: maf01={str(maf01):5s} | Muscle eQTL={m_eq} | Full5'SS={m_sq_full} | Bypass5'SS={m_sq_byp}")

    # 2.7 Exact Analytical Power Analysis for the Allelic-Series QRS Prediction (rs201805957 p.Q176*)
    # Benchmark: Young et al. 2022 European QRS (GCST90179162):
    #   rs58255304 beta = -0.21 ms per 5G allele (= 0.0267 SD; implies QRS SD ~ 7.865 ms)
    #   Wait: let's verify exact SD from Open Targets beta_SD = 0.02670 vs Young 2022 -0.21 ms -> SD = 0.21 / 0.0267 = 7.865 ms.
    print("\n  --- Analytical Statistical Power for rs201805957 (p.Q176*) QRS Allelic-Series Test ---")
    q176_det = mod1["gnomad_detailed_allelic_series"]["rs201805957"]["data"]
    af_sas_joint = q176_det["joint"]["pops"]["sas"]["af"]      # ~0.03392
    af_sas_gen   = q176_det["genome"]["pops"]["sas"]["af"]     # ~0.03939
    af_nfe_joint = q176_det["joint"]["pops"]["nfe"]["af"]      # very rare in EUR!
    af_nfe_gen   = q176_det["genome"]["pops"]["nfe"]["af"]
    beta_sd_1x   = 0.0267   # exact rs58255304 effect in SD units (GCST90179162; ~ -0.21 ms)

    def calc_power(n, maf, beta_sd, alpha):
        # Under linear additive model with standardized outcome (Var(Y)=1):
        # SE(beta) = 1 / sqrt(2 * n * maf * (1 - maf)), NCP lambda = (beta_sd / SE)^2 = 2 * n * maf * (1 - maf) * beta_sd^2
        ncp = 2.0 * n * maf * (1.0 - maf) * (beta_sd ** 2)
        crit = stats.chi2.ppf(1.0 - alpha, df=1)
        return float(1.0 - stats.ncx2.cdf(crit, df=1, nc=ncp)), float(ncp)

    def min_n_for_power(target_power, maf, beta_sd, alpha):
        crit = stats.chi2.ppf(1.0 - alpha, df=1)
        # Solve 1 - ncx2.cdf(crit, 1, ncp) = target_power via binary search
        lo, hi = 0.0, 200.0
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if 1.0 - stats.ncx2.cdf(crit, df=1, nc=mid) < target_power:
                lo = mid
            else:
                hi = mid
        req_ncp = 0.5 * (lo + hi)
        return int(math.ceil(req_ncp / (2.0 * maf * (1.0 - maf) * (beta_sd ** 2))))

    power_table = []
    scenarios = [
        ("EUR GWAS (Young 2022, N=142,414)",     142414, af_nfe_joint),
        ("EUR GWAS (Open Targets, N=212,199)",   212199, af_nfe_joint),
        ("Pan-UKB CSA QRS (N=370)",                 370, af_sas_joint),
        ("South Asian ECG Biobank (N=10,000)",    10000, af_sas_joint),
        ("South Asian ECG Biobank (N=25,000)",    25000, af_sas_joint),
        ("South Asian ECG Biobank (N=50,000)",    50000, af_sas_joint),
        ("South Asian ECG Biobank (N=100,000)",  100000, af_sas_joint),
    ]
    for sname, n, maf in scenarios:
        row = {"scenario": sname, "N": n, "maf": maf}
        for mult, lbl in [(1.0, "1x_-0.21ms"), (1.5, "1.5x_-0.32ms"), (2.0, "2x_-0.42ms")]:
            p05, ncp = calc_power(n, maf, beta_sd_1x * mult, 0.05)
            pgw, _ = calc_power(n, maf, beta_sd_1x * mult, 5e-8)
            row[lbl] = {"power_p0.05": round(p05, 4), "power_gwas": round(pgw, 4), "ncp": round(ncp, 3)}
        power_table.append(row)
        print(f"  {sname:36s} (MAF={maf:.5f}): 1x p<.05={row['1x_-0.21ms']['power_p0.05']*100:5.1f}% | 1.5x p<.05={row['1.5x_-0.32ms']['power_p0.05']*100:5.1f}% | 2x p<.05={row['2x_-0.42ms']['power_p0.05']*100:5.1f}% (GWAS={row['2x_-0.42ms']['power_gwas']*100:4.1f}%)")

    min_n_sas = {}
    for mult, lbl in [(1.0, "1x_-0.21ms"), (1.5, "1.5x_-0.32ms"), (2.0, "2x_-0.42ms")]:
        min_n_sas[lbl] = {
            "N_80pct_p0.05_jointAF": min_n_for_power(0.80, af_sas_joint, beta_sd_1x * mult, 0.05),
            "N_80pct_gwas_jointAF":  min_n_for_power(0.80, af_sas_joint, beta_sd_1x * mult, 5e-8),
            "N_80pct_p0.05_genAF":   min_n_for_power(0.80, af_sas_gen, beta_sd_1x * mult, 0.05),
        }
    print(f"  Minimum N_SAS for 80% power (SAS AF={af_sas_joint:.4f}): {min_n_sas}")

    return {
        "allelic_series": series,
        "open_targets": ot_summary,
        "open_targets_srl_protein_studies": srl_pqtl_projects,
        "gwas_catalog_v2": gwascat_v2,
        "ebi_harmonised_tabix": ebi_results,
        "panukb_tabix": panukb_results,
        "pheweb": pheweb_res,
        "gtex_v10": gtex_res,
        "power_analysis": {
            "benchmark_beta_sd_1x": beta_sd_1x,
            "af_sas_joint": af_sas_joint,
            "af_sas_genome": af_sas_gen,
            "af_nfe_joint": af_nfe_joint,
            "af_nfe_genome": af_nfe_gen,
            "scenarios": power_table,
            "min_n_sas_80pct": min_n_sas,
        },
    }


# ===========================================================================
# MODULE 3: CROSS-SPECIES EVOLUTIONARY CONSERVATION & BYPASS 5'SS AUDIT
# ===========================================================================
def run_module3():
    print("\n" + "=" * 85)
    print("MODULE 3: CROSS-SPECIES EVOLUTIONARY CONSERVATION & BYPASS 5'SS AUDIT")
    print("=" * 85)

    # Human Q86TD4-1 protein & CDS (constructed cleanly from Ensembl Exon 1..7 with 4G functional allele!)
    up_iso1_fa = fetch_text("https://rest.uniprot.org/uniprotkb/Q86TD4-1.fasta", prefix="upfa_Q86TD4_1")
    h_prot = "".join(l.strip() for l in up_iso1_fa.splitlines() if not l.startswith(">"))
    assert len(h_prot) == 932

    # Construct exact human 932-aa (4G) CDS by fetching ENST00000399609 (short canonical CDS) + inserting 4G Exon 2!
    # Exon 1 CDS = first 61 bp of ENST00000399609 CDS; Exon 3..7 CDS = remaining bp of ENST00000399609 CDS
    h_short_cds_obj = fetch_json(f"{ENSEMBL_URL}/sequence/id/ENST00000399609?type=cds", prefix="ens_cds_short")
    h_short_cds = h_short_cds_obj["seq"]
    dna_ex2 = fetch_json(f"{ENSEMBL_URL}/sequence/region/human/16:4206600..4208200:1", prefix="ens_dna_ex2")["seq"]
    ex2_plus_ref = dna_ex2[4206727 - 4206600 : 4208104 - 4206600 + 1]
    ex2_plus_4g = ex2_plus_ref[:28] + ex2_plus_ref[29:]
    h_long_cds = h_short_cds[:61] + revcomp(ex2_plus_4g) + h_short_cds[61:]
    h_prot_4g = translate_cds(h_long_cds, stop_at_first=True)
    assert len(h_prot_4g) == 932 and sum(a != b for a, b in zip(h_prot_4g, h_prot)) <= 3, "Reconstructed human 932-aa CDS mismatch!"
    h_prot = h_prot_4g  # exact 1:1 codon-matched GRCh38-4G 932-aa sequence
    print(f"Verified exact human 932-aa (4G) CDS: {len(h_long_cds)} nt -> {len(h_prot)} aa")

    # Domain partitions (0-based amino acid indices in 932-aa Q86TD4-1):
    #   Signal peptide: 0..17 (aa 1-17)
    #   Retained N-term acidic long-exon: 17..404 (aa 18-404, 387 aa)
    #   Excised 75-aa bypass spacer:      404..479 (aa 405-479, 75 aa)
    #   Shared C-term GTPase/EF-hand:     479..932 (aa 480-932, 453 aa)
    DOMAINS = {
        "retained_acidic": (17, 404),
        "excised_75aa":    (404, 479),
        "shared_cterm":    (479, 932),
    }

    # Fetch Ensembl Compara one-to-one orthologs
    hom_data = fetch_json(f"{ENSEMBL_URL}/homology/id/human/ENSG00000185739?type=orthologues&sequence=none", prefix="ens_hom_srl")["data"][0]["homologies"]
    one2one = [h for h in hom_data if h["type"] == "ortholog_one2one"]
    print(f"Ensembl Compara orthologs: {len(hom_data)} total, {len(one2one)} one-to-one")

    # Curated broad phylogenetic panel covering ALL major jawed vertebrate clades (~60 species)
    CLADE_SPECIES = {
        "Primates_Apes": [
            "pan_troglodytes", "pan_paniscus", "gorilla_gorilla", "pongo_abelii", "nomascus_leucogenys"
        ],
        "Primates_OWM": [
            "macaca_mulatta", "macaca_fascicularis", "macaca_nemestrina", "papio_anubis",
            "chlorocebus_sabaeus", "theropithecus_gelada", "mandrillus_leucophaeus", "rhinopithecus_roxellana", "cercocebus_atys"
        ],
        "Primates_NWM_Strep": [
            "callithrix_jacchus", "saimiri_boliviensis_boliviensis", "cebus_imitator", "aotus_nancymaae",
            "microcebus_murinus", "otolemur_garnettii", "propithecus_coquereli", "carlito_syrichta"
        ],
        "Glires": [
            "mus_musculus", "rattus_norvegicus", "oryctolagus_cuniculus", "cavia_porcellus",
            "mesocricetus_auratus", "ictidomys_tridecemlineatus", "marmota_marmota_marmota", "ochotona_princeps"
        ],
        "Laurasiatheria": [
            "canis_lupus_familiaris", "felis_catus", "bos_taurus", "ovis_aries", "sus_scrofa",
            "equus_caballus", "ursus_americanus", "mustela_putorius_furo", "delphinapterus_leucas",
            "balaenoptera_musculus", "rhinolophus_ferrumequinum", "pteropus_vampyrus", "erinaceus_europaeus"
        ],
        "Afrotheria_Xenarthra": [
            "loxodonta_africana", "choloepus_hoffmanni", "dasypus_novemcinctus", "echinops_telfairi"
        ],
        "Marsupials_Monotremes": [
            "monodelphis_domestica", "sarcophilus_harrisii", "phascolarctos_cinereus", "vombatus_ursinus", "ornithorhynchus_anatinus"
        ],
        "Sauropsida_Amphibia_Fish": [
            "gallus_gallus", "taeniopygia_guttata", "anolis_carolinensis", "pelodiscus_sinensis",
            "xenopus_tropicalis", "danio_rerio", "oryzias_latipes", "lepisosteus_oculatus", "latimeria_chalumnae"
        ],
    }

    by_sp = {h["target"]["species"]: h["target"] for h in hom_data}
    clade_presence = {}
    ortholog_rows = []

    for clade, sp_list in CLADE_SPECIES.items():
        present_any, has_long = 0, 0
        for sp in sp_list:
            if sp not in by_sp:
                continue
            present_any += 1
            t = by_sp[sp]
            gid = t["id"]
            # Lookup gene with expand=1 to inspect ALL protein-coding transcripts (avoiding short-isoform canonical trap!)
            try:
                gobj = fetch_json(f"{ENSEMBL_URL}/lookup/id/{gid}?expand=1", prefix=f"ens_g_{sp}", allow_404=True)
            except Exception:
                continue
            if not isinstance(gobj, dict) or not gobj.get("Transcript"):
                continue
            coding_txs = []
            for tx in gobj["Transcript"]:
                tr = tx.get("Translation")
                if tr and tr.get("length"):
                    coding_txs.append((int(tr["length"]), tx["id"], tr["id"]))
            if not coding_txs:
                continue
            coding_txs.sort(reverse=True)
            max_len, best_tx, best_pid = coding_txs[0]
            min_len = coding_txs[-1][0]
            if max_len < 650:
                ortholog_rows.append({
                    "species": sp, "clade": clade, "gene_id": gid, "tx_id": best_tx,
                    "max_prot_len": max_len, "min_prot_len": min_len, "has_long_isoform": False
                })
                continue
            has_long += 1
            # Fetch protein + CDS of the TRUE longest coding transcript
            try:
                p_obj = fetch_json(f"{ENSEMBL_URL}/sequence/id/{best_pid}?type=protein", prefix=f"ens_p_{best_pid}")
                c_obj = fetch_json(f"{ENSEMBL_URL}/sequence/id/{best_tx}?type=cds", prefix=f"ens_c_{best_tx}")
            except Exception:
                continue
            o_prot = p_obj["seq"].rstrip("*")
            o_cds = c_obj["seq"]
            # Verify translation length alignment with CDS (skip if partial/ambiguous frameshift in draft assembly)
            cds_ok = (len(o_cds) >= 3 * len(o_prot)) and (translate_cds(o_cds[: 3 * len(o_prot)], stop_at_first=False).replace("X", "")[:20] == o_prot.replace("X", "")[:20])

            # Exact Gotoh affine-gap Needleman-Wunsch alignment against human Q86TD4-1 (932 aa)
            a_h, a_o = nw_align_proteins(h_prot, o_prot)

            # Partition alignment columns by human Q86TD4-1 residue index!
            dom_metrics = {}
            # Walk alignment tracking 0-based indices hi (human) and oi (ortholog)
            hi, oi = 0, 0
            col_map = {k: {"matches": 0, "aligned_pairs": 0, "gaps": 0, "cols": 0, "o_aa": [], "codon_pairs": []} for k in DOMAINS}
            for ch, co in zip(a_h, a_o):
                # Assign column to domain containing current human residue index hi (if ch=='-', assign to domain of hi if inside)
                dom_name = None
                for dn, (ds, de) in DOMAINS.items():
                    if ds <= hi < de:
                        dom_name = dn
                        break
                if dom_name is not None:
                    d = col_map[dom_name]
                    d["cols"] += 1
                    if ch != "-" and co != "-":
                        d["aligned_pairs"] += 1
                        if ch == co:
                            d["matches"] += 1
                        if cds_ok and (hi * 3 + 3 <= len(h_long_cds)) and (oi * 3 + 3 <= len(o_cds)):
                            d["codon_pairs"].append((h_long_cds[hi * 3 : hi * 3 + 3], o_cds[oi * 3 : oi * 3 + 3]))
                    else:
                        d["gaps"] += 1
                    if co != "-":
                        d["o_aa"].append(co)
                if ch != "-":
                    hi += 1
                if co != "-":
                    oi += 1

            for dn, d in col_map.items():
                o_seg = "".join(d["o_aa"])
                de_pct = round(100.0 * sum(c in "DE" for c in o_seg) / len(o_seg), 2) if o_seg else None
                net_q = (sum(c in "KR" for c in o_seg) - sum(c in "DE" for c in o_seg)) if o_seg else None
                id_over_cols = round(100.0 * d["matches"] / d["cols"], 2) if d["cols"] else None
                id_over_aligned = round(100.0 * d["matches"] / d["aligned_pairs"], 2) if d["aligned_pairs"] else None
                gap_pct = round(100.0 * d["gaps"] / d["cols"], 2) if d["cols"] else None
                ng = nei_gojobori_dnds(d["codon_pairs"]) if cds_ok else {"n_codons": 0, "dN": None, "dS": None, "dN_dS": None}
                dom_metrics[dn] = {
                    "o_len": len(o_seg),
                    "id_col_pct": id_over_cols,
                    "id_ungapped_pct": id_over_aligned,
                    "gap_pct": gap_pct,
                    "de_pct": de_pct,
                    "net_charge": net_q,
                    "dN": ng["dN"], "dS": ng["dS"], "dN_dS": ng["dN_dS"], "n_codons": ng["n_codons"],
                }

            # Also extract orthologous 9-mer aligned to human bypass 5'SS (human CDS nt 1210..1218 = codons 404[2],405,406[0..1] -> AAG|GTGGGG)!
            # Wait: human 4G CDS index of bypass 5'SS: Exon 1 (61 bp) + Bypass Exon 2 (1152 bp) = 1213 nt!
            # So exonic -3..-1 = h_long_cds[1210:1213] ("AAG") and intronic +1..+6 = h_long_cds[1213:1219] ("GTGGGG")!
            # In human amino acid coordinates (0-based):
            #   codon 403 (0-based): nt 1209..1211 = GAA (aa 404 = E) -> nt 1210,1211 = AA
            #   codon 404 (0-based): nt 1212..1214 = GGT (aa 405 = G) -> nt 1212 = G (last exonic), nt 1213..1214 = GT (intronic +1,+2!)
            #   codon 405 (0-based): nt 1215..1217 = GGG (aa 406 = G) -> nt 1215..1217 = GGG (+3,+4,+5)
            #   codon 406 (0-based): nt 1218..1220 = GAT (aa 407 = D) -> nt 1218 = G (+6)
            byp_cds_score = None
            if cds_ok:
                h_to_o = {}
                thi, toi = 0, 0
                for ch, co in zip(a_h, a_o):
                    if ch != "-":
                        h_to_o[thi] = toi if co != "-" else None
                        thi += 1
                    if co != "-":
                        toi += 1
                # Need orthologous codons aligned to human 0-based aa 403, 404, 405, 406!
                oc = [h_to_o.get(k) for k in (403, 404, 405, 406)]
                if all(x is not None and x * 3 + 3 <= len(o_cds) for x in oc):
                    c403, c404, c405, c406 = [o_cds[x * 3 : x * 3 + 3] for x in oc]
                    o_nine = c403[1:3] + c404 + c405 + c406[0]
                    byp_cds_score = score_5ss(o_nine)

            ortholog_rows.append({
                "species": sp, "clade": clade, "gene_id": gid, "tx_id": best_tx, "prot_id": best_pid,
                "max_prot_len": len(o_prot), "min_prot_len": min_len, "has_long_isoform": True,
                "cds_verified": cds_ok, "domains": dom_metrics, "bypass_5ss_cds_ortholog": byp_cds_score,
            })
        clade_presence[clade] = {"queried": present_any, "with_long_isoform": has_long}

    long_rows = [r for r in ortholog_rows if r["has_long_isoform"]]
    print(f"Phylogenetic audit across {len(ortholog_rows)} vertebrate orthologs: {len(long_rows)} true long-isoform (>=650 aa) species!")
    for cl, cp in clade_presence.items():
        print(f"  {cl:24s}: {cp['with_long_isoform']:2d} / {cp['queried']:2d} have annotated long-form isoform (>=650 aa)")

    # Aggregate statistics by macro-clade + paired Wilcoxon signed-rank tests!
    macro_groups = {
        "All_Primates": [r for r in long_rows if r["clade"].startswith("Primates")],
        "NonPrimate_Eutheria": [r for r in long_rows if r["clade"] in ("Glires", "Laurasiatheria", "Afrotheria_Xenarthra")],
        "Marsupials_Monotremes": [r for r in long_rows if r["clade"] == "Marsupials_Monotremes"],
        "All_LongIsoform_Mammals": [r for r in long_rows if r["clade"] != "Sauropsida_Amphibia_Fish"],
    }
    human_dom_comp = {}
    for dn, (ds, de) in DOMAINS.items():
        seg = h_prot[ds:de]
        human_dom_comp[dn] = {
            "len": len(seg),
            "de_pct": round(100.0 * sum(c in "DE" for c in seg) / len(seg), 2),
            "kr_pct": round(100.0 * sum(c in "KR" for c in seg) / len(seg), 2),
            "net_charge": sum(c in "KR" for c in seg) - sum(c in "DE" for c in seg),
        }

    clade_summary = {}
    print("\n  --- Evolutionary Conservation Summary (Excised 75-aa vs Retained Acidic vs Shared C-term) ---")
    for gname, rows in macro_groups.items():
        if not rows:
            continue
        gsum = {"n_species": len(rows), "domains": {}}
        for dn in ("retained_acidic", "excised_75aa", "shared_cterm"):
            id_c = [r["domains"][dn]["id_col_pct"] for r in rows if r["domains"][dn]["id_col_pct"] is not None]
            id_u = [r["domains"][dn]["id_ungapped_pct"] for r in rows if r["domains"][dn]["id_ungapped_pct"] is not None]
            gaps = [r["domains"][dn]["gap_pct"] for r in rows if r["domains"][dn]["gap_pct"] is not None]
            lens = [r["domains"][dn]["o_len"] for r in rows]
            des  = [r["domains"][dn]["de_pct"] for r in rows if r["domains"][dn]["de_pct"] is not None]
            omgs = [r["domains"][dn]["dN_dS"] for r in rows if r["domains"][dn]["dN_dS"] is not None]
            dns  = [r["domains"][dn]["dN"] for r in rows if r["domains"][dn]["dN"] is not None]
            dss  = [r["domains"][dn]["dS"] for r in rows if r["domains"][dn]["dS"] is not None]
            gsum["domains"][dn] = {
                "median_id_col_pct": round(float(np.median(id_c)), 2),
                "mean_id_col_pct": round(float(np.mean(id_c)), 2),
                "median_id_ungapped_pct": round(float(np.median(id_u)), 2),
                "median_gap_pct": round(float(np.median(gaps)), 2),
                "len_mean": round(float(np.mean(lens)), 1),
                "len_cv_pct": round(100.0 * float(np.std(lens, ddof=1)) / float(np.mean(lens)), 2) if len(lens) > 1 and np.mean(lens) > 0 else 0.0,
                "median_de_pct": round(float(np.median(des)), 2) if des else None,
                "n_dnds": len(omgs),
                "median_dN": round(float(np.median(dns)), 4) if dns else None,
                "median_dS": round(float(np.median(dss)), 4) if dss else None,
                "median_dN_dS": round(float(np.median(omgs)), 4) if omgs else None,
            }
        # Paired Wilcoxon signed-rank tests (excised_75aa vs retained_acidic; excised_75aa vs shared_cterm)
        tests = {}
        for comp_dn in ("retained_acidic", "shared_cterm"):
            for metric in ("id_col_pct", "gap_pct", "dN_dS"):
                pairs = [(r["domains"]["excised_75aa"][metric], r["domains"][comp_dn][metric])
                         for r in rows if r["domains"]["excised_75aa"][metric] is not None and r["domains"][comp_dn][metric] is not None]
                if len(pairs) >= 6:
                    x = np.array([p[0] for p in pairs])
                    y = np.array([p[1] for p in pairs])
                    diff = x - y
                    if np.any(diff != 0):
                        w_stat, w_p = stats.wilcoxon(x, y)
                        tests[f"excised_vs_{comp_dn}_{metric}"] = {"n": len(pairs), "median_diff": round(float(np.median(diff)), 4), "wilcoxon_p": float(w_p)}
        gsum["wilcoxon_tests"] = tests
        clade_summary[gname] = gsum
        print(f"\n  [{gname}] (N={len(rows)} species):")
        for dn in ("retained_acidic", "excised_75aa", "shared_cterm"):
            dm = gsum["domains"][dn]
            print(f"    {dn:16s}: med_ID={dm['median_id_col_pct']:5.1f}% (ungap={dm['median_id_ungapped_pct']:5.1f}%) | med_gap={dm['median_gap_pct']:5.1f}% | lenCV={dm['len_cv_pct']:5.1f}% | D+E={dm['median_de_pct']}% | med_dN/dS={dm['median_dN_dS']} (n={dm['n_dnds']})")
        for tk, tv in tests.items():
            print(f"    Wilcoxon {tk}: n={tv['n']}, med_diff={tv['median_diff']:+.4f}, P={tv['wilcoxon_p']:.3e}")

    # 3.2 Cryptic Bypass 5'SS (chr16:4206953) & Full Exon 5'SS (chr16:4206727) Conservation via Ensembl EPO!
    print("\n  --- Cryptic Bypass 5'SS (4206953) vs Full-Exon 5'SS (4206727) EPO Conservation & Scoring ---")
    # Fetch GRCh38 exact 9-mers first (minus strand):
    # Bypass 5'SS exon ends at 4206953 (minus strand); 9-mer (-3..-1 exonic | +1..+6 intronic) = plus strand 4206947..4206955 revcomp!
    dna_ex2 = fetch_json(f"{ENSEMBL_URL}/sequence/region/human/16:4206600..4208200:1", prefix="ens_dna_ex2")["seq"]
    byp_9mer_h = revcomp(dna_ex2[4206947 - 4206600 : 4206955 - 4206600 + 1])
    full_9mer_h = revcomp(dna_ex2[4206721 - 4206600 : 4206729 - 4206600 + 1])
    # Also secondary bypass 5'SS at 4206989 (ENST00001030349, 845 aa): plus 4206983..4206991 revcomp
    byp2_9mer_h = revcomp(dna_ex2[4206983 - 4206600 : 4206991 - 4206600 + 1])
    human_5ss_scores = {
        "full_exon_5ss_4206727": score_5ss(full_9mer_h),
        "bypass_5ss_4206953": score_5ss(byp_9mer_h),
        "secondary_bypass_5ss_4206989": score_5ss(byp2_9mer_h),
    }
    for k, v in human_5ss_scores.items():
        print(f"  Human {k:30s}: {v}")

    epo_audit = {}
    for ss_name, reg_str, target_anchor_start, target_anchor_end in [
        ("bypass_5ss_4206953", "16:4206947..4206955:1", 4206947, 4206955),
        ("full_exon_5ss_4206727", "16:4206721..4206729:1", 4206721, 4206729),
    ]:
        epo_audit[ss_name] = {}
        for grp, method in [("primates", "EPO"), ("mammals", "EPO_EXTENDED")]:
            url = f"{ENSEMBL_URL}/alignment/region/human/{reg_str}?species_set_group={grp}&method={method}&aligned=1"
            aln = fetch_json(url, prefix=f"ens_epo_{ss_name}_{grp}", allow_404=True)
            sp_scores = []
            if isinstance(aln, list) and aln:
                # Find block containing homo_sapiens
                blk = next((b for b in aln if any(s.get("species") == "homo_sapiens" for s in b.get("alignments", []))), aln[0])
                h_aln = next((s for s in blk.get("alignments", []) if s.get("species") == "homo_sapiens"), None)
                if h_aln:
                    h_seq = h_aln["seq"]
                    # Map non-gap positions of human sequence (which is plus strand 4206947..4206955 or minus if strand=-1)
                    non_gap_cols = [idx for idx, ch in enumerate(h_seq) if ch != "-"]
                    if len(non_gap_cols) == 9:
                        seen_sp = set()
                        for s in blk.get("alignments", []):
                            sp = s.get("species")
                            if not sp or sp.startswith("ancestral") or "[" in sp or "-" in sp or sp in seen_sp:
                                continue
                            seen_sp.add(sp)
                            raw9 = "".join(s["seq"][idx] for idx in non_gap_cols)
                            if "-" in raw9:
                                sp_scores.append({"species": sp, "seq": raw9, "is_gt": False, "shapiro_senapathy": None, "u1_bp": None})
                            else:
                                # Flip to coding minus strand if h_aln is on plus strand (+1)
                                coding9 = revcomp(raw9) if h_aln.get("strand", 1) == 1 else raw9
                                sc = score_5ss(coding9)
                                sc["species"] = sp
                                sp_scores.append(sc)
            n_tot = len(sp_scores)
            n_gt = sum(1 for x in sp_scores if x.get("is_gt"))
            valid_ss = [x["shapiro_senapathy"] for x in sp_scores if x.get("shapiro_senapathy") is not None]
            epo_audit[ss_name][grp] = {
                "n_species": n_tot,
                "n_gt_conserved": n_gt,
                "gt_pct": round(100.0 * n_gt / n_tot, 1) if n_tot else 0.0,
                "median_shapiro_senapathy": round(float(np.median(valid_ss)), 2) if valid_ss else None,
                "species_rows": sp_scores,
            }
            print(f"  EPO {ss_name:22s} [{grp:8s}]: GT conserved in {n_gt:2d}/{n_tot:2d} ({epo_audit[ss_name][grp]['gt_pct']:5.1f}%) | med SS score={epo_audit[ss_name][grp]['median_shapiro_senapathy']}")

    # Summarize CDS-aligned orthologous bypass 5'SS across ALL 31 long-isoform mammals!
    cds_byp_mammals = [r for r in long_rows if r["clade"] != "Sauropsida_Amphibia_Fish" and r.get("bypass_5ss_cds_ortholog")]
    cds_byp_nonprimate = [r for r in cds_byp_mammals if not r["clade"].startswith("Primates")]
    cds_byp_primate = [r for r in cds_byp_mammals if r["clade"].startswith("Primates")]
    cds_byp_summary = {
        "n_mammals_aligned": len(cds_byp_mammals),
        "n_mammals_gt": sum(1 for r in cds_byp_mammals if r["bypass_5ss_cds_ortholog"]["is_gt"]),
        "n_primates_aligned": len(cds_byp_primate),
        "n_primates_gt": sum(1 for r in cds_byp_primate if r["bypass_5ss_cds_ortholog"]["is_gt"]),
        "n_nonprimate_mammals_aligned": len(cds_byp_nonprimate),
        "n_nonprimate_mammals_gt": sum(1 for r in cds_byp_nonprimate if r["bypass_5ss_cds_ortholog"]["is_gt"]),
        "gt_species": [(r["species"], r["clade"], r["bypass_5ss_cds_ortholog"]["seq"], r["bypass_5ss_cds_ortholog"]["shapiro_senapathy"]) for r in cds_byp_mammals if r["bypass_5ss_cds_ortholog"]["is_gt"]],
        "non_gt_examples": [(r["species"], r["clade"], r["bypass_5ss_cds_ortholog"]["seq"], r["bypass_5ss_cds_ortholog"]["shapiro_senapathy"]) for r in cds_byp_mammals if not r["bypass_5ss_cds_ortholog"]["is_gt"]][:12],
    }
    print(f"  CDS-aligned Bypass 5'SS across mammals: GT in {cds_byp_summary['n_mammals_gt']}/{cds_byp_summary['n_mammals_aligned']} mammals "
          f"(Primates: {cds_byp_summary['n_primates_gt']}/{cds_byp_summary['n_primates_aligned']}; Non-primate mammals: {cds_byp_summary['n_nonprimate_mammals_gt']}/{cds_byp_summary['n_nonprimate_mammals_aligned']})")
    print(f"    GT-carrying mammalian species: {cds_byp_summary['gt_species']}")

    return {
        "human_domain_composition": human_dom_comp,
        "clade_long_isoform_presence": clade_presence,
        "n_orthologs_audited": len(ortholog_rows),
        "n_long_isoform_orthologs": len(long_rows),
        "clade_summary": clade_summary,
        "ortholog_rows": ortholog_rows,
        "human_5ss_scores": human_5ss_scores,
        "epo_5ss_conservation": epo_audit,
        "cds_bypass_5ss_mammal_summary": cds_byp_summary,
    }


# ===========================================================================
# MODULE 4: PUBLIC TISSUE PROTEOMICS & SPLICING AUDIT
# ===========================================================================
def run_module4():
    print("\n" + "=" * 85)
    print("MODULE 4: PUBLIC TISSUE PROTEOMICS & SPLICING AUDIT (EBI Proteomics / UniProt / PRIDE / GTEx v10)")
    print("=" * 85)

    # 4.1 Fetch exact protein sequences & compute exact tryptic / Lys-C / chymotryptic junction peptides!
    def get_up_seq(acc):
        txt = fetch_text(f"https://rest.uniprot.org/uniprotkb/{acc}.fasta", prefix=f"upfa_{acc}")
        return "".join(l.strip() for l in txt.splitlines() if not l.startswith(">"))

    seq_932 = get_up_seq("Q86TD4-1")
    seq_473 = get_up_seq("Q86TD4-2")
    seq_486 = get_up_seq("I3L4D6")
    seq_857 = get_up_seq("A0ACP2B1M9")
    seq_845 = get_up_seq("A0ACP2DBB1")
    # Verify A0ACP2B1M9 == NP_001422369.1
    ref_857_fa = fetch_text("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id=NP_001422369.1&rettype=fasta&retmode=text", prefix="ncbi_NP_001422369")
    seq_np857 = "".join(l.strip() for l in ref_857_fa.splitlines() if not l.startswith(">"))
    assert seq_857 == seq_np857, "A0ACP2B1M9 differs from NP_001422369.1!"

    def digest_trypsin(seq: str, missed: int = 0):
        """Standard trypsin cleavage after K/R unless followed by P (returns list of (start_1b, end_1b, pep))."""
        cuts = [0]
        for i in range(len(seq) - 1):
            if seq[i] in "KR" and seq[i + 1] != "P":
                cuts.append(i + 1)
        cuts.append(len(seq))
        peps = []
        for idx in range(len(cuts) - 1):
            for mc in range(missed + 1):
                if idx + 1 + mc < len(cuts):
                    s, e = cuts[idx], cuts[idx + 1 + mc]
                    peps.append((s + 1, e, seq[s:e], mc))
        return peps

    # Exact junction boundaries (1-based residue index of last residue of upstream exon | first residue of downstream exon):
    #   473-aa short isoform (Q86TD4-2):  Exon 1 ends at aa 20 (GQA), Exon 3 starts at aa 21 (EETED...) -> junction between 20 and 21!
    #   932-aa full long isoform (Q86TD4-1): Exon 1|2 at 20|21 (GQA|ELQVS); Exon 2|3 at 479|480 (IIVAQ|EETED)!
    #   857-aa bypass isoform (A0ACP2B1M9): Exon 2(byp)|3 at 404|405 (GGEPQE|EETED)!
    #   486-aa NMD GRCh38 ref (I3L4D6): frameshift starts at aa 470 (...EGHQ|GEGESHHCCPGRDGGCK, aa 470-486)
    junction_audit = {}
    for jname, seq, jpos, label in [
        ("short_473_ex1_ex3",    seq_473, 20,  "Exon 1 | Exon 3 (473-aa short)"),
        ("full_932_ex1_ex2",     seq_932, 20,  "Exon 1 | Exon 2 (long-form N-term)"),
        ("full_932_ex2_ex3",     seq_932, 479, "Exon 2 full | Exon 3 (932-aa full long)"),
        ("bypass_857_ex2b_ex3",  seq_857, 404, "Exon 2 bypass | Exon 3 (857-aa bypass)"),
        ("bypass_845_ex2b2_ex3", seq_845, 392, "Exon 2 bypass2 | Exon 3 (845-aa secondary bypass)"),
        ("nmd_486_fs_tail",      seq_486, 472, "Frameshift C-term tail (486-aa GRCh38 NMD)"),
    ]:
        peps0 = digest_trypsin(seq, missed=0)
        spanning = [p for p in peps0 if p[0] <= jpos < p[1]]
        p0 = spanning[0] if spanning else None
        if p0:
            pseq = p0[2]
            de_cnt = sum(c in "DE" for c in pseq)
            kr_cnt = sum(c in "KR" for c in pseq)
            # Check MS proteotypicity: ideal tryptic length 7-25 aa, not hyper-acidic
            ms_feasible = (7 <= len(pseq) <= 30) and (de_cnt / len(pseq) < 0.45)
            junction_audit[jname] = {
                "label": label, "junction_aa": jpos, "context_20aa": f"{seq[jpos-10:jpos]}|{seq[jpos:jpos+10]}",
                "tryptic_start": p0[0], "tryptic_end": p0[1], "tryptic_len": len(pseq),
                "tryptic_seq": pseq, "de_count": de_cnt, "de_pct": round(100.0 * de_cnt / len(pseq), 1),
                "net_charge_pH7": kr_cnt - de_cnt, "standard_trypsin_ms_feasible": ms_feasible,
            }
            print(f"  [{jname:22s}] ctx={junction_audit[jname]['context_20aa']} | tryptic len={len(pseq):2d} aa, D+E={de_cnt}/{len(pseq)} ({junction_audit[jname]['de_pct']}%), feasible={ms_feasible}")
            print(f"      pep = {pseq}")

    # Also digest the excised 75-aa spacer (aa 405-479 of Q86TD4-1) with trypsin
    peps_932_all = digest_trypsin(seq_932, missed=0)
    excised_tryptic = [
        {"start": s, "end": e, "len": len(p), "seq": p, "de_pct": round(100.0 * sum(c in "DE" for c in p) / len(p), 1)}
        for s, e, p, _ in peps_932_all if not (e < 405 or s > 479)
    ]
    print(f"\n  Predicted tryptic peptides overlapping excised 75-aa spacer (aa 405-479): {len(excised_tryptic)}")
    for ep in excised_tryptic:
        print(f"    aa {ep['start']:3d}-{ep['end']:3d} (len={ep['len']:2d}, D+E={ep['de_pct']:4.1f}%): {ep['seq']}")

    # 4.2 Query EBI Proteins Proteomics API (PeptideAtlas, MassIVE, PRIDE, MaxQB, CPTAC) for ALL human SRL entries!
    ebi_prot_accs = ["Q86TD4", "I3L4D6", "A0ACP2B1M9", "A0ACP2DBB1", "A0ACI8VJ47"]
    obs_peptides = {}  # seq -> dict(sources, accessions, peptide_atlas_ids, unique_flags)
    acc_counts = {}
    for acc in ebi_prot_accs:
        pdata = fetch_json(f"https://www.ebi.ac.uk/proteins/api/proteomics/{acc}", prefix=f"ebi_prot_{acc}", allow_404=True)
        feats = pdata.get("features", []) if isinstance(pdata, dict) else []
        pseq = pdata.get("sequence", "") if isinstance(pdata, dict) else ""
        acc_counts[acc] = {"seq_len": len(pseq), "n_features": len(feats)}
        for f in feats:
            pep = f.get("peptide") or (pseq[int(f["begin"]) - 1 : int(f["end"])] if pseq and f.get("begin") and f.get("end") else "")
            if not pep:
                continue
            rec = obs_peptides.setdefault(pep, {"peptide": pep, "len": len(pep), "sources": set(), "ids": set(), "mapped_accs": set(), "unique_flag": f.get("unique")})
            rec["mapped_accs"].add(acc)
            for ev in f.get("evidences") or []:
                src = ev.get("source") or {}
                if src.get("name"):
                    rec["sources"].add(src["name"])
                if src.get("id"):
                    rec["ids"].add(src["id"])
        print(f"  EBI Proteomics {acc:12s} (len={len(pseq):3d}): {len(feats):3d} peptide features")

    # Map EVERY observed unique human MS peptide onto Q86TD4-1 (932), Q86TD4-2 (473), A0ACP2B1M9 (857), and I3L4D6 (486)!
    domain_obs = {
        "signal_1_17": [],
        "retained_long_18_404": [],
        "excised_75aa_405_479": [],
        "shared_cterm_480_932": [],
        "junction_473_short": [],
        "junction_932_full": [],
        "junction_857_bypass": [],
        "junction_845_bypass2": [],
        "tail_486_nmd_fs": [],
        "unmapped_other": [],
    }
    for pep, rec in sorted(obs_peptides.items()):
        rec_clean = {
            "peptide": pep, "len": len(pep),
            "sources": sorted(rec["sources"]),
            "ids": sorted(rec["ids"])[:5],
            "mapped_accs": sorted(rec["mapped_accs"]),
        }
        mapped = False
        # Check isoform-specific junctions first!
        # Short 473 junction: spans aa 20|21 of Q86TD4-2
        i473 = seq_473.find(pep)
        if i473 >= 0 and (i473 + 1 <= 20 < i473 + len(pep)):
            rec_clean["pos_473"] = f"{i473+1}-{i473+len(pep)}"
            domain_obs["junction_473_short"].append(rec_clean)
            mapped = True
        # Bypass 857 junction: spans aa 404|405 of A0ACP2B1M9
        i857 = seq_857.find(pep)
        if i857 >= 0 and (i857 + 1 <= 404 < i857 + len(pep)):
            rec_clean["pos_857"] = f"{i857+1}-{i857+len(pep)}"
            domain_obs["junction_857_bypass"].append(rec_clean)
            mapped = True
        # Bypass 845 junction: spans aa 392|393 of A0ACP2DBB1
        i845 = seq_845.find(pep)
        if i845 >= 0 and (i845 + 1 <= 392 < i845 + len(pep)):
            rec_clean["pos_845"] = f"{i845+1}-{i845+len(pep)}"
            domain_obs["junction_845_bypass2"].append(rec_clean)
            mapped = True
        # NMD 486 frameshift tail: overlaps aa 471-486 of I3L4D6 (not in Q86TD4-1)
        i486 = seq_486.find(pep)
        if i486 >= 0 and (i486 + len(pep) >= 471) and (seq_932.find(pep) < 0):
            rec_clean["pos_486"] = f"{i486+1}-{i486+len(pep)}"
            domain_obs["tail_486_nmd_fs"].append(rec_clean)
            mapped = True

        # Map onto 932-aa Q86TD4-1
        i932 = seq_932.find(pep)
        if i932 >= 0:
            s1, e1 = i932 + 1, i932 + len(pep)
            rec_clean["pos_932"] = f"{s1}-{e1}"
            if s1 <= 479 < e1:
                domain_obs["junction_932_full"].append(rec_clean)
            elif e1 <= 17:
                domain_obs["signal_1_17"].append(rec_clean)
            elif s1 <= 404 and e1 <= 404:
                domain_obs["retained_long_18_404"].append(rec_clean)
            elif not (e1 < 405 or s1 > 479):
                domain_obs["excised_75aa_405_479"].append(rec_clean)
            elif s1 >= 480:
                domain_obs["shared_cterm_480_932"].append(rec_clean)
            mapped = True

        if not mapped:
            domain_obs["unmapped_other"].append(rec_clean)

    print(f"\n  --- Observed Human MS Peptides Across SRL Domains & Isoform Junctions (Unique peptides = {len(obs_peptides)}) ---")
    for k, v in domain_obs.items():
        print(f"    {k:24s}: {len(v):2d} peptides" + (f" -> {[x['peptide'] + ' (' + x.get('pos_932', x.get('pos_473', '')) + ')' for x in v[:6]]}" if v else ""))

    # 4.3 Check PRIDE Archive v2 API for human striated muscle / cardiac SRL proteomics studies
    pride_q = fetch_json("https://www.ebi.ac.uk/pride/ws/archive/v2/projects?keyword=skeletal%20muscle%20sarcalumenin&pageSize=10", prefix="pride_srl_muscle", allow_404=True)
    pride_q2 = fetch_json("https://www.ebi.ac.uk/pride/ws/archive/v2/projects?keyword=human%20heart%20proteome&pageSize=5", prefix="pride_heart", allow_404=True)
    pride_hits = len(pride_q) if isinstance(pride_q, list) else 0

    # 4.4 GTEx v10 Median Junction Expression Audit across Striated Muscle & Cardiac Tissues
    print("\n  --- GTEx v10 Striated Muscle / Cardiac SRL Splice Junction Stoichiometry ---")
    gid = "ENSG00000185739.13"
    j_data = fetch_json(f"{GTEX_URL}/expression/medianJunctionExpression?gencodeId={gid}&datasetId=gtex_v10&itemsPerPage=500", prefix="gtex_med_junc")["data"]
    j_audit = {}
    for tis in ["Muscle_Skeletal", "Heart_Left_Ventricle", "Heart_Atrial_Appendage", "Artery_Tibial", "Artery_Coronary"]:
        rows = [r for r in j_data if r["tissueSiteDetailId"] == tis]
        # Map junctions involving exon 1 (4242006), exon 2 (4208105, 4206952, 4206988, 4206726), exon 3 (4204635)
        jmap = {r["junctionId"]: round(r["median"], 2) for r in rows}
        short_skip = next((v for k, v in jmap.items() if "4204635" in k and "4242006" in k), 0.0)
        long_3ss   = next((v for k, v in jmap.items() if "4208105" in k and "4242006" in k), 0.0)
        full_5ss   = next((v for k, v in jmap.items() if "4204635" in k and "4206726" in k), 0.0)
        byp_5ss    = next((v for k, v in jmap.items() if "4204635" in k and "4206952" in k), 0.0)
        byp2_5ss   = next((v for k, v in jmap.items() if "4204635" in k and "4206988" in k), 0.0)
        tot_5ss = short_skip + full_5ss + byp_5ss + byp2_5ss
        j_audit[tis] = {
            "short_skip_4204635_4242006": short_skip,
            "long_3ss_4208105_4242006": long_3ss,
            "full_5ss_4204635_4206726": full_5ss,
            "bypass_5ss_4204635_4206952": byp_5ss,
            "bypass2_5ss_4204635_4206988": byp2_5ss,
            "short_fraction_pct": round(100.0 * short_skip / (short_skip + long_3ss), 2) if (short_skip + long_3ss) > 0 else None,
            "bypass_share_of_long_5ss_pct": round(100.0 * byp_5ss / (full_5ss + byp_5ss + byp2_5ss), 2) if (full_5ss + byp_5ss + byp2_5ss) > 0 else None,
            "all_exon1_3_junctions": {k: v for k, v in jmap.items() if any(x in k for x in ["4204635", "4206726", "4206952", "4206988", "4208105", "4242006"])},
        }
        print(f"  {tis:24s}: short_skip={short_skip:6.1f} | long_3SS={long_3ss:5.1f} | full_5SS={full_5ss:5.1f} | bypass_5SS={byp_5ss:5.1f} | bypass2={byp2_5ss:4.1f} | short%={j_audit[tis]['short_fraction_pct']}% | bypass/long={j_audit[tis]['bypass_share_of_long_5ss_pct']}%")

    return {
        "junction_tryptic_audit": junction_audit,
        "excised_75aa_tryptic_peptides": excised_tryptic,
        "ebi_proteomics_accessions": acc_counts,
        "total_unique_observed_peptides": len(obs_peptides),
        "observed_peptides_by_domain": domain_obs,
        "pride_srl_muscle_projects": pride_hits,
        "gtex_v10_junction_stoichiometry": j_audit,
    }


def main():
    t0 = time.time()
    results = {}
    results["module1_allelic_series"] = run_module1()
    results["module2_phenotypes_power"] = run_module2(results["module1_allelic_series"])
    results["module3_evolution_conservation"] = run_module3()
    results["module4_proteomics_splicing"] = run_module4()
    OUT_JSON.write_text(json.dumps(results, indent=2, default=str))
    print(f"\n[DONE] Completed all 4 follow-up modules in {time.time() - t0:.1f}s -> {OUT_JSON}")


if __name__ == "__main__":
    main()

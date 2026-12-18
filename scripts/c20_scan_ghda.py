#!/usr/bin/env python3
"""
Stage 2 helper: Exhaustive scan of GHDA01.1 (344,409 contigs) for:
  1. Stop-rich ORFs (TAA/TAG -> Q, TGA -> *) vs TGA-rich ORFs (TGA -> W, TAA/TAG -> *)
  2. Ordinary ORFs (standard code >= 200 aa with clean terminal TAA/TAG + 3' UTR)
  3. Nucleotide +4 context around internal stops vs terminal stops
  4. eRF1 (ETF1) translational release factor motifs in GHDA01.1
"""

import gzip
import json
import re
from collections import Counter
from pathlib import Path
from Bio.Seq import Seq

DATA_DIR = Path("/Users/andrewrobinson/research/claude-conjectures-verifications/data/c20")
GHDA_PATH = DATA_DIR / "GHDA01.1.fsa_nt.gz"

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
# Ciliate code (table 6): TAA/TAG -> Q, TGA -> *
CODE6 = dict(STD_TABLE)
CODE6['TAA'] = 'Q'
CODE6['TAG'] = 'Q'
# TGA-sense code (table 4/10 control): TGA -> W, TAA/TAG -> *
CODE_TGA = dict(STD_TABLE)
CODE_TGA['TGA'] = 'W'

RC_TRANS = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s):
    return s.translate(RC_TRANS)[::-1]


def iter_fasta_gz(path):
    name, chunks = None, []
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks).upper()
                name = line[1:].strip().split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
        if name is not None:
            yield name, "".join(chunks).upper()


def translate_frame(seq, table):
    n = (len(seq) // 3) * 3
    return "".join(table.get(seq[i:i+3], "X") for i in range(0, n, 3))


def scan_ghda():
    n_contigs = 0
    total_bp = 0
    stop_rich_taatag = []
    stop_rich_tga = []
    ordinary_controls = []
    erf1_hits = []

    # Track internal vs terminal +4 base
    for cid, seq in iter_fasta_gz(GHDA_PATH):
        n_contigs += 1
        L = len(seq)
        total_bp += L
        if L < 450:
            continue

        rc = revcomp(seq)
        best_c6 = None
        best_std_len = 0
        best_std_info = None
        best_tga = None

        for strand, s in (("+", seq), ("-", rc)):
            for frame in (0, 1, 2):
                sub = s[frame:]
                # Standard code longest ORF
                std_aa = translate_frame(sub, STD_TABLE)
                if "TASNIKS" in std_aa or "TSNIKS" in std_aa or "GTASNIK" in std_aa:
                    erf1_hits.append({"contig": cid, "strand": strand, "frame": frame, "len_nt": L, "aa": std_aa})

                # Longest standard ORF (M to * or edge to *)
                pos = 0
                for seg in std_aa.split("*"):
                    sl = len(seg)
                    if sl > best_std_len:
                        best_std_len = sl
                        nt_end = frame + (pos + sl) * 3
                        stop_cod = s[nt_end:nt_end+3] if nt_end + 3 <= L else ""
                        m_idx = seg.find("M")
                        best_std_info = {
                            "contig": cid, "strand": strand, "frame": frame,
                            "orf_len": sl, "m_orf_len": sl - m_idx if m_idx >= 0 else 0,
                            "nt_start": frame + pos * 3, "nt_end": nt_end,
                            "stop_codon": stop_cod, "utr3_len": L - (nt_end + 3) if stop_cod else 0,
                            "plus4": s[nt_end+3:nt_end+4] if nt_end + 4 <= L else "",
                            "aa": seg,
                        }
                    pos += sl + 1

                # Code 6 (TAA/TAG -> Q, TGA -> *)
                c6_aa = translate_frame(sub, CODE6)
                pos = 0
                for seg in c6_aa.split("*"):
                    sl = len(seg)
                    if sl >= 180:
                        nt_start = frame + pos * 3
                        nt_end = nt_start + sl * 3
                        # Count internal TAA/TAG codons in this segment
                        stops = []
                        caa = cag = 0
                        for idx in range(sl):
                            cod = s[nt_start + idx*3 : nt_start + idx*3 + 3]
                            if cod in ("TAA", "TAG"):
                                plus4 = s[nt_start + idx*3 + 3 : nt_start + idx*3 + 4]
                                stops.append((idx, cod, plus4))
                            elif cod == "CAA":
                                caa += 1
                            elif cod == "CAG":
                                cag += 1
                        if len(stops) >= 3:
                            # Prefer segments with high internal stop count and long ORF
                            # Trim leading/trailing? Keep full segment
                            cand = {
                                "contig": cid, "strand": strand, "frame": frame,
                                "len_nt": L, "orf_len": sl, "nt_start": nt_start, "nt_end": nt_end,
                                "n_stops": len(stops),
                                "n_taa": sum(1 for _, c, _ in stops if c == "TAA"),
                                "n_tag": sum(1 for _, c, _ in stops if c == "TAG"),
                                "n_caa": caa, "n_cag": cag,
                                "stops": stops,
                                "gc": round((s[nt_start:nt_end].count("G") + s[nt_start:nt_end].count("C")) / max(1, nt_end - nt_start), 4),
                                "aa_q": seg,
                                "cds_nt": s[nt_start:nt_end],
                            }
                            if best_c6 is None or (cand["orf_len"], cand["n_stops"]) > (best_c6["orf_len"], best_c6["n_stops"]):
                                best_c6 = cand
                    pos += sl + 1

                # Control: TGA -> W, TAA/TAG -> *
                tga_aa = translate_frame(sub, CODE_TGA)
                pos = 0
                for seg in tga_aa.split("*"):
                    sl = len(seg)
                    if sl >= 180:
                        nt_start = frame + pos * 3
                        nt_end = nt_start + sl * 3
                        n_tga = sum(1 for idx in range(sl) if s[nt_start + idx*3 : nt_start + idx*3 + 3] == "TGA")
                        if n_tga >= 3:
                            if best_tga is None or sl > best_tga["orf_len"]:
                                best_tga = {"contig": cid, "orf_len": sl, "n_tga": n_tga, "std_len": best_std_len}
                    pos += sl + 1

        # Keep stop-rich TAA/TAG candidates where code-6 ORF significantly exceeds standard ORF
        if best_c6 is not None:
            best_c6["best_std_len"] = best_std_len
            best_c6["extension_ratio"] = round(best_c6["orf_len"] / max(1, best_std_len), 3)
            # Require that standard ORF doesn't explain the whole contig (i.e. code 6 extends by >= 1.3x and >= 80 aa)
            if best_c6["orf_len"] >= best_std_len + 60 and best_c6["extension_ratio"] >= 1.25:
                stop_rich_taatag.append(best_c6)

        if best_tga is not None and best_tga["orf_len"] >= best_std_len + 60 and best_tga["orf_len"] / max(1, best_std_len) >= 1.25:
            stop_rich_tga.append(best_tga)

        # Ordinary control: clean standard ORF >= 200 aa with M start, terminal TAA/TAG, and >= 45 nt 3'UTR
        if (
            best_c6 is None
            and best_std_info is not None
            and best_std_info["m_orf_len"] >= 200
            and best_std_info["stop_codon"] in ("TAA", "TAG")
            and best_std_info["utr3_len"] >= 45
            and len(ordinary_controls) < 3000
        ):
            s = seq if best_std_info["strand"] == "+" else rc
            utr3_nt = s[best_std_info["nt_end"] + 3 : best_std_info["nt_end"] + 93]
            utr3_aa = translate_frame(utr3_nt, STD_TABLE).split("*")[0]
            ordinary_controls.append({
                "contig": cid,
                "strand": best_std_info["strand"],
                "frame": best_std_info["frame"],
                "orf_len": best_std_info["orf_len"],
                "stop_codon": best_std_info["stop_codon"],
                "plus4": best_std_info["plus4"],
                "aa_prefix": best_std_info["aa"][-40:],
                "aa_suffix": utr3_aa[:30],
                "gc": round((s[best_std_info["nt_start"]:best_std_info["nt_end"]].count("G") + s[best_std_info["nt_start"]:best_std_info["nt_end"]].count("C")) / max(1, best_std_info["nt_end"] - best_std_info["nt_start"]), 4),
            })

    # Sort stop-rich by n_stops and orf_len
    stop_rich_taatag.sort(key=lambda x: (x["n_stops"], x["orf_len"]), reverse=True)

    print(f"Total contigs scanned: {n_contigs:,} ({total_bp/1e6:.1f} Mb)")
    print(f"Stop-rich TAA/TAG candidates (>=180aa, >=3 stops, >=1.25x & +60aa over std): {len(stop_rich_taatag)}")
    print(f"Control TGA-rich candidates (>=180aa, >=3 TGA, >=1.25x & +60aa over std): {len(stop_rich_tga)}")
    print(f"Ordinary control proteins collected: {len(ordinary_controls)}")
    print(f"eRF1 (TASNIKS) hits in GHDA01.1: {len(erf1_hits)}")
    for h in erf1_hits[:5]:
        print("  eRF1:", h["contig"], h["strand"], h["frame"], len(h["aa"]), "aa")

    # Summary stats on stop_rich_taatag
    gc_vals = [x["gc"] for x in stop_rich_taatag]
    low_gc = [x for x in stop_rich_taatag if x["gc"] < 0.35]
    mid_gc = [x for x in stop_rich_taatag if 0.35 <= x["gc"] <= 0.55]
    high_gc = [x for x in stop_rich_taatag if x["gc"] > 0.55]
    print(f"Stop-rich GC split: <0.35 (ciliate-like?): {len(low_gc)}, 0.35-0.55 (amphipod-like?): {len(mid_gc)}, >0.55: {len(high_gc)}")
    ord_gc = [x["gc"] for x in ordinary_controls]
    print(f"Ordinary amphipod ORF GC median: {sorted(ord_gc)[len(ord_gc)//2]:.3f} (IQR {sorted(ord_gc)[len(ord_gc)//4]:.3f}-{sorted(ord_gc)[3*len(ord_gc)//4]:.3f})")

    # Save full stop-rich candidates & ordinary controls
    with open(DATA_DIR / "ghda_stop_rich_taatag.json", "w") as f:
        json.dump(stop_rich_taatag, f)
    with open(DATA_DIR / "ghda_ordinary_controls.json", "w") as f:
        json.dump(ordinary_controls, f)
    with open(DATA_DIR / "ghda_erf1_hits.json", "w") as f:
        json.dump(erf1_hits, f, indent=2)

    # Print top 15 by GC band
    print("\nTop 10 mid-GC (0.35-0.55) stop-rich candidates:")
    for x in mid_gc[:10]:
        print(f"  {x['contig']} len={x['orf_len']}aa std={x['best_std_len']}aa stops={x['n_stops']} (TAA={x['n_taa']},TAG={x['n_tag']}) CAA={x['n_caa']} CAG={x['n_cag']} GC={x['gc']}")
    print("\nTop 10 low-GC (<0.35) stop-rich candidates:")
    for x in low_gc[:10]:
        print(f"  {x['contig']} len={x['orf_len']}aa std={x['best_std_len']}aa stops={x['n_stops']} (TAA={x['n_taa']},TAG={x['n_tag']}) CAA={x['n_caa']} CAG={x['n_cag']} GC={x['gc']}")


if __name__ == "__main__":
    scan_ghda()

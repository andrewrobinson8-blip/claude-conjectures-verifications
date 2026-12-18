#!/usr/bin/env python3
"""
Query NCBI BLASTp (nr) for discovered non-paralog stop-rich contigs from GHDA01.1
to determine:
  1. Functional identity & taxonomic affinity (Crustacea/Arthropoda vs Ciliophora/Protista)
  2. Whether internal TAA/TAG positions align to conserved Q, E, or other amino acids in homologs!
"""

import json
import re
import time
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path
import requests

DATA_DIR = Path("/Users/andrewrobinson/research/claude-conjectures-verifications/data/c20")


def run_ncbi_blastp(fasta_str, db="nr", hitlist=10):
    r = requests.post(
        "https://blast.ncbi.nlm.nih.gov/Blast.cgi",
        data={
            "CMD": "Put",
            "PROGRAM": "blastp",
            "DATABASE": db,
            "QUERY": fasta_str,
            "HITLIST_SIZE": str(hitlist),
            "EXPECT": "1e-3",
        },
        timeout=60,
    )
    r.raise_for_status()
    m = re.search(r"RID = ([A-Z0-9]+)", r.text)
    if not m:
        raise RuntimeError(f"No RID in BLAST response: {r.text[:400]}")
    rid = m.group(1)
    print(f"Submitted BLASTp ({db}) RID={rid}", flush=True)

    for attempt in range(45):
        time.sleep(8)
        st = requests.get(
            "https://blast.ncbi.nlm.nih.gov/Blast.cgi",
            params={"CMD": "Get", "FORMAT_OBJECT": "SearchInfo", "RID": rid},
            timeout=30,
        ).text
        if "Status=READY" in st:
            break
        if "Status=FAILED" in st or "Status=UNKNOWN" in st:
            raise RuntimeError(f"BLAST failed: {st[:300]}")
    else:
        raise TimeoutError(f"BLAST RID={rid} timed out")

    xml_resp = requests.get(
        "https://blast.ncbi.nlm.nih.gov/Blast.cgi",
        params={"CMD": "Get", "FORMAT_TYPE": "XML", "RID": rid},
        timeout=60,
    )
    xml_resp.raise_for_status()
    return rid, xml_resp.text


def parse_blast_xml(xml_text, sr_by_cid):
    root = ET.fromstring(xml_text)
    results = {}
    for it in root.findall(".//BlastOutput_iterations/Iteration"):
        qdef = it.findtext("Iteration_query-def", "")
        cid = qdef.split()[0]
        stop_set = {p for p, _, _ in sr_by_cid[cid]["stops"]} if cid in sr_by_cid else set()
        hits = []
        stop_aligned_aa = Counter()
        for hit in it.findall(".//Hit")[:5]:
            hdef = hit.findtext("Hit_def", "")
            hacc = hit.findtext("Hit_accession", "")
            hsp = hit.find(".//Hsp")
            if hsp is None:
                continue
            evalue = float(hsp.findtext("Hsp_evalue", "1"))
            ident = int(hsp.findtext("Hsp_identity", "0"))
            alen = int(hsp.findtext("Hsp_align-len", "1"))
            qfrom = int(hsp.findtext("Hsp_query-from", "1"))  # 1-indexed
            qseq = hsp.findtext("Hsp_qseq", "")
            hseq = hsp.findtext("Hsp_hseq", "")

            # Map query stop positions (0-indexed) onto aligned subject residues!
            qpos = qfrom - 1
            aligned_at_stops = []
            for qc, hc in zip(qseq, hseq):
                if qc != "-":
                    if qpos in stop_set and hc != "-":
                        aligned_at_stops.append((qpos, qc, hc))
                        if len(hits) == 0:  # top hit
                            stop_aligned_aa[hc] += 1
                    qpos += 1

            hits.append({
                "acc": hacc,
                "def": hdef[:160],
                "evalue": evalue,
                "pct_id": round(100.0 * ident / max(1, alen), 1),
                "align_len": alen,
                "aligned_at_stops": aligned_at_stops,
            })
        results[cid] = {
            "top_hits": hits,
            "top_hit_stop_aligned_aa": dict(stop_aligned_aa),
        }
    return results


def main():
    sr = {x["contig"]: x for x in json.load(open(DATA_DIR / "ghda_stop_rich_taatag.json"))}
    cids = [
        "GHDA01130602.1", "GHDA01191279.1", "GHDA01075405.1", "GHDA01284204.1",
        "GHDA01022324.1", "GHDA01111894.1", "GHDA01064688.1", "GHDA01076332.1",
        # Plus 2 low-GC ciliate-like contigs as positive ciliate controls!
        "GHDA01202314.1", "GHDA01297945.1",
    ]
    fasta = "\n".join(f">{c}\n{sr[c]['aa_q']}" for c in cids if c in sr)
    rid, xml_text = run_ncbi_blastp(fasta, db="nr", hitlist=8)
    with open(DATA_DIR / "blastp_nr_batch1.xml", "w") as f:
        f.write(xml_text)
    res = parse_blast_xml(xml_text, sr)
    with open(DATA_DIR / "blastp_nr_batch1.json", "w") as f:
        json.dump(res, f, indent=2)
    for cid, d in res.items():
        if d["top_hits"]:
            h0 = d["top_hits"][0]
            print(f"{cid}: top={h0['pct_id']}% ({h0['align_len']}aa, E={h0['evalue']:.1e}) | {h0['def'][:95]}")
            print(f"    stops align to (top hit): {d['top_hit_stop_aligned_aa']}")
        else:
            print(f"{cid}: NO NR HITS")


if __name__ == "__main__":
    main()

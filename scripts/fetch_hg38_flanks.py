#!/usr/bin/env python3
"""Concurrently fetch +-30 bp GRCh38 flanking sequences for all unique 3-4 bp insertion sites
in Palsson et al. dnms.tsv AND Kim et al. (Korean) sheet 2A."""

import csv
import json
import time
import urllib.request
import zipfile
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

DNM_PATH = Path("data/palsson2024/DecodeGenetics-PalssonEtAl_Nature_2024-8e49794/data/DNMs/dnms.tsv")
KOREA_PATH = Path("data/korean_moesm3.xlsx")
OUT_PATH = Path("data/hg38_flanks_ins34.json")
FLANK = 30
BATCH_SIZE = 50
URL = "https://rest.ensembl.org/sequence/region/human"
AUTOS = {f"chr{i}" for i in range(1, 23)}

def get_korean_ins34_sites():
    NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    sites = set()
    if not KOREA_PATH.exists():
        return sites
    with zipfile.ZipFile(KOREA_PATH) as z:
        ss = []
        with z.open("xl/sharedStrings.xml") as f:
            for ev, elem in ET.iterparse(f, events=("end",)):
                if elem.tag == NS + "si":
                    ss.append("".join(t.text or "" for t in elem.iter(NS + "t")))
                    elem.clear()
        header = None
        col_by_name = {}
        with z.open("xl/worksheets/sheet2.xml") as f:
            for ev, elem in ET.iterparse(f, events=("end",)):
                if elem.tag == NS + "row":
                    vals = {}
                    for c in elem:
                        col = "".join(ch for ch in c.attrib.get("r", "") if ch.isalpha())
                        t = c.attrib.get("t")
                        v = c.find(NS + "v")
                        vals[col] = "" if v is None else (ss[int(v.text)] if t == "s" else v.text)
                    if header is None:
                        header = vals
                        col_by_name = {v: k for k, v in vals.items()}
                    else:
                        ch = vals.get(col_by_name["chr"], "")
                        if ch in AUTOS:
                            pos = int(vals.get(col_by_name["pos"], "0"))
                            ref = vals.get(col_by_name["ref"], "")
                            alt = vals.get(col_by_name["alt"], "")
                            if len(ref) == 1 and len(alt) in (4, 5) and alt[0] == ref[0]:
                                sites.add((ch, pos, ref, alt))
                    elem.clear()
    return sites

def fetch_batch(batch_idx, batch):
    regions = []
    for chrom, pos, ref, alt in batch:
        c = chrom.replace("chr", "")
        start = max(1, pos - FLANK)
        end = pos + FLANK
        regions.append(f"{c}:{start}..{end}:1")

    for attempt in range(6):
        try:
            req = urllib.request.Request(
                URL,
                data=json.dumps({"regions": regions}).encode("utf-8"),
                headers={"Content-Type": "application/json", "Accept": "application/json"},
            )
            with urllib.request.urlopen(req, timeout=45) as resp:
                data = json.loads(resp.read().decode("utf-8"))
            assert len(data) == len(batch), f"Length mismatch: {len(data)} vs {len(batch)}"
            res = {}
            for (chrom, pos, ref, alt), item in zip(batch, data):
                key = f"{chrom}:{pos}:{ref}:{alt}"
                seq = item["seq"].upper()
                offset = pos - max(1, pos - FLANK)
                res[key] = {
                    "chrom": chrom,
                    "pos": pos,
                    "ref": ref,
                    "alt": alt,
                    "flank_start": max(1, pos - FLANK),
                    "flank_end": pos + FLANK,
                    "anchor_idx": offset,
                    "seq": seq,
                }
            return batch_idx, res
        except Exception as e:
            time.sleep(2 * (attempt + 1))
            last_err = e
    raise RuntimeError(f"Batch {batch_idx} failed after retries: {last_err}")

def main():
    iceland_sites = set()
    with open(DNM_PATH) as f:
        reader = csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t")
        for row in reader:
            ref, alt = row["Ref"], row["Alt"]
            if len(ref) == 1 and len(alt) in (4, 5) and alt[0] == ref[0]:
                iceland_sites.add((row["Chr"], int(row["pos"]), ref, alt))

    korean_sites = get_korean_ins34_sites()
    all_sites = sorted(iceland_sites | korean_sites)
    print(f"Iceland sites: {len(iceland_sites)}, Korean sites: {len(korean_sites)}, Union: {len(all_sites)}", flush=True)

    cache = {}
    if OUT_PATH.exists():
        cache = json.loads(OUT_PATH.read_text())
        print(f"Loaded {len(cache)} cached sites", flush=True)

    todo = [s for s in all_sites if f"{s[0]}:{s[1]}:{s[2]}:{s[3]}" not in cache]
    batches = [(i // BATCH_SIZE, todo[i:i + BATCH_SIZE]) for i in range(0, len(todo), BATCH_SIZE)]
    print(f"Fetching {len(todo)} sites in {len(batches)} batches (6 workers)...", flush=True)

    done = 0
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(fetch_batch, idx, b) for idx, b in batches]
        for fut in as_completed(futs):
            idx, res = fut.result()
            cache.update(res)
            done += 1
            if done % 5 == 0 or done == len(batches):
                OUT_PATH.write_text(json.dumps(cache))
                print(f"Completed {done}/{len(batches)} batches (total cached: {len(cache)})", flush=True)

    mismatches = 0
    for key, info in cache.items():
        if info["seq"][info["anchor_idx"]] != info["ref"]:
            mismatches += 1
            if mismatches <= 5:
                print("MISMATCH:", key, info["seq"][info["anchor_idx"]], "vs", info["ref"], flush=True)
    print(f"ALL DONE! Total cached: {len(cache)}, Ref anchor mismatches: {mismatches}", flush=True)

if __name__ == "__main__":
    main()

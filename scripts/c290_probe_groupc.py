#!/usr/bin/env python3
"""
Targeted high-depth flanking-probe verification for MC38 Group C (Kras G13R) == MCA101 fibrosarcoma:
Streams up to 350 MB of compressed FASTQ (using curl | gzip -dc for seamless multi-member bgzf/gzip)
to measure exact allele depths at Kras G13R (c.37G>C), Kras G12D, Trp53 G242V/R245L, Ptpn11 G507V,
all candidate Leuven MCA38 / Curie MCA101 somatic SNVs, and Group A/B/4th-tumor hallmarks.
"""

import json
import ssl
import subprocess
import time
import urllib.request
from collections import Counter
from pathlib import Path

WORKSPACE = Path(__file__).resolve().parent.parent
DATA = WORKSPACE / "data" / "c290_followup"
panel = json.loads((DATA / "gencode_panel_v2.json").read_text())
SSL_CTX = ssl.create_default_context()
RC_TAB = str.maketrans("ACGTNacgtn", "TGCANtgcan")
rc = lambda s: s.translate(RC_TAB)[::-1]
COMP_B = {ord("A"): "T", ord("T"): "A", ord("C"): "G", ord("G"): "C"}

PROBE_LOCI = [
    ("Kras:176:G>C(p.G13R)",        "Kras",     panel["Kras"]["cds_start"] + 36, "G", "C"),
    ("Kras:174:G>A(p.G12D)",        "Kras",     panel["Kras"]["cds_start"] + 34, "G", "A"),
    ("Trp53:881:G>T(p.G242V)",      "Trp53",    panel["Trp53"]["cds_start"] + 241 * 3 + 1, "G", "T"),
    ("Trp53:890:G>T(p.R245L)",      "Trp53",    panel["Trp53"]["cds_start"] + 244 * 3 + 1, "G", "T"),
    ("Ptpn11:1633:G>T(p.G507V)",    "Ptpn11",   panel["Ptpn11"]["cds_start"] + 506 * 3 + 1, "G", "T"),
    # Candidate MCA101 / Leuven MCA38 somatic SNVs
    ("Pkm:1067:T>A(p.L258Q)",       "Pkm",      1067, "T", "A"),
    ("Hnrnpa1:389:C>A(p.T103N)",    "Hnrnpa1",  389,  "C", "A"),
    ("Eef1g:338:G>T(p.G56C)",       "Eef1g",    338,  "G", "T"),
    ("Hsp90ab1:2165:C>T(p.G687G)",  "Hsp90ab1", 2165, "C", "T"),
    ("Hnrnpa1:834:T>A(p.G251G)",    "Hnrnpa1",  834,  "T", "A"),
    ("Hnrnpa1:835:G>A(p.G252S)",    "Hnrnpa1",  835,  "G", "A"),
    ("Fn1:6191:G>T(p.R2000L)",      "Fn1",      6191, "G", "T"),
    ("Fn1:5483:G>A(p.R1764Q)",      "Fn1",      5483, "G", "A"),
    ("Rps27a:508:G>A(p.C126Y)",     "Rps27a",   508,  "G", "A"),
    ("Rps6:209:G>C(p.G42R)",        "Rps6",     209,  "G", "C"),
    ("Ldha:863:T>G(p.L207R)",       "Ldha",     863,  "T", "G"),
    ("Npm1:904:C>A(p.F226L)",       "Npm1",     904,  "C", "A"),
    ("Srsf1:774:C>G(p.H247D)",      "Srsf1",    774,  "C", "G"),
    # Hallmarks for Group A, Group B (MCA205), and 4th Tumor
    ("Ppia:952:G>T(GrpA)",          "Ppia",     952,  "G", "T"),
    ("Npm1:575:G>T(GrpA)",          "Npm1",     575,  "G", "T"),
    ("Actg1:612:G>T(GrpB_MCA205)",  "Actg1",    612,  "G", "T"),
    ("Rpl8:126:C>A(GrpB_MCA205)",   "Rpl8",     126,  "C", "A"),
    ("Hspa8:844:A>C(GrpB_MCA205)",  "Hspa8",    844,  "A", "C"),
    ("Eef1a1:1241:G>A(4thTumor)",   "Eef1a1",   1241, "G", "A"),
    ("Tubb5:478:G>T(4thTumor)",     "Tubb5",    478,  "G", "T"),
]

PROBES = []
for name, g, pos, rb, ab in PROBE_LOCI:
    seq = panel[g]["seq"]
    assert seq[pos] == rb, f"Ref mismatch {name}: {seq[pos]} != {rb}"
    fl_l = seq[pos - 10 : pos]
    fl_r = seq[pos + 1 : pos + 11]
    PROBES.append({
        "name": name, "ref": rb, "alt": ab,
        "fl_f": fl_l.encode(), "fr_f": fl_r.encode(),
        "fl_r": rc(fl_r).encode(), "fr_r": rc(fl_l).encode(),
    })

RUNS = [
    ("SRR18039188", "Leuven_MCA38_r1",  350_000_000),
    ("SRR18039190", "Leuven_MCA38_r2",  350_000_000),
    ("SRR20283776", "Curie_MCA101_WT",  400_000_000),
    ("SRR20283779", "Curie_MCA101_OVA", 400_000_000),
    ("SRR20283818", "Curie_MCAOVA_r1",  400_000_000),
    ("SRR20283799", "Curie_MCAOVA_r2",  400_000_000),
    ("SRR20283780", "Curie_MC38_CtrlA", 250_000_000),
    ("ERR10322281", "Ref_GrpA_Keraf",   200_000_000),
    ("SRR18268260", "Ref_GrpB_MCA205",  200_000_000),
    ("SRR13594944", "Ref_4th_Duke",     200_000_000),
]


def get_ena_url(acc):
    txt = urllib.request.urlopen(
        f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={acc}&result=read_run&fields=run_accession,fastq_ftp,fastq_bytes&format=tsv",
        timeout=25, context=SSL_CTX
    ).read().decode()
    parts = txt.splitlines()[1].split("\t")
    ftps = [u for u in parts[1].split(";") if u]
    fbytes = [int(x) for x in parts[2].split(";") if x]
    return "https://" + ftps[0], fbytes[0]


def scan_one(acc, lbl, max_b):
    cf = DATA / f"probe_v2_{acc}.json"
    if cf.exists():
        rec = json.loads(cf.read_text())
        if rec.get("decomp_mb", 0) > 5:
            return rec

    url, fsize = get_ena_url(acc)
    rng_end = min(max_b, fsize - 1)
    t0 = time.time()
    p_curl = subprocess.Popen(
        ["curl", "-sL", "--retry", "3", "--retry-delay", "2", "--max-time", "120", "--range", f"0-{rng_end}", url],
        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL
    )
    p_gz = subprocess.Popen(["gzip", "-dc"], stdin=p_curl.stdout, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    p_curl.stdout.close()

    counts = {pr["name"]: Counter() for pr in PROBES}
    n_decomp = 0
    rem = b""
    while True:
        chunk = p_gz.stdout.read(2097152)
        if not chunk:
            break
        n_decomp += len(chunk)
        buf = rem + chunk
        rem = buf[-32:] if len(buf) > 32 else b""
        blen = len(buf)
        for pr in PROBES:
            nm = pr["name"]
            fl_f, fr_f = pr["fl_f"], pr["fr_f"]
            idx = buf.find(fl_f)
            while idx != -1:
                if idx + 21 <= blen and buf[idx + 11 : idx + 21] == fr_f:
                    b = chr(buf[idx + 10])
                    if b in "ACGT":
                        counts[nm][b] += 1
                idx = buf.find(fl_f, idx + 1)
            fl_r, fr_r = pr["fl_r"], pr["fr_r"]
            idx = buf.find(fl_r)
            while idx != -1:
                if idx + 21 <= blen and buf[idx + 11 : idx + 21] == fr_r:
                    b = COMP_B.get(buf[idx + 10])
                    if b:
                        counts[nm][b] += 1
                idx = buf.find(fl_r, idx + 1)
    p_gz.terminate()
    p_curl.terminate()
    dt = round(time.time() - t0, 1)
    rec = {
        "run": acc, "label": lbl, "url": url,
        "decomp_mb": round(n_decomp / 1e6, 1), "elapsed_s": dt,
        "counts": {k: dict(v) for k, v in counts.items()},
    }
    if rec["decomp_mb"] > 5:
        cf.write_text(json.dumps(rec, indent=2))
    k13 = counts["Kras:176:G>C(p.G13R)"]
    pkm = counts["Pkm:1067:T>A(p.L258Q)"]
    hnr = counts["Hnrnpa1:389:C>A(p.T103N)"]
    eef = counts["Eef1g:338:G>T(p.G56C)"]
    hsp = counts["Hsp90ab1:2165:C>T(p.G687G)"]
    print(f"  [OK] {lbl:18s} ({acc}, {rec['decomp_mb']:6.1f}MB, {dt:4.1f}s) | Kras13={dict(k13)} | Pkm={dict(pkm)} | Hnrnpa1={dict(hnr)} | Eef1g={dict(eef)} | Hsp90={dict(hsp)}", flush=True)
    return rec


def main():
    res = []
    for acc, lbl, mb in RUNS:
        rec = scan_one(acc, lbl, mb)
        res.append(rec)
        time.sleep(1.0)  # Polite pacing for ENA

    print("\n" + "=" * 115)
    print("COMPLETE HIGH-DEPTH PROBE MATRIX: LEUVEN MCA38 (PRJNA807316) vs CURIE MCA101 (PRJNA859788) vs CONTROLS")
    print("=" * 115)
    for pr in PROBES:
        nm, rb, ab = pr["name"], pr["ref"], pr["alt"]
        parts = []
        for r in res:
            c = r["counts"][nm]
            dp = sum(c.values())
            ac = c.get(ab, 0)
            if dp > 0:
                s = f"{r['label']}:{ac}/{dp}"
                if ac > 0:
                    s += f"({ac/dp:.2f})"
                parts.append(s)
        print(f"  {nm:28s} | " + " ; ".join(parts))

    out_p = WORKSPACE / "results" / "c290_groupc_probe_matrix.json"
    out_p.write_text(json.dumps(res, indent=2))
    print(f"\nSaved probe matrix to {out_p}")


if __name__ == "__main__":
    main()

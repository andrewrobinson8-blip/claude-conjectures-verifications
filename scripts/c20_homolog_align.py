#!/usr/bin/env python3
"""
Fast local homology & stop-codon alignment audit against RefSeq proteomes:
  - Hyalella azteca (GCF_000764305.2, freshwater amphipod!)
  - Daphnia pulex (GCF_021134715.1, crustacean!)
  - Tetrahymena thermophila (GCF_000189635.1, ciliate!)

Aligns:
  1. Our 13 MS-validated non-paralog stop-rich contigs
  2. 25 low-GC (<0.32) ciliate-like stop-rich contigs from GHDA01.1
to determine taxonomic origin, functional identity, AND exact amino acid identity at aligned TAA/TAG sites!
"""

import json
from collections import Counter, defaultdict
from pathlib import Path
from Bio.Align import PairwiseAligner, substitution_matrices

DATA_DIR = Path("/Users/andrewrobinson/research/claude-conjectures-verifications/data/c20")
PROT_DIR = DATA_DIR / "proteomes"


def load_proteome(path):
    seqs = []
    name, desc, chunks = None, "", []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    seqs.append((name, desc, "".join(chunks)))
                parts = line[1:].strip().split(None, 1)
                name = parts[0]
                desc = parts[1] if len(parts) > 1 else ""
                chunks = []
            else:
                chunks.append(line.strip())
        if name is not None:
            seqs.append((name, desc, "".join(chunks)))
    return seqs


def build_kmer_index(seqs, k=4):
    idx = defaultdict(list)
    for i, (_, _, s) in enumerate(seqs):
        seen = set()
        for p in range(0, len(s) - k + 1, 2):
            km = s[p : p + k]
            if km not in seen and "X" not in km:
                seen.add(km)
                idx[km].append(i)
    return idx


def align_queries_to_db(queries, db_seqs, db_idx, aligner, db_label):
    results = {}
    for cid, qseq, stop_set in queries:
        # Score candidates by shared 4-mers
        votes = Counter()
        for p in range(len(qseq) - 3):
            km = qseq[p : p + 4]
            if km in db_idx:
                for i in db_idx[km]:
                    votes[i] += 1
        top_cands = [i for i, _ in votes.most_common(12)]
        best = None
        for i in top_cands:
            acc, desc, sseq = db_seqs[i]
            # Local SW alignment (replace Q at stops? Keep Q, and also test E neutrality via BLOSUM62)
            # Use 'X' at stop positions during alignment so we have ZERO bias toward Q vs E!
            q_unbiased = "".join("X" if idx in stop_set else ch for idx, ch in enumerate(qseq))
            aln = aligner.align(q_unbiased, sseq)[0]
            score = float(aln.score)
            if best is None or score > best["score"]:
                # Map aligned stop positions!
                q_blocks, s_blocks = aln.aligned
                n_id = 0
                n_al = 0
                aligned_stops = []
                for (qs, qe), (ss, se) in zip(q_blocks, s_blocks):
                    for offset in range(qe - qs):
                        qp = qs + offset
                        sp = ss + offset
                        n_al += 1
                        if qseq[qp] == sseq[sp]:
                            n_id += 1
                        if qp in stop_set:
                            aligned_stops.append((qp, sseq[sp]))
                best = {
                    "db": db_label,
                    "acc": acc,
                    "desc": desc[:140],
                    "score": round(score, 1),
                    "align_len": n_al,
                    "pct_id": round(100.0 * n_id / max(1, n_al), 1),
                    "aligned_stops": aligned_stops,
                }
        results[cid] = best
    return results


def main():
    d7 = json.load(open(DATA_DIR / "ms2_search_all7.json"))
    sr_list = json.load(open(DATA_DIR / "ghda_stop_rich_taatag.json"))
    sr_by = {x["contig"]: x for x in sr_list}

    # Queries: 13 MS-validated non-paralog stop-rich contigs + 25 low-GC (<0.30) ciliate contigs
    cids13 = d7["non_paralog_contigs"]
    ciliates = [x["contig"] for x in sr_list if x["gc"] < 0.30 and x["orf_len"] >= 350 and x["n_stops"] >= 20][:25]

    q_sr13 = [(c, sr_by[c]["aa_q"], {p for p, _, _ in sr_by[c]["stops"]}) for c in cids13]
    q_cil = [(c, sr_by[c]["aa_q"], {p for p, _, _ in sr_by[c]["stops"]}) for c in ciliates]
    all_q = q_sr13 + q_cil

    aligner = PairwiseAligner()
    aligner.mode = "local"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -11
    aligner.extend_gap_score = -1

    all_res = {}
    for db_name in ("hyalella", "daphnia", "tetrahymena"):
        seqs = load_proteome(PROT_DIR / f"{db_name}.faa")
        idx = build_kmer_index(seqs, k=4)
        print(f"Loaded {db_name}: {len(seqs):,} proteins", flush=True)
        all_res[db_name] = align_queries_to_db(all_q, seqs, idx, aligner, db_name)

    print("\n=== 13 MS-VALIDATED NON-PARALOG STOP-RICH CONTIGS (UNBIASED X-AT-STOP ALIGNMENT) ===")
    sr13_stop_aa = Counter()
    sr13_summary = {}
    for c in cids13:
        hits = {db: all_res[db][c] for db in ("hyalella", "daphnia", "tetrahymena")}
        best_db = max(hits, key=lambda db: hits[db]["score"] if hits[db] else 0)
        b = hits[best_db]
        hy = hits["hyalella"]
        te = hits["tetrahymena"]
        if b and b["score"] >= 80:
            for _, aa in b["aligned_stops"]:
                sr13_stop_aa[aa] += 1
        sr13_summary[c] = hits
        print(
            f"  {c} (GC={sr_by[c]['gc']:.3f}, st={sr_by[c]['n_stops']:2d}): "
            f"Hyalella={hy['score'] if hy else 0:5.1f} | Daphnia={hits['daphnia']['score'] if hits['daphnia'] else 0:5.1f} | "
            f"Tetrahym={te['score'] if te else 0:5.1f} | BEST={best_db:10s} ({b['pct_id'] if b else 0}%/{b['align_len'] if b else 0}aa) "
            f"| {b['desc'][:65] if b else 'NONE'} | stops->{dict(Counter(a for _,a in b['aligned_stops'])) if b else {}}"
        )
    print("  POOLED 13-gene TAA/TAG aligned AAs (score>=80):", sr13_stop_aa.most_common(10))

    print("\n=== 25 LOW-GC (<0.30) CILIATE CONTIGS (UNBIASED X-AT-STOP ALIGNMENT) ===")
    cil_stop_aa = Counter()
    cil_winners = Counter()
    for c in ciliates:
        hits = {db: all_res[db][c] for db in ("hyalella", "daphnia", "tetrahymena")}
        best_db = max(hits, key=lambda db: hits[db]["score"] if hits[db] else 0)
        b = hits[best_db]
        if b and b["score"] >= 80:
            cil_winners[best_db] += 1
            for _, aa in b["aligned_stops"]:
                cil_stop_aa[aa] += 1
    print(f"  Low-GC ciliate contigs (score>=80): winners={dict(cil_winners)}")
    print("  POOLED Low-GC ciliate TAA/TAG aligned AAs (score>=80):", cil_stop_aa.most_common(10))

    out = {
        "sr13": sr13_summary,
        "sr13_pooled_stop_aa": dict(sr13_stop_aa),
        "ciliate_winners": dict(cil_winners),
        "ciliate_pooled_stop_aa": dict(cil_stop_aa),
    }
    with open(DATA_DIR / "homolog_align_audit.json", "w") as f:
        json.dump(out, f, indent=2)
    print("\nSaved data/c20/homolog_align_audit.json")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Live ENA FTP raw DNA & RNA-seq read streaming audit for Conjecture #30 (ev-reads + Control 1).
Streams gzipped FASTQ directly from ENA FTP without writing multi-GB files to disk.
Verifies:
  1. Intact 4-bp quadruplet vs 3-bp deletion (RNA editing!) vs 5-bp insertion in DNA & RNA-seq.
  2. Mean Phred Q-score at the 4th base of quadruplets in raw DNA & RNA-seq reads.
  3. Anti-gDNA contamination control: % of mitochondrial reads falling on protein-coding genes
     vs intergenic regions in RNA-seq vs DNA-seq.
  4. Control 1: Indel rate at CCN proline triplets & 4-bp homopolymers (TTTT/AAAA/CCCC/GGGG)
     in the EXACT SAME recruited mitochondrial reads.
  5. Raw DNA & RNA-seq read support for tRNA-Pro A37 (GTTGGAG) vs G37 (GTTGGGG).
"""
import sys, os, json, subprocess
from collections import Counter, defaultdict
from Bio import SeqIO
from Bio.Seq import Seq

def rc(s):
    return str(Seq(s).reverse_complement())

def build_index(sp_key):
    fa = f'data/c30/curated/{sp_key}.fa'
    contigs = {r.id: str(r.seq).upper() for r in SeqIO.parse(fa, 'fasta')}
    with open('data/c30/sites_for_reads.json') as f:
        sdata = json.load(f)
    sites = sdata[sp_key]
    gene_ints = sdata['gene_intervals'][sp_key]

    # Build 19-mer probe set (for fast O(1) prefilter) and 21-mer -> (contig, pos, is_gene) map
    k19 = set()
    k21_map = {}  # kmer -> (cid, pos, on_gene)
    for cid, seq in contigs.items():
        intervals = gene_ints.get(cid, [])
        on_gene_arr = [False] * len(seq)
        for iv in intervals:
            for p in range(max(0, iv['start']), min(len(seq), iv['end'])):
                on_gene_arr[p] = True
        for i in range(len(seq) - 19 + 1):
            m = seq[i:i+19]
            k19.add(m)
            k19.add(rc(m))
        for i in range(0, len(seq) - 21 + 1, 2):
            m = seq[i:i+21]
            og = on_gene_arr[i + 10]
            k21_map[m] = (cid, i, og)
            k21_map[rc(m)] = (cid, i, og)

    # Precompute exact anchor matchers for every site (using 10-bp left + 10-bp right flanks)
    # Allows verifying intact (len=4 for QUAD/HP, len=3 for CCN), del (-1bp), ins (+1bp), other
    site_matchers = []
    for st in sites:
        l10 = st['left10'] if 'left10' in st else st['left12'][-10:]
        r10 = st['right10'] if 'right10' in st else st['right12'][:10]
        site_matchers.append({
            'type': st['type'], 'gene': st['gene'], 'contig': st['contig'],
            'aa_pos': st['aa_pos'], 'codon': st['codon'],
            'l10': l10, 'r10': r10, 'exp_len': len(st['codon'])
        })

    # tRNA-Pro anticodon loop matcher (flanking 8 bp around GTTGGAG)
    trna_seq = ('CAGGATATGGTGTCAATGGTAGCATATAAGGGTTGGAGTCTTGTGGAATGGGTTCAATTCCCATTATCCTGA'
                if sp_key == 'protist1' else
                'CAAGGTATAGTGTTAATGGTAGCATGTAAGGGTTGGAGTCTTGCGGTATGAGTTCGATTCTCATTACTTTGA')
    # loop is at index 31..38: GTTGGAG; left8 = trna_seq[23:31] = ATATAAGG / ATGTAAGG, right8 = trna_seq[38:46] = TCTTGTGG / TCTTGCGG
    trna_l = trna_seq[23:31]
    trna_r = trna_seq[38:46]
    return k19, k21_map, site_matchers, (trna_l, trna_r)

def score_read_against_sites(seq, qual, site_matchers, trna_flanks, stats_dict):
    # Check both strands
    seq_rc = rc(seq)
    qual_rc = qual[::-1]
    for sq, qv in ((seq, qual), (seq_rc, qual_rc)):
        for sm in site_matchers:
            lp = sq.find(sm['l10'])
            if lp == -1:
                continue
            mid_s = lp + 10
            # Search right flank within mid_s .. mid_s + 10
            rp = sq.find(sm['r10'], mid_s, min(len(sq), mid_s + 18))
            if rp == -1:
                continue
            mid = sq[mid_s:rp]
            mid_q = [ord(c) - 33 for c in qv[mid_s:rp]]
            cat = sm['type']
            exp_len = sm['exp_len']
            d = stats_dict['sites'][cat]
            site_key = f"{sm['gene']}:{sm['aa_pos']}:{sm['codon']}"
            if len(mid) == exp_len:
                if mid == sm['codon']:
                    d['intact_exact'] += 1
                else:
                    d['intact_snp'] += 1
                if len(mid_q) == exp_len:
                    d['q_last_sum'] += mid_q[-1]
                    d['q_last_n'] += 1
                stats_dict['covered_sites'][cat].add(site_key)
            elif len(mid) == exp_len - 1:
                d['del_1bp'] += 1
                stats_dict['indel_examples'].append((cat, site_key, sm['codon'], mid, 'del_1bp'))
            elif len(mid) == exp_len + 1:
                d['ins_1bp'] += 1
                stats_dict['indel_examples'].append((cat, site_key, sm['codon'], mid, 'ins_1bp'))
            else:
                d['other_len'] += 1
                stats_dict['indel_examples'].append((cat, site_key, sm['codon'], mid, f'len={len(mid)}'))

        # Check tRNA-Pro anticodon loop
        tl, tr = trna_flanks
        lp = sq.find(tl)
        if lp != -1:
            mid_s = lp + len(tl)
            rp = sq.find(tr, mid_s, min(len(sq), mid_s + 15))
            if rp != -1:
                loop = sq[mid_s:rp]
                stats_dict['trna_pro_loops'][loop] += 1

def stream_run(run_label, url, sp_key, max_bytes=None):
    k19, k21_map, site_matchers, trna_flanks = build_index(sp_key)
    cmd = f'curl -s {f"-r 0-{max_bytes}" if max_bytes else ""} {url} | gunzip -c 2>/dev/null'
    p = subprocess.Popen(cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)

    stats_dict = {
        'run': run_label, 'url': url, 'species': sp_key, 'max_bytes': max_bytes,
        'reads_scanned': 0, 'reads_recruited': 0,
        'reads_on_gene': 0, 'reads_intergenic': 0,
        'contig_hits': Counter(),
        'sites': defaultdict(lambda: {'intact_exact': 0, 'intact_snp': 0, 'del_1bp': 0, 'ins_1bp': 0, 'other_len': 0, 'q_last_sum': 0, 'q_last_n': 0}),
        'covered_sites': defaultdict(set),
        'trna_pro_loops': Counter(),
        'indel_examples': [],
    }

    line_idx = 0
    seq = ''
    for line in p.stdout:
        m = line_idx & 3
        if m == 1:
            seq = line.rstrip('\n')
        elif m == 3:
            qual = line.rstrip('\n')
            stats_dict['reads_scanned'] += 1
            L = len(seq)
            if L >= 60:
                # Ultra-fast 4-probe 19-mer check
                hit = (seq[8:27] in k19 or seq[L//3:L//3+19] in k19 or
                       seq[2*L//3-10:2*L//3+9] in k19 or seq[L-27:L-8] in k19)
                if hit:
                    # Confirm >= 2 distinct 21-mer hits
                    hits21 = []
                    for pos in range(0, L - 21 + 1, 7):
                        h = k21_map.get(seq[pos:pos+21])
                        if h is not None:
                            hits21.append(h)
                    if len(hits21) >= 2:
                        stats_dict['reads_recruited'] += 1
                        cid = hits21[0][0]
                        stats_dict['contig_hits'][cid] += 1
                        if any(h[2] for h in hits21):
                            stats_dict['reads_on_gene'] += 1
                        else:
                            stats_dict['reads_intergenic'] += 1
                        score_read_against_sites(seq, qual, site_matchers, trna_flanks, stats_dict)
        line_idx += 1
    p.wait()

    # Summarize
    out = {
        'run': run_label, 'species': sp_key, 'max_bytes': max_bytes,
        'reads_scanned': stats_dict['reads_scanned'],
        'reads_recruited': stats_dict['reads_recruited'],
        'reads_on_gene': stats_dict['reads_on_gene'],
        'reads_intergenic': stats_dict['reads_intergenic'],
        'pct_on_gene': round(100.0 * stats_dict['reads_on_gene'] / max(1, stats_dict['reads_recruited']), 2),
        'contig_hits': dict(stats_dict['contig_hits']),
        'trna_pro_loops': dict(stats_dict['trna_pro_loops']),
        'sites': {},
        'indel_examples': stats_dict['indel_examples'][:30],
    }
    for cat, d in stats_dict['sites'].items():
        tot = d['intact_exact'] + d['intact_snp'] + d['del_1bp'] + d['ins_1bp'] + d['other_len']
        out['sites'][cat] = {
            'intact_exact': d['intact_exact'], 'intact_snp': d['intact_snp'],
            'del_1bp': d['del_1bp'], 'ins_1bp': d['ins_1bp'], 'other_len': d['other_len'],
            'total_obs': tot, 'distinct_sites_covered': len(stats_dict['covered_sites'][cat]),
            'mean_q_last_base': round(d['q_last_sum'] / max(1, d['q_last_n']), 2),
        }
    print(f"=== {run_label} ({sp_key}) === scanned={out['reads_scanned']:,}, recruited={out['reads_recruited']:,}, on_gene={out['pct_on_gene']}% ({out['reads_on_gene']}/{out['reads_recruited']})", flush=True)
    for cat, sd in sorted(out['sites'].items()):
        print(f"  {cat:10s}: intact={sd['intact_exact']}+{sd['intact_snp']}snp | del1={sd['del_1bp']} | ins1={sd['ins_1bp']} | sites={sd['distinct_sites_covered']} | meanQ4={sd['mean_q_last_base']}", flush=True)
    if out['trna_pro_loops']:
        print(f"  tRNA-Pro loops: {out['trna_pro_loops']}", flush=True)
    return out

JOBS = {
    'p1_rna': [
        ('SRR28959727_R1_full', 'http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR289/027/SRR28959727/SRR28959727_1.fastq.gz', 'protist1', None),
        ('SRR28959727_R2_full', 'http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR289/027/SRR28959727/SRR28959727_2.fastq.gz', 'protist1', None),
        ('SRR38479233_R1_400M', 'http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR384/033/SRR38479233/SRR38479233_1.fastq.gz', 'protist1', 400000000),
        ('SRR38479234_R1_400M', 'http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR384/034/SRR38479234/SRR38479234_1.fastq.gz', 'protist1', 400000000),
    ],
    'p1_dna': [
        ('ERR13828555_R1_400M', 'http://ftp.sra.ebi.ac.uk/vol1/fastq/ERR138/055/ERR13828555/ERR13828555_1.fastq.gz', 'protist1', 400000000),
        ('ERR13828567_R1_400M', 'http://ftp.sra.ebi.ac.uk/vol1/fastq/ERR138/067/ERR13828567/ERR13828567_1.fastq.gz', 'protist1', 400000000),
    ],
    'p2_dna_rna': [
        ('SRR41633903_R1_400M', 'http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR416/003/SRR41633903/SRR41633903_1.fastq.gz', 'protist2', 400000000),
        ('SRR30017989_R1_350M', 'http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR300/089/SRR30017989/SRR30017989_1.fastq.gz', 'protist2', 350000000),
        ('SRR31175554_R1_350M', 'http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR311/054/SRR31175554/SRR31175554_1.fastq.gz', 'protist2', 350000000),
        ('SRR35697770_R1_350M', 'http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR356/070/SRR35697770/SRR35697770_1.fastq.gz', 'protist2', 350000000),
        ('SRR35786795_R1_350M', 'http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR357/095/SRR35786795/SRR35786795_1.fastq.gz', 'protist2', 350000000),
    ],
}

if __name__ == '__main__':
    batch = sys.argv[1]
    res = []
    for args in JOBS[batch]:
        res.append(stream_run(*args))
    os.makedirs('data/c30/reads', exist_ok=True)
    with open(f'data/c30/reads/{batch}.json', 'w') as f:
        json.dump(res, f, indent=2)
    print(f"Saved data/c30/reads/{batch}.json", flush=True)

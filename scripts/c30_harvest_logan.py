#!/usr/bin/env python3
"""Ultra-fast Logan S3 mitochondrial protein-coding & tRNA-Pro harvester."""
import sys, os, re, subprocess
from Bio.Seq import Seq

# Use compact, high-specificity motifs (anchored on Trp=TGG/TGA, His=CA[TC], Tyr=TA[TC], Phe=TT[TC], Met=ATG)
# Pre-compile ONE single-pass regex per strand on GC<=41%, ka>=3.5 contigs
AA_RE = {
    'A': 'GC[ACGT]', 'C': 'TG[TC]', 'D': 'GA[TC]', 'E': 'GA[AG]', 'F': 'TT[TC]',
    'G': 'GG[ACGT]', 'H': 'CA[TC]', 'I': 'AT[ATC]', 'K': 'AA[AG]', 'L': '(?:TT[AG]|CT[ACGT])',
    'M': 'ATG', 'N': 'AA[TC]', 'P': 'CC[ACGT]', 'Q': 'CA[AG]', 'R': '(?:CG[ACGT]|AG[AG])',
    'S': '(?:TC[ACGT]|AG[TC])', 'T': 'AC[ACGT]', 'V': 'GT[ACGT]', 'W': 'TG[AG]', 'Y': 'TA[TC]',
}

# Only low-degeneracy, universal mitochondrial 5-mers (plus 6-mers)
MOTIFS = {
    'cox1':  ['NHKDI', 'FWFFG', 'HFHYV', 'WFFGH', 'EVYIL'],
    'cox2':  ['HQWYW', 'GHQWY'],
    'cox3':  ['WYWHF', 'WHFVD'],
    'cob':   ['EWYFL', 'KDLFG', 'YLHAN', 'WGQMS'],
    'atp6':  ['RLFAN', 'AYVFT'],
    'atp9':  ['ILFTF'],
    'nad1':  ['YNVEY', 'YRYDQ', 'GYYGL'],
    'nad2':  ['MGAFS'],
    'nad3':  ['YECGF'],
    'nad4':  ['EAHVE', 'VIGAFT'],
    'nad5':  ['HAFFK', 'NHAFF'],
    'nad7':  ['GDCYD', 'WGFEE'],
    'nad9':  ['TDYGF'],
    'nad11': ['ECDLQ', 'ICDQG'],
    'rps12': ['VAKVR', 'KMFIM'],
}

def rc_dna(s):
    return str(Seq(s).reverse_complement())

def motif_to_re(m):
    return ''.join(AA_RE[c] for c in m)

# Compile individual regexes (faster than 1 giant alternation with named groups!)
GENE_RES = [(g, re.compile('|'.join(motif_to_re(m) for m in ms))) for g, ms in MOTIFS.items()]
# Also a fast kmer set from SRR12108688_276365
with open('data/c30/contigs/SRR12108688_276365.fa') as f:
    _ref = ''.join(f.read().splitlines()[1:]).upper()
_ref_rc = rc_dna(_ref)
REF_KMERS = set()
for _s in (_ref, _ref_rc):
    for _i in range(0, len(_s)-15, 5):
        REF_KMERS.add(_s[_i:_i+15])

WC = {'AT','TA','GC','CG','GT','TG'}

def find_trna_pro(seq):
    hits = []
    # Quick C-speed substring check before anything else!
    if ('TTGGAG' not in seq and 'CTCCAA' not in seq and
        'TTGGGA' not in seq and 'TCCCAA' not in seq and
        'TTGGGG' not in seq and 'CCCCAA' not in seq):
        return hits
    for strand, sq in [('+', seq), ('-', rc_dna(seq))]:
        for pat in ('TTGGAG', 'TTGGGA', 'TTGGGG'):
            idx = sq.find(pat, 30)
            while idx != -1 and idx + 40 <= len(sq):
                loop = sq[idx-1:idx+6]
                st5 = sq[idx-6:idx-1]
                st3 = sq[idx+6:idx+11]
                ac_pairs = sum(1 for a, b in zip(st5, st3[::-1]) if a+b in WC)
                if ac_pairs >= 4:
                    sub_t = sq[idx+14:idx+34]
                    tpos = -1
                    for tp in ('TTCAA', 'TTCGA', 'TTCAG', 'TTCGG'):
                        p = sub_t.find(tp)
                        if p != -1:
                            tpos = idx + 14 + p
                            break
                    if tpos != -1:
                        ts5 = sq[tpos-5:tpos]
                        ts3 = sq[tpos+7:tpos+12]
                        t_pairs = sum(1 for a, b in zip(ts5, ts3[::-1]) if a+b in WC)
                        if t_pairs >= 4:
                            acc3_end = tpos + 19
                            if acc3_end <= len(sq):
                                acc3 = sq[tpos+12:acc3_end]
                                best_acc = (0, 0)
                                for shift in range(-4, 5):
                                    s0 = idx - 32 + shift
                                    if s0 >= 0:
                                        acc5 = sq[s0:s0+7]
                                        ap = sum(1 for a, b in zip(acc5, acc3[::-1]) if a+b in WC)
                                        if ap > best_acc[0]:
                                            best_acc = (ap, s0)
                                if best_acc[0] >= 5:
                                    s0 = best_acc[1]
                                    hits.append({
                                        'strand': strand, 'pos': s0, 'loop': loop, 'pos37': loop[5],
                                        'ac_pairs': ac_pairs, 't_pairs': t_pairs, 'acc_pairs': best_acc[0],
                                        'seq': sq[s0:acc3_end+1]
                                    })
                idx = sq.find(pat, idx + 1)
    return hits

def scan_run(run, out_dir='data/c30/logan_mito', max_gc=0.41, min_ka=3.5):
    os.makedirs(out_dir, exist_ok=True)
    url = f'https://s3.amazonaws.com/logan-pub/c/{run}/{run}.contigs.fa.zst'
    p = subprocess.Popen(f'curl -s {url} | zstd -dc', shell=True, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    cur_id = None
    cur_hdr = None
    cur_seq = []
    n_tot = 0
    n_pass = 0
    gene_hits = []
    trna_hits = []

    def process(cid, hdr, seq):
        nonlocal n_pass
        if not cid:
            return
        L = len(seq)
        if L < 180:
            return
        # parse ka:f:
        ka = 0.0
        parts = hdr.split()
        if len(parts) > 1 and parts[1].startswith('ka:f:'):
            try: ka = float(parts[1][5:])
            except: pass
        su = seq.upper()
        gc = (su.count('G') + su.count('C')) / L
        if gc > max_gc:
            return
        # Always check tRNA-Pro (fast C substring prefilter!)
        if ka >= 2.5:
            th = find_trna_pro(su)
            if th:
                # Filter out massive bacterial chromosomes (>30 kb) unless GC<=38%
                if L <= 35000:
                    trna_hits.append((cid, L, round(100*gc, 2), ka, hdr, th, su))
        if L < 400 or ka < min_ka or L > 35000:
            return
        n_pass += 1
        # Check kmer overlap with Protist 2 first
        kh = 0
        for i in range(0, L-15, 15):
            if su[i:i+15] in REF_KMERS:
                kh += 1
        found_genes = []
        rc = None
        for g, rx in GENE_RES:
            if rx.search(su):
                found_genes.append(g)
            else:
                if rc is None:
                    rc = rc_dna(su)
                if rx.search(rc):
                    found_genes.append(g)
        if found_genes or kh >= 4:
            gene_hits.append((cid, L, round(100*gc, 2), ka, kh, found_genes, hdr, su))

    for line in p.stdout:
        if line.startswith('>'):
            process(cur_id, cur_hdr, ''.join(cur_seq))
            n_tot += 1
            cur_id = line[1:].split()[0]
            cur_hdr = line.strip()
            cur_seq = []
        else:
            cur_seq.append(line.strip())
    process(cur_id, cur_hdr, ''.join(cur_seq))
    p.wait()

    print(f'=== {run}: scanned={n_tot}, checked={n_pass}, gene_contigs={len(gene_hits)}, trna_pro={len(trna_hits)} ===', flush=True)
    with open(f'{out_dir}/{run}_genes.fa', 'w') as out:
        for cid, L, gc, ka, kh, gs, hdr, su in sorted(gene_hits, key=lambda x: (-len(x[5]), -x[4], -x[1])):
            out.write(f'{hdr} genes={",".join(gs)} kh={kh} gc={gc}\n{su}\n')
    with open(f'{out_dir}/{run}_trna_pro.fa', 'w') as out:
        for cid, L, gc, ka, hdr, th, su in sorted(trna_hits, key=lambda x: (-max(h["acc_pairs"]+h["ac_pairs"]+h["t_pairs"] for h in x[5]), -x[1])):
            loops = ','.join(f'{h["loop"]}({h["acc_pairs"]}/{h["ac_pairs"]}/{h["t_pairs"]})' for h in th)
            out.write(f'{hdr} trna_pro={loops} gc={gc}\n{su}\n')
    for cid, L, gc, ka, kh, gs, hdr, _ in sorted(gene_hits, key=lambda x: (-len(x[5]), -x[4], -x[1]))[:15]:
        print(f'  GENE {cid:22s} len={L:5d} ka={ka:5.1f} gc={gc:4.1f}% kh={kh:3d} genes={gs}', flush=True)
    for cid, L, gc, ka, hdr, th, _ in sorted(trna_hits, key=lambda x: (-max(h["acc_pairs"]+h["ac_pairs"]+h["t_pairs"] for h in x[5]), -x[1]))[:10]:
        print(f'  tPRO {cid:22s} len={L:5d} ka={ka:5.1f} gc={gc:4.1f}% hits={[(h["loop"], h["acc_pairs"], h["ac_pairs"], h["t_pairs"], h["seq"]) for h in th]}', flush=True)

if __name__ == '__main__':
    for run in sys.argv[1:]:
        scan_run(run)

#!/usr/bin/env python3
"""Parallel live ENA FTP raw-read FASTQ audit (DNA + RNA-seq) for Conjecture #30."""
import json, os, sys
from concurrent.futures import ThreadPoolExecutor, as_completed
sys.path.insert(0, 'scripts')
import c30_stream_reads as sr

TARGETS = [
    # Protist 1 DNA (2 independent labs: PRJEB81273 sea bream tank + PRJNA1348496 phycosphere)
    ('ERR13828555_R1_25M', 'http://ftp.sra.ebi.ac.uk/vol1/fastq/ERR138/055/ERR13828555/ERR13828555_1.fastq.gz', 'protist1', 25000000),
    ('ERR13828567_R1_25M', 'http://ftp.sra.ebi.ac.uk/vol1/fastq/ERR138/067/ERR13828567/ERR13828567_1.fastq.gz', 'protist1', 25000000),
    ('SRR35862876_R1_25M', 'http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR358/076/SRR35862876/SRR35862876_1.fastq.gz', 'protist1', 25000000),
    ('SRR35862950_R1_25M', 'http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR358/050/SRR35862950/SRR35862950_1.fastq.gz', 'protist1', 25000000),
    # Protist 1 RNA-seq (Tridacna gigas + Ulva prolifera)
    ('SRR28959727_R1_25M', 'http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR289/027/SRR28959727/SRR28959727_1.fastq.gz', 'protist1', 25000000),
    ('SRR38479233_R1_25M', 'http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR384/033/SRR38479233/SRR38479233_1.fastq.gz', 'protist1', 25000000),
    ('SRR38479234_R1_25M', 'http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR384/034/SRR38479234/SRR38479234_1.fastq.gz', 'protist1', 25000000),
    # Protist 2 DNA (Halophila stipulacea)
    ('SRR41633903_R1_25M', 'http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR416/003/SRR41633903/SRR41633903_1.fastq.gz', 'protist2', 25000000),
]

def main():
    results = []
    with ThreadPoolExecutor(max_workers=3) as ex:
        futs = {ex.submit(sr.stream_run, *t): t[0] for t in TARGETS}
        for f in as_completed(futs):
            try:
                results.append(f.result())
            except Exception as e:
                print('ERR', futs[f], e, flush=True)
    results.sort(key=lambda x: x['run'])
    os.makedirs('data/c30/reads', exist_ok=True)
    with open('data/c30/reads/ena_raw_fastq_audit.json', 'w') as f:
        json.dump(results, f, indent=2)
    print('\n=== POOLED RAW FASTQ SUMMARY ===')
    for grp, pred in [
        ('Protist1_DNA', lambda x: x['species']=='protist1' and (x['run'].startswith('ERR') or x['run'].startswith('SRR358'))),
        ('Protist1_RNA', lambda x: x['species']=='protist1' and (x['run'].startswith('SRR289') or x['run'].startswith('SRR384'))),
        ('Protist2_DNA', lambda x: x['species']=='protist2'),
    ]:
        sub = [r for r in results if pred(r)]
        sc = sum(r['reads_scanned'] for r in sub)
        rec = sum(r['reads_recruited'] for r in sub)
        og = sum(r['reads_on_gene'] for r in sub)
        ig = sum(r['reads_intergenic'] for r in sub)
        q_int = sum(r['sites'].get('QUAD', {}).get('intact_exact', 0) + r['sites'].get('QUAD', {}).get('intact_snp', 0) for r in sub)
        q_del = sum(r['sites'].get('QUAD', {}).get('del_1bp', 0) for r in sub)
        q_ins = sum(r['sites'].get('QUAD', {}).get('ins_1bp', 0) for r in sub)
        ccn_int = sum(r['sites'].get('CCN_CTRL', {}).get('intact_exact', 0) + r['sites'].get('CCN_CTRL', {}).get('intact_snp', 0) for r in sub)
        ccn_del = sum(r['sites'].get('CCN_CTRL', {}).get('del_1bp', 0) for r in sub)
        hp_int = sum(sum(v.get('intact_exact',0)+v.get('intact_snp',0) for k,v in r['sites'].items() if k.startswith('HP_')) for r in sub)
        hp_del = sum(sum(v.get('del_1bp',0)+v.get('ins_1bp',0) for k,v in r['sites'].items() if k.startswith('HP_')) for r in sub)
        trna = {}
        for r in sub:
            for k, v in r['trna_pro_loops'].items():
                trna[k] = trna.get(k, 0) + v
        print(f'{grp:14s}: scanned={sc:,} | recruited={rec:,} | on_gene={og}/{rec} ({100*og/max(1,rec):.1f}%) | QUAD={q_int} intact, {q_del} del1, {q_ins} ins1 | CCN={ccn_int} intact, {ccn_del} del1 | HP={hp_int} intact, {hp_del} indel | tRNA-Pro={trna}')

if __name__ == '__main__':
    main()

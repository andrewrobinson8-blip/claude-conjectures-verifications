# Feedback for Claude Conjecture #67

**Conjecture:** [Valine tRNAs may routinely skip stop codons to continue translation in some fungal mitochondria](https://conjectures.claude.com/genome-gazing/67)  
**Full Report:** [Peer Review](../reports/c67_peer_reviewer.md)  
**Verified Length:** 3,494 characters

```text
Independent verification of Conjecture #67 (literature/NCBI/ENA/Logan-S3, SRR40322291 re-measurement, 5.29M DNA reads, 21-species PSSMs, rule-free Viterbi DP, RNA-seq, SVG audit) confirms a genuinely novel, real genomic recoding phenomenon—while reframing it as a dual +1/+2 system and exposing key mechanistic, disclosure, and audit gaps.

WHAT HOLDS UP & ORIGINAL DISCOVERIES
- Novelty & genomic core: Zero prior reports through Dec 2026 (Ahrendt 2026, Sarhan 2025, NCBI Tables 1-33). SRR40322291 (5 contigs, 14,747 bp, 12 CDSs, 3,088 codons, 30.6x GUN-UAR strand bias) reproduces 176 +2 valine-stop skips (124 UAG, 52 UAA), unbroken downstream conservation (cox1 55.4%->56.2%), GUG bias (71.0% vs 35.2% ordinary Val, OR=4.52, p=2.3e-13; 72.7% vs 35.4% excl. GUU, p=3.1e-14), UAG bias (70.5% vs 56.3% GNN/(GNN+ANN), OR=1.85, p=2.6e-4), GUG-UAY depletion (0/11 vs 90/254, p=0.018), and unflagged CUN->Pro (42/44 = 95.5% Pro, 0 Leu; zero NCBI precedent).
- Reads, profiles, replication & RNA: 5.29M SRR40322291 reads show 0/558 (0.00%) indels across 133/176 +2 stops and 128/158 +1 skips. ERR14374222 (390/392 = 99.5% ID to cox1) replicates +2/+1 skips and captures a live +1 ATT-skip indel polymorphism. On 21-species PSSMs (n=154), 1 Val beats shift-allowed best-X readthrough (103/154, p=3.4e-5) and 0 residues (127/154, p=1.0e-16). Live RNA-seq confirms unedited skips in SRR7276863_290323 (98.7% ID to nad1: 3/3 +2, 5/5 +1) and Chaoborus poly(A) SRR28378164_311101 (2/2 +1, score 415->619).
- Dual +1/+2 system: SRR40322291 requires 158 unreported +1 skips (120 at 11 unused NNY codons, 38 after GUU) alongside 176 +2 stops (334 total = 1/9.25 codons; 97/158 = 61.4% after Val; 11 +1/+1 pairs = net +2 non-stop skips), explaining why rule-free alignment failed >=90% (56/84 = 66.7%, p=5.3e-9).
- Pre-adaptation (Q1) & tRNA structure: "Non-skipping" Han River sister SRR31616053 already has 25/64 extinct codons (0 CUN), 3 +1_gtt skips in cob (518->1,099; 0 +2 stops), and 14.32% Val in cox1+cob (2.06x RefSeq 6.94%, p=2.8e-13; vs 13.10% in SRR40322291 cox1+cob, p=0.48 NS), showing +1 skipping and 2x Val predated +2 stops. SRR40322291 tRNA^Val(UAC) confirms a 7-nt loop (G-U-U-A-C-A-A) with a fungus-unique C32->G32 (G32*A38) mutation (0/14 RefSeq genes), plus tRNA^Ser(ACU) (A34) explaining AGC extinction.

CRITICAL MECHANISTIC, AUDIT & REPORTING FIXES
1. Hopping limits & yield wall: 29.0% of Val stops (51/176: 47 GUA, 4 GUU; 90/328 NEON) cannot land on GUA, plus 3 non-Val +2 stops (UUU/AAU/GGA-UAG). Total skips (cob 47, nad1 44, cox1 43) yield Y=0.7-1.1% at eps=0.90 (39-42% at 0.98). Un-poly(A) PCR oak-log RNA (SRR7276863) cannot exclude trace DNA or guide-RNA editing; DNase-treated spliced/poly(A) RNA-seq + LC-MS/MS are needed.
2. Omitted tests & mismatches: Report the blinded alignment (<164 cutoff = 328/2, 0 numbers), reconcile 56/84 vs 57/67 (27 vs 28) and 174 (166 vs 8, prose-omitted) vs 175 (173 vs 2), quantify +1/GUG-UGG skips, 6 exceptions, landing triplets, and ordinary Val n, and fix Fig. 1c/2b rounding (73.02% vs 72.56%; 80% axis) without CIs.
3. Accessions & citations: Report 5 missing Inputs (SRR24999990, 4 GCA_ fungi), orphaned SRR31616082, zero-result SRR28378175/1738213/7109024, ~595 RNA runs, and JGI OIDs; fix Ref [12] (Chevalier & Stoddard 2001), Ref [2] (2017; purifying-selection framing), Ref [8] summary (preprints [6]/[8]), and cite Weiss 1987/Falahee 1988 (GUG-UG), O'Connor 1993/2003, Bregeon 2001, Szaboova 2018, Nosek 2015, and Masuda 2010.
```

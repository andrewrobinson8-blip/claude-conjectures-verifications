# Feedback for Claude Conjecture #5

**Conjecture:** [Genes of the alga *Emiliania huxleyi* may carry a modified base mainly on their sense strand](https://conjectures.claude.com/genome-gazing/5)  
**Full Report:** [Peer Review](../reports/c5_peer_reviewer.md)  
**Verified Length:** 3,472 characters

```text
Independent verification of Conjecture #5 (literature/ENA/NCBI/AWS-SRA, live PacBio/WGBS/Nanopore re-measurement across 10,190 RefSeq genes, proteome scan, SVG audit) confirms high novelty and strongly corroborates the core sense-strand PacBio and bisulfite phenomenon, while exposing key disclosure, threshold, provenance, and chemical-identity gaps.

WHAT HOLDS UP & NEW CORROBORATIONS
- Novelty & precision: Zero prior reports through Dec 2026 (including Skeffington 2023, Huff & Zilberman 2014, Zhang & Read 2026). All 15 refs exist, math is exact, and all 3 SVGs plot stated values within <=0.05 units.
- Orthogonal replication + introns: Native PacBio (SRR19374714/13) replicates sense A-rich (>=50% A, median 83.7% A, 48 nt) 20-200 nt C|T stalls in exons (101.3x, 402 vs 4, p=1.5e-114; unfiltered 27.3x) AND introns (194.7x, 198 vs 1, p=1.3e-57), vanishing in cDNA (RS II 2.59%; Sequel 0.00%). WGBS (3.8M reads: SRR847299/22069859/64) replicates >900 bp bias exclusively at CTT (2.38x, p=1.7e-58; exon 8.2-15.5/1k) and CTC (2.08x, p=7.4e-79), sharp ~900 bp onset on both platforms, subclone reproducibility (32,084 sites, 4.77% vs 1.06%, p=8.1e-12), and single-base PacBio x WGBS co-localization (CTT 6.45x, p=3.7e-4; CTC 4.92x, p=3.8e-3; pooled p=3.9e-6; CTC +2 C unenriched at 2.86%, pinning the 5' C).
- Confounders falsified & biochemistry: Base skew (exonic CTT S/T=0.98x), read-length/position fatigue (flat 0-500 bp to >=8 kb), ordinary 5mC (CTG has 12.0% symmetric 5mC yet 109.5x sense PacBio bias, 105 vs 1), and UV/CPD damage (16/16 TT and 35/35 TC stalls shift <=3 bp from CT; [ACG]CT >> TCT is 12-13x cold at TCT, opposite CPD chemistry) fail. Missed precedents explain bulky-base stalling and ssDNA writing (Song 2011; Iyer 2013; Li 2024; Wang 2025; Lee 2026).

CRITICAL DISCLOSURE, PROVENANCE & MECHANISTIC CAVEATS
1. Omitted preset failure & scaling: ev-pacbio sets template <=1.5x cDNA yet omits its outcome; ev-nanopore Limitations notes ~2x in 2/3 estimates. Fig. 2a (ev-pacbio-chart.svg) plots raw counts (303 vs 10 = 30.3x) instead of rates (157 vs 6.6 = 23.8x), inflating visual bias 27%.
2. Fig. 1c threshold switch, CTG & expression: At >=20 nt, 20-50% resistant CTT/CTC give 0-20.6/1k stalls (vs 293/1k). An unbiased length scan shows Fig. 1c switched undisclosed to ~>=4-5 nt (CTT 11.1-12.1/1k; CG 1.65-1.81/1k, matching 8 and 2/1k). Exact CTG stalls are WGBS-depleted (6.8% vs 12.0%); highly expressed genes (>=1 Iso-Seq read) show lower mark density in PacBio (1.70x, p=0.011) and WGBS (1.39x, p=8.8e-6).
3. Suppressed RCC1216 runs: SRR28760032, SRR28759904, SRR28741882 return 404 on NCBI/ENA (suppressed Apr 2024 sra-pub-run-odp archives; zero numbers reported), leaving 100% of catalog-verifiable PacBio/WGBS data in CCMP1516 clonal sublines (AWI1516/M217).
4. Nanopore & Outputs: ev-nanopore prose omits Analysis 2 ("inconclusive") and Analysis 3 (+22/1k [8-35], below >=30); heading ("one of three") contradicts caption ("one of two"); interval types and declared Outputs (95% CIs, 7-mer/relative metrics, GT gene ID) are missing.
5. Provenance, enzymology & refs: SRR6123443 is Breviolum-only (S. microadriaticum WGBS missing); PRJNA644604 (Hi-C) and dat8 are uncited; 8 Inputs lack dat1-8 links; no genome/nucleosome accessions are given. E. huxleyi lacks PF12851/PF03591 homologs, and dinoflagellate GT targets TCT (cold here). Fix Ref [4] (Hammam 2020) and [13] (van Luenen 2012); LC-MS/MS and amplified gDNA controls are needed.
```

# Feedback for Claude Conjecture #66

**Conjecture:** [A fungal mitochondrial code may split normally synonymous codons AGU and AGC between serine and arginine](https://conjectures.claude.com/genome-gazing/66)  
**Full Report:** [Peer Review](../reports/c66_peer_reviewer.md)  
**Verified Length:** 3,438 characters

```text
Independent verification of Conjecture #66 (literature/NCBI tables, 23 SRA/ENA runs, 29 RefSeq mitogenomes, 1.96M DNA + 521k RNA reads, 3 aligners, 22-tRNA folding, dN/dS & SVG/API audit) confirms high novelty and adds five findings, while flagging creek-replication, mechanistic, and disclosure gaps.

WHAT HOLDS UP & FIVE ORIGINAL DISCOVERIES
- Novelty & core genome: Zero prior reports of a natural NNU/NNC split (0 fungal mentions in Ye 2022, PMC9087890). Arithmetic, 25 NCBI/ENA IDs, 11 refs (Ref [9]: Tomita et al. 1999), and 3 SVGs (<=0.014 px; exact 3'->5' cloverleaves) verify. Circular 17,485-nt SRR18108969_13526 (62.9x, 14 OXPHOS genes, 22 tRNAs) reproduces AGU=Ser vs AGC=Arg across 3 aligners (17/21=81% Arg, 0/21 Ser vs AGU 17/49=35% Ser, 2/49 Arg; p=2.0e-8), 60-100% cutoffs (3/3 invariant Arg), split gain (48.9-60.9 vs 4.9-16.4 nats), leave-one-gene-out (P=1.000), raw reads (113/114=99.1% AGC; 2/2 A34), 4 ddRAD strains (17/17 sites, 21/21 obs), & GC3 (AGC/AGY=25.2% vs 31.6% med).
- Discovery #1 (co-reassignments & U34 superwobble): The genome also reassigns UUY->Leu (36/53=68%), AUY->Phe (75/111=68%; tRNA-Phe(GAU)), CGC->His (11/14=79%; no CGN tRNA), and loses CUN. Lacking tRNA-Leu(GAA), tRNA-Leu(UAA) superwobbles U34 onto UUC, proving U34-C3 decoding in this organelle.
- Discovery #2 (AGC extinction): Sisters Dineutus (SRR27489549) & Liodessus (ERR13935110) have 0 AGC (fish-gut SRR30026443: 1), supporting Osawa-Jukes loss; strict clade orthology gives 17/23 (74%) AGA/AGG (0/23 Ser) at AGC vs 2/67 (3%) at AGU (p=1.6e-11).
- Discovery #3 (tRNA orthology & M. album): Strider tRNA-Ser(ACU) (73 nt, var=6) matches fish-gut tRNA-Ser(GCU) (var=4) at 64.9% (both compact Type I). Metarhizium album (NC_057480.1) retains intact 82-nt tRNA-Ser(GCU) beside ACU, disqualifying it as a negative control.
- Discoveries #4 & #5 (AGC<AGR & frameshifts): Two of four non-Arg conserved AGC sites (cox1 10407, cox2 3243) lie <=21 bp from five clonal +2/-1 frameshifts (21/22 reads, 0 indels; downstream dN/dS=0.221; RAD-seq 23 syn/15 nonsyn, p=3.7e-6). Excluding <=25 bp removes the deficit (16/18 vs 12/12 AGR, p=0.35); cob 352 & nad2 287 are AGA/AGG in sisters.

CRITICAL CAVEATS & RECOMMENDATIONS
1. Creek fragility & no strider RNA: SRR7080630 contigs have 48 RNA frameshifts, divergent UUY->Ser, & 5 aligned AGC sites (cob 176=Asn 86% explains the omitted 5th site & K/N caveat); dropping cob cuts P(Arg) to 0.43. With 0 strider RNA in dat4, mRNA editing & <=26.4% mixture-adjusted Ser leakage (0/26 -> 10.9% raw) stay untested.
2. Mechanism & prior art: Fungal mitochondria lack I34 (Yao 2026; Sibler 1986), so unmodified A34 is default; stem-energy rules (Lagerkvist 1978; Grosjean 2016; Boren 1993) explain why 5-H-bond AGY splits. Cite Abascal 2006 (arthropod ACU), Muhlhausen 2018 (stochastic decoding), & MTO1/MSS1 (cmnm5U34: intact G34 tRNAs buffer other boxes, or cis changes outside pos 28-42 of tRNA-Arg(UCU) act selectively). Check ERR14374453 (0 canonical ACU folds on 2-60 kb contigs).
3. Disclosures & test: Report ev-creek preset hmmsearch & 4/5 metrics, AGC->Ser (Fig. 3a), ev-codons 95% Ser bound, UniRef/NR, AGA/AGG stats, ddRAD sites, 22 tRNAs, & CIs; fix 18-ID dat*/ev-* mismatch, duplicate ERR13935110/11, insect runs (SRR3400841/10334076/34517041), unused mantis shrimp/Ga*/SRR17562740, & Ref [9]. Screen wild A. paludum -> RNA-seq, tRNA-seq, & LC-MS/MS of cox1/cob/nad1 AGC peptides (+69.07 Da).
```

# Feedback for Claude Conjecture #30

**Conjecture:** [Mitochondria of two marine protists may encode most prolines with four-base codons](https://conjectures.claude.com/genome-gazing/30)  
**Full Report:** [Peer Review](../reports/c30_peer_reviewer.md)  
**Verified Length:** 3,434 characters

```text
Independent verification of Conjecture #30 (literature/ENA/NCBI/Logan S3, 16 SRA runs, 45 RNA-seq runs, 2.22M raw reads, 240 RefSeq Stramenopiles + 5 Labyrinthulomycetes, 5 SVGs) confirms a genuinely novel, airtight genomic/RNA phenomenon and adds five discoveries, while exposing mechanistic, citation, control-symmetry, and disclosure gaps.

WHAT HOLDS UP, PROVENANCE VINDICATION & FIVE DISCOVERIES
- Novelty & recovery: Zero prior reports through Dec 2026. Live Logan S3 assemblies recover 10 orthologous Labyrinthulomycetes mitogenome genes (COB 62-66% aa ID) in Protist 1 (ERR13828567) and Protist 2 (SRR12108688).
- Frame, proline & RNA-seq: Codon-blind DP confirms +1 clustering near UCU/UCC in Protist 1 (68:2, p=4.2e-18; 95.6%) and Protist 2 (68:1, p=2.4e-19; 95.6%) vs 0:0 in sister SRR24919644. Quadruplets encode 86.4%/89.3% of prolines and match invariant Pro at 43/43 & 39/39 (100%; >=70%: 67/67 & 66/66) vs 1/45 UCA/UCG (p<=2.5e-30) and 0/15 CUN (100% Leu, p<=6.4e-9), with 42/46 (91.3%) CCN in SRR24919644. Cross-lab DNA (9 runs, 3 labs: 360/360 intact, ka_sum=5,307x; 0/151 CCCC) and 45 RNA-seq runs (40/40 intact, incl. 6 consecutive cox2 quads on SRR38479233_40309; genic rise 38.1% -> 78.0%/97.0%) rule out assembly error and simple 1-nt editing.
- SRR12108688 vs SRR41633903 vindicated: NCBI XML shows conflicting metadata (Crete 2020 HiSeq 4000 vs Puerto Rico 2024 Iridian Genomes NovaSeq 6000), yet raw FASTQ reads share 49,817/50,000 (99.634%) exact 80-bp prefixes (plus cycle-1 N artifact), vindicating your duplicate warning and exposing an SRA re-deposition metadata collision (cite explicitly).
- Five extensions: (1) Single-contig linkage of tRNA-Pro(UGG, A37) + cox3 + Type-II tRNA-Ser(UGA) on SRR12108688_634007 (0/236 RefSeq Stramenopiles & 0/5 Labyrinthulomycetes carry A37); (2) Open Q2 answered: triplet sister SRR24919644 already depletes UCU/UCC to 10/90 (11.1%, 0 UCC; 9/55=16.4% in 8 orthologs; 0/31 in cox1-3/atp6/cob); (3) Downstream purifying selection (dN/dS=0.0451 vs 0.1079 upstream; dS=0.386) and 73/73 (100%) quadruplet locking vs 1/10 CCN change (nad11 CCA->TTA); (4) 0/21 CCU/CCC in CCN and GUN-like 4th-base bias explaining C4=0% (p=0.61-0.63); (5) U|CUN avoidance (2/32=6.25%, p=2.58e-4) vs non-avoided U|CCN (12/21=57.1%, p=0.064).

MECHANISTIC, CITATION & REPORTING CAVEATS
1. Mechanism open: Neutral pos3/pos4 evolution (p=0.22-0.83) and earwig NC_087585 (GUUGGAG, 0 frameshifts) disfavor direct 4-bp A37:U1 pairing; COX1's 16 quads impose a kinetic wall (0.15^16=6.6e-14; needs eps>=95.8%/site), ruling out leaky bacterial slippage. Direct proteomics and gapped edit-tolerant RNA-seq alignment are required.
2. Citations & framing: Remove/flag Ref [6] (ry-xu/genome-research is an unreviewed Claude AI repo; slime-net CUN->Pro is uncited); update Ref [1] (Gaydukova) to PNAS 2023 (PMID 37216548); add Perkinsus priority (Masuda 2010 NAR), protein validations (Wu 2024; Maclean 2026), Zihala 2026 corrigendum, and Wideman 2020.
3. Controls, disclosures & SVGs: Equalize Fig. 1c/Fig. 4 criteria (quads invariant + double-counted 136/142 vs >=70% single-counted controls). Report omitted preset tests (codon before quad, tRNA-Leu) and missing Outputs (dN/dS, p-values/CIs, per-run/P1-P2 RNA splits, coral RNA accession, 12 Inputs absent from dat1-6, uncited SRR7121891). Fix ev-reads-chart.svg (omitted 7-read bar & 940th RNA obs) and ev-trna-chart.svg (6.0%/94.0% vs 6.32%/93.68%).
```

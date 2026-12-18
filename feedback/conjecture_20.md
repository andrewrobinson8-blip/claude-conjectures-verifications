# Feedback for Claude Conjecture #20

**Conjecture:** [Ribosomes in amphipod testes may insert glutamine at several stop codons along certain mRNAs](https://conjectures.claude.com/genome-gazing/20)  
**Full Report:** [Peer Review](../reports/c20_peer_reviewer.md)  
**Verified Length:** 3,434 characters

```text
Independent verification of Conjecture #20 (25 accessions, 14 refs, 2 SVGs, GHDA01.1, 427,305 raw MS2 spectra across 5 testis + caecum + ovary runs, 654k raw RNA reads, RefSeq) confirms high novelty, corroborates the core amphipod Gln-at-stop signal, and adds three discoveries, while exposing major omitted-control, polymorphism/paralog, woodlouse, and disclosure caveats.

WHAT HOLDS UP & THREE ORIGINAL DISCOVERIES
- Novelty, data & SVGs: Zero prior reports in PubMed/Europe PMC or source papers (Trapp 2014/2018, Cogne 2019, Weiss 2025, Altenburg 2026, Lu 2026, Martinez-Redondo 2026). All 25 accessions resolve live (PXD064337 PLAE-2501-ok.pdResult confirms P. laevis), all 14 refs exist, and both SVGs match prose to <=0.1 px.
- Independent MS2 & RNA: Searching 32,501 stop-rich GHDA01.1 contigs against 427,305 spectra (after 6-frame Standard-Code paralog filtering and removing ciliate ABC-2 GHDA01070020.1 + 1 polymorphic stop) yields 27 clean testis stop-crossing PSMs (14 peptides, 17 stops, 11 mid-GC contigs; 4/5 males) vs 0 decoys, 0/2,504 ordinary stops, 0 caecum, 0 ovary, plus 36 downstream PSMs. Flanking b/y gaps (n=26, med 128.0591 Da) and MS1 (+0.81 vs -22.7 ppm Lys) confirm Gln; all-19-AA + K/R-cleavage audit gives 26 Q + 4 E vs 0 other AAs and 0 K/R cleavage. Outside the polymorphic stop, 11/12 covered stops show 0/88 Gln in ERR386132 and 0/94 U-to-C editing in SRR8089722.
- Discovery #1 (H. azteca ATAD1 retrocopy): GHDA01343722.1 (8 stops, RLPL[Q<-TAG]FEVPLPQQK + downstream LRPISMSDLLR) is a >100-Myr ortholog (54.3% id/573 aa, Code 6) of Hyalella azteca XM_047884000.1 (LOC125178997, 9 stops, 0 TGA)—an intronless ATAD1 retrocopy in 12-exon kuzbanian (NW_025944135.1) with strict TAG<->TAA and TAG/TAA<->CAA/CAG swaps, refuting ciliates and illustrating Q1.
- Discoveries #2 & #3 (eRF1-B & +4 context): Amphipods share an intronless remodeled eRF1-B paralog (H. azteca XP_018017079.1 & G. fossarum GHDA01175597.1/98.1; 57.7% vs 37.6% canonical; intact GGQ, remodeled TASNIKS/YxCxxxF; absent in Daphnia; 0 suppressor tRNA-Gln; 0 testis PSMs). Internal stops lack +4 C bias (14.9% vs 14.7%, p=0.91; 60% crossed stops carry +4 A/G), ruling out leaky +4 C readthrough.

CRITICAL CAVEATS & NEEDED REVISIONS
1. Omitted controls & Outputs: Six declared non-testis/outgroup proteomes (PXD001002, PXD040344, PXD017017, PXD013656, PXD013712, L. oceanica) report zero results, weakening testis specificity; report them plus GHDA01* IDs, 400-gene sensitivity, 89->47 & 39->11 filters, 2 editing outliers, GA control rates, and per-stop counts.
2. Polymorphism, paralogs & TS4: Raw search had 66.4% paralog PSMs (71/107, hscore>24). Our #1 hit (GHDA01130602.1:385) is 45.5% CAA (15:18) in ERR386132, mirroring your 10/11-animal Gln allele; drop all 5 Gln-allele stops from headline 47/41/18 counts and explain Q20392_TS4 (top controls, 0/13 stop-rich genes) + 0.5-0.75x dosage.
3. Preset failure & woodlouse: Preset gene count failed (26 vs 36, p=0.046). P. laevis (PXD064337) has low-res IT MS2, post-hoc cutoff, flawed control, marginal signal (3/242 vs 0/690, p=0.017), and unaccepted Run 2-3 pooling—downweight it.
4. Provenance & refs: Sync dat1-6/Inputs (add SRR8089722; clarify SDVV01, ERR17889310, PRJEB108694/121234 & subsets 7/35, 11/25, 227/228), note N-methyl-Asn, update [9] (PMID:39455052), qualify [5]/[12], cite Hopes 2022, Prieto-Godino 2016, Blanchet 2014/2018, Roy 2015, Swart 2016, Kachale 2023.
```

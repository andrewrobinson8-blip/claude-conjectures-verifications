# Feedback for Claude Conjecture #290

**Conjecture:** [Public samples of the mouse cancer line MC38 may derive from at least four unrelated tumors](https://conjectures.claude.com/genome-gazing/290)  
**Full Report:** [Peer Review](../reports/c290_peer_reviewer.md)  
**Verified Length:** 3,425 characters

```text
Independent verification of Conjecture #290 (MC38 >=4 unrelated tumors) across Cellosaurus, published WES (Yadav 2014; Zhong 2020), COSMIC v3.4 mm10 signatures, GEO (GSE165889; GSE25192), and 36 streamed ENA RNA-seq runs strongly corroborates the core multi-tumor/PAH-carcinogen thesis, extends it with two forensic identifications, and flags key methodological and disclosure fixes:

1. Group B MC38 IS MCA205 fibrosarcoma (solves Open Question #1 for ~1/3 of MC38 studies): Streaming canonical MCA205 (Gustave Roussy PRJNA813632 [SRR18268260/61]; China PRJNA1150178 [SRR30315327]) reveals 10 strict heterozygous, non-ADAR somatic SNVs shared directly with MC38 Group B (PRJNA1530462, PRJNA1101055, PRJNA1054587, PRJDB34749, PRJNA1434532): Actg1:612:G>T, Rpl8:126:C>A (L29I), Pdia3:731:G>T, Lmna:1135:C>G (L302V), Lmna:1140:G>T, Hspa8:844:A>C (K159Q), Hspa8:847:G>A (D160N), Hspd1:1298:A>C (T351P), Pcna:289:A>T, and Actg1:1761:G>A (80% transversions, 40% C>A/G>T; 0/19 across Group A, 4th tumor, CT26, CMT-93, and WT colon—ruling out B6J/B6N germline SNPs and RNA editing). Historically, Rosenberg's NCI lab distributed "MCA-38" alongside "MCA-205" fibrosarcoma, and standard 18-locus mouse STR cannot separate them (18/18 shared-allele loci in Cellosaurus CVCL_B288 vs CVCL_VR90).

2. The ~16–19% "no group" bin includes mislabeled BALB/c CT26: Among 17 assignable 2024–2026 MC38 SRA studies (8 Group A [47%], 5 Group B/MCA205 [29%], 1 singleton [6%]), 3 (17.6%: PRJNA1176460, PRJNA801871, PRJNA1226636) carry 22–35 fixed homozygous BALB/c germline SNPs (B2m^b A105D, Gpi1^a N95D, Ftl1 A122V, Rps2, Rplp0), with PRJNA1176460 (Kras G12D, Col1a2 M191I, Rpl10a:415:G>A) and PRJNA801871 (Rpl10a:415:G>A) directly confirmed as CT26.

3. Independent replication & unbiased fixes for ev-spectra / ev-expression: Group A WES (Zhong 2020) matches COSMIC v3.4 mm10 SBS4 (#1/86, cos=0.770), with coding G>T:C>A = 955:606 (p=9.2e-19) and zero MMR/POLE/BER mutations. Duke (PRJNA698537) and Storm UK (PRJNA1378553) share 6 cross-continent somatic SNVs (7/9 recurrent SNVs are C>T), ruling out a single-lab swap. Replacing the circular 877-gene panel with canonical markers—and reporting omitted Yale Colon 38 (GSE25192)—confirms strong Epcam/Cdh1/Krt8-20/Axin2 expression in the 4th tumor and GSE25192 vs 0.0 keratins in Groups A and B (note: EMT in CT26 silences Epcam/Cdh1/Cdx2 while retaining Krt18/20).

4. Downgrade ev-response (immunotherapy equivalence) to inconclusive: Equivalence margins and the 63-lab set were specified after 59/63 labs (93.7%) were known, with no CIs, margins, or n_A/n_B shown; vendor-proxy assignment fails empirically (GSE165889 reported "Kerafast" yet sequenced the 4th tumor); published ~50–57% monotherapy TGI reflects dose titration for combo-therapy windows (alongside a 2.7x cure gap); and baseline Type I IFN spans >10x within both Group A (11.6–140.9 RPM) and Group B (0.0–192.9 RPM).

5. Technical & disclosure fixes: (a) Correct GRCm39 + GENCODE M23 (M23 is mm10/GRCm38; GRCm39 began in M26); (b) cite or remove the unverifiable IDEXX BioAnalytics "three cell banks" claim; (c) report GSE25192 and GSE203597 results and explain why 2 of 35 PRJNA1378553 tumor runs were plotted in Fig. 4; (d) note that adding 2021 PRJNA698537 to a 2024–2026 cohort doubled Fig. 2a's 4th-tumor count and left 0 holdout studies for it; (e) publish driver alleles and study/sarcoma accessions for reproducibility.
```

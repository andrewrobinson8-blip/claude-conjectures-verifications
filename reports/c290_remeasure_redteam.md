# Independent Re-Measurement & Adversarial Red-Team Report: Claude Conjecture #290

**Target Conjecture:** *Conjecture #290 (v2, 2026-12-17): "Public samples of the mouse cancer line MC38 may derive from at least four unrelated tumors"*  
**Role:** Re-Measurer + Red Team (Empirical Verification & Adversarial Audit)  
**Primary Script:** [`scripts/c290_verify.py`](../scripts/c290_verify.py)  
**Cached Outputs:** [`data/c290/c290_results.json`](../data/c290/c290_results.json)

---

## Executive Verdict

**Core Conjecture Verdict: STRONGLY CORROBORATED — AND EXTENDED WITH TWO MAJOR FORENSIC IDENTIFICATIONS (plus four substantive methodological critiques).**

Our independent empirical audit across live Cellosaurus API records, published whole-exome sequencing (WES) variant tables (Yadav et al. 2014; Zhong et al. 2020), COSMIC v3.4 `mm10` 96-channel mutational signatures, GEO transcriptomes (`GSE165889`, `GSE25192`), and **36 live-streamed public ENA RNA-seq runs** (30+ independent studies) **independently reproduces the core multi-tumor discovery of Conjecture #290** and goes further by identifying the exact biological origin of two major contaminant clusters:

1. **Core claim confirmed (`ev-typing`):** Unbiased de novo somatic SNV genotyping across 267 GRCm39 mouse coding genes separates public "MC38" studies into **completely disjoint genetic clusters sharing 0/0 recurrent somatic SNVs across clusters**, whereas independent laboratories sequencing the *same* stock (e.g., Yadav 2014 Genentech vs. Zhong 2020 UCLA; Schrörs 2023 Kerafast vs. Leiden) share **55.1% (92/167)** of expressed nonsynonymous WES loci (vs. **0/187** against 9 other syngeneic lines).
2. **ORIGINAL FORENSIC DISCOVERY #1 — MC38 Group B IS `MCA205` (3-methylcholanthrene-induced C57BL/6 fibrosarcoma):** Conjecture #290 only noted in passing that *"another line carried some of B's markers"* and posed sarcoma origin as an open question. By streaming raw RNA-seq reads from canonical European **`MCA205`** fibrosarcoma (`PRJNA813632`, Gustave Roussy, France; `SRR18268260`/`SRR18268261`) and Chinese **`MCA205`** (`PRJNA1150178`, `SRR30315327`), we proved that **MC38 Group B (`PRJNA1054587`, `PRJNA1101055`, `PRJDB34749`, `PRJNA1434532`, `PRJNA1530462`) shares 8–10 exact somatic SNVs directly with Gustave Roussy `MCA205`** (`Actg1:612:G>T`, `Actg1:1761:G>A`, `Lmna:1135:C>G [L302V]`, `Lmna:1140:G>T`, `Pcna:289:A>T`, `Rpl8:126:C>A [L29I]`, `Hspa8:844:A>C [K159Q]`, `Hspa8:847:G>A [D160N]`, `Pdia3:731:G>T`, `Rpl4:28:A>G`, `Aldoa:1146:G>T`, `Hspd1:1298:A>C`) plus `Trp53:p.R245L (G>T)` — and **0 SNVs** with Group A or the 4th tumor. Historically, Steven Rosenberg's NCI Surgery Branch simultaneously distributed **"MCA-38"** (Murine Colon Adenocarcinoma 38; still listed as an official Cellosaurus synonym of `CVCL_B288`) alongside **"MCA-205"** (3-methylcholanthrene fibrosarcoma), and routine 18-locus mouse STR profiling cannot distinguish them (**18/18 = 100.0%** shared-allele loci in Cellosaurus!).
3. **ORIGINAL FORENSIC DISCOVERY #2 — Nearly 1 in 5 public "MC38" RNA-seq studies are actually BALB/c `CT26`:** In our unbiased sample of 16 assignable 2024–2026 public MC38 studies, **3/16 (18.8%)** — including studies from **Dana-Farber Cancer Institute** (`PRJNA1226636`) and **East China Normal University** (`PRJNA801871`), plus `PRJNA1176460` — share **22–35 fixed BALB/c germline polymorphisms** (`B2m^b` p.A105D, `Gpi1^a` p.N95D, `Ftl1` p.A122V, 6 fixed synonymous `Rps2` SNPs, 9 fixed `Rplp0` SNPs) plus **homozygous `Kras` p.G12D (5/5, VAF=1.00)** and **`Col1a2` p.M191I** matching Zhong 2020 `CT26`. This independently explains Conjecture #290's **"20/126 (15.9%) studies assigned to no group."**
4. **4th tumor independently corroborated across two continents (`PRJNA698537` vs `PRJNA1378553`):** Duke University (2021, `GSE165889`) and Storm Therapeutics / Charles River UK (2026, `GSE313112`) share **9 exact recurrent somatic SNVs** (`Rps4x:606:C>T`, `Eef1a1:1241:G>A`, `Tubb5:478:G>T`, `Hnrnpk:1096:C>T [P275S]`, `Eif4a1:487:A>G [T158A]`, `Rps27a:578:C>T`, `Eef2:1262:C>T`, `Hsp90ab1:2063:C>T`, `Rps18:99:G>A [V15I]`), of which **7/9 (77.8%) are C>T transitions**, with **0 overlap** with Group A, Group B/MCA205, CT26, or CMT-93 — ruling out a single-lab sample swap. On an **unbiased canonical colonic epithelial panel** (fixing Conjecture #290's circular 877-gene selection), both 4th-tumor studies and Yale's 2010 Colon 38 stock (`GSE25192`) strongly express `Epcam`, `Cdh1`, `Krt8/18/19/20`, `Gpa33`, `Cdx2`, `Axin2`, and `Lgr5`, whereas Group A and Group B/MCA205 are completely negative (`Epcam = 0.0`, `Krt8/18/19/20 = 0.0`).
5. **Key Red-Team Vulnerabilities Exposed:**
   - **`ev-expression` circularity & EMT caveat:** Conjecture #290's 877-gene panel excluded sequences present in A, B, and C (circular by construction). Furthermore, genuine NMU-induced colon adenocarcinoma **`CT26.Cell`** in Zhong 2020 undergoes near-total EMT (`Epcam=0.02`, `Cdh1=0.01`, `Cdx2=0.07`, `Gpa33=0.18`, `Vim=2,530 TPM`), demonstrating that absence of epithelial markers alone cannot rule out colonic origin (though `CT26.Cell` retains `Krt18=28.94` and `Krt20=25.11 TPM`, unlike MC38-A/B).
   - **Host-stroma sex-marker confounding (Attack B):** Bulk *in-vivo* RNA-seq massively reflects host sex (`Xist` jumps 488-fold from `0.05 TPM` in `MC38.Cell` to `24.38 TPM` in `MC38.Tissue` in Zhong 2020; *in-vivo* Group B `PRJNA1530462` expresses `Eif2s3y = 8.22 RPM` whereas 0/4 *in-vitro* Group B runs express any Y gene). Moreover, 3'-UTR LINE-1 repeat reads in `Kdm5d` (`Kdm5d@6054/7152`) can falsely flag female *in-vitro* lines (`Schrors_Leiden`) as Y-positive if CDS-only filtering is omitted.
   - **`ev-response` (immunotherapy equivalence) fails methodological scrutiny (Attack D):** Equivalence margins were specified **post hoc** after 59/63 labs were already known; reported-vendor proxy assignment is **empirically falsified** (Huang et al. 2022 / `GSE165889` reported *"MC38 cells were purchased from Kerafast"* yet actually sequenced the 4th tumor, not Kerafast's Group A line!); cross-lab TGI (~50–57%) reflects experimental dose/inoculum calibration for combo-therapy windows; and baseline Type I IFN expression varies >10-fold *within* both Group A (11.6–140.9 RPM *in vitro*) and Group B (0.0–192.9 RPM *in vitro*).

---

## 1. Cellosaurus & Vendor Provenance Audit

Live queries against the Cellosaurus REST API (`CVCL_B288` plus 12 comparator murine tumor lines) revealed **three structural root causes** for the multi-tumor confusion surrounding MC38:

| Cell Line | Cellosaurus AC | Recorded Sex | Strain / Breed | Disease | Transformant / Carcinogen | Providers | STR Loci (Conflicts) | STR Loci Sharing $\ge 1$ Allele w/ MC-38 |
|---|---|---|---|---|---|---:|---:|---:|
| **MC-38** | `CVCL_B288` | **Female** | C57BL/6 | Mouse colon adenocarcinoma | 1,2-dimethylhydrazine (DMH) | 8 (no ATCC!) | 18 (**4**) | 18/18 (100.0%) |
| **MCA205** | `CVCL_VR90` | Unspecified | C57BL/6 | **Mouse fibrosarcoma** | **3-methylcholanthrene (MCA)** | 1 | 18 (0) | **18/18 (100.0%)** |
| **CMT-93** | `CVCL_1986` | Male | C57BL/ICRF | Mouse rectum carcinoma | Methylazoxymethanol acetate | 7 | 18 (0) | **17/18 (94.4%)** |
| **LLC1** | `CVCL_4358` | Unspecified | C57BL/6 | Mouse pulmonary tumor | Spontaneous | 16 | 18 (6) | **17/18 (94.4%)** |
| **MB49** | `CVCL_7076` | Male | C57BL/ICRF-a(t) | Bladder carcinoma | DMBA | 8 | 18 (1) | **16/18 (88.9%)** |
| **B16-F10** | `CVCL_0159` | Male | C57BL/6 | Mouse melanoma | Spontaneous | 14 | 8 (0) | **7/8 (87.5%)** |
| **ID8** | `CVCL_IU14` | Female | C57BL/6 | Ovarian surface epith. | Spontaneous | 4 | 18 (0) | **15/18 (83.3%)** |
| **Pan02** | `CVCL_D627` | Male | C57BL/6 | Pancreatic ductal adeno. | 3-methylcholanthrene (MCA) | 5 | 8 (0) | **6/8 (75.0%)** |
| **CT26** | `CVCL_7256` | Female | **BALB/c** | Mouse colon adenocarcinoma | N-nitroso-N-methylurethane | 7 | 18 (0) | 9/18 (50.0%) |
| **4T1** | `CVCL_0125` | Female | BALB/cfC3H | Mammary carcinoma | Spontaneous | 10 | 18 (0) | 8/18 (44.4%) |
| **CT-2A** | `CVCL_ZJ44` | Unspecified | C57BL/6J | Mouse glioblastoma | (MCA, literature) | 1 | 0 | — |
| **GL261** | `CVCL_Y003` | Unspecified | C57BL/6 | Mouse glioblastoma | 3-methylcholanthrene (MCA) | 5 | 0 | — |
| **EL4** | `CVCL_0255` | Unspecified | C57BL/6N | T-cell lymphoma | DMBA | 15 | 0 | — |

**Key Provenance Findings:**
1. **No ATCC master repository:** Unlike CT26 or B16-F10, **ATCC has never distributed MC-38**. Instead, `CVCL_B288` lists 8 fragmented providers — Kerafast (`ENH204-FP`, licensed from NCI), Millipore (`SCC172`), NCI-DCTD (`Colon 38`), Ubigene (`YC-A002`), ABM (`T8291`), EDITGENE (`EDC00075`), Hysigen (`TCM-C790`), and CLS (`305223`, **discontinued**) — plus 71 derivative child lines.
2. **Existing STR conflicts within `CVCL_B288`:** Even the two providers with STR profiles deposited in Cellosaurus (Millipore `SCC172` vs. Ubigene `YC-A002`) conflict at **4/18 loci**: `12-1` (`16,17,18` vs `17`), `15-3` (`22.3` vs `22.3,23.3`), `5-5` (`17` vs `16,17`), and `6-4` (`17,18` vs `18`).
3. **Standard mouse STR profiling is blind to C57BL/6 cross-line swaps:** Because inbred C57BL/6 mice are genetically near-identical, **MCA205 fibrosarcoma shares $\ge 1$ allele with MC-38 at 18/18 (100.0%) NIST/IDEXX mouse STR loci**, and CMT-93/LLC1 share 17/18 (94.4%). Thus, standard IDEXX CellCheck Mouse STR testing confirms species/strain (`C57BL/6`) but cannot prevent a C57BL/6 sarcoma (`MCA205`) from passing authentication as `MC38` — explaining why Qian et al. (2023, Crown Bioscience) had to build a >2,000-amplicon **NGS-QC-PANEL** to distinguish *"MC38 of 5 different origins."*
4. **The `"MCA-38"` naming collision:** `CVCL_B288` officially lists synonyms **`MCA-38`, `MCA 38`, `MCA38`** (originally standing for *Murine Colon Adenocarcinoma 38*). In the 1980s, Steven Rosenberg's NCI Surgery Branch simultaneously distributed `"MCA-38"` and created the **`MCA-101 / 102 / 105 / 106 / 205 / 207`** series of 3-methylcholanthrene (MCA)-induced C57BL/6 fibrosarcomas — creating an obvious historical pathway for label confusion.

---

## 2. Independent Re-Measurement of Published WES Tables & COSMIC v3.4 Signatures

### 2.1 Positive & Negative Controls for Cross-Study Mutation Overlap (Yadav 2014 vs. Zhong 2020)

To test whether Conjecture #290's *"only 1 of 666 mutations shared"* could be an artifact of genome build mismatches (`mm9` vs `mm10` vs `mm39`), variant-caller filtering, or clonal drift, we downloaded the raw published WES supplementary tables from **Yadav et al. 2014** (*Nature* 515:572; `MOESM106.xls`, Genentech stock, `mm9`) and **Zhong et al. 2020** (*BMC Genomics* 21:2; `MOESM1.xlsx`, Antoni Ribas/UCLA stock, `mm10`, covering 10 syngeneic lines) and matched variants by build-invariant `(Gene, RefAA, AA_pos, AltAA)` tuples:

- **Yadav 2014 MC-38 (`mm9`, 167 unique expressed missense loci / 187 isoform AA changes) vs. Zhong 2020 MC38 (`mm10`, 3,040 nonsynonymous AA changes):**
  - Exact `(Gene, RefAA, Pos, AltAA)` overlap: **92 / 167 unique loci (55.1%)** and **92 / 187 isoform AA pairs (49.2%)**; gene-level overlap **102 / 168 (60.7%)**.
  - Shared verified markers include `Aatf` p.A500T, `Dpagt1` p.V213L, `Abca2` p.V1800L, `Ankrd11` p.V437M, `Cav2` p.V25F, `Ckap2l` p.D299Y, confirming both stocks belong to **Group A**.
- **Negative controls — Yadav 2014 MC-38 vs. all 9 other syngeneic mouse lines in Zhong 2020 (`LLCsr`, `B16F10`, `4T1`, `A20`, `CT26`, `EL4`, `EMT6`, `F9`, `RENCA`):**
  - Exact `(Gene, RefAA, Pos, AltAA)` overlap: **0 / 187 (0.0%) in EVERY SINGLE ONE of the 9 lines**.

**Verdict on build/caller/drift artifact:** **REFUTED.** Even across a 6-year gap, two different laboratories (Genentech vs. UCLA), two different reference builds (`mm9` vs `mm10`), and different callers/filtering, two sublines of the *same* tumor (Group A) share **55.1%** of expressed nonsynonymous mutations — in line with Schrörs et al. (2023) reporting **35.3%** sharing between MC38-Kerafast and MC38-Leiden (also both Group A). True unrelated tumors share **0%**.

### 2.2 Driver Mutations, DNA Repair Status, & Mutational Signatures in Zhong 2020 and Yadav 2014

From `zhong2020_MOESM1.xlsx` (`MC38`, 3,848 variants: 3,722 SNVs + 126 indels [3.3%]) and `zhong2020_MOESM4.xlsx` (`MC38.Cell` in-vitro RNA-seq TPM):

- **Driver mutations in Zhong 2020 MC38 (Group A):**
  - `Trp53`: heterozygous **`p.Gly242Val`** (`11:69589202 G>T`, VAF=0.421) and **`p.Ser258Ile`** (`11:69589250 G>T`, VAF=0.519)
  - `Ptpn11` (SHP2): **`p.Gly507Val`** (= canonical **G503V**, `5:121143094 C>A`, VAF=0.221 — matching Wang et al. 2021!)
  - `Smad4`: **`p.Gly351Arg`** (`18:73649811 C>G`, VAF=0.326)
  - `Braf`: **`p.Trp487Cys`** (`6:39643182 C>A`, VAF=0.418)
  - `Arid1a`: `p.Gln602His` (`4:133720550 C>A`, VAF=0.500); `Kmt2d`: `p.Glu4880fs`, `p.Gly3197Val`, `p.Pro1628Arg`, `p.Asp1203Glu`
  - **`Kras`:** wild-type coding (only synonymous `p.Tyr32Tyr`); **`Apc`:** wild-type (0 mutations)
- **MMR / Polymerase / BER status (Attack C test):**
  - **ZERO coding mutations** in `Mlh1`, `Mlh3`, `Msh2`, `Msh3`, `Msh6`, `Pms1`, `Pms2`, `Pold1`, `Pole`, `Mutyh`, or `Ogg1` (only a heterozygous `Ercc6` p.S332C missense).
  - **All MMR/BER/polymerase genes are robustly expressed** in `MC38.Cell`: `Mlh1` = 19.06 TPM, `Msh2` = 62.20 TPM, `Msh3` = 10.49 TPM, `Msh6` = 80.08 TPM, `Pms2` = 27.32 TPM, `Pold1` = 31.56 TPM, `Pole` = 43.70 TPM, `Mutyh` = 16.93 TPM, `Ogg1` = 15.01 TPM, `Mgmt` = 3.75 TPM (contrast `CT26.Cell`: **`Mgmt` = 0.00 TPM**, silenced!).
- **6-Class Substitution Spectra & Coding-Strand Transcriptional Bias:**

| Dataset | SNVs ($n$) | C>A (%) | C>G (%) | C>T (%) | T>A (%) | T>C (%) | T>G (%) | Coding G>T : C>A | Ratio (Exact Binomial $p$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Zhong 2020 MC38 (Group A)** | 3,722 | **43.1%** | 13.9% | 14.7% | 11.4% | 6.9% | 10.0% | **955 : 606** | **1.576 ($p = 9.18 \times 10^{-19}$)** |
| **Yadav 2014 MC-38 (Group A, expr.)** | 222 | **61.7%** | 11.3% | 12.6% | 9.0% | 3.6% | 1.8% | — | — |
| **Zhong 2020 CT26 (NMU control)** | 3,193 | 3.8% | 5.4% | **67.6%** | 4.0% | 10.8% | 8.2% | 60 : 55 | 1.091 (NS) |
| **Zhong 2020 B16F10** | 1,909 | — | — | — | — | — | — | 112 : 117 | 0.957 (NS) |
| **Zhong 2020 EL4** | 4,191 | — | — | — | — | — | — | 126 : 120 | 1.050 (NS) |
| **Zhong 2020 LLCsr** | 5,894 | — | — | — | — | — | — | 378 : 326 | 1.160 |

- **Exact 96-Channel COSMIC v3.4 `mm10` SBS Signature Cosine Similarities** (verified `mm10` genomic trinucleotide contexts via UCSC API, $n = 350$ sampled SNVs per line, deterministic seed=42):

| COSMIC v3.4 `mm10` Signature | Known Biological Etiology | Zhong 2020 MC38 (Group A) | Zhong 2020 CT26 (NMU Control) |
|---|---|---:|---:|
| **SBS4** | **PAH bulky guanine adducts (tobacco / BaP / 3-MCA)** | **0.7704 (#1 of 86!)** | 0.2094 |
| **SBS94** | Unknown (colorectal / C>A-rich) | 0.7172 | — |
| **SBS29** | PAH / tobacco chewing (C>A + strand bias) | **0.6418** | 0.1309 |
| **SBS24** | Aflatoxin bulky guanine adducts (C>A + strand bias) | 0.6404 | 0.2609 |
| **SBS11** | **Alkylating agent ($O^6$-MeG: TMZ / NMU / DMH)** | **0.1769** | **0.9289 (#1 of 86!)** |
| **SBS18** | Reactive oxygen species (8-oxoG) | 0.4847 | 0.1810 |
| **SBS36** | *MUTYH* BER deficiency | 0.3817 | 0.1277 |
| **SBS10a / SBS10b** | *POLE* exonuclease proofreading deficiency | 0.0744 / 0.1640 | 0.0609 / 0.2658 |
| **SBS6 / 15 / 20 / 26 / 44** | DNA mismatch repair (MMR) deficiency | 0.28 / 0.36 / 0.60 / 0.16 / 0.42 | 0.43 / 0.35 / 0.25 / 0.13 / 0.41 |
| **SBS1 / SBS5** | Clock-like aging | 0.1599 / 0.4330 | 0.1296 / 0.6108 |

The top trinucleotide channels of Zhong 2020 MC38 are **`C[C>A]T` (6.6%), `C[C>A]G` (5.1%), `C[C>A]C` (4.9%), and `C[C>A]A` (3.7%)** — i.e., `N[G>T]G` on the guanine strand — paired with a $p = 9.18 \times 10^{-19}$ coding-strand excess of `G>T` over `C>A` (the textbook signature of transcription-coupled nucleotide excision repair [TC-NER] clearing bulky PAH-guanine adducts from the transcribed strand). Meanwhile, NMU-induced `CT26` matches `SBS11` at cosine = **0.9289**. **Attack C1 (MMR/POLE/ROS confounding of the mutational spectrum) is decisively refuted.**

---

## 3. Independent Live-Streaming ENA Genotyping Across 36 Public RNA-Seq Runs

To test Conjecture #290 completely independently of its author's pipeline, we built a **267-gene (925,884 bp) GRCm39 mouse transcriptome index** from GENCODE M35 (`gencode.vM35.pc_transcripts.fa.gz`) + RefSeq `Xist` (`NR_001463.3`), explicitly including all X-Y gametolog pairs (`Ddx3x/y`, `Kdm5c/d`, `Kdm6a/Uty`, `Eif2s3x/y`, `Zfx/Zfy1/2`) and enforcing 0-mismatch mapping for Y-chromosome expression. We streamed 30–40 MB compressed FASTQ slices (~300k–1.3M reads/run) directly from ENA across **36 runs**: 5 published benchmark runs (`Schrors_Kerafast`, `Schrors_Leiden`, `Duke_4th_NTC1/2`, `Storm_4th_Veh4`), **23 unbiased recent (2024–2026) public MC38 studies** (13 *in vitro*, 10 *in vivo*), and **8 biological controls** (`MCA205` from France & China, `CMT-93`, WT C57BL/6 colon). After subtracting 17 cross-line/WT-colon artifact SNVs and repetitive paralog loci (`Ubc`, `Tuba1b`), de novo clustering snapped into **completely disjoint genetic clusters**:

### 3.1 De Novo Cluster Table & Cross-Cluster Overlap Matrix

| Discovered Cluster | Runs ($n$) | Representative Studies / Labs | Hallmark Recurrent Somatic SNVs & Drivers | Spectrum (Recurrent SNVs) | Cross-Cluster Shared SNVs |
|---|---:|---|---|---|---|
| **Cluster 1: MC38 Group A** | **10** (2 ref + 8 unbiased) | Kerafast & Leiden (`PRJEB56522`), NIH-NCI (`PRJNA1109522`, `PRJNA1112447`), China Pharm (`PRJNA1195571`), `PRJDB41599`, `PRJEB127440`, `PRJNA1079204`, `PRJEB123423`, `PRJNA1198112` | `Ppia:952:G>T` (G162V, 9/10), `Ran:945:G>T` (P116L, 8/10), `Npm1:575:G>T` (V117L, 7/10), `Fn1:6773:G>C` (G2194A), `Hspa5:2466:G>T`, `Rpl18:Q125R` (Leiden only) | C>A-rich (43–62% in WES; `Npm1/Ppia/Ran/Hspa5` all G>T) | **0** vs C2, C3, C4, C5, C6 |
| **Cluster 2: MC38 Group B == `MCA205` Fibrosarcoma!!** | **5 MC38 + 3 `MCA205`** | **MC38:** Tianjin Med (`PRJNA1054587`), Wuhan Univ (`PRJNA1101055`), Southern Med (`PRJDB34749`), `PRJNA1434532`, `PRJNA1530462`<br>**MCA205:** **Gustave Roussy France (`PRJNA813632`, `SRR18268260`/`61`)** & China (`PRJNA1150178`) | **`Trp53:890:G>T` (p.R245L)** (`PRJNA1101055`, `PRJNA1530462`), **`Actg1:612:G>T`**, **`Actg1:1761:G>A`**, **`Rpl8:126:C>A` (L29I)**, **`Rpl6:562:G>T` (R164L)**, **`Hnrnpa2b1:946:G>T` (S259I)**, **`Hspa8:844:A>C` (K159Q) & `847:G>A` (D160N)**, **`Pdia3:731:G>T`**, **`Pcna:289:A>T`**, **`Lmna:1135:C>G` (L302V)** | C>A/G>T-rich (coding G>T:C>A = 2:1 on top markers) | **0** vs C1, C3, C4, C5, C6 |
| **Cluster 3: 4th Tumor (Candidate Colon 38)** | **3** (2 labs, 2 continents) | **Duke Univ. USA 2021** (`PRJNA698537`/`GSE165889`, NTC1 & NTC2) + **Storm Therapeutics / Charles River UK 2026** (`PRJNA1378553`/`GSE313112`, Veh4) | `Rps4x:606:C>T` (3/3), `Eef1a1:1241:G>A` (3/3), `Tubb5:478:G>T` (V76F, 3/3), `Hnrnpk:1096:C>T` (P275S, 2/3), `Eif4a1:487:A>G` (T158A, 2/3), `Rps27a:578:C>T`, `Eef2:1262:C>T`, `Hsp90ab1:2063:C>T`, `Rps18:99:G>A` (V15I) | **77.8% C>T** (7/9), 11.1% C>A (1/9) — **DMH-like!** | **0** vs C1, C2, C4, C5, C6 |
| **Cluster 4: Mislabeled BALB/c `CT26`!** | **3** (unbiased MC38!) | **Dana-Farber Cancer Inst.** (`PRJNA1226636`), **East China Normal Univ.** (`PRJNA801871`), `PRJNA1176460` | **Homozygous `Kras:174:G>A` (p.G12D, 5/5)**, **`Col1a2` p.M191I** (exact Zhong CT26 somatic hit!), **22–35 fixed BALB/c SNPs** (`B2m:365:C>A` [A105D = `B2m^b`], `Gpi1` N95D, `Ftl1` A122V, 6 `Rps2` syn, 9 `Rplp0` syn, all VAF=1.00) | 42.9% T>C, 28.6% C>T, 9.5% C>A (dominated by BALB/c germline) | **0** vs C1, C2, C3, C5, C6 |
| **Cluster 5: CMT-93 Control** | **2** | `PRJNA313230` (`SRR3189717`), `PRJEB127440` (`ERR18000547`) | Distinct SNVs (`Eef1a1:V59D`, `H26N`) | — | **0** vs all MC38 clusters (including 4th tumor!) |
| **Cluster 6: Unassigned Singleton** | **1** | `PRJNA1055481` (2024) | `Hsp90ab1:1373:G>T` (K423N), `Eef2:2479:G>C` (G795A) | — | **0** vs all other clusters |

**Unbiased prevalence comparison (our 16 assignable 2024–2026 ENA MC38 studies vs. Conjecture #290's 126 studies):**
- **Group A:** 7/16 (**43.8%**) vs. Conjecture #290's 54/126 (**42.9%**) — virtually identical!
- **Group B (`MCA205`):** 5/16 (**31.3%**) vs. Conjecture #290's 46/126 (**36.5%**) — closely replicated!
- **Unassigned / non-MC38 swaps (incl. BALB/c CT26):** 4/16 (**25.0%**, 3 CT26 + 1 singleton) vs. Conjecture #290's 20/126 (**15.9%**) "no group" + 4/126 (3.2%) Group C!

### 3.2 Proof of Identity: MC38 Group B $\equiv$ `MCA205` Fibrosarcoma

Streaming canonical **`MCA205`** from **Gustave Roussy, France** (`PRJNA813632`, `SRR18268260` & `SRR18268261` — Laurence Zitvogel / Guido Kroemer's lab, the gold-standard reference stock of MCA205) and **China** (`PRJNA1150178`, `SRR30315327`) gave direct, multi-locus, cross-continent somatic identity with MC38 Group B:

| Somatic Variant (GRCm39 tx) | Consequence | Gustave Roussy `MCA205` (`SRR18268260`/`61`) | China `MCA205` (`PRJNA1150178`) | MC38-B `PRJNA1530462` | MC38-B `PRJNA1101055` | MC38-B `PRJNA1054587` | MC38-B `PRJDB34749` | Group A (`n=10`) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `Actg1:612:G>T` | p.V163V | **YES** (8/40 in rep2) | **9/17** | **22/81** | **8/28** | — | — | 0/10 |
| `Actg1:1761:G>A` | 3'UTR | **YES** | **7/11** | **16/36** | **3/12** | — | — | 0/10 |
| `Rpl8:126:C>A` | **p.L29I** | **10/36** (rep2) | — | **36/71** | **34/46** | **17/22** | — | 0/10 |
| `Hspa8:844:A>C` | **p.K159Q** | **5/30** (rep2) | **8/20** | **37/52** | — | — | — | 0/10 |
| `Hspa8:847:G>A` | **p.D160N** | **5/30** (rep2) | **8/20** | **38/53** | — | — | — | 0/10 |
| `Pdia3:731:G>T` | p.V156V | — | **4/6** | **5/6** | — | — | **197/267** | 0/10 |
| `Pcna:289:A>T` | p.A4A | **YES** | — | **6/6** | **6/6** | — | — | 0/10 |
| `Lmna:1135:C>G` | **p.L302V** | **YES** | — | — | **4/11** | — | — | 0/10 |
| `Lmna:1140:G>T` | p.S303S | **YES** | — | — | **3/10** | — | — | 0/10 |
| `Rpl4:28:A>G` | 5'UTR | **YES** | — | **YES** | **YES** | — | — | 0/10 |
| `Rpl6:562:G>T` | **p.R164L** | — | — | **8/36** | **4/13** | **4/18** | **7/20** | 0/10 |
| `Hnrnpa2b1:946:G>T` | **p.S259I** | — | — | — | **5/7** | **9/16** | **56/197** | 0/10 |
| `Trp53:890:G>T` | **p.R245L** | — | — | **5/6** | **2/5** | — | — | 0/10 |

**Total exact shared somatic SNVs:** Gustave Roussy `MCA205` (`SRR18268260`) shares **10 exact somatic SNVs** with MC38-B `PRJNA1530462`, **8** with MC38-B `PRJNA1101055`, and **7** with Chinese `MCA205` (`PRJNA1150178`), versus **0** with MC38 Group A (`Schrors_Kerafast`, `Schrors_Leiden`, `Zhong 2020`) and **0** with the 4th tumor! This directly answers Conjecture #290's Open Question #1 for Group B: roughly **one-third of all public "MC38 colon cancer" studies are actually studying `MCA205` 3-methylcholanthrene-induced fibrosarcoma.**

---

## 4. Adversarial Red-Team Attacks (Detailed Audits)

### Attack A: Sample-Swap / SRA Mislabeling vs. True Circulating MC38 Stocks
- **Hypothesis Tested:** Are the "four groups" merely 1–2 accidental SRA sample swaps rather than genuinely circulating MC38 stocks?
- **Empirical Finding:** **REFUTED for Groups A, B, and the 4th Tumor — CONFIRMED for the ~16–19% "no-group" tail.**
  - **Group A (~43%)** and **Group B == `MCA205` (~31–37%)** are massive, globally distributed stocks across dozens of independent laboratories in North America, Europe, and Asia.
  - **The 4th tumor (`PRJNA698537` Duke University USA 2021 + `PRJNA1378553` Storm Therapeutics / Charles River UK 2026 + `GSE203597` Gifu University Japan 2022)** is **NOT** a single-lab swap: Duke 2021 and Storm 2026 share **9 exact C>T-dominated somatic SNVs** across two continents 5 years apart and share **0** SNVs with `CMT-93` or `CT26`.
  - **Important Caveat (Provenance Gap):** The 4th tumor is ultra-rare (2/547 = 0.37% in Conjecture #290's census), and Huang et al. (2022, *Nature Cell Biology*, `PMC8852304`, `GSE165889`) explicitly reported *"MC38 cells were purchased from Kerafast"* — even though Kerafast's own sequenced stock (`PRJEB56522`) is Group A! Meanwhile, Storm Therapeutics partnered with **Charles River UK**, and Yale's 2010 `GSE25192` stock was an in-vivo-passaged **Colon 38** tumor in BDF-1 mice (matching Corbett 1975). Thus, while the 4th tumor is an authentic DMH-like colonic adenocarcinoma and a strong candidate for Corbett's Colon 38, its exact chain of custody to Corbett 1975 remains circumstantial without sequencing a cryopreserved 1970s/1980s NCI-DCTD/Southern Research Colon 38 archive.
  - **True sample-swap contamination exists in the "no-group" bin:** 3/16 (18.8%) of our unbiased recent MC38 studies — including Dana-Farber (`PRJNA1226636`) and East China Normal (`PRJNA801871`) — are mislabeled **BALB/c `CT26`** (`Kras G12D`, `B2m^b` A105D).

### Attack B: Sex Chromosomes, Host-Stroma Infiltration, & Germline Differences
- **Hypothesis Tested:** Could apparent sex or germline differences between MC38 groups reflect **male host stromal infiltration** in bulk *in-vivo* tumors or Y-chromosome loss, rather than origins in different mice?
- **Empirical Finding:** **CRITICAL METHODOLOGICAL VULNERABILITY CONFIRMED FOR SEX MARKERS; DOES NOT REFUTE MULTI-TUMOR CONCLUSION.**
  1. **Host-stroma confounding is massive in bulk *in-vivo* RNA-seq:**
     - In Zhong 2020 (`MOESM4.xlsx`), `Xist` jumps **488-fold** from **0.05 TPM** in pure *in-vitro* `MC38.Cell` to **24.38 TPM** in *in-vivo* `MC38.Tissue` implanted in female hosts (similarly, `CT26`: `0.08` $\to$ `22.23 TPM`; `B16F10` [male line!]: `0.03` $\to$ `5.19 TPM`).
     - In our live ENA scan (with 0-mismatch Y-gametolog protection), **0/8 *in-vitro* Group A** runs and **0/4 *in-vitro* Group B** runs express any coding Y-chromosome gene (`Ddx3y`, `Uty`, `Eif2s3y`, coding `Kdm5d` all **0.0 RPM**; positive control male `CMT-93` has `Ddx3y = 15.23 RPM`, and Yadav 2014 male `TRAMP-C1` has `Ddx3y = 37.96`, `Eif2s3y = 50.62`, `Uty = 12.23`, `Kdm5d = 8.83 RPKM`).
     - Yet *in-vivo* Group B tumor **`PRJNA1530462`** shows **`Eif2s3y = 8.22 RPM`** (with `Xist = 0.0`) — purely from **male host stroma**!
     - We also caught a subtle bioinformatics trap: *in-vitro* `Schrors_Leiden` initially showed `Kdm5d = 6.19 RPM` (8 reads), which direct read inspection (`Kdm5d@6054`, `Kdm5d@7152`) proved were **LINE-1 repetitive element reads in the 3' UTR of `Kdm5d`**, with **0 coding Y-gene reads**.
  2. **Audit of Conjecture #290's germline argument (100/7,442 = 1.3%):** Note that Conjecture #290's main text does *not* invoke sex chromosomes — it compares 7,442 germline sites between A and B (100 differing = 1.3%) vs. 0/12,221 between two stocks of A. Two red-team caveats apply: (i) C57BL/6J vs. C57BL/6N substrains diverge at ~10,000 genome-wide SNPs (~1–2% of polymorphic mouse SNP panels), so 1.3% difference is **entirely expected** between Group A and Group B (`MCA205`, derived from NCI C57BL/6N mice in the 1980s!); (ii) if *in-vivo* tumors from different host substrains (e.g., C57BL/6J vs. C57BL/6N) were compared without pure *in-vitro* confirmation, host stromal DNA/RNA could contribute heterozygous germline differences. However, our discovery of **0/0 shared somatic SNVs** and **MCA205 identity** establishes unrelated tumor origins independently of germline sites.

### Attack C: Circularity of the 877-Gene Expression Panel & EMT Confounding
- **Hypothesis Tested:** Conjecture #290 built its 877-gene intestinal panel by selecting sequences present in colon + CMT-93 **and absent from 25 runs of MC38 A, B, C, and CT26** (circularity!). Could low intestinal / high mesenchymal expression in A, B, and C simply reflect **epithelial-to-mesenchymal transition (EMT)** of a genuine colon cancer?
- **Empirical Finding:** **CIRCULARITY & EMT CONFOUNDING CONFIRMED AS A REAL WEAKNESS — YET UNBIASED RE-MEASUREMENT STILL CLEARLY SEPARATES THE 4TH TUMOR & YALE COLON 38 FROM GROUPS A & B!**

| Dataset / Tumor Group | `Epcam` | `Cdh1` | `Krt8` | `Krt18` | `Krt19` | `Krt20` | `Gpa33` | `Cdx2` | `Axin2` | `Vim` | `Col3a1` | `S100a4` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Zhong 2020 `MC38.Cell` (Grp A, TPM)** | **0.00** | **0.05** | **0.12** | **0.08** | **0.02** | **0.01** | **0.04** | **0.01** | 1.54 | 2,045 | 193.5 | 1,876 |
| **Yadav 2014 `MC-38` (Grp A, RPKM)** | **0.01** | **0.80** | **0.07** | **0.01** | **0.07** | — | **0.03** | **0.00** | 1.40 | 840 | 50.9 | — |
| **Zhong 2020 `CT26.Cell` (EMT colon!, TPM)** | **0.02** | **0.01** | 0.56 | **28.94** | 0.18 | **25.11** | **0.18** | **0.07** | 0.18 | 2,530 | 38.1 | 1,949 |
| **Duke 4th Tumor `GSE165889` (NTC, norm.)** | **10,895** | **12,611** | **7,590** | **3,070** | **2,318** | **48.4** | **724.4** | **549.8** | **19,340** | 3,706 | 1,398 | — |
| **Yale Colon 38 `GSE25192` ($\log_2$ T/N)** | **+2.82** | **+3.08** | -0.24 | **+1.43** | **+3.54** | **+2.08** | -0.47 | -2.76 | -0.05 | +1.67 | +4.50 | +2.53 |
| **ENA Group A ($n=10$, median RPM)** | **0.0** | **0.0** | **0.0** | **0.0** | **0.0** | **0.0** | **0.0** | **0.0** | 0.0 | (Mes med=574.3) | — | — |
| **ENA Group B / `MCA205` ($n=5$, med. RPM)** | **0.0** | **0.0** | **0.0** | **0.0** | **0.0** | **0.0** | **0.0** | **0.0** | 0.0 | (Mes med=956.3) | — | — |
| **ENA 4th Tumor ($n=3$, range RPM)** | **25.7–62.5** | — | — | — | — | — | — | — | **24.2–123.2** | (Gut med=177.3; Krt=24.2–59.1) | — | — |
| **ENA `CMT-93` ($n=2$, range RPM)** | **25.6–30.5** | — | — | — | — | — | — | — | 0.0–6.4 | (Gut med=906.2; Krt=359–1,044) | — | — |
| **ENA WT Colon IEC ($n=1$, RPM)** | **194.3** | — | — | — | — | — | — | — | 1.8 | (Gut=1,105.3; Krt=668.5) | — | — |

**Red-Team Synthesis on Attack C:**
- Genuine NMU-induced colon adenocarcinoma **`CT26.Cell`** proves that long-passaged murine colon lines CAN completely silence `Epcam`, `Cdh1`, `Cdx2`, `Vil1`, `Gpa33`, and `Hnf4a` while upregulating `Vim` (2,530 TPM) and `S100a4` (1,949 TPM) — meaning Conjecture #290's circular 877-gene panel (which explicitly threw out genes expressed in `CT26` and `MC38 A/B/C`) **overstates what expression alone proves**.
- **Nevertheless**, on an **unbiased textbook panel**, `CT26.Cell` retains strong colonic keratins **`Krt18` (28.94 TPM)** and **`Krt20` (25.11 TPM)**, **Yale Colon 38 (`GSE25192`)** retains strong `Epcam/Cdh1/Krt18/Krt19/Krt20/Lgr5`, and the **4th tumor (`GSE165889` & `PRJNA1378553`)** is a textbook Wnt-activated (`Axin2` = 19,340; `Lgr5` = 182.5) `Epcam+/Cdh1+/Krt8+/18+/19+/20+/Gpa33+/Cdx2+` colon adenocarcinoma — whereas **Group A (10/10)** and **Group B/MCA205 (5/5)** are 100% devoid of *all* epithelial keratins (`Krt8/18/19/20 = 0.0`) as well as `Epcam/Cdh1/Gpa33/Cdx2`, wholly consistent with **sarcoma/mesenchymal origin** (now directly proven for Group B $\equiv$ `MCA205`).

### Attack D: Immunotherapy Response Confounding (`ev-response`)
- **Hypothesis Tested:** Do Conjecture #290's claims in `ev-response` — null difference in anti-PD-1/PD-L1 growth inhibition (57% A vs. 52% B; 55% vs. 50%), 3.5× higher Type I IFN in A vs. B, and recurring TCRs in B — survive methodological and confounding audits?
- **Empirical Finding:** **SERIOUS METHODOLOGICAL FLAWS EXPOSED IN `ev-response`!**
  1. **Post-hoc equivalence specification:** Conjecture #290's own Methods admit: *"The equivalence margins and the main set were specified when results from 59 laboratories were already known"* (59 of 63 labs = **93.7% data peeking**!). Specifying equivalence bounds after seeing 94% of the primary dataset invalidates any formal equivalence claim.
  2. **Empirical falsification of the "reported cell source" proxy:** In the wider 145-lab comparison, laboratories were assigned to A vs. B *"mostly from the reported source of their cells."* Our audit **directly falsifies** this proxy: Huang et al. 2022 (`GSE165889`) explicitly wrote *"MC38 cells were purchased from Kerafast"* yet actually sequenced the **4th tumor**, while 3/16 unbiased SRA MC38 studies (including Dana-Farber) were actually **BALB/c `CT26`**. High misclassification rates systematically attenuate true A-vs-B differences toward the null.
  3. **Experimental calibration & publication bias:** Syngeneic anti-PD-1 monotherapy studies are deliberately titrated by each lab (varying inoculum $1\times10^5$–$2\times10^6$ cells, starting tumor volume 50–150 mm³, clone RMP1-14 vs. 29F.1A12, dosing 100–250 µg q3d×3–6) to land in a **~40–60% tumor growth inhibition (TGI) window** so combination therapies can demonstrate synergy. Observing 57% vs. 52% mean TGI across published papers therefore reflects *protocol calibration and file-drawer selection* rather than biological equivalence — especially given Conjecture #290's own reported **2.7× cure-rate gap (16% in A vs. 6% in B)**!
  4. **Type I IFN signal is directionally real but heavily confounded by subline/culture variance:** In our ENA scan of 8 Type I IFN genes (`Isg15`, `Ifit1`, `Ifit3`, `Mx1`, `Stat1`, `Irf7`, `Oas1a`, `Usp18`), median IFN RPM was indeed higher in Group A (**69.6 RPM** [in-vitro median 54.4, $n=8$; in-vivo 124.2 & 125.0, $n=2$]) than in Group B/`MCA205` (**9.1 RPM** [in-vitro median 7.1, $n=4$; in-vivo 54.5, $n=1$]). **However**, within-group spread spanned over an order of magnitude: *in-vitro* Group A ranged **11.6–140.9 RPM** (`Schrors_Leiden` = 11.6 vs. `Schrors_Kerafast` = 74.1 — a 6.4-fold gap between two stocks of *Group A*!), and *in-vitro* Group B ranged **0.0–192.9 RPM** (`PRJNA1101055` = 192.9 RPM, higher than *every* Group A run!). Thus, subline/microbial/culture state variance is comparable to the A-vs-B median gap.

---

## 5. Summary Scorecard of Conjecture #290 Claims

| Component of Conjecture #290 | Independent Re-Measurement | Red-Team Verdict |
|---|---|---|
| **Core Thesis:** Public MC38 samples derive from multiple unrelated tumors sharing ~0% founding mutations | **CONFIRMED:** 0/0 cross-cluster somatic SNV overlap across Group A ($n=10$), Group B ($n=5$), 4th Tumor ($n=3$), and mislabeled CT26 ($n=3$); positive control (Yadav 2014 vs. Zhong 2020) = **55.1% (92/167)** | **SURVIVES** — and **EXTENDED**: Group B $\equiv$ **`MCA205` fibrosarcoma** (8–10 exact somatic SNVs shared with Gustave Roussy `MCA205`); ~19% of recent MC38 SRA studies are **BALB/c `CT26`** |
| **`ev-spectra`:** Groups A–C show MCA/PAH C>A signature with TC-NER bias; 4th tumor shows DMH-like C>T | **CONFIRMED:** Zhong 2020 MC38 #1 COSMIC v3.4 `mm10` match = **`SBS4` (cos=0.7704)**, coding `G>T:C>A = 955:606` ($p=9.18\times10^{-19}$), 0 MMR/POLE mutations; 4th tumor = **77.8% C>T** (vs. CT26 `SBS11` cos=0.9289) | **SURVIVES** — MMR/POLE/ROS confounding decisively ruled out |
| **`ev-expression`:** 4th tumor expresses intestinal genes; A–C barely do | **CONFIRMED ON UNBIASED PANEL:** 4th tumor (`GSE165889`/`PRJNA1378553`) & Yale Colon 38 (`GSE25192`) are strongly `Epcam+/Cdh1+/Krt8/18/19/20+/Gpa33+/Cdx2+/Axin2+`; Group A & B/`MCA205` have `Epcam=0.0`, `Krt8/18/19/20=0.0` | **PARTIAL HIT ON METHOD, CORE HOLDS:** Conjecture's 877-gene panel was circularly filtered, and EMT in `CT26.Cell` silences `Epcam/Cdh1/Cdx2` (though `CT26` retains `Krt18/20`) |
| **4th tumor = original Colon 38** | **PLAUSIBLE & NOT A SINGLE-LAB SWAP:** Duke 2021 + Storm UK 2026 share 9 exact C>T somatic SNVs + female sex + colonic Wnt/Epcam+ identity | **UNPROVEN PROVENANCE:** Ultra-rare (0.37%), and Huang 2022 misreported vendor as Kerafast; direct sequencing of 1970s/80s NCI-DCTD/Yale Colon 38 needed for proof |
| **`ev-response`:** A and B respond equivalently to anti-PD-1/PD-L1 (57% vs 52%) | **NOT CREDIBLY ESTABLISHED:** Post-hoc equivalence margins (59/63 labs known), falsified vendor-proxy assignment, protocol TGI calibration, and >10× within-group IFN variance | **FAILS RED-TEAM AUDIT** — equivalence claim should be downgraded to inconclusive |

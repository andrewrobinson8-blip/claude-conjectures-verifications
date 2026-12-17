# Auditor Report — Claude Conjecture #290

**Target:** Conjecture #290 (Version 2, released `2026-12-17T16:21:55Z`): *"Public samples of the mouse cancer line MC38 may derive from at least four unrelated tumors"*  
**Source files audited:** [`conjecture_290.md`](../conjecture_290.md), [`conjecture_290.json`](../conjecture_290.json), and all 5 SVG figures downloaded from `https://conjectures.claude.com/data/` into [`scratch/c290_svgs/`](../scratch/c290_svgs/).  
**Role:** Auditor (rigorous verification of SVG geometry, statistics/arithmetic, all 15 literature references, all dataset accessions, and internal consistency/disclosure).

---

## Executive Verdict & Audit Scorecard

Conjecture #290 presents a clean, arithmetically consistent quantitative narrative whose SVG bar lengths match its prose numbers to within `<0.02` units, whose 15 numbered references are all **real, accurately titled, accurately DOI-linked papers** (zero fabricated citations), and whose explicitly listed NCBI/GEO/SRA/Cellosaurus accessions are all **real and accurately described** at the metadata level.

However, rigorous auditing uncovered **several substantial methodological, attribution, technical, and disclosure issues** that weaken reproducibility and overstate or obscure key nuances:

| Audit Domain | Verdict | Key Findings |
|---|---|---|
| **SVG Figures (5 SVGs)** | **Numerically accurate; design/disclosure flaws** | Every bar matches prose values (`<0.02` px-scaled error). However: (1) symbol switch for Fourth Tumor (**yellow pentagon** in Fig. 1a vs **orange star** in Figs. 2–4, while pentagon is repurposed in Fig. 2b); (2) zero error bars, CIs, p-values, or equivalence margins in Fig. 5; (3) `107`/`38` labs, `3,073`/`113` mutations, and `n = 6 runs` appear only in SVGs, never in prose; (4) `n_A`/`n_B` missing for the 63-lab main set; (5) Fig. 3b combines RNA-seq (`57%`) and WES (`69%`) into a single "range" bar for CT26; (6) Fig. 3a pools purportedly unrelated Tumors A, B, and C into one bar. |
| **Literature Citations (15 + uncited)** | **15/15 real; 1 uncited/unverified claim + 3 nuances** | All 15 numbered references verified via Crossref/PubMed/PMC full text. **Gaps:** (1) Uncited **IDEXX BioAnalytics** claim ("found that three MC38 cell banks held genetically distinct cell lines") has no citation and could not be verified in indexed literature or `idexxbioanalytics.com`; (2) **Ref [2] (Zhong 2020)** Table S1 yields **67.65%** (all 3,193 SNPs) or **68.46%** (2,530 coding SNPs) C>T in CT26, slightly below the stated `69%`; (3) **Ref [10] (Iorgulescu 2023)** sequenced `CT2A-luc`/`GL261-luc2` and explicitly filtered against 3 C57BL/6 tail normals—the "diluted by germline variants" explanation is Conjecture #290's own unverified attribution; (4) **Ref [3] (Schrörs 2023)** merely fit COSMIC signature AC4 (benzo[a]pyrene) via YAPSA rather than proposing PAH exposure. |
| **Dataset Accessions & References** | **All 10 accessions real; 1 genome/annotation mismatch + 2 omitted-result inputs** | All listed NCBI/GEO/SRA/Cellosaurus IDs verified. **Major issues:** (1) **Assembly-annotation mismatch**: `ev-typing` Inputs specifies `GRCm39` (`GCF_000001635.27`) paired with `GENCODE M23 transcripts`, but **GENCODE M23 is annotated on GRCm38.p6 (mm10)**—GRCm39 support began in **GENCODE M26**; (2) **`GSE25192`** (Yale 2010 Colon 38 arrays) is listed in `ev-expression` Inputs with **zero reported result** anywhere in text or figures; (3) **`GSE203597`** is claimed "matched on expression arrays alone" with zero supporting evidence; (4) `PRJNA1378553`/`SRP653953` has **35 tumor runs** (5 vehicle + 30 STC-15-treated) and 34 blood runs (plus GEO `GSE312944`/`GSE313112`), yet Fig. 4 calls it *"the newer study's two runs"* without explaining which 2 of 35 tumor runs were chosen; (5) Severe accession opacity across the other 732 census studies, 124 genotyped studies, controls, and sarcoma lines. |
| **Statistics, Bias & Disclosures** | **Arithmetic exact; major bias & disclosure gaps** | All sums and percentages check out (`54+46+4+2+20=126`, `100/7,442=1.3437%`, `1+80+71=152`, `107+38=145`, Fisher's exact $p=3.33\times10^{-16}$ for germline and $p=1.19\times10^{-12}$ for TCR recurrence). **Major issues:** (1) **Cohort selection bias**: `PRJNA698537` (2021) was added into a 2024–2026 cohort ("all but one released in 2024–2026"), doubling the fourth tumor's count in Fig. 2a from `1/125` (0.80%) to `2/126` (1.59%); (2) **Zero holdout validation** for the fourth tumor (and only 1 holdout study for tumor C); (3) **Post-hoc equivalence design** (`ev-response`): equivalence margins and the 63-lab main set were defined *after 59 of 63 labs (93.7%) were already known*—buried in Method bullets and absent from prose/Limitations; (4) Unexplained failed pre-specified threshold (`36% versus 50%`) in `ev-expression` Limitations and 16 dropped census markers after an unspecified control failed; (5) Key driver mutations (*Kras*/*Trp53* variants for A, B, C, Fourth) and cell bank identities are largely withheld. |

---

## 1. SVG Figure Audit (Geometry, Labels & Prose Cross-Check)

All 5 SVGs listed in `conjecture_290.json` were downloaded from `https://conjectures.claude.com/data/<path>`, parsed at the XML coordinate level, and visually rendered via `qlmanage` for inspection.

### 1.1 Pixel-Level Bar Verification Table

| Figure & Panel | Plotted Item | SVG Bar Geometry (px) | Axis Scale (px/unit) | Computed SVG Value | Prose / Caption Value | Match? |
|---|---|---|---:|---:|---|---|
| `figure.svg` (1b) | Unique markers | `x=202, w=165.3` | `0.24857` | `665.01` | `665` of `666` | Exact |
| `figure.svg` (1b) | Shared markers | stroke at `x=202.12, sw=1.5` | `0.24857` | labeled `1 of 666` | `1` of `666` | Exact |
| `figure.svg` (1c) | A vs. B (`n=7,442`) | `x=630, w=126.31` | `94.0 / %` | `1.3437%` | `100 of 7,442 (1.3%)` | Exact (`100/7442 = 1.3437%`) |
| `figure.svg` (1c) | Two A stocks (`n=12,221`) | labeled `0` | `94.0 / %` | `0%` | `0 of 12,221` | Exact |
| `ev-typing-chart.svg` (2a) | Tumor A | `x=173, w=140.4` | `2.6 / study` | `54.00` | `54` | Exact |
| `ev-typing-chart.svg` (2a) | Tumor B | `x=173, w=119.6` | `2.6 / study` | `46.00` | `46` | Exact |
| `ev-typing-chart.svg` (2a) | Tumor C | `x=173, w=10.4` | `2.6 / study` | `4.00` | `4` | Exact |
| `ev-typing-chart.svg` (2a) | Fourth tumor | `x=173, w=5.2` | `2.6 / study` | `2.00` | `2` | Exact |
| `ev-typing-chart.svg` (2a) | No group | `x=173, w=52.0` | `2.6 / study` | `20.00` | `20` | Exact |
| `ev-typing-chart.svg` (2b) | Unshared markers | `x=582, w=191.9` | `0.28857` | `665.01` | `665` of `666` | Exact |
| `ev-typing-chart.svg` (2b) | Shared markers | stroke at `x=582.75, sw=1.5` | `0.28857` | `~1` (`Seen: almost none`) | `1` of `666` | Exact |
| `ev-spectra-chart.svg` (3a) | Tumors A, B, C (`11 studies`) | `w=102.12 + 24.42` | `2.22 / %` | `46.00%–57.00%` | `46–57%` | Exact |
| `ev-spectra-chart.svg` (3a) | CT-2A glioma (`3,625 mutations`) | `w=126.54` | `2.22 / %` | `57.00%` | `57%` (`3,625 used`) | Exact |
| `ev-spectra-chart.svg` (3a) | GL261 glioma (`8,425 mutations`) | `w=57.72` | `2.22 / %` | `26.00%` | `26%` (`8,425 used`) | Exact |
| `ev-spectra-chart.svg` (3a) | Azoxymethane (`2 control cancers`) | `w=2.22` | `2.22 / %` | `1.00%` | `1%` | Exact |
| `ev-spectra-chart.svg` (3b) | Fourth tumor (`3,073 mutations`) | `w=202.02` | `2.22 / %` | `91.00%` | `91%` (`3,073` SVG-only) | Exact |
| `ev-spectra-chart.svg` (3b) | CC531 control (`343 mutations`) | `w=193.14` | `2.22 / %` | `87.00%` | `87%` (`343` in Method) | Exact |
| `ev-spectra-chart.svg` (3b) | CMT-93 control (`113 mutations`) | `w=193.14` | `2.22 / %` | `87.00%` | `87%` (`113` SVG-only) | Exact |
| `ev-spectra-chart.svg` (3b) | CT26 control | `w=126.54 + 26.64` | `2.22 / %` | `57.00%–69.00%` | `57%` (RNA) / `69%` (WES) | Exact |
| `ev-expression-chart.svg` (4) | Normal colon (`n = 6 runs`) | `w=369.0 + 39.4` | `4.92 / %` | `75.00%–83.01%` | `75–83%` (`n=6` SVG-only) | Exact |
| `ev-expression-chart.svg` (4) | Fourth tumor — newer study | `w=226.3 + 44.3` | `4.92 / %` | `46.00%–55.00%` | `46% and 55%` (2 runs) | Exact |
| `ev-expression-chart.svg` (4) | Fourth tumor — first study | `w=152.5 + 64.0` | `4.92 / %` | `31.00%–44.00%` | `31–44%` | Exact |
| `ev-expression-chart.svg` (4) | MC38 tumors A, B, C | `w=64.0` | `4.92 / %` | `0.00%–13.01%` | `0–13%` (`at most 13%`) | Exact |
| `ev-expression-chart.svg` (4) | Normal liver | `w=98.4 + 9.8` | `4.92 / %` | `20.00%–21.99%` | `20–22%` | Exact |
| `ev-response-chart.svg` (5) | Main set (63 labs) — Likely A | `x=180, w=451.4` | `7.92 / %` | `56.99%` | `57%` | Exact |
| `ev-response-chart.svg` (5) | Main set (63 labs) — Likely B | `x=180, w=411.8` | `7.92 / %` | `51.99%` | `52%` | Exact |
| `ev-response-chart.svg` (5) | Wider set (145 labs) — Likely A (`107`) | `x=180, w=435.6` | `7.92 / %` | `55.00%` | `55%` (`107` SVG-only) | Exact |
| `ev-response-chart.svg` (5) | Wider set (145 labs) — Likely B (`38`) | `x=180, w=396.0` | `7.92 / %` | `50.00%` | `50%` (`38` SVG-only) | Exact |

### 1.2 Figure-vs-Prose & Visual Audit Issues

1. **Cross-figure symbol contradiction (Minor/Visual):** In `figure.svg` (Fig. 1a), the fourth group ("Candidate original") is encoded as a **yellow pentagon**, while a **star** denotes *"new, private mutation"*. In `ev-typing-chart.svg` (Fig. 2a–b), `ev-spectra-chart.svg` (Fig. 3b), and `ev-expression-chart.svg` (Fig. 4), the fourth tumor switches to an **orange star**, while the **pentagon** is reassigned in Fig. 2b to denote *"Founding mutations"* under the single-origin null hypothesis.
2. **Figures contain critical counts omitted from prose (Moderate):**
   - `ev-spectra-chart.svg`: `3,073 mutations` (Fourth tumor) and `113 mutations` (CMT-93) appear only in the SVG.
   - `ev-expression-chart.svg`: `n = 6 runs` (Normal colon) appears only in the SVG; sample counts for Normal liver, First study, and Tumors A/B/C are absent from both SVG and prose.
   - `ev-response-chart.svg`: `107 laboratories` (Likely tumor A) and `38 laboratories` (Likely tumor B) in the exploratory set appear only in the SVG, while the A vs. B split of the **Main set (`63 laboratories`)** is omitted from **both** prose and SVG.
3. **Zero uncertainty quantification in Fig. 5 (`ev-response-chart.svg`) (Major):** None of the four mean growth-reduction bars (`57% vs 52%`, `55% vs 50%`) show error bars, confidence intervals, SD/SEM, p-values, or the pre-specified/post-hoc equivalence margins, making it impossible to evaluate whether the 5-percentage-point difference (`57%` vs `52%`) is statistically equivalent or merely underpowered.
4. **Incompatible range bar in Fig. 3b (`ev-spectra-chart.svg`) (Moderate):** The `CT26 control` bar depicts `57–69%` as a shaded `range` segment identical in visual grammar to multi-sample ranges (such as `Tumors A, B, C` across 11 studies or `Normal colon` across 6 runs). In reality, `57%` comes from Conjecture #290's custom RNA-seq pipeline whereas `69%` comes from Zhong et al.'s published WES [2]—mixing assay technologies and variant-calling pipelines into a single "range."
5. **Pooling of supposedly unrelated tumors in Fig. 3a (`ev-spectra-chart.svg`) (Moderate):** Tumors A, B, and C are argued to be three independent tumors, yet Fig. 3a collapses all three into a single `Tumors A, B, C (11 studies)` bar (`46–57%`). Moreover, the prose reveals that when analyzed with the CC531 pipeline, A and B yielded `41–42%` C-to-A (not `46–57%`), and omits Tumor C from that sensitivity check altogether.
6. **Circularity in Fig. 4 (`ev-expression-chart.svg`) (Moderate):** The 877-sequence panel was constructed by requiring sequences to be **absent from 25 runs of A, B, C** (plus skin, CT26, and other lines). Plotting A, B, and C (`0–13%`) below Normal liver (`20–22%`, which was *not* negatively filtered) visually exaggerates the contrast, even though the Limitations bullet candidly notes *"Low expression in A, B, and C says little about origin because the panel used sequences they lack."*

---

## 2. Literature Citation Audit (All 15 References + Uncited Claims)

Every numbered reference was checked against Crossref, PubMed, and (where open-access) full-text JATS XML on NCBI PMC, plus raw supplementary data tables for Ref [2].

### 2.1 Reference-by-Reference Verification Table

| Ref | Cited Metadata in Conjecture #290 | Verified Bibliographic Record | Claim Accuracy & Audit Notes |
|---|---|---|---|
| **[1]** | Corbett et al. 1975, *Cancer Research*. PMID `1149045` | Corbett TH, Griswold DP, Roberts BJ, Peckham JC, Schabel FM. *Cancer Res.* 1975 Sep; 35(9):2434–2439. PMID `1149045`. | **VERIFIED.** Title, journal, year, and abstract summary (82 colon tumors in 4 inbred strains, 4 serially transplantable lines, 2 highly metastatic, Colon 38 from DMH in C57BL/6) match verbatim. |
| **[2]** | Zhong et al. 2020, *BMC Genomics*. DOI `10.1186/s12864-019-6344-3` | Zhong W et al. *BMC Genomics.* 2020 Jan 2; 21(1):2. PMID `31898484` / `PMC6941261`. | **VERIFIED WITH MINOR NUMERICAL CAVEAT.** Title, DOI, year, and text summary verified verbatim (MC38 enriched for C>A;G>T; CT26 mostly C>T;G>A). **However**, checking Zhong's `Additional file 1: Table S1` (`WES.variantcall`) directly yields **67.65%** C>T in CT26 across all 3,193 SNPs (`2,160/3,193`) and **68.46%** across 2,530 coding (`HIGH`/`MODERATE`/`LOW`) SNPs (`1,732/2,530`), whereas `HIGH`+`MODERATE` gives `63.52%` and `FREQ>=0.5` gives `88.28%`. Figure S2B also shows ~68%. Thus `69%` is ~0.5–1.3 percentage points above Table S1 (likely an undisclosed filter or visual estimate). Also verified: Zhong's MC38 carries `Trp53` G242V & S258I and `Ptpn11` G507V (canonical G503V; Tumor A), and is E-cadherin-negative / Vimentin-positive (Fig. S3). |
| **[3]** | Schrörs et al. 2023, *Frontiers in Immunology*. DOI `10.3389/fimmu.2023.1102282` | Schrörs B et al. *Front Immunol.* 2023 Mar 8; 14:1102282. PMID `36969213` / `PMC10030996`. | **VERIFIED WITH INTERPRETIVE CAVEAT (LINE 42).** Title, DOI, year, and Ref summary (`35.3%` shared nonsynonymous variants between Kerafast MC38-K and Leiden MC38-L, differing ploidy, MC38-K lacking *Adpgk* and *Rpl18* neoantigens) match verbatim. **Caveat:** Line 42 cites `[3]` for *"a hydrocarbon [3] other than methylcholanthrene"*. In `PMC10030996`, Schrörs et al. only observed a statistically higher YAPSA/COSMIC relative exposure of signature `AC4 (tobacco mutagens, benzoapyrene)` in MC38-L vs MC38-K; they did not propose benzo[a]pyrene or another hydrocarbon as MC38's inducing carcinogen (they still state MC38 was induced by DMH). |
| **[4]** | Qian et al. 2023, *Molecular Cancer Therapeutics* 22(12 Suppl). DOI `10.1158/1535-7163.targ-23-a009` | Qian W, Chen X, Sheng Y, Guo S (Crown Bioscience). *Mol Cancer Ther.* 2023 Dec 1; 22(12_Supplement):A009. | **VERIFIED.** Exact title, DOI, journal/volume, >2,000 primer pairs, 92 mouse models, and distinguishing MC38 from 5 origins verified. Note: conference abstract, not peer-reviewed full manuscript. |
| **[5]** | Wang et al. 2021, *Scientific Reports*. DOI `10.1038/s41598-021-80999-x` | Wang Y et al. *Sci Rep.* 2021 Jan 14; 11(1):1399. PMID `33446805` / `PMC7809281`. | **VERIFIED.** Full text `PMC7809281` verbatim: *"MC38 tumor cells are insensitive to direct inhibition of SHP2 as they carry the G503V mutation of Ptpn11 gene."* |
| **[6]** | Agalioti et al. 2017, *Nature Communications*. DOI `10.1038/ncomms15205` | Agalioti T et al. *Nat Commun.* 2017 May 16; 8(1):15205. PMID `28508873` / `PMC5440809`. | **VERIFIED.** Full text `PMC5440809` confirms heterozygous *Kras* G13R in MC38 colon adenocarcinoma driving MPE via CCL2. |
| **[7]** | Ben-David et al. 2018, *Nature*. DOI `10.1038/s41586-018-0409-3` | Ben-David U et al. *Nature.* 2018 Aug; 560(7718):325–330. PMID `30089904` / `PMC6522222`. | **VERIFIED.** Title, DOI, 27 MCF7 strains, 13 additional lines verified. Full text `PMC6522222`: *"Only 35% of 95 non-synonymous single nucleotide variants (SNVs) and indels affecting coding sequence or splicing were shared by all strains."* Even after rapid divergence, 35% shared coding SNVs across 27 strains is ~230× higher than 1/666 (0.15%). |
| **[8]** | Brennick et al. 2021, *Journal of Clinical Investigation*. DOI `10.1172/JCI142823` | Brennick CA et al. *J Clin Invest.* 2021 Feb 1; 131(3):e142823. PMID `33320837` / `PMC7843235`. | **VERIFIED.** Full text `PMC7843235` confirms `MC38-FABF` (provided by Alan Frey, NYU) with 1,883 WES SNVs (Supplemental Data 1) and notably shows that standard MC38 lacked MC38-FABF's *Fam171b* mutation (Fig. 2E). Formatting note: Reference [8] omits a descriptive summary sentence. |
| **[9]** | Kucab et al. 2019, *Cell*. DOI `10.1016/j.cell.2019.03.001` | Kucab JE et al. *Cell.* 2019 May; 177(4):821–836.e16. PMID `30982602` / `PMC6506336`. | **VERIFIED.** Although the abstract lists *agent* counts (41, 6, and 8 of 79 agents), the main text of `PMC6506336` explicitly confirms the exact *signature* counts cited by Conjecture #290: *"53 putative single-base substitution mutational signatures were observed from 41 agents (Figure 3B), along with 8 double-substitution (Figure 4) and 10 indel signatures (Figure 5)."* |
| **[10]** | Iorgulescu et al. 2023, *Frontiers in Immunology*. DOI `10.3389/fimmu.2023.1297932` | Iorgulescu JB et al. *Front Immunol.* 2023 Dec 28; 14:1297932. PMID `38213329` / `PMC10782385`. | **VERIFIED WITH ATTRIBUTION CAVEATS.** Title, DOI, and methylcholanthrene etiology + C>A/G>T signature of CT2A and GL261 verified. **Three caveats:** (a) Iorgulescu et al. sequenced luciferase-modified lines (`CT2A-luc` and `GL261-luc2`), not unmodified `CT-2A`/`GL261`; (b) the numbers `3,625`, `8,425`, `57%`, and `26%` do not appear in the paper text (computed by the Conjecture authors from Supplementary Table 5; totals are consistent with Iorgulescu's reported TMBs of ~79 and ~176 mut/Mb over 49.6 Mb capture = ~3,918 and ~8,730 mutations); (c) **Attribution caveat**: Conjecture #290 asserts *"The share was only 26% in a second such glioma, where germline variants diluted it"*, whereas Iorgulescu et al. explicitly filtered all variant calls against a **panel of normals (3 C57BL/6 tail samples)** and never attributed GL261-luc2's elevated C>T and A>G variants to germline dilution (even if substrain mismatch with 3 modern C57BL/6 tails is a plausible hypothesis, attributing this without caveat or supporting evidence blurs author inference with cited fact). Formatting note: Reference [10] also omits a descriptive summary sentence. |
| **[11]** | Yadav et al. 2014, *Nature* 515:572–6. DOI `10.1038/nature14001` | Yadav M et al. *Nature.* 2014 Nov 27; 515(7528):572–576. PMID `25428506`. | **VERIFIED.** Exact volume/pages (`515:572–6`), >1,300 amino acid changes in two murine models (MC-38 and TRAMP-C1), MHCI neoepitopes, and therapeutic T-cell vaccination responses verified. |
| **[12]** | Lee et al. 2019, *JCI Insight*. DOI `10.1172/jci.insight.128698` | Lee CL et al. *JCI Insight.* 2019 Jul 11; 4(13):e128698. PMID `31112524` / `PMC6629293`. | **VERIFIED.** Abstract confirms MCA-induced mouse soft tissue sarcomas carry high mutational burden predominantly G-to-T transversions (= C-to-A on the opposite strand). |
| **[13]** | Polak et al. 2015, *Nature*. DOI `10.1038/nature14221` | Polak P et al. *Nature.* 2015 Feb 19; 518(7539):360–364. PMID `25693567` / `PMC4405175`. | **VERIFIED.** Full text confirms cell-of-origin chromatin/epigenomic features explain up to 86% of variance in local mutation density and identify cell type of origin. |
| **[14]** | Hos et al. 2019, *OncoImmunology*. DOI `10.1080/2162402x.2019.1673125` | Hos BJ et al. *OncoImmunology.* Epub 2019 Oct 13; Print Vol. 9(1):1673125 (2020). PMID `32923109` / `PMC7458608`. | **VERIFIED.** Title, DOI, and finding (*Rpl18* mutant peptide dominated endogenous CD8 T-cell response over *Adpgk* in Leiden MC-38) verified. Minor note: PubMed/online year is 2019; print volume 9(1) is 2020. |
| **[15]** | Laumont et al. 2018, *Science Translational Medicine*. DOI `10.1126/scitranslmed.aau5516` | Laumont CM et al. *Sci Transl Med.* 2018 Dec 5; 10(470):eaau5516. PMID `30518613`. | **VERIFIED.** Abstract confirms antitumor response after TSA vaccination in mice depends on TSA expression and preimmune frequency of responsive T cells. |

### 2.2 Uncited & Unverified Prior-Art Claim

- **IDEXX BioAnalytics (`ev-typing`, line 21):** *"The testing laboratory IDEXX BioAnalytics had already found that three MC38 cell banks held genetically distinct cell lines..."*
  - **Audit finding (Major):** This concrete empirical claim has **no reference** in the citation list. Exhaustive searches across EuropePMC full text, PubMed, Cellosaurus (`CVCL_B288`), and `idexxbioanalytics.com` found **zero publicly indexed papers, posters, whitepapers, or database notes** reporting that IDEXX BioAnalytics found three MC38 cell banks holding genetically distinct cell lines. While IDEXX BioAnalytics provides murine STR testing (`CellCheck Mouse`) and Cellosaurus `CVCL_B288` shows STR allele conflicts between two providers (Millipore `SCC172` and Ubigene `YC-A002`), the specific "three MC38 cell banks" IDEXX claim is unverified and unreferenced.

---

## 3. Dataset Accession & Reference Version Audit

### 3.1 Accession-by-Accession Verification Table

| Accession(s) | Location in Conjecture | Verified Database Metadata | Audit Status & Caveats |
|---|---|---|---|
| `PRJNA698537` / `SRP304099` / `GSE165889` | `dat2`, `ev-typing`, `ev-expression` | *Mus musculus* bulk RNA-seq; 9 subcutaneous MC38 tumor runs (`SRR13594944`–`SRR13594952`, GAD1 shRNA vs NTC); Duke Univ. (De Huang / Xiao-Fan Wang); registered `2021-02-01`, public `2021-02-02`. | **VERIFIED.** Matches *"released 2021"* and *"in vivo study"*. |
| `PRJNA1378553` / `SRP653953` | `dat3`, `ev-typing`, `ev-expression` | *Mus musculus* bulk RNA-seq; **69 runs** (**35 subcutaneous MC38 tumour** [5 Vehicle 120h + 30 STC-15-treated] + **34 whole blood**); Storm Therapeutics (Harry Fischl, UK); BioProject registered `2025-12-10`, SRA/GEO public `2026-05-03`/`04`. Linked GEO Series: `GSE312944` / `GSE313112`. | **VERIFIED WITH CAVEATS.** Release year `2026` matches SRA/GEO public date (`2026-05-04`). **Caveats:** (1) `dat3` omits the GEO Series IDs (`GSE312944`/`GSE313112`), unlike `dat2`; (2) Fig. 4 caption calls it *"the newer study's two runs"*, even though the study has **35 tumor RNA-seq runs** (including 5 vehicle controls)—neither the 2 selected `SRR` IDs nor the selection rule is disclosed. |
| `GSE203597` | `ev-typing` Inputs only | Agilent expression microarray (`GPL21163`); 8 samples of subcutaneous MC38 tumors in WT vs *Ext1*-flox; S100a4-Cre mice; Gifu Univ., Japan; public `2022-06-13`; BioProject `PRJNA841566`. | **REAL DATASET; UNSUBSTANTIATED CLAIM.** Listed as *"a third [fourth-tumor study] matched on expression arrays alone (GSE203597)"*, yet **never mentioned** in prose, figures, or results—no matching metric, gene list, or score is reported. |
| `GSE25192` | `ev-expression` Inputs only | Expression microarray (`n = 111` samples); Colon 38 tumors in BDF-1 mice treated with PHY-906 / irinotecan; Yale School of Medicine (Yung-Chi Cheng; PMID `21569348`, *BMC Med Genomics* 2011); submitted `2010-11-08`, public `2011-10-22`. | **REAL DATASET; COMPLETELY OMITTED RESULT (MAJOR).** Listed in `ev-expression` Inputs as *"Expression arrays of a Colon 38 stock kept at Yale in 2010 (GSE25192)"*, yet **never mentioned once** in `ev-expression` prose, Fig. 4, or Limitations. Because a genuine Yale Colon 38 stock is directly relevant to identifying which MC38 group is the original Colon 38, omitting the outcome of this analysis is a major disclosure gap. |
| `SRR23694011`–`SRR23694013` | `ev-spectra` Inputs | `GSM7078681`–`GSM7078683` (Amsterdam UMC); *Rattus norvegicus* WAG/Rij colon carcinoma line **CC-531** cultured cells (passages p5, p8, p11), Illumina HiSeq 4000 RNA-seq; public `2023-03-03`/`04`. | **VERIFIED.** CC-531 is indeed a 1,2-dimethylhydrazine-induced rat colon carcinoma line. |
| `GCF_000001635.27` | `dat4`, `ev-typing` Inputs | NCBI RefSeq assembly **GRCm39** (*Mus musculus*), released `2020-07-21`. | **VERIFIED, BUT PAIRED WITH WRONG GENCODE VERSION (SEE §3.2).** |
| `CVCL_B288` | `dat5` | Cellosaurus `MC-38` (female C57BL/6 mouse colon adenocarcinoma, DMH-induced; STR profiles from Millipore `SCC172` and Ubigene `YC-A002` with allele conflicts at Mouse STR 12-1 and 15-3; cites Schrörs et al. 2023). | **VERIFIED.** |
| Logan index | `dat1`, `ev-typing` Method | Real planetary-scale SRA de Bruijn graph unitig/contig assembly & $k$-mer search index (Chikhi et al., Institut Pasteur / AWS Open Data). | **VERIFIED** as a real public resource, though no Logan release version, query $k$-mer list, or URL is provided in `dat1`. |

### 3.2 Critical Reference Version Mismatch: `GRCm39` + `GENCODE M23`

- **Location:** `ev-typing` Inputs (line 30): *"Reference genome GRCm39 and GENCODE M23 transcripts."*
- **Audit finding (Major):** **GENCODE Release M23** (May 2019) is annotated exclusively on **GRCm38.p6 (mm10)**, **not GRCm39 (mm39)**. GENCODE did not migrate mouse annotations to GRCm39 until **Release M26** (late 2020).
- **Impact:** If the pipeline mapped reads directly to GENCODE M23 transcript *FASTA* sequences (independent of genomic coordinates) and used GRCm39 separately for genomic filtering, sequence-based matching would still function; however, if GENCODE M23 GTF coordinates were combined with the GRCm39 reference genome, coordinate mismatches would invalidate variant calling. At minimum, reporting `GRCm39` alongside `GENCODE M23` without explanation is a clear genome-annotation version error or documentation error.

### 3.3 Severe Accession Opacity Across the Cohort

Outside the two fourth-tumor RNA-seq BioProjects (`PRJNA698537`, `PRJNA1378553`), two microarray GEOs (`GSE203597`, `GSE25192`), and three rat CC531 runs (`SRR23694011–013`), **zero public accessions are disclosed** for:
- The **124 other studies** in the 126-study genotyping cohort (54 Tumor A, 46 Tumor B, 4 Tumor C, 20 No group);
- The **13 marker-discovery studies** or **734 census studies** (547 assignable, 187 unassignable);
- The **two sarcoma lines** sharing 391 mutations with group C and **another line** carrying some of B's markers (`ev-typing` Limitations);
- The **two azoxymethane-induced control colon cancers**, **CMT-93 (two laboratories)**, **CT26 RNA-seq**, **normal mouse colon (`n = 6 runs`)**, and **normal mouse liver**;
- The **63 main / 145 exploratory immunotherapy laboratories**, **47 A / 30 B untreated RNA labs**, **27 B / 58 other TCR labs**, and the **3,700 MC38 papers**.

---

## 4. Arithmetic, Statistical Checks, Selection Bias & Disclosure Gaps

### 4.1 Exact Arithmetic & Implied Statistical Tests

All explicitly stated counts and ratios were independently verified:
- **Genotyping cohort:** $54 + 46 + 4 + 2 = 106$ assigned studies (`84.1%`); $106 + 20 = 126$ total studies; unassigned = $20/126 = 15.9\%$.
- **Census cohort:** $547/734 = 74.5\%$ assignable; $187/734 = 25.5\%$ unassignable; fourth tumor = $2/547 = 0.37\%$.
- **Marker sharing:** $665 + 1 = 666$ markers outside *Kras* and *Trp53*; $1/666 = 0.15\%$.
- **Germline divergence (`ev-typing`, Fig. 1c):**
  - A vs. B: $100 / 7{,}442 = 1.3437\%$ (prose rounds to `1.3%`; SVG bar is plotted at exact `1.3437%`).
  - Two A stocks (control): $0 / 12{,}221 = 0.0000\%$.
  - Two-sided Fisher's exact test: $p = 3.33 \times 10^{-16}$.
- **Expression 60-sequence screen:** $1\text{ (PRJNA698537)} + 80\text{ (cultured)} + 71\text{ (tumors)} = 152$ studies (exact match).
- **Wider immunotherapy set (Fig. 5):** $107\text{ (A)} + 38\text{ (B)} = 145$ laboratories (exact match, though `107`/`38` appear only in the SVG).
- **TCR recurrence (`ev-response`):** Tumor B = $20/27$ (`74.1%`) vs. other tumors = $1/58$ (`1.7%`); two-sided Fisher's exact test: $p = 1.19 \times 10^{-12}$, $\text{OR} = 162.9$.
- **Untreated interferon RNA comparison:** $47$ labs (A) vs. $30$ labs (B) = $77$ labs; fold-change `~3.5x` (range `2x–6x` by subline of A), no p-value or gene list reported.

### 4.2 Major Selection Bias, Statistical, & Internal Consistency Issues

1. **Cohort selection bias inflating fourth-tumor prevalence in the 126-study genotyping cohort (Major):**
   - `ev-typing` states: *"One sequencing run from each of 126 public MC38 studies, **all but one released in 2024–2026**, was genotyped..."*
   - The single pre-2024 study included in this 2024–2026 cohort is **`PRJNA698537` (released Feb 2021)**—one of only two fourth-tumor studies (`PRJNA1378553` was released May 2026).
   - Pulling a known 2021 fourth-tumor study into an otherwise 2024–2026 cohort **doubles** the fourth-tumor count in Fig. 1a and Fig. 2a from `1/125` (`0.80%`) to `2/126` (`1.59%`) without disclosing in the prose or figure caption *which* study broke the 2024–2026 inclusion window or *why*.
2. **Zero holdout validation for the fourth tumor (and $n=1$ holdout for Tumor C) (Major):**
   - `ev-typing` Inputs/Method states: `13` discovery studies, `11` of which are inside the `126` genotyping studies; sharing was reassessed in non-discovery ("holdout") studies: **`51 of A, 43 of B, and one of C`**.
   - Subtracting from the total assigned in the 126-study cohort (`54 A, 46 B, 4 C, 2 Fourth`): exactly `3 A + 3 B + 3 C = 9` discovery studies were in A/B/C, leaving `11 - 9 = 2` discovery studies in the 126-study set—precisely the **2 fourth-tumor studies** (leaving **0 holdout studies** for the fourth tumor and **only 1 holdout study** for Tumor C!). The prose (*"sharing remained rare in studies not used to define the markers"*) obscures that neither the fourth tumor (`0` holdout) nor Tumor C (`1` holdout) had meaningful out-of-sample replication of low marker sharing.
3. **Post-hoc / data-peeking equivalence design in `ev-response` (Major):**
   - Buried in `ev-response` Method (line 76): *"The equivalence margins and the main set were specified **when results from 59 laboratories were already known**, and further papers and assignments were exploratory."*
   - Setting equivalence margins and defining the 63-lab "main set" after already observing **59 of 63 laboratories (93.7%)** invalidates any confirmatory equivalence claim. This critical caveat is **absent from both the prose and the Limitations bullet**, and neither the equivalence margins nor the confidence intervals around the `57% vs 52%` (`+5%`) difference are disclosed.
   - Similarly, conflicting immune results (`28%` vs `24%` of pairs) and cure rates (`16%` vs `6%`) omit sample sizes ($N$ pairs / $N$ papers), confidence intervals, and p-values; and results were extracted by *"AI models blind to tumor identity"* with no reported inter-rater or human-validation accuracy rate.
4. **Omitted / unexplained failed tests and dropped controls (Moderate–Major):**
   - **`ev-typing` Method:** *"16 [markers] of which were excluded after a control failed"*—neither the failed control, the affected tumor group(s), nor the sensitivity of the 547-study census to those 16 markers is disclosed.
   - **`ev-expression` Limitations:** *"The fourth tumor expressed fewer intestinal sequences than expected (`36%` versus `50%`)"*—these numbers (`36%`, `50%`) never appear in the prose or Fig. 4! Presumably `50%` was a pre-specified threshold and `36%` was the first study's mean (range `31–44%`), meaning the fourth tumor **failed a pre-specified intestinal-expression benchmark** that was left unstated in the main text.
   - **`ev-spectra` prose:** Cites Jackson Laboratory inherited-variant dating (`1971–1974`) as supporting Colon 38 candidacy, even while conceding in the same sentence that the method *"placed four known lines 13–25 years too early, and failed several dating tests"*—rendering a `1971–1974` estimate uninterpretable (a 13–25 year systematic early bias would shift a true 1984–1999 origin back to 1971–1974!).
   - **`ev-expression` Inputs:** `GSE25192` (Yale 2010 Colon 38) listed with zero reported output (see §3.1).
5. **Unidentified driver mutations and cell-bank mappings (Moderate):**
   - The summary and `ev-typing` assert *"Each group has a different Kras or Trp53 mutation"*, yet **never report** what those *Kras* or *Trp53* mutations are for Tumor A, Tumor B, or the Fourth tumor (only *Kras* G13R in C and *Ptpn11* G503V in A are named; and in `ev-spectra`, unspecified *Apc* nonsense mutations in the fourth tumor vs. missense in B and "most C stocks").
   - Likewise, the conjecture never explicitly maps common commercial/academic MC38 stocks (Kerafast, Leiden, Millipore, NCI) to Tumors A, B, and C—leaving the reader to infer from `ev-spectra` Inputs (*"published mutations [3] shared by two stocks of A"*) that Schrörs et al.'s Kerafast and Leiden stocks are both **Tumor A**, and from `ev-typing` Inputs that Brennick et al.'s `MC38-FABF` [8] is **Tumor C**.
   - Even basic metadata like **sex** (`CVCL_B288` is listed as Female, while tumors from different mice could differ in sex or C57BL/6 substrain) is never compared across A, B, C, and the fourth tumor despite `CVCL_B288` being listed as `dat5`.

---

## 5. Summary of Actionable Audit Takeaways

1. **What holds up cleanly:** All 5 SVGs plot the exact numbers reported in prose (`<0.02` error); all arithmetic sums/ratios check out; all 15 numbered references are real, accurately cited works (with minor numerical/interpretive caveats on Refs [2], [3], and [10]); and all 10 explicitly listed accessions exist and match their basic descriptions.
2. **Highest-priority audit flags for the team:**
   - **Reference/annotation mismatch:** `GRCm39` paired with `GENCODE M23` (an `mm10`/GRCm38 annotation).
   - **Missing/omitted negative-or-confirmatory evidence:** `GSE25192` (Yale 2010 Colon 38) and `GSE203597` listed in Inputs with zero reported results; `36% vs 50%` failed threshold buried in `ev-expression` Limitations; 16 excluded census markers after unspecified control failure; unverified and uncited **IDEXX BioAnalytics** "three MC38 cell banks" claim.
   - **Selection & analytical biases:** `PRJNA698537` (2021) pulled into a 2024–2026 cohort (doubling fourth-tumor count in Fig. 2a); 0 holdout studies for the fourth tumor; `PRJNA1378553` has 35 tumor runs but only 2 unspecified runs were plotted in Fig. 4; `ev-response` equivalence margins set *after* seeing 59/63 labs (93.7%) with zero CIs or margins shown.
   - **Reproducibility bottleneck:** Almost none of the 126/547/734 studies, driver alleles (*Kras*/*Trp53*/*Apc*), sarcoma matches, or control accessions are disclosed, preventing full independent audit without reconstructing the cohorts from scratch.

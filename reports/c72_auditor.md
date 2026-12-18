# Specialist Auditor Report — Claude Conjecture #72

**Target:** Conjecture #72 (Version 4, released `2026-12-17T16:42:03Z`): *"A natural tRNA encoded by soil viruses may decode five bases as one amino acid"*  
**Source files audited:** [`conjecture_72.md`](../data/conjectures/conjecture_72.md), [`conjecture_72.json`](../data/conjectures/conjecture_72.json), and all 4 published SVG figures in [`data/conjectures/c72_svgs/`](../data/conjectures/c72_svgs/) (`figure.svg`, `ev-sisters-chart.svg`, `ev-reads-chart.svg`, `ev-loops-chart.svg`).  
**Verification scripts & cached outputs:** [`data/c72/audit_c72.py`](../data/c72/audit_c72.py), [`data/c72/audit_c72_deep.py`](../data/c72/audit_c72_deep.py), [`data/c72/audit_c72_followup.py`](../data/c72/audit_c72_followup.py), [`data/c72/audit_results.json`](../data/c72/audit_results.json).  
**Live primary databases queried:** Crossref REST API, Europe PMC REST API, NCBI E-utilities (PubMed, PMC XML, SRA, GenBank/RefSeq `NC_008095.1`), ENA Portal API, GTDB Release 232 official taxonomy & species-representative tree (`data.gtdb.ecogenomic.org`), plus public web index checks for JGI IMG/VR IDs.

---

## Executive Verdict & Audit Scorecard

Conjecture #72 rests on **100% real, accurately cited literature** (11/11 numbered references verified via Crossref, PubMed, Europe PMC, and PMC full-text XML; zero fabricated citations or year errors), **100% real public sequencing runs** (all 31 SRA/ENA/DDBJ runs and all 4 BioProjects verified live in ENA with exact biome/read-count matches, including `SRR14194035` having `69,447,520` spots matching *"69 million spots"*), **exact SVG bar lengths** (`< 0.01` data-unit error across all bar charts), and a directly verifiable genomic observation in *Myxococcus xanthus* DK1622 (`NC_008095.1`, `MXAN_1862`, where an in-frame `TTACC` at codon 201 indeed restores a clean 312-aa capsid C-terminus from an out-of-frame 286-aa RefSeq annotation).

However, rigorous auditing uncovered **one direct structural contradiction between two SVG diagrams of the viral tRNA loop**, **one critical SVG-only discordant observation omitted from prose and caption**, **five completely orphaned Method/Output analyses (including an unreported proteomics search and tyrosine-like tRNAs)**, **an undisclosed 64.7% omission of GTDB R232 Streptosporangiaceae genomes**, and **extensive accession/traceability gaps**:

| Audit Domain | Verdict | Key Findings |
|---|---|---|
| **SVG Figures (4 SVGs)** | **Bar lengths exact; structural loop contradiction & SVG-only discordant data** | Every quantitative bar matches its prose value to `< 0.01` units, and Watson–Crick pairing orientation (`5'→3'` mRNA vs `3'→5'` anticodon) is chemically valid. **Critical flaws:** (1) **Contradictory 10-base loop topology between Fig. 1a and Fig. 4:** `figure.svg` draws the viral loop as **`5'-NNN-GGUAA-NN-3'`** (3 bases on the 5' flank, 2 on the 3' flank, plus a 7-bp anticodon stem), whereas `ev-loops-chart.svg` draws **`5'-NN-GGUAA-NNN-3'`** (2 bases on the 5' flank, 3 on the 3' flank — the biologically canonical U33-preserving geometry implied by `Questions` #1); (2) **SVG-only discordant evidence omitted from prose/caption:** `ev-loops-chart.svg` prints **`"Another virus: UUACC at 1 of 3 sites"`** (only `2/3 = 66.7%` matched in a second `CGUAA` virus, failing the 85% genome-level match benchmark), yet **neither `ev-loops` prose nor Fig. 4's caption mentions this discordant virus**; (3) `ev-sisters-chart.svg` renders `1/1,570` (`0.0637%`, true width `0.27 px`) as a `1.5 px` orange stroke (`0.356%`, `5.6×` true width, though clearly labeled); (4) `ev-marine` has no figure despite being the sole block testing 5-base vs 3-base pairing via second-position covariation. |
| **Literature Citations (11 refs)** | **11/11 real & highly faithful; 2 minor contextual caveats** | All 11 DOIs, author lists, years, journals, and titles verified verbatim via Crossref/PubMed/PMC. Zero hallucinations. **Minor caveats:** (1) `Summary` cites `[5]` (Atkins & Björk 2009) alongside `[4][6]` for expanded-loop 5-base decoding, even though `[5]` argues *against* the expanded-loop yardstick model (cited accurately later in `ev-loops` Limitations); (2) Ref `[6]` (Anderson et al. 2002) found 5-base codons preferred **`N + 4 = 9`-base** anticodon loops, whereas Conjecture #72's viral tRNAs have **10-base** (`N + 5`) loops — a discrepancy never discussed. |
| **Datasets & Databases (`dat1`–`dat7` + Inputs)** | **31/31 SRA runs & 4/4 BioProjects verified; GTDB R232 host count discrepancy & severe traceability gaps** | All 31 SRA/ENA/DDBJ runs and 4 BioProjects exist live and match their stated biomes (topsoil, pine/tropical soil, Arctic peat/Stordalen Mire permafrost, soil water, groundwater, Yap Trench, Lau Basin hydrothermal plume). `NC_008095.1` (`MXAN_1862`) and GTDB R232 `f__Myxococcaceae` (`344` genomes) verified to the exact integer. **Major findings:** (1) **GTDB R232 `f__Streptosporangiaceae` contains `1,581` genomes (`859` species reps)**, NOT `558` — so `ev-loops`/`dat6` omitted **1,023 genomes (`64.7%`)** without disclosing any selection filter; (2) **JGI IMG/GOLD direct API returned HTTP 403** (`3300036802`, `3300051193`, `3300023216`, `3300023192` unreachable via direct API; `3300010376` corroborated via public index as Panama tropical forest soil Plot 28 matching `SRR5215545`); (3) **6 accessions in `dat1`–`dat5` are never cited in prose/Inputs**, while **11 accessions cited in Inputs are omitted from `dat1`–`dat7`** (including `SRR34877076`, the reassembled 1/1,570 noncarrier, and all 7 Arctic peat runs); (4) No accessions are given for the `193` tRNA-matching runs, `283` capsid runs, `28/36` metatranscriptomes, `246` DNA libraries, or proteomics datasets. |
| **Statistics, Outputs & Internal Consistency** | **Core arithmetic exact; 5 completely orphaned Method/Output results & unquantified controls** | Every reported percentage and ratio (`38/40 = 95%`, `21/36 = 58%`, `1/1,570 = 0.06%`, `180/181 = 99.45%`) checks out, and independent exact tests confirm strong enrichment (`21/36` vs `1/1,570`: Fisher `p = 3.38×10⁻³⁷`; `10` vs `0` sister pairs: McNemar `p = 0.00195`; `11/15` Thr vs `14%`: binomial `p = 3.19×10⁻⁷`). **Major omissions:** Five explicitly listed Method/Input/Output items have **zero reported results**: (1) A37/A38 adenosine frequencies in `500` ordinary `tRNA-Thr(GGU)` genes (`ev-loops` Outputs); (2) Tyrosine-like tRNAs with `GGUAA` loops in 4 runs (`ev-loops` Inputs & `dat4`); (3) DIAMOND host gene-end analysis (`ev-loops` Method); (4) Public soil/peat proteomics & `246` DNA libraries search (`ev-reads` Method); (5) Per-run read counts for 5 other runs (`ev-reads` Outputs). Additionally: ambiguity between `21-kb virus + 21 further lineages` vs `21 of 36 lineages`; unexplained `45M/69M` and `57%` partial read subsampling; zero numeric counts for `NNACC`/`NNACG` controls, `UUAGC` viruses, Arctic peat viruses, or 344 Myxococcaceae prophages. |

---

## 1. Pixel-Level SVG XML Geometry & Sequence-Diagram Audit

All four SVGs in [`data/conjectures/c72_svgs/`](../data/conjectures/c72_svgs/) were parsed programmatically at the exact XML coordinate level (`figure.svg`, 48,509 B; `ev-sisters-chart.svg`, 17,498 B; `ev-reads-chart.svg`, 18,607 B; `ev-loops-chart.svg`, 28,930 B). None of the four SVGs contain error bars or confidence-interval whiskers (so there is no SE/CI mixing defect).

### 1.1 Quantitative Bar-Height Verification Table

| SVG File & Panel | Plotted Bar / Series | Axis Origin & Scale | SVG Width (px) | Decoded Value | Prose / Caption Value | Discrepancy | Audit Status |
|---|---|---|---:|---:|---:|---:|---|
| `figure.svg` (1b) | One amino acid (`UUACC = 1 aa`) | `x0 = 170`, `5.400 px/copy` (`0–40`) | `205.20` | **`38.000`** | `38` of `40` | `0.000` | **EXACT** *(title says `UUACC`, data include `UUACG`)* |
| `figure.svg` (1b) | Triplets or mixed (`UUA CCN`) | `x0 = 170`, `5.400 px/copy` (`0–40`) | `10.80` | **`2.000`** | `2` of `40` | `0.000` | **EXACT** |
| `figure.svg` (1c) | With gene (`n = 36`) | `x0 = 626`, `2.4667 px/%` (`0–60%`) | `143.89` | **`58.3338%`** | `21/36 = 58.3333%` (`58%`) | `+0.0005%` | **EXACT** |
| `figure.svg` (1c) | Without gene (`control, n = 1,570`) | `x0 = 626`, `2.4667 px/%` (`0–60%`) | `0.16` | **`0.0649%`** | `1/1,570 = 0.0637%` (`<0.1%`) | `+0.0012%` | **EXACT** |
| `ev-sisters-chart.svg` (2) | Soil viruses with tRNA (`21/36`) | `x0 = 522`, `4.2167 px/%` (`0–60%`) | `245.97` | **`58.3328%`** | `21/36 = 58.3333%` (`58%`) | `−0.0005%` | **EXACT** |
| `ev-sisters-chart.svg` (2) | Relatives without tRNA (`1/1,570`) | `x0 = 522`, `4.2167 px/%` (`0–60%`) | `1.50` *(stroke)* | **`0.3557%`** *(visual)* | `1/1,570 = 0.0637%` (`0.06%`) | `+0.292%` (`5.6×`) | **Visual floor stroke** *(true `0.269 px`; cleanly labeled)* |
| `ev-reads-chart.svg` (3) | First analysis (`10 sites`, 5 bases) | `x0 = 196`, `0.24909 px/read` (`0–1,100`) | `43.34` | **`173.99`** | `174` reads | `−0.01` | **EXACT** |
| `ev-reads-chart.svg` (3) | Independent analysis (`13 sites`, 5 bases) | `x0 = 196`, `0.24909 px/read` (`0–1,100`) | `261.79` | **`1,050.99`** | `1,051` reads | `−0.01` | **EXACT** |
| `ev-reads-chart.svg` (3) | Shorter form (both analyses) | `x0 = 510`, `0.24909 px/read` | *(no rect)* | **`0`** / **`0`** | `0` / `0` reads | `0` | **EXACT** |
| `ev-loops-chart.svg` (4) | `5'-GGUAA-3'` loop matching (`UUACC`) | `x0 = 395`, `55.00 px/site` (`0–7`) | `385.00` | **`7.000`** | `7` of `7` sites | `0.000` | **EXACT** |
| `ev-loops-chart.svg` (4) | `5'-CGUAA-3'` loop matching (`UUACG`) | `x0 = 395`, `55.00 px/site` (`0–7`) | `220.00` | **`4.000`** | `4` of `4` sites | `0.000` | **EXACT** |
| `ev-loops-chart.svg` (4) | Mismatch controls (both loops) | `x0 = 395`, `55.00 px/site` | *(no rect)* | **`0`** / **`0`** | `0 of 7` / `0 of 4` | `0` | **EXACT** |

### 1.2 Molecular Base-Pairing & Anticodon-Loop Structural Audit (`figure.svg` vs `ev-loops-chart.svg`)

1. **Antiparallel Polarity & Base-Pairing Complementarity — VERIFIED CORRECT:**
   - In `figure.svg` Panel (a), the mRNA runs `5'→3'` left-to-right (`x = 89` `5'`, `x = 389.68` `3'`), and both tRNA cloverleaves are horizontally mirrored with `3'` on the left (`x = 180.7`, higher acceptor strand at `y = 81.4` for the 3'-CCA tail; 5-bp T-stem on left) and `5'` on the right (`x = 216.84`, top at `y = 90.9`; 4-bp D-stem on right; 7-bp acceptor stem).
   - Consequently, reading right-to-left (`5'→3'`) across the anticodon loops gives:
     - Ordinary tRNA (`figure.svg` left): `3'-AAU-5'` (`5'-UAA-3'`), correctly pairing antiparallel with mRNA `5'-UUA-3'` (**Leu**), leaving downstream `CCN` frameshifted.
     - Viral tRNA (`figure.svg` right & `ev-loops-chart.svg` top): `3'-AAUGG-5'` (`5'-GGUAA-3'`), correctly pairing antiparallel with mRNA `5'-UUACC-3'`.
     - Variant viral tRNA (`ev-loops-chart.svg` bottom): `3'-AAUGC-5'` (`5'-CGUAA-3'`), correctly pairing antiparallel with mRNA `5'-UUACG-3'` with the wobble-position `C`–`G` pair highlighted in gold (`#F0D174`).

2. **DIRECT STRUCTURAL CONTRADICTION BETWEEN `figure.svg` (Fig. 1a) AND `ev-loops-chart.svg` (Fig. 4):**
   Tracing every anticodon-loop nucleotide circle angularly around the loop contour from the 3' (left) stem exit to the 5' (right) stem exit reveals that the two figures depict **mutually inconsistent 10-base loop geometries** for the exact same viral tRNA:
   - **`figure.svg` Panel (a) viral tRNA loop:**
     - `3'→5'`: `N(553.1,206.9) – N(529.5,217.0) – A(523.3,242.0) – A(543.9,257.3) – U(569.1,262.0) – G(594.8,262.0) – G(620.0,257.3) – N(640.6,241.9) – N(634.3,217.0) – N(610.8,206.9)`
     - Read `5'→3'`: **`5'-NNN-GGUAA-NN-3'`** (**3** unlabeled bases on the **5' side**, **2** on the **3' side**).
     - Furthermore, `figure.svg` draws the viral tRNA anticodon stem with **7 base pairs** (`y = 160.2, 165.4, 170.5, 175.6, 180.7, 185.9, 191.0`) versus **5 base pairs** in the ordinary tRNA (`y = 160.2..191.0`) — a 2-bp stem elongation never mentioned anywhere in the prose!
   - **`ev-loops-chart.svg` (Fig. 4) viral tRNA loops (both GGUAA and CGUAA):**
     - `3'→5'` (top loop): `N(283.5,71.5) – N(266.0,74.4) – N(251.5,84.6) – A(252.0,106.4) – A(277.0,113.1) – U(302.0,115.0) – G(327.0,113.1) – G(352.0,106.4) – N(351.5,84.6) – N(336.6,74.8)`
     - Read `5'→3'`: **`5'-NN-GGUAA-NNN-3'`** (**2** unlabeled bases on the **5' side**, **3** on the **3' side**).
   - **Biological significance:** In canonical tRNAs (`5'-N32-U33-[34-35-36]-N37-N38-3'`), exactly **2 bases** precede the anticodon on the 5' side (with U33 forming the conserved U-turn), placing the two extra adenosines immediately 3' of `GGU` at positions 37–38 — exactly as implied by `Questions` #1 (*"position 37 [11], just after its anticodon, where the viral tRNA could form an extra base pair"*) and drawn in `ev-loops-chart.svg` (`5'-NN-GGUAA-NNN-3'`). `figure.svg` Panel (a) reverses the loop asymmetry (`5'-NNN-GGUAA-NN-3'`), contradicting both Fig. 4 and the conjecture's own mechanistic discussion.

3. **CRITICAL SVG-ONLY DISCORDANT DATA OMITTED FROM PROSE & CAPTION (`ev-loops-chart.svg`):**
   - At `x = 780, y = 387.6`, `ev-loops-chart.svg` prints: **`"Another virus: UUACC at 1 of 3 sites"`** (also reflected in the image alt-text).
   - This reveals a **second `CGUAA`-loop virus** (presumably JGI `3300036802` / `SRR11835592` from `ev-loops` Inputs) in which **only 2 of 3 sites (`66.7%`)** match the `CGUAA` loop and **1 of 3 (`33.3%`)** is a mismatched `UUACC` site — falling short of the prespecified `85%` matching criterion at the individual-genome level (though pooled `CGUAA` sites are `6/7 = 85.7%`).
   - **Neither the `ev-loops` evidence prose NOR the Fig. 4 caption mentions this discordant `1 of 3` virus.** The prose highlights only the perfect `4 of 4` (one soil sample) and `0 of 39` (20 `GGUAA` lineages), while the caption ambiguously says *"notes at right give mismatch counts over a wider set (6 of the 39 sites are from this sample)"* without disclosing the `1 of 3` mismatch.

---

## 2. Complete Literature Citation Audit (All 11 Numbered References)

Every numbered reference `[1]`–`[11]` was independently queried via Crossref REST, Europe PMC REST, and NCBI PubMed/PMC full-text XML (`PMC7803779`, `PMC3101222`, `PMC9550989`).

| Ref | Cited in Conjecture #72 | Verified Metadata (Crossref / PubMed / PMC) | DOI Valid? | Claim Fidelity & Audit Notes |
|---|---|---|---|---|
| **[1]** | Bossi & Smith 1984, *PNAS*. "Suppressor sufJ: a novel type of tRNA mutant that induces translational frameshifting." (base-pair insertion expanding Thr tRNA loop to 8 nt; 3-out-of-4 reading) | Bossi L, Smith DM (1984), *Proc Natl Acad Sci USA* 81(19):6105–6109. `doi:10.1073/pnas.81.19.6105`, PMID `6091135`, `PMC391868`. Exact title match. | **Exact** | **Verbatim verified.** Abstract explicitly confirms a G·C base-pair insertion in one strand of the anticodon stem of *S. typhimurium* `tRNA3Thr` pushes an unpaired C into the loop, increasing loop size to 8 nt, discussed in connection with `"three-out-of-four"` reading. |
| **[2]** | Gamper et al. 2021, *Nat Commun*. "Insights into genome recoding from the mechanism of a classic +1-frameshifting tRNA." (*SufB2* triplet pairing in 0-frame, +1 shift during EF-G translocation; modification prevents 4-base pairing) | Gamper H et al. (10 authors, 2021), *Nature Communications*, `doi:10.1038/s41467-020-20373-z`, PMID `33436566`, `PMC7803779`. Exact title match. | **Exact** | **Verbatim verified.** Abstract and `PMC7803779` confirm natural post-transcriptional modification of *SufB2* prevents quadruplet-pairing frameshifting, causing 0-frame triplet pairing at the A site and +1 shift during EF-G-catalyzed translocation. *(Minor nuance: `Summary` cites `[1][2]` for *"insert one amino acid for four bases"*, which is accurate for net coding outcome though both papers argue against 4-base pairing.)* |
| **[3]** | Szabóová et al. 2018, *FEMS Yeast Res*. "The complete mitochondrial DNA sequence from *Kazachstania sinensis* reveals a general +1C frameshift mechanism in CTGY codons." (G37 in tRNA-Cys proposed to pair extra C) | Szabóová D, Hapala I, Sulo P (2018), *FEMS Yeast Research*, `doi:10.1093/femsyr/foy028`, PMID `29528462`. Exact title match. | **Exact** | **Verbatim verified.** Abstract confirms `+1C` frameshifts at `CTGT`/`CTGC` (`CTGY`) in *Kazachstania*, *N. delphensis*, and *C. glabrata* linked to an A→G substitution at position 37 of mt tRNA-Cys, proposed to pair the skipped C so the quadruplet is read as cysteine. |
| **[4]** | Hohsaka et al. 2001, *NAR*. "Five-base codons for incorporation of nonnatural amino acids into proteins." (*E. coli* in vitro translation; CGGUA & 15 other CGGNN codons) | Hohsaka T, Ashizuka Y, Murakami H, Sisido M (2001), *Nucleic Acids Research* 29(17):3646–3651. `doi:10.1093/nar/29.17.3646`, PMID `11522835`, `PMC55885`. Exact title match. | **Exact** | **Verbatim verified.** Abstract confirms `CGGUA` and `"Another 15 five-base codons CGGN(1)N(2)"` decoded in frame in *E. coli* in vitro translation by chemically aminoacylated tRNAs with complementary 5-base anticodons. |
| **[5]** | Atkins & Björk 2009, *MMBR*. "A Gripping Tale of Ribosomal Frameshifting: Extragenic Suppressors of Frameshift Mutations Spotlight P-Site Realignment." (P-site realignment; "yardstick" model long discounted) | Atkins JF, Björk GR (2009), *Microbiol Mol Biol Rev*, `doi:10.1128/mmbr.00010-08`, PMID `19258537`, `PMC2650885`. Exact title match. | **Exact** | **Verified, with minor in-text caveat.** Abstract verbatim confirms P-site realignment and `"yardstick" model ... has long been discounted`. Accurately cited in `ev-loops` Limitations; however, citing `[5]` in `Summary` for *"Mutant and engineered tRNAs with expanded loops can even decode five bases [4][5][6]"* is slightly strained given `[5]`'s skeptical thesis against expanded-loop pairing. |
| **[6]** | Anderson et al. 2002, *Chem Biol*. "Exploring the Limits of Codon and Anticodon Size." (3–5 base codons in *E. coli*; N-base codons preferred N+4 anticodon loops) | Anderson JC, Magliery TJ, Schultz PG (2002), *Chemistry & Biology*, `doi:10.1016/s1074-5521(02)00094-7`, PMID `11880038`. Exact title match. | **Exact** | **Verbatim verified — notable omitted contrast.** Abstract confirms 3–5 base codons tolerated in *E. coli* and `"N-length codons were found to prefer N + 4-length anticodon loops"`. **Note:** For `N = 5`, `N + 4 = 9` nucleotides — whereas Conjecture #72's candidate viral tRNAs have **10-nucleotide** (`N + 5`) loops. This structural discrepancy with `[6]` is never discussed. |
| **[7]** | Masuda et al. 2010, *NAR*. "Extensive frameshift at all AGG and CCC codons in the mitochondrial cytochrome c oxidase subunit 1 gene of *Perkinsus marinus* (Alveolata; Dinoflagellata)." (AGGY & CCCCU) | Masuda I, Matsuzaki M, Kita K (2010), *Nucleic Acids Research*, `doi:10.1093/nar/gkq449`, PMID `20507907`. Exact title match. | **Exact** | **Verbatim verified.** Abstract confirms 10 frameshifts at every `AGG` and `CCC` in *P. marinus* `cox1` mRNA, proposing either stalled-ribosome base skipping or specialized tRNAs reading `AGGY` and `CCCCU`. |
| **[8]** | Zhang et al. 2011, *PLoS ONE*. "Spliced Leader RNAs, Mitochondrial Gene Frameshifts and Multi-Protein Phylogeny Expand Support for the Genus *Perkinsus* as a Unique Group of Alveolates." (UAGGC & UCGGU; specialized tRNAs "may be more likely") | Zhang H, Campbell DA, Sturm NR, Dungan CF, Lin S (2011), *PLoS ONE*, `doi:10.1371/journal.pone.0019933`, PMID `21629701`, `PMC3101222`. Exact title match. | **Exact** | **Verbatim verified in PMC full text (`PMC3101222`).** Text explicitly boxes `"quintuplet codons 'uaggc' and 'ucggu' for glycine"` in `cob` and states specialized tRNAs `"may be more likely than the ribosomal frameshifting scenario"`. |
| **[9]** | Gornik et al. 2022, *Mol Biol Evol*. "Mitochondrial Genomes in *Perkinsus* Decode Conserved Frameshifts in All Genes." (75 conserved frameshifts in 4 species; tRNA sequencing found no extended-anticodon tRNAs) | Gornik SG et al. (13 authors, 2022), *Mol Biol Evol*, `doi:10.1093/molbev/msac191`, PMID `36108082`, `PMC9550989`. Exact title match. | **Exact** | **Verbatim verified in PMC full text (`PMC9550989`).** Abstract confirms `"75 frameshifts across the four species"`; body confirms LOTTE-seq CCA-end tRNA sequencing found `"No candidates ... suggesting that the frameshifts in the Perkinsus mitochondria are not translated by specialized tRNAs with novel, extended anticodons."` |
| **[10]** | Atkins et al. 2016, *NAR*. "Ribosomal frameshifting and transcriptional slippage: From genetic steganography and cryptography to adventitious use." | Atkins JF, Loughran G, Bhatt PR, Firth AE, Baranov PV (2016), *Nucleic Acids Research*, `doi:10.1093/nar/gkw530`, PMID `27436286`, `PMC5009743`. Exact title match. | **Exact** | **Verbatim verified.** Abstract confirms coverage of additional products, regulatory frameshifting, translational correction of indels, and stimulatory mRNA signals. |
| **[11]** | Kimura et al. 2014, *NAR*. "Discovery of the β-barrel–type RNA methyltransferase responsible for N6-methylation of N6-threonylcarbamoyladenosine in tRNAs." (*E. coli* tRNA-Thr for ACC/ACU carries m⁶t⁶A37) | Kimura S et al. (6 authors, 2014), *Nucleic Acids Research*, `doi:10.1093/nar/gku618`, PMID `25063302`, `PMC4132733`. Exact title match. | **Exact** | **Verbatim verified.** Abstract confirms `m6t6A` at position 37 of *E. coli* `tRNA(Thr)` specific for `ACY` (`ACC`/`ACU`) codons, methylated by `TrmO` (`YaeB`). |

---

## 3. Complete Dataset Accession & Database Verification Audit

### 3.1 Live ENA/NCBI Verification of All 31 SRA/ENA/DDBJ Runs & 4 BioProjects

Every single sequencing run (`31/31`) and BioProject (`4/4`) referenced anywhere in `dat1`–`dat5` or the `Inputs` blocks resolved cleanly in ENA/NCBI with verified read counts and biome metadata:

| Accession | Cited In | BioProject | Verified Read/Spot Count | Verified Organism / Biome & Location | Cross-Check Status |
|---|---|---|---:|---|---|
| `SRR14194035` | `dat1`, `ev-sisters`, `ev-reads` | `PRJNA691683` | `69,447,520` | Soil metagenome (`CT2`), China — *"Topsoil viromes from five types of land uses"* (50 runs) | **EXACT** (`"69 million spots"`) |
| `SRR14194062` | `dat1`, `ev-sisters` | `PRJNA691683` | `75,841,687` | Soil metagenome (`T2`), China (topsoil virome) | **VERIFIED** |
| `SRR14194065` | `dat1`, `ev-sisters` | `PRJNA691683` | `62,935,292` | Soil metagenome (`SK2`), China (topsoil virome) | **VERIFIED** |
| `SRR14194067` | **`dat1` ONLY** | `PRJNA691683` | `50,414,255` | Soil metagenome (`S18`), China (topsoil virome) | **VERIFIED — ORPHANED** *(never cited in prose/Inputs)* |
| `SRR14194039` | **`dat1` ONLY** | `PRJNA691683` | `53,278,252` | Soil metagenome (`CS18`), China (topsoil virome) | **VERIFIED — ORPHANED** *(never cited in prose/Inputs)* |
| `SRR27234830` | `dat2`, `ev-reads`, `ev-loops` | `PRJNA1053430` | `65,819,792` | Soil metagenome, China (Guangdong) | **VERIFIED** |
| `SRR11835592` | `dat2`, `ev-reads`, `ev-loops` | `PRJNA620646` | `196,276,116` | Soil metagenome, Australia (NSW native pine forests) | **VERIFIED** *(57% subsampled unexplained)* |
| `SRR35907313` | **`dat2` ONLY** | `PRJNA1340271` | `138,489,063` | Soil metagenome, Puerto Rico (El Yunque National Forest) | **VERIFIED — ORPHANED** *(never cited in prose/Inputs)* |
| `SRR35907344` | **`dat2` ONLY** | `PRJNA1340856` | `101,358,912` | Soil metagenome, Puerto Rico (El Yunque National Forest) | **VERIFIED — ORPHANED** *(never cited in prose/Inputs)* |
| `DRR1121091` | `dat2`, `ev-reads` | `PRJDB44305` | `83,490,038` | Soil metagenome (`M14`, DDBJ) | **VERIFIED** |
| `SRR35305938` | `dat2`, `ev-reads` | `PRJNA1321884` | `50,099,989` | Non-fertilized soil metagenome (NovaSeq 6000) | **VERIFIED** |
| `SRR5215545` | `dat3`, `ev-reads` | `PRJNA364916` | `265,241,614` | Tropical forest soil metagenome, Panama | **VERIFIED** *(pairs with JGI `3300010376`)* |
| `SRR34877016` | `dat3`, `ev-sisters` | `PRJNA1298497` | `37,436,794` | Soil metagenome, Singapore | **VERIFIED** |
| `SRR14194037` | `dat3`, `ev-sisters` | `PRJNA691683` | `52,990,728` | Soil metagenome (`CSK2`), China (topsoil virome) | **VERIFIED** |
| `SRR34877076` | **`ev-sisters` ONLY** | `PRJNA1298497` | `44,158,177` | Soil metagenome, Singapore (reassembled 1/1,570 noncarrier) | **VERIFIED — OMITTED FROM `dat1`–`dat7`** |
| `SRR35912867` | **`ev-sisters` ONLY** | `PRJNA1341300` | `41,585,593` | Peat metagenome, Sweden (Stordalen Mire, polar biome) | **VERIFIED — OMITTED FROM `dat1`–`dat7`** |
| `SRR8676597` | **`ev-sisters` ONLY** | `PRJNA525463` | `119,915,022` | Permafrost metagenome, Stordalen Mire Arctic soil virome | **VERIFIED — OMITTED FROM `dat1`–`dat7`** |
| `SRR8839596` | **`ev-sisters` ONLY** | `PRJNA466144` | `84,118,875` | Permafrost metagenome, Stordalen Mire Arctic soil virome | **VERIFIED — OMITTED FROM `dat1`–`dat7`** |
| `SRR8839730` | **`ev-sisters` ONLY** | `PRJNA466153` | `81,390,617` | Permafrost metagenome, Stordalen Mire Arctic soil virome | **VERIFIED — OMITTED FROM `dat1`–`dat7`** |
| `SRR8694729` | **`ev-sisters` ONLY** | `PRJNA525475` | `96,242,915` | Permafrost metagenome, Stordalen Mire Arctic soil virome | **VERIFIED — OMITTED FROM `dat1`–`dat7`** |
| `SRR8839588` | **`ev-sisters` ONLY** | `PRJNA466142` | `82,379,858` | Permafrost metagenome, Stordalen Mire Arctic soil virome | **VERIFIED — OMITTED FROM `dat1`–`dat7`** |
| `SRR8693972` | **`ev-sisters` ONLY** | `PRJNA525476` | `95,951,016` | Permafrost metagenome, Stordalen Mire Arctic soil virome | **VERIFIED — OMITTED FROM `dat1`–`dat7`** |
| `SRR22500537` | `dat4`, `ev-loops` | `PRJNA823538` | `86,315,701` | Forest **soil water** metagenome, Luxembourg | **VERIFIED** *(result never reported in prose!)* |
| `SRR40431569` | `dat4`, `ev-loops` | `PRJNA1521472` | `59,899,687` | **Groundwater** metagenome, Canada (Quebec) | **VERIFIED** *(result never reported in prose!)* |
| `SRR40431590` | `dat4`, `ev-loops` | `PRJNA1521472` | `59,787,179` | **Groundwater** metagenome, Canada (Quebec) | **VERIFIED** *(result never reported in prose!)* |
| `SRR25077023` | `dat4`, `ev-loops` | `PRJNA891246` | `49,925,818` | **Soil** metagenome, China (Hangzhou) | **VERIFIED** *(result never reported in prose!)* |
| `SRR7467835` | `dat5`, `ev-marine` | `PRJNA479337` | `159,741,276` | Marine sediment metagenome, Pacific Ocean (Yap Trench) | **VERIFIED** |
| `SRR7467836` | `dat5`, `ev-marine` | `PRJNA479337` | `215,883,190` | Seawater metagenome, Pacific Ocean (Yap Trench) | **VERIFIED** |
| `SRR1217461` | `dat5`, `ev-marine` | `PRJNA234377` | `90,741,094` | Hydrothermal vent metagenome (`Tahi Moana Above plume background`, Lau Basin) | **VERIFIED** |
| `SRR5915382` | `dat5`, `ev-marine` | `PRJNA385736` | `19,244,171` | Marine metagenome, Australia (Tasman Sea shelf) | **VERIFIED** |
| `ERR10503106` | `dat5`, `ev-marine` | `PRJEB57745` | `247,189,820` | Marine metagenome (sediment multicorer) | **VERIFIED** |

- **BioProjects verified:** `PRJNA691683` (`50` metagenomic topsoil virome runs); `PRJNA479337` (`12` Yap Trench metagenomic runs, listed in `dat5` but unnamed in prose/Inputs); `PRJNA234377` (`12` hydrothermal plume viral metagenomes, in `ev-marine` Inputs but omitted from `dat5`); `PRJEB23349` (`28` tropical forest soil runs: **`8` metatranscriptomic** + `20` metagenomic, in `ev-reads` Inputs but omitted from `dat1`–`dat7` — leaving **28 of the 36 metatranscriptomes completely unattributed**).

### 3.2 GTDB Release 232 Audit: Exact Match for Myxococcaceae, Major Undisclosed Subsetting for Streptosporangiaceae

Direct download and parsing of official GTDB Release 232 (`bac120_taxonomy_r232.tsv.gz` and `bac120_r232.tree.gz`; `878,998` total bacterial genomes, `189,801` species representatives) yields:

| GTDB R232 Family | Total Genomes (`RS_` / `GB_`) | Species Reps (`RS_` / `GB_`) | Conjecture #72 Claim | Audit Status |
|---|---:|---:|---:|---|
| `f__Myxococcaceae` | **`344`** (`185` / `159`) | `208` (`81` / `127`) | `344 Myxococcaceae genomes` (`ev-sisters` Inputs) | **EXACT MATCH (100% of R232)** |
| `f__Streptosporangiaceae` | **`1,581`** (`1,012` / `569`) | **`859`** (`440` / `419`) | **`558` Streptosporangiaceae genomes of GTDB R232** (`ev-loops`, `dat6`) | **MAJOR DISCREPANCY — only 35.3% of all R232 genomes (65.0% of reps); filter undisclosed!** |

*(For reference, older GTDB releases also do not equal 558: R207 = 377, R214 = 435, R220 = 573, R226 = 981.)* Because `ev-loops` uses the absence of the viral tRNA gene across `558` Streptosporangiaceae genomes as key evidence against host-tRNA decoding, omitting **1,023 genomes (`64.7%`)** of the family from GTDB R232 without stating any selection or quality filter is a significant methodological disclosure gap.

### 3.3 Independent Sequence Verification of `NC_008095.1` (`MXAN_1862`)

Direct NCBI GenBank/FASTA retrieval of *Myxococcus xanthus* DK1622 (`NC_008095.1`, `complement(2181500..2183600)`) confirms `MXAN_1862` (`MXAN_RS09010`, `CDS 587..1447`, `WP_011551964.1`, phage major capsid protein; omitted from `dat1`–`dat7`):
- **Exact in-frame `TTACC` site:** Located at offset `600 nt` (`mod 3 = 0`, **codon 201**): `...AGCATGGGGTTCCTC[TTACC]AGCGTCGACGCGGACCTG...`.
- **Standard 0-frame translation (annotated RefSeq protein `WP_011551964.1`, `286 aa`):** After `SMGFL`, switches into an 86-aa Arg/Ser/Pro-rich out-of-frame tail (`LPASTRTWTTAARWRRGPRLSATSSSRATRLSSTRASRCGRFLSGRRTSARRMTARPSSCATPRISTSASGGRFGSSRRATSPRAR*`).
- **Restored frame (`TTACC` → 1 residue `T`):** Extends smoothly to **`312 aa`** (stopping 9 bp upstream of `MXAN_1861`) with a realistic globular protein C-terminus (`...SMGFLTSVDADLDYRSTLAERATAVGDKFLEGDAPVLYSGVPLRPIPLWPENLGATNDRTAILLCNPKNIHVGIWRQIRLESARDISEGTLKVVATLRFDAKFAEEPGTAKAINVQL*`).  
This directly corroborates the conjecture's remarkable finding that `MXAN_1862` exhibits a genuine five-base `TTACC` frameshift — yet intensifies the limitation that no ten-base-loop tRNA was found in *M. xanthus* (and no quantitative count is reported across the 344 Myxococcaceae genomes).

### 3.4 JGI IMG / IMG-VR Accessions Status

Direct programmatic requests to `img.jgi.doe.gov` and `gold.jgi.doe.gov` returned **HTTP 403** (WAF/bot protection; per audit rules, no bypass was attempted). Status of all 5 JGI Taxon OIDs:
- `3300010376` (`dat3` ONLY — never mentioned in prose/Inputs): Corroborated via public web index as JGI IMG metagenome *"Tropical forest soil microbial communities from Panama - MetaG Plot_28"*, matching companion SRA run `SRR5215545` (`PRJNA364916`).
- `3300036802` (`dat2`, `ev-loops`), `3300051193` (`dat2` ONLY — orphaned), `3300023216` (`IMGVR_UViG_3300023216_001799`), and `3300023192` (`IMGVR_UViG_3300023192_004473`): **UNVERIFIABLE via live JGI API (HTTP 403)**; formats conform to valid JGI IMG metagenome OIDs and IMG/VR v4 UViG identifiers.

---

## 4. Statistical Recomputations, Orphaned Outputs & Internal Consistency Audit

### 4.1 Independent Statistical Verification of All Reported Quantities

| Evidence Block | Reported Quantity / Comparison | Independent Recomputation | Audit Notes |
|---|---|---|---|
| `sum`, `fig`, `ev-sisters` | `38 of 40` in-frame `UUACC`/`UUACG` copies align as one residue (`≥85%` prespecified) | `95.00%` (Clopper–Pearson 95% CI: **`83.08%–99.39%`**); one-sided exact binomial test vs `85%`: **`p = 0.0486`** | Passes prespecified `85%` point criterion; lower 95% CI slightly below `85%`. Note 3 of 21 lineages were assigned by hand, and 4 parameters were post hoc. |
| `fig`, `ev-sisters` | `21 of 36` (`58%`) carriers vs `1 of 1,570` (`0.06%`) noncarriers | `21/36 = 58.33%`, `1/1,570 = 0.0637%`; Fisher exact **`OR = 2,197`**, **`p = 3.38 × 10⁻³⁷`** (`0/1,570` after reassembly: **`p = 1.55 × 10⁻³⁸`**) | Exact arithmetic; note `15/36` carriers had no copy to score, so `21/21` (`100%`) of scorable carriers had five-base sites. |
| `ev-sisters` | Sister-lineage pairs: `10 of 12` carrier-only, `0` noncarrier-only | `10/12 = 83.3%`; exact McNemar test (`10` vs `0` discordant): two-sided **`p = 0.00195`**, one-sided **`p = 0.00098`** | Strong phylogenetic control (`SH-like ≥ 0.9`). |
| `ev-sisters` | Homolog residue at sites: `"about 11 of 15"` Thr vs `14%` capsid baseline | `11/15 = 73.33%`; one-sided binomial test vs `0.14`: **`p = 3.19 × 10⁻⁷`** | Exact; `"about 11 of 15"` is imprecise phrasing for an integer count. |
| `ev-sisters` | Purifying selection `dN/dS`: `0.13` (`33` pairs) & `0.11` (`4` pairs) downstream vs `0.14` & `0.21` upstream | Consistent with strong purifying selection (`dN/dS ≪ 1`); cannot independently recompute without alignments | Properly qualified as pooled Nei–Gojobori across `2–35%` nt divergence. |
| `ev-reads` | `174` reads (`99` fragments, `10` sites) and `1,051` reads (`13` sites), `0` shorter/longer | Mean `17.4` and `80.8` reads/site; Clopper–Pearson upper 95% CI on shorter-form frequency: **`2.10%`** (`0/174`) and **`0.35%`** (`0/1,051`) | Strongly rules out sequencing/assembly error in the 21-kb virus. |
| `ev-reads` | Metatranscriptomes: `2/2` closely matching molecules vs `0/218` less similar fragments | Fisher exact **`p = 4.17 × 10⁻⁵`** (tiny `n = 2` closely matching molecules) | Appropriately placed in Limitations. |
| `ev-loops` | One soil sample: `7/7` `GGUAA`→`UUACC` vs `4/4` `CGUAA`→`UUACG`; wider `20` `GGUAA` lineages `0/39` `UUACG`; SVG-only `CGUAA` virus `1/3` `UUACC` | Soil sample Fisher exact (`7:0` vs `0:4`): **`p = 0.00303`** (site-level; non-independent); pooled `CGUAA` = `6/7` (`85.7%`), wider `39:0` vs `1:6` Fisher **`p = 1.65 × 10⁻⁸`**; Limitations chance prob `~0.28` across 2 positions implies homolog `ACG` frequency `~√0.28 = 53%` | Correctly warns in Limitations that `CGUAA` reflects 1 evolutionary event (`p ≈ 0.28`), but omits the `1/3` mismatch virus from prose! |
| `ev-marine` | `64/2,363` IMG/VR assemblies (`24` distinct genomes), `46/46` sites complementary (`38` blind), `180/181` capsid aa identity | `64/2,363 = 2.71%`; `46/24 = 1.92` sites/genome; `180/181 = 99.45%` aa identity | Internally consistent; non-independence & reagent-contamination caveats properly disclosed in Limitations. |

### 4.2 Five Completely Orphaned Method / Input / Output Analyses (Never Reported in Prose or Figures)

1. **Ordinary `tRNA-Thr(GGU)` A37/A38 Adenosine Frequencies (`ev-loops` Inputs & Outputs):**  
   `ev-loops` Inputs lists `500` ordinary tRNA genomes from GTDB R232 (`100 Streptosporangiaceae, 100 other Actinomycetota, and 300 further genomes`), and `ev-loops` Outputs explicitly states: *"and the frequency of adenosine at positions 37 and 38 was recorded for ordinary tRNA-Thr(GGU) genes."* **Not a single number or qualitative statement about A37/A38 frequencies appears anywhere in the conjecture.**
2. **Tyrosine-Like tRNA Bodies Carrying `GGUAA` Loops (`ev-loops` Inputs & `dat4`):**  
   Both `ev-loops` Inputs and `dat4` dedicate an entire data block to four runs (`SRR22500537`, `SRR40431569`, `SRR40431590`, `SRR25077023`) containing *"Soil water, groundwater, and soil viruses with GGUAA loops on tyrosine-like tRNA bodies."* **These tyrosine-like tRNAs are never mentioned once in Summary, Evidence prose, Limitations, Questions, or Figures** — a conspicuous omission because a `GGUAA` loop on a tyrosine-type tRNA body directly tests whether five-base `UUACC` decoding specifies Thr vs Tyr or occurs independently of aminoacyl-tRNA identity!
3. **Candidate Host Gene-End Analysis (`ev-loops` Method):**  
   `ev-loops` Method explicitly states: *"Gene ends in candidate hosts were located by DIAMOND alignment of open reading frames to RefSeq proteomes."* **Zero results from this analysis appear anywhere.**
4. **Public Soil/Peat Proteomics & `246` DNA Libraries Search (`ev-reads` Method):**  
   `ev-reads` Method states: *"Peptides spanning five-base sites were sought in public soil and peat proteomes, and the tRNA gene was sought in 246 DNA libraries from the same locations."* **Zero results are reported anywhere** (not even in Limitations) — likely representing an unreported negative/null proteomics result.
5. **Per-Run Read Counts for Other Carrier & `UUAGC` Viruses (`ev-reads` Inputs & Outputs):**  
   `ev-reads` Outputs states *"Reads with the five-base form or a form of another length were counted for each sequencing run"*, yet quantitative counts are reported only for the 21-kb virus (`174` and `1,051`). **Zero numerical read counts** are given for `SRR27234830`, `DRR1121091`, `SRR35305938`, `57% of SRR11835592`, or the three `UUAGC` viruses (`SRR5215545`, `SRR34877016`, `SRR14194037`).

### 4.3 Additional Internal Consistency, Disclosure & Reproducibility Gaps

- **Lineage-count ambiguity (`21-kb virus` + `21 further lineages` vs `21 of 36`):** `ev-sisters` describes the 21-kb discovery virus (`7` capsid sites, `11–14` total) and then says *"The pattern recurred in **21 further lineages** with the tRNA gene (carriers), where 38 of 40 in-frame copies..."*, whereas Summary, Fig. 1c, and Fig. 2 all state **`21 of 36` lineages** (leaving `15` with no copy to score). Either the 21-kb virus is excluded from the 36-lineage test cohort (giving 22 total carrier lineages with five-base sites), or `"further"` is a prose misstatement; additionally, because `15/36` had no copy to score, both non-five-base copies (`40 − 38 = 2`) must reside inside lineages that also had ≥1 five-base site.
- **Unquantified controls & counterexamples:** Zero numerical counts are reported for (a) `NNACC`/`NNACG` negative-control sequences (*"did not show frameshifts, except near five-base sites"*), (b) Arctic peat five-base sites lacking the tRNA gene across 7 SRA runs, (c) myxobacterial prophage five-base sites across `344` Myxococcaceae genomes, and (d) `UUAGC` sites in 3 viruses lacking the gene.
- **Unexplained partial read subsampling & site overlap:** `ev-reads` Inputs uses `45M of 69M` spots (`64.8%`) of `SRR14194035` and `57%` of `SRR11835592` without explanation; Fig. 4 caption states `(6 of the 39 sites are from this sample)` even though the soil sample has `7` GGUAA sites in the same figure, without explaining the excluded 7th site.
- **Opaque custom software & patent disclosure:** Core assembly, frameshift alignment, tRNA detection, and 31-mer read counting all rely on unpublished `"a custom program"` with no code or parameters provided, and `[disclosure]` notes *"A patent application related to this conjecture has been filed."*

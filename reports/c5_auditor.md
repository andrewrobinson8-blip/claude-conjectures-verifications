# Rigorous Audit Report: Conjecture #5

**Target:** Conjecture #5 (Version 7, Released `2026-12-17T16:18:41Z`): *"Genes of the alga Emiliania huxleyi may carry a modified base mainly on their sense strand"*
**Source files audited:** [`conjecture_5.md`](../data/conjectures/conjecture_5.md), [`conjecture_5.json`](../data/conjectures/conjecture_5.json), and all three published SVG figures ([`figure.svg`](../data/conjectures/c5_svgs/figure.svg), [`ev-pacbio-chart.svg`](../data/conjectures/c5_svgs/ev-pacbio-chart.svg), [`ev-nanopore-chart.svg`](../data/conjectures/c5_svgs/ev-nanopore-chart.svg)).
**Verification scripts & cached outputs:** [`audit_c5.py`](../data/c5/audit_c5.py), [`audit_c5_deep.py`](../data/c5/audit_c5_deep.py), [`audit_c5_verify2.py`](../data/c5/audit_c5_verify2.py), and [`audit_c5_results.json`](../data/c5/audit_c5_results.json).
**Verification sources:** Live APIs from ENA Portal API (`filereport`, `search`, `browser/api/xml`), NCBI E-utilities (`sra`, `bioproject`, `assembly`, `pubmed`, `pmc`), NCBI GEO (`GSM1134616`), NCBI AWS Open Data Registry public SRA bucket (`sra-pub-run-odp.s3.amazonaws.com`), NCMA Bigelow strain catalog (`CCMP1742`, `CCMP2758`), Crossref REST API, Europe PMC REST API, and University of Glasgow Enlighten Theses (`theses.gla.ac.uk/85047/`).

---

## Executive Verdict

Conjecture #5's **published SVG geometry and internal arithmetic are numerically exact**—every bar length, coordinate, point estimate, and interval whisker across all three SVG figures reproduces the text values to within sub-pixel rounding (`≤ 0.05` units), and all 15 bibliographic references correspond to real, accurately summarized works. Furthermore, 39 of 42 cited SRA/ENA/BioProject accessions resolve live on NCBI/ENA with organism, strain, platform, and library metadata matching the conjecture's descriptions (including subtle details such as `ERR2661860` carrying `library_selection = PCR`, `SRP420661` having exactly 18 coral/larval WGBS runs, and `CCMP2758` being a mutant derivative of `CCMP1742`).

However, the audit uncovered **three major issues** (an omitted failed preset statistical threshold, three suppressed/unreachable SRA accessions whose published links return *"No items found"*, and systematic omission of unfavorable analyses and declared `Outputs`), **several moderate traceability/metadata gaps**, and **minor bibliographic/wording errors**:

| Severity | Issue | Location |
|---|---|---|
| **Major (Omitted Failed Preset Test)** | **A preset statistical threshold failed in 2 of 3 estimates and is omitted from `ev-pacbio`.** `ev-pacbio` Method specifies three preset thresholds: (1) `≥3×` native bias, (2) `≤15%` cDNA retention, and (3) **template-strand rate `≤ 1.5×` the cDNA rate**. The prose in `ev-pacbio` never reports the template-to-cDNA ratio. Buried instead in **`ev-nanopore` Limitations** is the disclosure that the template strand *"had about **twice** the PacBio insertion rate of cDNA copies in **two of three estimates**"*—directly failing the preset `≤1.5×` criterion. | `ev-pacbio` Method vs `ev-nanopore` Limitations |
| **Major (Suppressed Accessions & Broken Links)** | **Three `Emiliania` accessions (`SRR28760032`, `SRR28759904`, `SRR28741882`) are absent/suppressed from live NCBI SRA and ENA.** Both live ENA API and NCBI SRA search return `No items found`, breaking the hyperlinks in `dat6`. HTTP HEAD & KAR header inspection on NCBI's official AWS Open Data SRA bucket (`sra-pub-run-odp`) proves they are genuine April 24–25, 2024 archives (`1.86 GB`, `6.20 GB`, `6.38 GB`) that were subsequently suppressed/withdrawn, rendering their organism/strain (`RCC1216`) and library metadata unverifiable via live catalogs. Moreover, `SRR28760032` has zero numbers reported in prose, while `SRR28759904` and `SRR28741882` are never cited anywhere outside `dat6`. | `ev-pacbio` Inputs, `dat6` |
| **Major (Selective Prose Reporting & Missing Outputs)** | **Unfavorable nanopore analyses and declared `Outputs` omitted from prose.** `ev-nanopore` prose reports only **Analysis 1** (`59`, interval `25–88`), omitting **Analysis 2** (labeled *"inconclusive"* in SVG, *"used other sites"* in caption, zero numbers) and **Analysis 3** (`22`, interval `8–35`, **below** the `30` expected minimum—shown only in SVG/caption). Additionally, the `ev-nanopore` heading says *"one of **three** analyses"* whereas the caption says *"one of **two** analyses"*. Across all four evidence blocks, numerous promised `Outputs` (95% CIs for rates/ratios, 7-mer-matched ratios, `RCC1216` numbers, `CTC`/other-`CHH`/intermediate-bin/nucleosome-curve data, all haptophyte/dinoflagellate/glycosyltransferase-line metrics, and candidate glycosyltransferase gene ID) are missing from both prose and figures. | `ev-nanopore`, `ev-pacbio`, `ev-bisulfite`, `ev-relatives` |
| **Moderate (Accession Inventory & Attribution Gaps)** | **Systematic mismatch between `dat1`–`dat8` and `ev-*` Inputs, plus missing/misattributed accessions.** (a) **8 accessions** in `ev-*` Inputs are missing from `dat1`–`dat8` (`SRR28760032`, `ERR15563502`, `ERR15563503`, `DRR1071488`, `DRR670775`, `SRR14361550`, `SRP192127`, `PRJNA644604`). (b) **6 accessions** in `dat1`–`dat8` are never cited in prose/Inputs (`SRR28759904`, `SRR28741882`, and all 4 runs of `dat8` *"Logan RNA contigs"*). (c) `ev-relatives` cites `SRR6123443` for *"S. microadriaticum and Breviolum"*, but `SRR6123443` is exclusively **`Breviolum minutum`** (`Symbiodinium sp. clade B`, `mC_S_minutum_25C`); no *S. microadriaticum* bisulfite run is listed. (d) `PRJNA644604` (35 *Breviolum* Hi-C runs) is listed in `ev-relatives` Inputs without any mention of Hi-C in prose or Method. (e) **Zero reference genome accessions** (or nucleosome-center sources) are disclosed despite reliance on genome alignments, exons, and nucleosome positions. (f) Only 3 of 6 identical-condition Sequel unfractionated Iso-Seq SMRT cells in `SRP350908` (`SC1, SC2, SC4`; omitting `SC3, SC5, SC6`) were used without explanation. | `dat1`–`dat8`, `ev-pacbio`, `ev-bisulfite`, `ev-relatives` |
| **Moderate (Visual Scaling Distortion)** | **`ev-pacbio-chart.svg` Panel (a) plots raw counts (`303` vs `10` = `30.3×`) rather than normalized rates (`157` vs `6.6` per 100k = `23.8×`).** Because the implied sense-strand denominator (`~193,000` exonic C-T sites) is `1.27×` larger than the template-strand denominator (`~151,500`), plotting raw counts visually inflates the strand ratio by `27%` without displaying site counts. | `ev-pacbio-chart.svg` |
| **Minor (Bibliographic & Wording Errors)** | (a) **Ref [4] (`Hammam et al. 2019`) year error:** Official *Nucleic Acids Research* print issue (Vol. 48, Issue 1, pp. 184–199) is **2020** (Jan 10, 2020; Epub was Nov 28, 2019). (b) **Ref [13] (`Luenen et al. 2012`) surname error:** First author is **van Luenen** (`van Luenen et al. 2012`). (c) **`ev-nanopore` Method wording:** States *"error rate at the C"* on each strand, whereas template-strand reads interrogate the complementary **G** (correctly shown in SVG/caption). (d) **Interval type undisclosed** in `ev-nanopore` (`"interval 25–88"`, `"8–35"` — unspecified whether 95% CI or other). (e) **Schematic inconsistency:** `?` sits on the C–T boundary in `figure.svg` (all 3 panels) but centered on `C` in `ev-pacbio-chart.svg` Panel (b). | `refs` [4], [13]; `ev-nanopore`; `ev-pacbio-chart.svg` |

---

## 1. Arithmetic, Statistical, and Internal Consistency Audit

### 1.1 Independent Recomputation of Every Reported Number

| Claim / Comparison | Conjecture Value | Independently Recomputed Value | Status & Notes |
|---|---|---|---|
| Sense vs template exonic C-T A-rich insertion rate (`sum`, Fig. 1b) | `157` vs `6.6` per `100,000`; *"about 24 times"* / *"24-fold"* | `157 / 6.6 = 23.7879×` (rounds to **`24×`**) | **EXACT** |
| Sense vs template raw insertion counts (`ev-pacbio`, Fig. 1b, Fig. 2a) | `n = 303` vs `n = 10` | Count ratio = `303 / 10 = 30.30×`. Implied denominators: sense `= 303 / 0.00157 = 192,994` sites; template `= 10 / 0.000066 = 151,515` sites (denominator ratio = `1.2738×`). | **CONSISTENT** — reveals `1.27×` more covered C-T sites on sense vs template strand |
| Exact Poisson 95% CIs & rate-ratio test (omitted from prose despite `ev-pacbio` `Outputs`) | *(not reported)* | Sense rate 95% Poisson CI: **`139.8–175.7`** per 100k; template rate 95% CI: **`3.16–12.14`** per 100k; exact conditional-binomial rate-ratio 95% CI: **`12.76–50.11×`**, two-sided exact binomial **`P = 6.82 × 10⁻⁶²`**. | **OMITTED FROM PROSE** (listed in `ev-pacbio` Outputs) |
| 162 transcripts covered by native DNA and cDNA (`ev-pacbio`, Fig. 2b) | `62` observed vs `1.2` expected at cDNA rate | Ratio `62 / 1.2 = 51.67×`; cDNA rate is `1.94%` of native sense rate; exact Poisson `P(X ≥ 62 | μ = 1.2) = 7.92 × 10⁻⁸²`. | **ARITHMETIC CONSISTENT** |
| Same-instrument cDNA retention (`ev-pacbio`, `sum`) | `0.7%` (95% CI `−0.1%` to `1.5%`); *"under 1%"* | Symmetric CI (`0.7 ± 0.8%`), consistent with normal/delta-method or bootstrap SE `≈ 0.41%`; crosses zero slightly because excess = `cDNA_sense − cDNA_template` can be slightly negative. | **INTERNALLY CONSISTENT** |
| Bisulfite-resistant CTT rate by strand (`ev-bisulfite`, 3 runs) | Sense `7.8–15.6` vs template `2.5–4.1` per `1,000` | `0.78%–1.56%` (sense) vs `0.25%–0.41%` (template); sense/template ratio `3.12×` (min/min) to `3.80×` (max/max), overall possible span `1.90×–6.24×`. Consistent with pooled `0.4–0.6%` overall CHH in Ref [7] (since CTT/CTC are a minority of CHH trinucleotides). | **CONSISTENT** |
| PacBio stalls by bisulfite resistance & CG control (`ev-bisulfite`, Fig. 1c) | CTT `20–50%` res: `293`; CTT `0–2%` res: `8`; methylated CG: `2` per `1,000` passes | `293 / 8 = 36.6×` higher at resistant vs rarely resistant CTT; `293 / 2 = 146.5×` higher at resistant CTT vs methylated CG. *(Note: `n` of sites/passes and intermediate `2–20%` or `>50%` bins are unreported.)* | **ARITHMETIC CONSISTENT / PARTIALLY REPORTED** |
| Nanopore Analysis 1 error rates & strand difference (`ev-nanopore`, Fig. 3a–b) | Sense: `138` vs `52`; Template: `109` vs `82`; Sense minus template excess: `59` (interval `25–88`) | Sense excess `= 138 − 52 = 86` per 1,000; Template excess `= 109 − 82 = 27` per 1,000; Difference `= 86 − 27 = 59` per 1,000 (**exact**). Asymmetric interval (`59 − 25 = 34` below, `88 − 59 = 29` above), consistent with bootstrap percentile interval. | **EXACT** *(interval type undisclosed)* |
| Nanopore Analysis 3 (`ev-nanopore-chart.svg` & caption ONLY) | `22` (interval `8–35`), expected minimum `≥ 30` | Point estimate `22` falls **below** the `30` expected threshold (`CI 8–35` overlaps `30`, lower half-width `14`, upper `13`). | **OMITTED FROM MAIN PROSE** |

### 1.2 Internal Contradictions, Omitted Preset Tests, and Missing `Outputs`

1. **Undisclosed Failure of Preset Threshold #3 (`ev-pacbio` vs `ev-nanopore`):**
   - `ev-pacbio` Method explicitly defines three preset criteria: *"Preset thresholds were a threefold native bias, at most 15% retention in cDNA, and **a template-strand rate of at most 1.5 times the cDNA rate**."*
   - `ev-pacbio` reports results for thresholds 1 and 2 (`24×` and `0.7%`) but is **completely silent** on threshold 3.
   - Instead, `ev-nanopore` **Limitations** quietly states: *"The template strand could also be marked, because it had **about twice the PacBio insertion rate of cDNA copies in two of three estimates**."*
   - Thus, the third preset threshold (`≤ 1.5×`) **failed in 2 of 3 estimates**, yet this failure is omitted from the PacBio evidence block where the threshold was defined.

2. **Heading vs Caption Contradiction and Selective Prose Reporting in `ev-nanopore`:**
   - `ev-nanopore` heading: *"...favor the sense strand in one of **three** analyses, and more weakly in another."*
   - `ev-nanopore` caption: *"...favor the sense strand in one of **two** analyses, and more weakly in the other."* (followed by *"Analysis 2 used other sites"*).
   - `ev-nanopore` main prose reports **only Analysis 1** (`59`, interval `25–88`) and omits both Analysis 2 (*"inconclusive"*, zero numbers) and Analysis 3 (`22`, `8–35`, failing the `30` expected minimum).

3. **Declared `Outputs` Missing from Prose and Figures:**
   - **`ev-pacbio` Outputs** lists *"Insertions per 100,000 positions on each strand, sense-to-template ratios and the percentage of the excess retained in cDNA, **with 95% intervals**"* — 95% intervals are missing for all rates and all sense-to-template ratios; quantitative values are also missing for the 7-mer-matched comparison and second isolate `RCC1216`.
   - **`ev-bisulfite` Outputs** lists *"Frequency of resistance by strand, context and distance from the nucleosome center, and the stall rate of each group of sites"* — missing quantitative resistance rates for `CTC` and other `CHH`, missing nucleosome-distance profile data (beyond *"about 35 nucleotides past the center"*), missing intermediate resistance bins (`2–20%`, `>50%`), and missing sample sizes (`n`).
   - **`ev-relatives` Outputs** lists *"Strand ratios and preferred motifs by species, bisulfite resistance by strand and genotype, and the deficit of fragment starts"* — missing all numerical values for the 3 haptophytes (*Chrysotila*, *Ochrosphaera*, *Diacronema*), *G. oceanica* fragment-start deficit, *Polarella*, *Cladocopium*, *Breviolum*, *Symbiodinium*, *Durusdinium* bisulfite rates, and intact vs disrupted glycosyltransferase lines (plus no gene identifier/accession for the candidate glycosyltransferase).

---

## 2. Pixel-Level SVG XML Geometry Audit (All 3 SVGs)

All three published SVGs were parsed programmatically from XML to verify every bar width/height, tick scale, plotted point, interval whisker, and schematic element against the prose and captions:

| SVG File | Panel / Element | Axis Geometry & Scale | Plotted Value (SVG XML) | Text / Caption Value | Discrepancy |
|---|---|---|---:|---:|---|
| `figure.svg` | (b) Sense strand (`n = 303`) | `x = 191..335` (`0..160`), `0.9000 px/unit` | `157.000` (`w = 141.3 px`) | `157` | `0.000` (**EXACT**) |
| `figure.svg` | (b) Template control (`n = 10`) | `x = 191..335` (`0..160`), `0.9000 px/unit` | `6.556` (`w = 5.9 px`) | `6.6` | `-0.044` (**EXACT**, 0.1 px round) |
| `figure.svg` | (c) Bisulfite-resistant CTT (`20–50%`) | `x = 584..767` (`0..300`), `0.6100 px/unit` | `292.951` (`w = 178.7 px`) | `293` | `-0.049` (**EXACT**, 0.1 px round) |
| `figure.svg` | (c) Rarely resistant CTT (`0–2%`) | `x = 584..767` (`0..300`), `0.6100 px/unit` | `8.033` (`w = 4.9 px`) | `8` | `+0.033` (**EXACT**, 0.1 px round) |
| `figure.svg` | (c) Methylated CG control | `x = 584..767` (`0..300`), `0.6100 px/unit` | `1.967` (`w = 1.2 px`) | `2` | `-0.033` (**EXACT**, 0.1 px round) |
| `ev-pacbio-chart.svg` | (a) Native sense strand (raw count) | `y = 308..69.88` (`0..300`), `0.79375 px/unit` | `303.005` (`h = 240.51 px`) | `303` | `+0.005` (**EXACT**) |
| `ev-pacbio-chart.svg` | (a) Template control (raw count) | `y = 308..69.88` (`0..300`), `0.79375 px/unit` | `10.003` (`h = 7.94 px`) | `10` | `+0.003` (**EXACT**) |
| `ev-pacbio-chart.svg` | (b) Native sense (162 transcripts) | `y = 394..75.25` (`0..60`), `5.3125 px/unit` | `62.001` (`h = 329.38 px`) | `62` | `+0.001` (**EXACT**) |
| `ev-pacbio-chart.svg` | (b) Amplified cDNA expected (dashed) | `y = 394..75.25` (`0..60`), `5.3125 px/unit` | `1.201` (`h = 6.38 px`) | `1.2` | `+0.001` (**EXACT**) |
| `ev-nanopore-chart.svg` | (a) Sense: Resistant / Control (`C`) | `y = 354..87` (`0..150`), `1.7800 px/unit` | `138.000` / `52.000` (excess `86.000`) | `138` / `52` | `0.000` (**EXACT**) |
| `ev-nanopore-chart.svg` | (a) Template: Opp. res / Opp. ctrl (`G`) | `y = 354..87` (`0..150`), `1.7800 px/unit` | `109.000` / `82.000` (excess `27.000`) | `109` / `82` | `0.000` (**EXACT**) |
| `ev-nanopore-chart.svg` | (b) Analysis 1 point & interval | `x = 606..776` (`0..90`), `1.8889 px/unit` | `58.998` (`[24.999, 87.999]`) | `59` (`25–88`) | `≤ 0.003` (**EXACT**) |
| `ev-nanopore-chart.svg` | (b) Analysis 2 | `y = 222` | Text `"inconclusive"` (no point/CI) | `"used other sites"` (caption) | **SVG-ONLY / NO NUMBERS** |
| `ev-nanopore-chart.svg` | (b) Analysis 3 point & interval | `x = 606..776` (`0..90`), `1.8889 px/unit` | `22.002` (`[7.999, 34.999]`) | `22` (`8–35`) | `≤ 0.003` (**EXACT / OMITTED FROM PROSE**) |
| `ev-nanopore-chart.svg` | (b) Expected minimum dashed line | `x = 662.67` | `30.002` | `30` | `+0.002` (**EXACT / OMITTED FROM PROSE**) |

**Additional SVG Findings:**
- **Zero numerical plotting errors** across all 3 SVGs.
- **Visual exaggeration in `ev-pacbio-chart.svg` Panel (a):** Plots raw insertion counts (`303` vs `10`, height ratio `30.3×`) rather than normalized rates (`157` vs `6.6` per 100k, ratio `23.8×`), inflating the visual asymmetry by `27%` without reporting the unequal site denominators (`~193k` vs `~151.5k`).
- **Missing error bars** on `figure.svg` Panels (b)–(c) and `ev-pacbio-chart.svg` Panels (a)–(b), and **missing `n`** on `figure.svg` Panel (c) and `ev-nanopore-chart.svg`.
- **Minor schematic inconsistency:** In `figure.svg` Panels (a), (b), and (c), the dashed `?` mark is anchored precisely at the **C–T dinucleotide boundary** (`x = 299, 387, 475`; `166`; `542`), faithfully reflecting ambiguity between C and T; in `ev-pacbio-chart.svg` Panel (b), however, `?` is anchored directly to the **center of `C`** (`x = 656`, `C` box `645..667`).

---

## 3. Complete Accession-by-Accession Audit (All 42 Unique Accessions)

Cross-tabulating `dat1`–`dat8` (`34` accessions) against `ev-*` Inputs (`36` accessions) yields **`42` unique accessions**:
- **In both `dat1`–`dat8` and `ev-*` Inputs (`28` accessions)**
- **In `ev-*` Inputs ONLY — missing from `dat1`–`dat8` (`8` accessions):** `DRR1071488`, `DRR670775`, `ERR15563502`, `ERR15563503`, `PRJNA644604`, `SRP192127`, `SRR14361550`, `SRR28760032`
- **In `dat1`–`dat8` ONLY — never cited in prose/Inputs (`6` accessions):** `SRR28741882`, `SRR28759904` (`dat6`), plus all 4 accessions of `dat8` (`SRR24363585`, `SRR29211305`, `SRR29452882`, `SRR33679355`)

### 3.1 *Emiliania huxleyi* (`Gephyrocapsa huxleyi`) Core Datasets

| Accession | Where Listed | Live Database Record (ENA / NCBI) | Audit Status |
|---|---|---|---|
| `SRR19374714` | `dat1`, `ev-pacbio`, `ev-bisulfite` | *E. huxleyi* CCMP1516/AWI1516 (`SRP350908`), PacBio Sequel CLR WGS (`RANDOM`), `706,741` reads, `5.66 Gb` (`SMRT cell 1`, calcified 6h light) | **VERIFIED** |
| `SRR19374713` | `dat1`, `ev-pacbio`, `ev-bisulfite` | *E. huxleyi* CCMP1516/AWI1516 (`SRP350908`), PacBio Sequel CLR WGS (`RANDOM`), `400,318` reads, `3.20 Gb` (`SMRT cell 2`, calcified 6h light) | **VERIFIED** |
| `SRP350908` | `dat2`, `ev-pacbio` | *E. huxleyi* AWI1516 Transcriptome (`78` runs total: `2` Sequel WGS CLR + `24` Sequel FL-cDNA + `52` RS II FL-cDNA). Note: standard 6h-light unfractionated Sequel Iso-Seq has **6 SMRT cells** (`SRR17239045` SC1, `SRR17239044` SC2, `SRR17239082` SC3, `SRR17239054` SC4, `SRR17239066` SC5, `SRR17239065` SC6); only SC1, SC2, SC4 were used without explaining why SC3, SC5, SC6 were omitted. | **VERIFIED / UNDISCLOSED SUBSET** |
| `SRR17239081`, `SRR17239053` | `dat2`, `ev-pacbio` | *E. huxleyi* CCMP1516/AWI1516 (`SRP350908`), PacBio RS II size-fractionated Iso-Seq (`2–3.5 kb`, `819,828` reads / `1.65 Gb`; `5–10 kb`, `284,056` reads / `1.29 Gb`) | **VERIFIED** |
| `SRR17239044`, `SRR17239045`, `SRR17239054` | `dat2`, `ev-pacbio` | *E. huxleyi* CCMP1516/AWI1516 (`SRP350908`), PacBio Sequel unfractionated Iso-Seq cDNA (`SMRT cells 2, 1, 4`; `13.4M`, `17.3M`, `16.2M` reads; `7.36`, `9.48`, `9.81 Gb`) | **VERIFIED** |
| `SRR13590470` | `dat3`, `ev-pacbio` | *E. huxleyi* CCMP3266, PacBio Sequel FL-cDNA (`Oligo-dT`), `336,459` reads, `622.7 Mb` | **VERIFIED** |
| **`SRR28760032`** | `ev-pacbio` Inputs **ONLY** (missing from `dat1`–`dat8`) | **Live NCBI SRA & ENA: `No items found` / `0 runs`.** Official AWS Open Data SRA bucket (`sra-pub-run-odp`) returns HTTP 200 (`1,858,193,589` bytes, `2024-04-24 20:54 GMT`, single-end KAR schema). Real archive, subsequently **suppressed/withdrawn**; organism/strain (`RCC1216`) unverifiable via live APIs; zero numbers reported in prose. | **SUPPRESSED / UNVERIFIABLE METADATA / OMITTED FROM `dat*`** |
| `SRR847299` | `dat6`, `ev-bisulfite` | *E. huxleyi* (`GSM1134616`, strain `CCMP1516`, Huff & Zilberman 2014 `PRJNA201680`), Illumina HiSeq 2000 `Bisulfite-Seq|RANDOM`, `71.7M` reads, `7.17 Gb` | **VERIFIED** |
| `SRR22069859`, `SRR22069864` | `dat6`, `ev-bisulfite` | *E. huxleyi* `CCMP1516` (`RANDOM`, `59.9M` reads, `18.0 Gb`) & calcifying subclone `M217` (`PCR`, `61.7M` reads, `18.5 Gb`), BGISEQ-500 WGBS (`PRJNA894788`, Zhang & Read 2026 [7]) | **VERIFIED** |
| **`SRR28759904`, `SRR28741882`** | `dat6` **ONLY** (never cited in prose/Inputs) | **Live NCBI SRA & ENA: `No items found` / `0 runs` (broken links in `dat6`).** Official AWS Open Data SRA bucket returns HTTP 200 (`6.20 GB`, `2024-04-24 20:25 GMT`; `6.38 GB`, `2024-04-25 05:07 GMT`, paired-end `ALTREAD` KAR schema). Real archives, subsequently **suppressed/withdrawn**; never analyzed or cited in `ev-bisulfite`. | **SUPPRESSED / BROKEN LINKS / UNCITED** |
| `ERR17172024`, `ERR17172025` | `dat7`, `ev-nanopore` | *E. huxleyi* (`G. huxleyi`) `CCMP1742` (`573,450` reads, `1.80 Gb`) & `CCMP2758` (`226,672` reads, `0.93 Gb`), Oxford Nanopore MinION WGS (`RANDOM`), *"after_removing_contaminant_reads"*. NCMA Bigelow confirms `CCMP2758` (`CCMP1742C`, `NEPCC55A`) is a spontaneous alkenone mutant derivative of `CCMP1742` (`NEPCC55A`). | **VERIFIED** |
| `ERR15563502`, `ERR15563503` | `ev-nanopore` Inputs **ONLY** (missing from `dat7`) | Same NIOZ study, unfiltered raw MinION WGS reads of `CCMP1742` (`1,010,807` reads, `2.46 Gb`) & `CCMP2758` (`364,076` reads, `1.08 Gb`). | **VERIFIED / OMITTED FROM `dat7`** |

### 3.2 Comparative Algae, Haptophytes, *Euglena*, Dinoflagellates, and `dat8`

| Accession | Where Listed | Live Database Record (ENA / NCBI) | Audit Status |
|---|---|---|---|
| `DRR1071488` | `ev-relatives` Inputs **ONLY** | *Chrysotila haptonemofera*, PacBio Sequel WGS (`RANDOM`), `9.58M` reads, `85.2 Gb` | **VERIFIED / OMITTED FROM `dat*`** |
| `DRR670775` | `ev-relatives` Inputs **ONLY** | *Ochrosphaera neapolitana*, PacBio Sequel WGS (`RANDOM`), `3.02M` reads, `22.4 Gb` | **VERIFIED / OMITTED FROM `dat*`** |
| `SRR14361550` | `ev-relatives` Inputs **ONLY** | *Diacronema lutheri* NIVA-4/92, PacBio Sequel WGS (`size fractionation`), `1.35M` reads, `17.1 Gb` | **VERIFIED / OMITTED FROM `dat*`** |
| `SRP192127` | `ev-relatives` Inputs **ONLY** | `65` Illumina HiSeq 2500 WGS runs (`807 Gb`) of *E. huxleyi*, *Gephyrocapsa oceanica*, *G. muellerae*, *G. ericsonii*, *G. parvula*, *R. sessilis* | **VERIFIED / OMITTED FROM `dat*`** |
| `DRR669947` | `dat5`, `ev-relatives` | *Euglena gracilis* (ENA leaves `scientific_name` blank, but NCBI SRA `DRX650049`/`DRP012952` explicitly confirms `taxid=3039`, `Euglena gracilis`), PacBio Sequel WGS (`RANDOM`), `5.46M` reads, `66.4 Gb` | **VERIFIED** |
| `ERR2661860` | `dat5`, `ev-relatives` | *Euglena gracilis* (`ERP109500`, Univ. Cambridge), PacBio RS WGS with **`library_selection = PCR`** (ENA reports `0` reads due to native PacBio submission; NCBI SRA confirms **`817,410` spots, `7.01 Gb`**). Matches *"one run labeled as amplified"*. | **VERIFIED** |
| `SRR22800948`, `SRR30560968` | `dat5`, `ev-relatives` | *Euglena gracilis* PacBio Sequel (`23.8M` reads, `35.1 Gb`, `RNA-Seq|Oligo-dT`) & Sequel IIe strain Z (`2.73M` reads, `5.73 Gb`, `FL-cDNA|Oligo-dT`) | **VERIFIED** |
| `ERR9991647` | `dat4`, `ev-relatives` | *Prorocentrum cordatum* CCMP1329, PacBio Sequel II CLR WGS (`size fractionation`), `5.95M` reads, `90.4 Gb` | **VERIFIED** |
| `ERR3569104`, `ERR3569119` | `dat4`, `ev-relatives` | *Polarella glacialis* CCMP1383, PacBio Sequel WGS (`407,925` reads, `2.21 Gb`) & cDNA (`6.31M` reads, `8.47 Gb`) | **VERIFIED** |
| `ERR10032843` | `dat4`, `ev-relatives` | *Cladocopium goreaui* SCF055, PacBio Sequel CLR WGS (`size fractionation`), `897,258` reads, `6.67 Gb` | **VERIFIED** |
| `SRR12273196` | `dat4`, `ev-relatives` | *Symbiodinium microadriaticum* (`GSM4679579`), PacBio Sequel genomic DNA (`777,619` reads, `9.00 Gb`) | **VERIFIED** |
| `SRR29211310` | `dat4`, `ev-relatives` | *Karlodinium veneficum* PLY720, PacBio Sequel II RNA-Seq (`PolyA`), `51.1M` reads, `73.9 Gb` | **VERIFIED** |
| `SRP420661` | `dat6`, `ev-relatives` | *Pocillopora damicornis* (`18` Illumina HiSeq 2500 WGBS runs, `365.9 Gb`), adult genotypes 1–3 + larvae (`29°C`/`32°C`). Matches *"all 18 sequencing runs of symbionts living inside three coral genotypes and their larvae"*. | **VERIFIED** |
| `SRP404913` | `dat6`, `ev-relatives` | *Montipora capitata* coral metagenome (`160` runs total, **`40` NovaSeq 6000 `Bisulfite-Seq|METAGENOMIC|RANDOM PCR`** holobiont methylome runs) | **VERIFIED** |
| `SRP376827` | `dat6`, `ev-relatives` | *Pocillopora damicornis* (`10` Illumina HiSeq 2500 `Bisulfite-Seq` runs, `107.6 Gb`). *(Metadata caveat: ENA lists `library_selection = 5-methylcytidine antibody` despite experiment title stating `whole-genome bisulfite sequencing`.)* | **VERIFIED (METADATA CAVEAT)** |
| `SRR6123443` | `dat6`, `ev-relatives` | **`Symbiodinium sp. clade B`** (`mC_S_minutum_25C` = ***Breviolum minutum***, `GSM2801019`, `PRJNA412800`), Illumina HiSeq 1500 WGBS (`87.0M` reads, `8.78 Gb`). **Does NOT contain *Symbiodinium microadriaticum*!** Study `PRJNA412800` contains only *B. minutum* (`SRR6123443–4`) and *F. kawagutii* (`SRR6123441–2`); *S. microadriaticum* WGBS runs exist in another study (`SRR7123176–SRR7123185`) that was omitted. | **MISATTRIBUTED (*S. microadriaticum* MISSING)** |
| `PRJNA644604` | `ev-relatives` Inputs **ONLY** | *Breviolum minutum* (`35` NextSeq 500 **Hi-C** runs, `444.2 Gb`, `GSM4658994+`). Hi-C is **never mentioned** in `ev-relatives` prose or Method, and `PRJNA644604` is omitted from `dat1`–`dat8`. | **VERIFIED / UNUSED IN PROSE / OMITTED FROM `dat*`** |
| `SRR33679355`, `SRR24363585`, `SRR29211305`, `SRR29452882` | `dat8` **ONLY** (*"Logan RNA contigs"*) | Illumina NovaSeq 6000 RNA-Seq runs of *P. cordatum* (`160.7M` & `22.6M` reads), *K. veneficum* (`26.9M`), and *P. glacialis* (`40.5M`). Real runs, but **never cited or referenced** in any Evidence block's `Data`, `Inputs`, or prose! | **VERIFIED / COMPLETELY UNCITED** |

*(Additional traceability gap: **Zero reference genome assembly accessions**—e.g. `GCA_000372725.1` for E. huxleyi CCMP1516, or assemblies for Euglena, Prorocentrum, Durusdinium, Cladocopium, Breviolum—and **zero source accessions for inferred nucleosome centers** are provided anywhere in the conjecture.)*

---

## 4. Literature Reference Audit (All 15 References)

Every numbered reference was independently verified via Crossref, Europe PMC, PubMed, PMC full-text XML, and/or the primary institutional repository:

| # | Cited Reference | Bibliographic Verification (Crossref / PubMed / Repo) | In-Text & Annotation Accuracy |
|---|---|---|---|
| **1** | Wen et al. 2014, *Genome Biology* (`10.1186/gb-2014-15-3-r49`) | **EXACT** (`PMID 24594098`, `PMC4053808`, Vol. 15, Issue 3, R49, Mar 4, 2014; 21 authors, Lu Wen first) | **EXACT:** PMC4053808 confirms slight but significant transcription-correlated hmC enrichment on the sense strand and mC on the antisense strand in both human and mouse brain. |
| **2** | Krasilnikova 2025, thesis, Univ. of Glasgow (`theses.gla.ac.uk/85047/...`) | **EXACT** (Marija Krasilnikova, PhD thesis 2025, DOI `10.5525/gla.thesis.85047`, PDF HTTP 200; **non-peer-reviewed**) | **SUPPORTED (ABSTRACT PARTIAL):** Thesis abstract confirms strand-specific Nanopore/Tombo modified-base enrichment around coding sequences in *T. brucei*; the specific sense-strand-only & VSG exception resides in Chapter 4 of the full PDF rather than the abstract. |
| **3** | Ponts et al. 2013, *Cell Host & Microbe* (`10.1016/j.chom.2013.11.007`) | **EXACT** (`PMID 24331467`, `PMC3931529`, Vol. 14, Issue 6, pp. 696–706, Dec 2013) | **EXACT:** PMC3931529 confirms asymmetric CHH methylation (78%), hypomethylated core promoters, intraexonic methylation correlating with expression, one functional DNMT (`PfDNMT`), and explicit strand specificity (*"methylations clearly localize on the **template** strand within the gene body"*—opposite strand to *Emiliania*). |
| **4** | **Hammam et al. 2019**, *Nucleic Acids Research* (`10.1093/nar/gkz1093`) | **YEAR ERROR:** Official print publication is **Jan 10, 2020** (Vol. 48, Issue 1, pp. 184–199; `PMID 31777939`, `PMC6943133`, PubMed/EPMC year `2020`); `2019-11-28` was Epub online. | **CONTENT EXACT:** PMC6943133 confirms 5mC at `0.01–0.05%` vs predominant gene-body-enriched 5hmC-like cytosine modification at `0.2–0.4%`, challenging Ref [3]. |
| **5** | Flusberg et al. 2010, *Nature Methods* (`10.1038/nmeth.1459`) | **EXACT** (`PMID 20453866`, `PMC2879396`, Vol. 7, Issue 6, pp. 461–465, Jun 2010) | **EXACT:** Confirms SMRT polymerase kinetics detect N6-mA, 5-mC, and 5-hmC. *(Nuance: Flusberg et al. measured IPD/pulse kinetics, not `≥20 nt` A-rich insertion stalls; citing [5] solely for polymerase sensitivity to modified bases is appropriate.)* |
| **6** | Francino & Ochman 2001, *Mol. Biol. Evol.* (`10.1093/oxfordjournals.molbev.a003888`) | **EXACT** (`PMID 11371605`, Vol. 18, Issue 6, pp. 1147–1150, Jun 2001; M. Pilar Francino & Howard Ochman) | **EXACT:** Confirms 2–3-fold C→T excess on nontranscribed strand of *E. coli*/*Salmonella* genes, untranslated transcribed vs adjacent nontranscribed comparison, attributed to transcription-associated cytosine deamination. |
| **7** | Zhang & Read 2026, *G3: Genes\|Genomes\|Genetics* (`PMC13334186`) | **EXACT** (`PMID 42160072`, `DOI 10.1093/g3journal/jkag076`, Epub May 20, 2026, Issue Jul 2026; X. Zhang & B. Read) | **EXACT:** PMC13334186 Table 1 verbatim reports CHH methylation of `0.4%–0.6%` (`CCMP1516B/C: 0.5%, 0.4%`; `M217A/B/C: 0.6%, 0.6%, 0.5%`), *"CHH sites showed negligible methylation levels across scaffolds and were not analyzed further"*, CpG `~15.5%` (`15.40%–15.88%`), and confirms `CCMP1516` and `M217` are subclones from the same South Pacific isolate (`PRJNA894788`). |
| **8** | Huff & Zilberman 2014, *Cell* (`10.1016/j.cell.2014.01.029`) | **EXACT** (`PMID 24630728`, `PMC3969382`, Vol. 156, Issue 6, pp. 1286–1297, Mar 2014) | **EXACT:** Confirms Dnmt5-catalyzed symmetric CG methylation clustered in nucleosome linkers across diverse Dnmt1-lacking eukaryotes, including *E. huxleyi* CCMP1516 (`SRR847299`). |
| **9** | Xue et al. 2019, *Nature* (`10.1038/s41586-019-1160-0`) | **EXACT** (`PMID 31043749`, `PMC6628258`, Vol. 569, pp. 581–585, May 2019) | **EXACT:** Confirms vitamin-C-derived 5-glyceryl-methylcytosine (5gmC) catalyzed by algal TET homolog CMD1 in *Chlamydomonas reinhardtii*. |
| **10** | Marinov et al. 2024, *Genome Biology* (`10.1186/s13059-024-03261-3`) | **EXACT** (`PMID 38711126`, `PMC11071213`, Vol. 25, Issue 1, May 6, 2024) | **EXACT:** PMC11071213 confirms 5-hmU enrichment over repeats (especially Maverick elements at dinoTAD/gene-array boundaries), anticorrelation with accessibility, and no sequence motif. |
| **11** | Dooijes et al. 2000, *Nucleic Acids Research* (`10.1093/nar/28.16.3017`) | **EXACT** (`PMID 10931915`, `PMC108458`, Vol. 28, Issue 16, pp. 3017–3021, Aug 15, 2000; 6 authors) | **EXACT:** PMC108458 verbatim confirms `~0.2 mole percent` base J in *E. gracilis* nuclear DNA and that most J is non-telomeric. |
| **12** | Donahue et al. 1994, *PNAS* (`10.1073/pnas.91.18.8502`) | **EXACT** (`PMID 8078911`, `PMC44634`, Vol. 91, Issue 18, pp. 8502–8506, Aug 30, 1994) | **EXACT:** Confirms CPD on transcribed strand strongly blocks RNAP II on an adenovirus promoter template, while CPD on nontranscribed strand does not. |
| **13** | **Luenen et al. 2012**, *Cell* (`10.1016/j.cell.2012.07.030`) | **AUTHOR SURNAME ERROR:** First author is **Henri G.A.M. van Luenen** (`van Luenen et al. 2012`, `PMID 22939620`, `PMC3684241`, Vol. 150, Issue 5, pp. 909–921, Aug 2012). | **CONTENT EXACT:** Confirms loss of chromosome-internal base J in *Leishmania* causes massive RNAP II transcriptional readthrough. |
| **14** | Ramiro et al. 2003, *Nature Immunology* (`10.1038/ni920`) | **EXACT** (`PMID 12692548`, Vol. 4, Issue 5, pp. 452–456, May 2003) | **EXACT:** Confirms transcription enhances AID-mediated cytidine deamination on the exposed single-stranded nontemplate (sense) strand in *E. coli*. |
| **15** | Sarmini et al. 2025, *J. Biol. Chem.* (`10.1016/j.jbc.2025.108459`) | **EXACT** (`PMID 40157541`, `PMC12051148`, Vol. 301, Issue 5, `108459`, May 2025) | **EXACT:** PMC12051148 confirms three of four synthetic N2-dGuo adducts blocked transcription strand-specifically and required TC-NER proteins CSA (`ERCC8`) and CSB (`ERCC6`). |

---

## 5. Summary of Actionable Audit Recommendations

1. **Disclose the failed preset threshold (`template / cDNA ≤ 1.5×`) transparently inside `ev-pacbio`**, providing the exact point estimates and 95% CIs for all three estimates (rather than relegating *"about twice"* to `ev-nanopore` Limitations).
2. **Reconcile `ev-nanopore` prose, heading, and figure caption**: state all three analyses (`Analysis 1`, `Analysis 2`, `Analysis 3`) with their exact quantitative results, interval definitions (e.g., 95% bootstrap CI), and why Analysis 2 was inconclusive and Analysis 3 fell below the `30` expected minimum.
3. **Resolve suppressed/missing/uncited accessions**: flag or replace the three suppressed SRA runs (`SRR28760032`, `SRR28759904`, `SRR28741882`); synchronize `dat1`–`dat8` with `ev-*` Inputs (adding the 8 missing accessions and either citing or removing `dat8` and `PRJNA644604`); add the missing *S. microadriaticum* bisulfite accession(s) and all reference genome / nucleosome-map accessions; and disclose why 3 of 6 matching Sequel cDNA SMRT cells in `SRP350908` were excluded.
4. **Report the declared `Outputs`** (95% CIs for PacBio rates/ratios, 7-mer-matched ratios, `RCC1216` numbers, bisulfite `CTC`/other-`CHH`/nucleosome-curve/bin sample sizes, comparative algal ratios, and the candidate glycosyltransferase gene ID) and consider plotting normalized rates rather than raw counts in `ev-pacbio-chart.svg` Panel (a).
5. **Fix minor bibliographic and wording slips**: update Ref [4] year to `2020`, Ref [13] surname to `van Luenen et al. 2012`, `ev-nanopore` Method (*"at the C / opposite G"*), and `ev-pacbio-chart.svg` `?` alignment.

# Rigorous Audit Report: Conjecture #27

**Target:** Conjecture #27 (Version 1, Released `2026-12-17T16:19:00Z`): *"A wastewater phage may replace both adenine and thymine in its DNA with modified bases"*
**Source files audited:** [`conjecture_27.md`](../data/conjectures/conjecture_27.md), [`conjecture_27.json`](../data/conjectures/conjecture_27.json), and all three published SVG figures ([`figure.svg`](../data/conjectures/c27_svgs/figure.svg), [`ev-cuts-chart.svg`](../data/conjectures/c27_svgs/ev-cuts-chart.svg), [`ev-operon-chart.svg`](../data/conjectures/c27_svgs/ev-operon-chart.svg)).
**Verification scripts & cached outputs:** [`audit_c27.py`](../data/c27/audit_c27.py), [`audit_c27_deep.py`](../data/c27/audit_c27_deep.py), [`audit_c27_results.json`](../data/c27/audit_c27_results.json), and [`audit_c27_deep_results.json`](../data/c27/audit_c27_deep_results.json).
**Verification sources:** Live APIs from Crossref REST API, Europe PMC REST API, NCBI E-utilities (`pubmed`, `pmc` full-text XML, `sra`, `bioproject`, `protein`), ENA Portal API (`filereport`, `browser/api/xml`), RCSB PDB REST API (`entry`, `polymer_entity`), and InterPro/Pfam REST API.

---

## Executive Verdict

Conjecture #27's **bibliographic references, live database accessions, published SVG bar geometry, chemical structure diagrams, and internal arithmetic are all clean and accurately rendered**: every one of the 10 numbered references resolves live with verified full-text citation fidelity; all 35 unique database accessions (22 SRA/ENA runs, 7 BioProjects/studies, 4 RCSB PDB structures, 2 Pfam profiles) resolve live with zero suppressed/broken links; and every single plotted bar across all three SVGs matches its prose/caption value to within sub-pixel rounding (`≤ 0.02%` / `≤ 0.0004` weight / `0.00` bits), with chemically exact Watson–Crick structures for 2-aminoadenine (Z) and 5-hydroxymethyluracil (hmU).

However, the audit uncovered **three major analytical/reporting deficiencies**, **several moderate reproducibility and accession-traceability gaps**, and **minor bibliographic/chart-completeness issues**:

| Severity | Issue | Location |
|---|---|---|
| **Major (Failed & Unreported Pre-Specified Tests/Thresholds)** | **Multiple pre-specified predictions and thresholds either failed outright or have zero reported results.** (1) `ev-census` pre-specified *"at least five [IMG/VR] genomes"* carrying both genes and *"further double replacements (Z with hmU, or with a modified C or G)"*: **zero (`0`)** co-occurring genomes were found in `10,697,916` IMG/VR v4.1 contigs or 4 other databases, and zero results are reported for Z + modified C/G. (2) `ev-cuts` pre-specified *"the test of the Brazilian library"* (`ERR16981134`, `PRJEB111150`) and cutoffs (`≤ 0.25` for SP10 alongside hmU; `≥ 0.5` for Z and hmU in uncorrected fits), yet **zero results** are reported for any of these three pre-specified tests. (3) `ev-operon` pre-specified `weight < 0.3` as low hmU signal, and `Limitations` discloses **6 of 8 (75%)** genomes encoding a related synthase (without PurZ) showed low hmU signal (`< 0.3`), weakening the enzymatic assignment. (4) Buried in **`ev-census` Limitations**—never disclosed in `ev-operon`—is that **even this wastewater phage's own synthase appears to lack one required catalytic/diagnostic residue** (`Asp143` or `Asn177`, *E. coli* numbering). | `ev-cuts` Method, `ev-operon` Method/Limitations, `ev-census` Method/Limitations |
| **Major ("Phantom Inputs" & Omitted Declared `Outputs`)** | **Six entire input groups (11 cited accessions) and most declared `Outputs` have zero reported results in prose or figures.** Zero results are reported anywhere for: (a) WGA non-Tn5 control `ERR12949664` (`dat4`), (b) Brazilian non-Tn5 DNBSEQ-G400 `ERR16981134` & sister T-reference runs `ERR16981118`, `ERR16981121` (`dat4`), (c) German sludge digester second species `SRR11235434` *"and four other libraries"* (`dat6`), (d) fish-gut chimera positive control `SRR25891146` (`dat7`), (e) dinoflagellate *Amphidinium carterae* `SRR14100002` (`dat9`, natural hmU benchmark), (f) Dutch biogas fermenter second species `ERR14964779` (`dat6`) & ViI-like phages (`ev-operon`), and (g) **all four PDB crystal structures in `dat10` (`5JNH`, `5B6E`, `6AUJ`, `1W2Y`)**—whose 3D structural modeling/comparisons are never even mentioned in `ev-operon` prose, Method, or Outputs (notably, `5JNH`/`5B6E` are **CMP 5-hydroxymethylase MilA**, an **hmC** synthase, not an hmU synthase). Declared `Outputs` are likewise missing Z weights for 4 of 6 datasets, % explained for 5 of 6 datasets, all 15 window AT/TT excess values, all mixture/paired-cut fit metrics, and all active-site residues/operon coordinates. | `dat4`, `dat6`, `dat7`, `dat9`, `dat10`; `ev-cuts`, `ev-windows`, `ev-operon` |
| **Major (Selective Prose Reporting & Internal Tension)** | **(a) `ev-operon` prose omits SPO1's weak `58`-bit score:** Prose reports only *"two known or likely hmU synthases (`142` and `181` bits)"* vs thymidylate synthases (`21–52` bits), omitting the third reference bar plotted in `ev-operon-chart.svg` Panel (b) and caption: canonical 100%-hmU phage **SPO1 = `58` bits** (only `6` bits above the `52`-bit thymidylate synthase control). Meanwhile, the highest-scoring reference (`nACB2`, `181` bits, GenBank `WAW11718.1`) is an *Ackermannviridae* phage annotated only as `"thymidylate synthase"` whose DNA modifications are chemically unconfirmed. **(b) Unreconciled tension on second Indian study (`PRJEB81436`):** `ev-cuts-chart.svg` Panel (b) plots `PRJEB81436` at **`0.80`** hmU weight, whereas `ev-cuts` Limitations states *"In one analysis of a second Indian study, adding hmU to Z barely improved the fit"*—with zero Z weights or fit numbers reported to explain the discrepancy. **(c) `ev-census` profile cutoff bias:** The `180`-bit hmU-synthase profile cutoff sits 1 bit below this phage's own highest pairwise score (`181` bits), and the diagnostic-residue search (`Asp143` + `Asn177`) would miss this very phage. | `ev-operon` prose vs caption/SVG; `ev-cuts` Limitations vs Fig. 2b; `ev-census` Method/Limitations |
| **Moderate (Reproducibility, Run Selection & Traceability Gaps)** | **(a) Undisclosed run subsets inside massive projects:** `PRJNA1415085` has **`447`** runs (specific `12` Indian runs undisclosed); `PRJEB81436` has **`684`** runs (`387` metagenomes + `297` bacterial isolates; `464` WGS + `220` AMPLICON — specific runs undisclosed); `PRJNA524094` has **`554`** runs (`60` sludge digester runs — *"four other libraries"* undisclosed). **(b) Undisclosed third replicate in New Zealand (`PRJEB87631`):** `ERR14847233` (`W3_1`, `SAMEA117959871`) and `ERR14847235` (`W3_3`, `SAMEA117959873`) are two distinct BioSamples from three `T0_Primary_W3_*` replicates, silently omitting `ERR14847234` (`W3_2`, `SAMEA117959872`). **(c) Cross-inventory mismatches & missing sequence/control accessions:** 8 accessions appear only in `dat*` (`5JNH`, `5B6E`, `6AUJ`, `1W2Y`, `PRJNA1091428`, `SRR23373753`, `SRR23373810`, `SRR23373833`); `ev-windows` omits Kampala from Inputs despite citing *"five laboratories"*; `SRR37020607` (`dat5` Z reference) is actually a run from `PRJNA1415085` (`dat3`, Mumbai: Malad), undisclosed in `dat5`; and zero accessions/sequences are provided for the assembled `225,747`-bp phage genome, the 4 environmental T-substitute relatives (`phiR1-37`, `SP10`, `ViI`, `M6`), the 39 PurZ contigs, the nanopore Z-phage control, the 8 related-synthase genomes, or reference proteins. **(d) Library prep metadata:** Only `12` of `23` purported Tn5/Illumina accessions explicitly document Tn5/Nextera/tagmentation in SRA/ENA XML; `11` (including `ERR14847235`, `ERR14847233`, `SRR26638712`, `SRR19546428`, `SRR11235434`) have blank or generic boilerplate library-prep XML. | `dat1`–`dat10`; `ev-cuts`, `ev-windows`, `ev-operon` Inputs |
| **Minor (Bibliographic Date & Chart Completeness)** | (a) **Ref [4] (`Yang et al. 2026`, NAR `PMC13820954`) date vs cutoff:** Published **Nov 23, 2026** (online Dec 1, 2026), post-dating the claimed **Oct 24, 2026** literature-search cutoff in `ev-census` Method (explained by its Oct 23, 2025 bioRxiv preprint `10.1101/2025.10.22.683976`, subsequently updated to the NAR publication). (b) **Zero error bars or per-library cut counts (`n`)** appear on any bar in `figure.svg` (b–c), `ev-cuts-chart.svg` (a–b), or `ev-operon-chart.svg` (b). (c) **Nanopore check (`SRR31851543`)** rests on only `23` reads with no C/G baseline misread rates, base counts, or CIs. | `refs` [4]; all 3 SVGs; `ev-cuts` prose |

---

## 1. Arithmetic, Statistical, and Internal Consistency Audit

### 1.1 Independent Recomputation of Every Reported Number

| Claim / Comparison | Conjecture Value | Independently Recomputed Value | Status & Notes |
|---|---|---|---|
| Genome size & 15-kb windowing (`ev-windows`) | `225,747 bp`, `15-kb` windows, `15` windows | `225,747 / 15,000 = 15.0498` windows (remainder `747 bp`, or `15,049.8 bp/window` if split equally into 15) | **EXACT / CONSISTENT** |
| Cut counts: India & New Zealand (`ev-cuts`, `ev-windows`) | India (12 samples): `28,853`; NZ: `8,159` (`ERR14847235`) & `3,720` (`ERR14847233`) | NZ total `= 11,879` cuts (`ERR14847235 / ERR14847233 = 2.193×`, vs read-count ratio `254.1M / 192.0M = 1.323×`). Mean cuts/window: NZ deep `= 543.9`, India pooled `= 1,923.5`; India mean/sample `= 2,404.4`. | **CONSISTENT** *(cut counts missing for Kampala 1 & 2, Philippines, India 2)* |
| Cut pattern % explained (`sum`, Fig. 1b, `ev-cuts`, Fig. 2a) | Z + hmU `94%` (`86%` cultured refs); Z alone `59%`; hmU alone `47%`; Z + other T `61–74%` | Sum of single-base models `= 59% + 47% = 106%` (mild collinearity/overlap of `12` percentage points vs `94%`, consistent with `ev-cuts` note that loss of Tn5 preference mimics both bases). Incremental gain of hmU over Z alone `= +35` pp; gain over best alternative T substitute `= +20` pp (`94% vs 74%`). | **INTERNALLY CONSISTENT** *(individual % for `phiR1-37`, `SP10`, `ViI`, `M6` not reported)* |
| India & NZ pattern weights vs 50:50 mix & controls (`ev-cuts`, `ev-windows`, Fig. 1c, Fig. 2b) | India: Z `0.90`, hmU `0.84`; NZ: Z `0.96`, hmU `1.07`; 6-dataset hmU: `0.84, 0.80, 0.86, 1.07, 1.00, 0.92`; Mix expected `≈0.5` each; Control max: Z `0.36` (`0.09` excl. Z contig; `≤0.13` other libs), hmU `0.14` | Sum of weights: India `= 1.74`, NZ `= 2.03` (vs `1.00` expected under an additive 50:50 mixture). Across 6 datasets, hmU mean `= 0.915` (`SD = 0.103`, range `0.80–1.07`), `5.71×` to `7.64×` above max control (`0.14`). India Z (`0.90`) is `2.50×` raw max control (`0.36`) and `6.92×` clean control max (`0.13`). | **ARITHMETIC CONSISTENT** *(Z weights omitted for 4 of 6 datasets)* |
| Nanopore sewage misread rates (`ev-cuts`, `SRR31851543`) | `23` reads: A misread `17%`, T misread `4%` | `A / T` misread ratio `= 4.25×`. Without total aligned A/T base counts or C/G baseline misread rates, binomial CIs/p-values cannot be recomputed. | **UNDER-REPORTED** *(no base counts, C/G controls, or CIs)* |
| Operon & gene spacing (`ev-operon`, Fig. 3a) | `17-kb` operon; PurZ and likely hmU synthase `5.4 kb` center-to-center (`4.3-kb` gap) | `(L_PurZ + L_hmU) / 2 = 5.4 − 4.3 = 1.1 kb` → combined length `≈ 2.2 kb` (typical for bacterial/phage PurZ `~1.1–1.3 kb` + ThyA/hmU synthase `~0.9–1.1 kb`; e.g., `nACB2` `WAW11718.1` is `370 aa = 1,113 bp`). | **BIOLOGICALLY & ARITHMETICALLY CONSISTENT** |
| Synthase alignment bit scores (`ev-operon`, Fig. 3b) | `nACB2`: `181`, `ΦW-14`: `142`, `SPO1`: `58`; Thymidylate synthases (control): `21–52` | Ratios vs `52`-bit control max: `nACB2 = 3.48×`, `ΦW-14 = 2.73×`, **`SPO1 = 1.12×` (`+6` bits)**. | **CONSISTENT — SPO1 OMITTED FROM PROSE** |
| Related-synthase genomes without PurZ (`ev-operon` Limitations) | `6` of `8` genomes showed low hmU weight (`< 0.3`) | `6 / 8 = 75.0%` failed the `≥ 0.3` hmU cut-pattern criterion (only `25.0%` showed `≥ 0.3`). | **NEGATIVE RESULT / NO ACCESSIONS OR WEIGHTS** |
| Global detection census (`ev-census`) | `278` sequencing runs from `63` projects; `221` from wastewater | `221 / 278 = 79.50%` wastewater (`57` non-wastewater runs, `20.50%`); mean `4.41` runs/project. | **CONSISTENT** |
| IMG/VR v4.1 co-occurrence (`ev-census`) | `10,697,916` sequences (`≥ 5 kb`): PurZ `2,998`, hmU synthase `5,410`, overlap `0` (predicted `≥ 5`) | PurZ prevalence `= 0.0280%`; hmU synthase prevalence `= 0.0506%`. Under statistical independence, expected overlap `= 2,998 × 5,410 / 10,697,916 = 1.516` contigs; exact hypergeometric `P(overlap = 0) = 0.2194` (not statistically depleted relative to independence, but fails the `≥ 5` preset prediction). | **PRESET PREDICTION FAILED (`0` vs `≥5`)** |

### 1.2 Failed/Unreported Preset Criteria, Internal Tensions, and Missing `Outputs`

1. **Pre-Specified Predictions & Thresholds — Complete Scorecard:**

| Evidence Block | Pre-Specified Criterion (from `Method`) | Reported Result | Audit Verdict |
|---|---|---|---|
| `ev-cuts` | Comparison of substitutes for T (`phiR1-37`, `SP10`, `ViI`, `M6`) | Range `61–74%` vs `94%` for hmU | **PARTIALLY REPORTED** (individual scores & identity of `74%` phage omitted) |
| `ev-cuts` | Test of the Brazilian non-Tn5 library (`ERR16981134`, `PRJEB111150`) | *(none reported anywhere)* | **COMPLETELY OMITTED** |
| `ev-cuts` | Expected weight `≤ 0.25` for SP10 alongside hmU | *(none reported anywhere)* | **COMPLETELY OMITTED** |
| `ev-cuts` | Expected weights `≥ 0.5` for Z and hmU in **uncorrected** fits | *(only corrected weights clearly reported; uncorrected weights omitted)* | **COMPLETELY OMITTED** |
| `ev-windows` | 15-kb window test along `225,747`-bp genome | All 15 windows show both patterns; NZ `r = 0.84–0.94` | **PASSED / PARTIALLY REPORTED** (AT/TT excesses & Indian `r` omitted) |
| `ev-operon` | PurZ signature serine & resemblance to hmU synthases | PurZ Ser present; synthase `181`/`142`/`58` vs `21–52` bits | **MIXED** (SPO1 `58` bits omitted from prose; missing catalytic residue buried in `ev-census`) |
| `ev-operon` | Related-synthase genomes scored for hmU cut pattern (`< 0.3` = low) | **6 of 8 (75%)** scored low (`< 0.3`) | **FAILED IN 75% OF TEST GENOMES** (weights & accessions omitted) |
| `ev-census` | At least **5** IMG/VR genomes carrying both PurZ and hmU synthase | **0** found in `10,697,916` IMG/VR sequences | **FAILED OUTRIGHT (`0` vs `≥5`)** |
| `ev-census` | Further double replacements (Z with hmU, or with modified **C or G**) | *"related species and further lineages"* in metagenomes; **zero** mention of modified C or G | **PARTIALLY OMITTED** (Z + modified C/G completely unreported) |

2. **Buried Active-Site Defect (`ev-operon` vs `ev-census`):**
   - `ev-operon` argues that bit scores (`181`, `142` bits) favor an hmU synthase role and lists *"active-site residues"* under `Outputs`, yet never reports a single active-site residue of the synthase (only PurZ's serine).
   - Instead, `ev-census` Limitations quietly discloses: *"Searching by diagnostic residues could have missed genomes, because **even this phage's synthase appears to lack one required residue**"* (referring to `Asp143` or `Asn177`, *E. coli* ThyA numbering, specified in `ev-census` Method). Withholding this missing catalytic/diagnostic residue from `ev-operon` materially overstates the enzymatic evidence.

3. **Selective Prose Omission of SPO1 (`ev-operon`):**
   - `ev-operon` prose states *"it scored higher against **two** known or likely hmU synthases (`142` and `181` bits) than against thymidylate synthases (`21–52` bits; Fig. 3b)"*, omitting the third reference plotted in `ev-operon-chart.svg` Panel (b) and caption: *Bacillus* phage **SPO1 (`58` bits)**—barely `6` bits above the `52`-bit thymidylate synthase control.
   - Crucially, SPO1 is the *only* one of the three reference phages chemically confirmed to carry simple unmodified hmU (`100%` of T); `ΦW-14` (`142` bits) hypermodifies `~50%` of T to α-putrescinylthymine via hmU, and `nACB2` (`181` bits, GenBank `WAW11718.1`, 370 aa) is an *Acinetobacter* *Ackermannviridae* phage whose protein is annotated only as `"thymidylate synthase"` and whose DNA base chemistry has not been experimentally verified.

4. **Unreconciled Tension on Second Indian Study (`PRJEB81436`):**
   - `ev-cuts-chart.svg` Panel (b) plots `second Indian study` with a strong hmU weight of **`0.80`**, whereas `ev-cuts` Limitations states *"In one analysis of a second Indian study, **adding hmU to Z barely improved the fit**."* No Z weight, % explained, or explanation of how the two analyses differed is provided.

5. **Declared `Outputs` Missing Across All Blocks:**
   - **`ev-cuts` Outputs** promises *"Z and hmU weights for each library and contig, with a correlation or a percentage explained for each fit"* → missing Z weights for 4 of 6 datasets (`PRJEB81436`, `SRR26638712`, `SRR28434172`, `SRR28434171`), missing % explained for 5 of 6 datasets, missing all contig-level weights, missing all uncorrected fit numbers, and zero numbers for `ERR12949664`, `ERR16981134`, and `SRR11235434`.
   - **`ev-windows` Outputs** promises *"A correlation and the excess of cuts near AT and TT for each window, and Z and hmU weights for each library"* → missing all numerical AT and TT excess values, missing all 15 Indian window correlations, missing all mixture-fit (free vs fixed weights) and paired-cut statistics (including the Philippine discrepancy where one method favored a mixture), and zero numbers for `SRR25891146` and `SRR14100002`.
   - **`ev-operon` Outputs** promises *"The closest homologs, bit scores, active-site residues, and operon position of each gene"* → missing all homolog/bit-score/coordinate/active-site data for PurZ, the DNA polymerase, the dUTPase-like enzyme, `ERR14964779`, `ViI`-like phages, and the 4 PDB structures in `dat10`.

---

## 2. Pixel-Level SVG XML Geometry Audit (All 3 SVGs)

Every bar, axis tick, reference line, schematic element, and chemical bond across all three published SVGs was parsed programmatically from raw XML (`data/c27/audit_c27.py`, `audit_c27_deep.py`):

| SVG File | Panel / Element | Axis Geometry & Scale | Plotted Value (SVG XML) | Text / Caption Value | Discrepancy |
|---|---|---|---:|---:|---|
| `figure.svg` | (b) `Z + hmU` | `x = 169..369` (`0..100%`), `2.000 px/%` | `94.000%` (`w = 188.0 px`) | `94%` | `0.000%` (**EXACT**) |
| `figure.svg` | (b) `Z alone` | `x = 169..369` (`0..100%`), `2.000 px/%` | `59.000%` (`w = 118.0 px`) | `59%` | `0.000%` (**EXACT**) |
| `figure.svg` | (b) `hmU alone` | `x = 169..369` (`0..100%`), `2.000 px/%` | `47.000%` (`w = 94.0 px`) | `47%` | `0.000%` (**EXACT**) |
| `figure.svg` | (b) `Z + other` (best of 4) | `x = 169..369` (`0..100%`), `2.000 px/%` | `74.000%` (`w = 148.0 px`) | `74%` | `0.000%` (**EXACT**) |
| `figure.svg` | (c) Wastewater phage `Z` | `y = 574..440` (`0..1.0`), `134.0 px/unit` | `0.9000` (`h = 120.6 px`) | `0.90` | `0.0000` (**EXACT**) |
| `figure.svg` | (c) Wastewater phage `hmU` | `y = 574..440` (`0..1.0`), `134.0 px/unit` | `0.8403` (`h = 112.6 px`) | `0.84` | `+0.0003` (**EXACT**, 0.1 px round) |
| `figure.svg` | (c) Mix (expected) `Z`, `hmU` (dashed) | `y = 574..440` (`0..1.0`), `134.0 px/unit` | `0.5000`, `0.5000` (`h = 67.0 px`) | `≈0.5` | `0.0000` (**EXACT**) |
| `figure.svg` | (c) Control (max) `Z` | `y = 574..440` (`0..1.0`), `134.0 px/unit` | `0.3597` (`h = 48.2 px`) | `0.36` | `-0.0003` (**EXACT**, 0.1 px round) |
| `figure.svg` | (c) Control (max) `hmU` | `y = 574..440` (`0..1.0`), `134.0 px/unit` | `0.1403` (`h = 18.8 px`) | `0.14` | `+0.0003` (**EXACT**, 0.1 px round) |
| `figure.svg` | (c) Reference phages line | `y = 440.0` | `1.0000` | `1` | `0.0000` (**EXACT**) |
| `ev-cuts-chart.svg` | (a) `hmU alone` | `x = 194..386` (`0..100%`), `1.920 px/%` | `46.979%` (`w = 90.2 px`) | `47%` | `-0.021%` (**EXACT**, 0.1 px round) |
| `ev-cuts-chart.svg` | (a) `Z alone` | `x = 194..386` (`0..100%`), `1.920 px/%` | `59.010%` (`w = 113.3 px`) | `59%` | `+0.010%` (**EXACT**, 0.1 px round) |
| `ev-cuts-chart.svg` | (a) `Z + other T substitute` | `x = 194..386` (`0..100%`), `1.920 px/%` | `74.010%` (`w = 142.1 px`) | `74%` | `+0.010%` (**EXACT**, 0.1 px round) |
| `ev-cuts-chart.svg` | (a) `Z + hmU` | `x = 194..386` (`0..100%`), `1.920 px/%` | `94.010%` (`w = 180.5 px`) | `94%` | `+0.010%` (**EXACT**, 0.1 px round) |
| `ev-cuts-chart.svg` | (b) `India, 12 samples` | `x = 582..758` (`0..1.0`), `176.0 px/unit` | `0.8398` (`w = 147.8 px`) | `0.84` | `-0.0002` (**EXACT**) |
| `ev-cuts-chart.svg` | (b) `second Indian study` | `x = 582..758` (`0..1.0`), `176.0 px/unit` | `0.8000` (`w = 140.8 px`) | `0.80` | `0.0000` (**EXACT**) |
| `ev-cuts-chart.svg` | (b) `Philippines` | `x = 582..758` (`0..1.0`), `176.0 px/unit` | `0.8602` (`w = 151.4 px`) | `0.86` | `+0.0002` (**EXACT**) |
| `ev-cuts-chart.svg` | (b) `New Zealand` | `x = 582..758` (`0..1.0`), `176.0 px/unit` | `1.0699` (`w = 188.3 px`) | `1.07` | `-0.0001` (**EXACT**) |
| `ev-cuts-chart.svg` | (b) `Africa, Kampala 1` | `x = 582..758` (`0..1.0`), `176.0 px/unit` | `1.0000` (`w = 176.0 px`) | `1.00` | `0.0000` (**EXACT**) |
| `ev-cuts-chart.svg` | (b) `Africa, Kampala 2` | `x = 582..758` (`0..1.0`), `176.0 px/unit` | `0.9199` (`w = 161.9 px`) | `0.92` | `-0.0001` (**EXACT**) |
| `ev-cuts-chart.svg` | (b) `Control DNA (highest value)` | `x = 582..758` (`0..1.0`), `176.0 px/unit` | `0.1398` (`w = 24.6 px`) | `0.14` | `-0.0002` (**EXACT**) |
| `ev-operon-chart.svg` | (b) `Phage nACB2` | `x = 540..768` (`0..200 bits`), `1.140 px/bit` | `181.000` (`w = 206.34 px`) | `181` | `0.000` (**EXACT**) |
| `ev-operon-chart.svg` | (b) `Phage ΦW-14` | `x = 540..768` (`0..200 bits`), `1.140 px/bit` | `142.000` (`w = 161.88 px`) | `142` | `0.000` (**EXACT**) |
| `ev-operon-chart.svg` | (b) `Phage SPO1` | `x = 540..768` (`0..200 bits`), `1.140 px/bit` | `58.000` (`w = 66.12 px`) | `58` *(caption/SVG only)* | `0.000` (**EXACT — OMITTED FROM PROSE**) |
| `ev-operon-chart.svg` | (b) `Thymidylate synthases (control, highest)` | `x = 540..768` (`0..200 bits`), `1.140 px/bit` | `52.000` (`w = 59.28 px`) | `52` | `0.000` (**EXACT**) |

**Additional SVG Geometry, Chemical & Content Findings:**
- **Zero numerical plotting errors** across all 25 data elements in the 3 SVGs.
- **Chemical structures verified exact:** In `figure.svg` Panel (a), hydrogen-bond dot rows match chemistry (`Most cells A–T`: 2 rows at `y = 93.2, 114.0`; `Phage S-2L Z–T`: 3 rows at `y = 93.2, 114.0, 137.2`; `Phage SP8 A–hmU`: 2 rows at `y = 93.2, 114.0`; `Proposed Z–hmU`: 3 rows at `y = 213.9, 270.0, 326.1`). All purine/pyrimidine ring nitrogens (`N1, N3, N7, N9` in Z; `N1, N3` in hmU), conjugated double bonds (`N1=C6, C2=N3, C4=C5, N7=C8` in Z; `C5=C6, C2=O, C4=O` in hmU), C2-`NH₂`, C6-`NH₂`, and C5-`CH₂OH` substituents are chemically exact in both `figure.svg` and `ev-operon-chart.svg`.
- **Operon schematic scaling (`ev-operon-chart.svg` Panel a):** The `17-kb operon` bracket spans `364 px` (`x = 20..384`), with `PurZ` `74.76 px`, the `4.3-kb gap` `115.62 px` (`31.8%` of bracket vs `4.3/17 = 25.3%` true scale), and `Likely hmU synthase` `106.0 px`. The caption explicitly and appropriately warns: *"Gene order, sizes, and placement are arbitrary."*
- **SVG-only / caption-only data omitted from main prose:**
  1. `ev-operon-chart.svg` Panel (b): **Phage SPO1 = `58` bits** is omitted from `ev-operon` main prose (which mentions only `142` and `181` bits).
  2. `ev-cuts-chart.svg` Panel (b): Individual hmU weights for 4 of 6 datasets (`second Indian study 0.80`, `Philippines 0.86`, `Kampala 1 1.00`, `Kampala 2 0.92`) appear in the SVG and caption but are omitted from `ev-cuts` main prose.
- **Missing uncertainty indicators & `n`:** Zero error bars, CIs, or per-dataset cut counts (`n`) are plotted on any bar in `figure.svg` (b–c) or `ev-cuts-chart.svg` (b). Notice `figure.svg` Panel (c) plots the **conservative raw** control Z maximum (`0.36`, before excluding the Z-phage control contig in NZ), which is transparent.

---

## 3. Complete Accession-by-Accession Audit (All 35 Unique Accessions)

Cross-tabulating `dat1`–`dat10` (`33` accessions) against `ev-*` Inputs/Methods (`27` accessions) yields **`35` unique accessions**:
- **In both `dat*` and `ev-*` (`25` accessions)**
- **In `dat*` ONLY — never cited in any `ev-*` block (`8` accessions):** `5JNH`, `5B6E`, `6AUJ`, `1W2Y` (`dat10`), `PRJNA1091428` (`dat2`), `SRR23373753`, `SRR23373810`, `SRR23373833` (`dat5`)
- **In `ev-*` ONLY — missing from `dat*` (`2` accessions):** `PF00709`, `PF00303` (`ev-census`)

### 3.1 Core Wastewater & Environmental Test Libraries (`dat1`–`dat3`, `dat6`, `dat8`)

| Accession | Where Listed | Live Database Record (ENA / NCBI) | Library Prep (Tn5 Check) | Audit Status |
|---|---|---|---|---|
| `PRJEB87631` | `dat1`, `ev-windows` | `246` runs (`ERP170830`), University of Auckland, New Zealand wastewater/bioreactor (`NovaSeq X Plus`, `WGS\|PCR`) | Blank in ENA XML (`protocol=None`) | **VERIFIED** *(3rd replicate `ERR14847234` `W3_2` silently omitted)* |
| `ERR14847235` | `dat1`, `ev-cuts`, `ev-windows`, `ev-operon` | `PRJEB87631`, `SAMEA117959873` (`T0_Primary_W3_3`), `2024-07`, `39.05876°S 177.41135°E` (Wairoa, NZ), `254.1M` reads / `38.0 Gb` (`NovaSeq X Plus`, `WGS\|PCR`) | Blank in XML (Tn5 inferred from reads) | **VERIFIED** *(distinct BioSample from `ERR14847233`)* |
| `ERR14847233` | `dat1`, `ev-cuts`, `ev-windows` | `PRJEB87631`, `SAMEA117959871` (`T0_Primary_W3_1`), `2024-07`, `39.05876°S 177.41135°E` (Wairoa, NZ), `192.0M` reads / `28.7 Gb` (`NovaSeq X Plus`, `WGS\|PCR`) | Blank in XML (Tn5 inferred from reads) | **VERIFIED** |
| `PRJNA1091428` | `dat2` **ONLY** | `6` runs (`SRP497534`), Makerere University, Kampala wastewater (`NextSeq 550`, `WGS\|RANDOM`) | **CONFIRMED Tn5:** *"Illumina Nextera Flex kit ... tagmentation"* | **VERIFIED / OMITTED FROM `ev-*` INPUTS** *(Kampala also omitted from `ev-windows` Inputs)* |
| `SRR28434172` | `dat2`, `ev-cuts` | `PRJNA1091428`, Uganda: Kampala (`Sample 3`, `0.35°N 32.54°E`), `15.8M` reads / `3.61 Gb` (`NextSeq 550`) | **CONFIRMED Tn5:** Illumina Nextera Flex tagmentation | **VERIFIED** *(Z weight & cut count omitted)* |
| `SRR28434171` | `dat2`, `ev-cuts` | `PRJNA1091428`, Uganda: Kampala (`Sample 4`, `0.35°N 32.54°E`), `25.1M` reads / `6.54 Gb` (`NextSeq 550`) | **CONFIRMED Tn5:** Illumina Nextera Flex tagmentation | **VERIFIED** *(Z weight & cut count omitted)* |
| `PRJNA1415085` | `dat3`, `ev-cuts`, `ev-windows` | **`447` runs** (`SRP668983`), CSIR-CCMB India wastewater: Mumbai (`189`), Chennai (`109`), Delhi (`100`), Kolkata (`49`), `NovaSeq 6000`, `WGS\|RANDOM PCR` | **CONFIRMED Tn5:** *"DNA was first tagmented, followed by indexing..."* | **VERIFIED / UNDISCLOSED SUBSET** *(which `12` of `447` runs were used is undisclosed)* |
| `PRJEB81436` | `dat3`, `ev-cuts`, `ev-windows` | **`684` runs** (`ERP165266`), INSACOG/THSTI India: `387` metagenomes + `297` bacterial isolates (`464` WGS, `220` AMPLICON), `NextSeq 2000` | **CONFIRMED Tn5:** `Nextera XT Library preparation kit` | **VERIFIED / UNDISCLOSED SUBSET** *(specific runs undisclosed; conflicting prose vs Fig. 2b)* |
| `SRR26638712` | `dat3`, `ev-cuts`, `ev-windows` | `PRJNA823379`, Philippines: Pasig (`14.5715°N 121.0895°E`), Sapang Malapit Creek freshwater metagenome, `124.3M` reads / `37.5 Gb` (`NovaSeq 6000`) | Generic boilerplate XML (*"random fragmentation ... Alternatively, 'tagmentation'..."*) | **VERIFIED** *(Z weight & mixture-fit numbers omitted)* |
| `ERR14964779` | `dat6`, `ev-operon` | `PRJEB87655`, Wageningen Univ., Netherlands (`51.9846°N 5.6615°E`), municipal WWTP anaerobic digestion sludge (`KR1`), `169.4M` reads / `25.4 Gb` (`NovaSeq 6000`) | Blank in XML (used for assembly/annotation only) | **VERIFIED / ZERO RESULTS REPORTED** |
| `SRR11235434` | `dat6`, `ev-cuts` | `PRJNA524094` (`554` runs total, `60` `SlDig` runs), Germany: Goettingen digested sludge (`1708Go_SlDig`), `38.2M` reads / `15.0 Gb` (`HiSeq 2500`) | Blank in XML | **VERIFIED / ZERO RESULTS REPORTED** *("four other libraries" undisclosed)* |
| `SRR31851543` | `dat8`, `ev-cuts` | `PRJNA1203075`, Sri Lanka wastewater (`s2_Nanopore`, `7.93°N 81.0°E`), **PromethION** (`SINGLE`), `12.6M` reads / `11.7 Gb` | **CONFIRMED Oxford Nanopore** | **VERIFIED** *(only `23` reads; no baseline C/G rates or CIs)* |

### 3.2 Reference Phages, Non-Tn5 Controls, Chimera, Dinoflagellate, PDBs & Pfam (`dat4`, `dat5`, `dat7`, `dat9`, `dat10`, `ev-census`)

| Accession | Where Listed | Live Database Record (ENA / NCBI / RCSB / InterPro) | Library Prep / Identity Check | Audit Status |
|---|---|---|---|---|
| `ERR12949664` | `dat4`, `ev-cuts` | `PRJEB75220`, KAUST Saudi Arabia wastewater (`w6c7`), `NovaSeq 6000`, `12.9M` reads / `3.24 Gb`, **`library_strategy = WGA`**, `sel = PCR` | **CONFIRMED WGA** (erases native DNA modifications) | **VERIFIED / ZERO RESULTS REPORTED** |
| `PRJEB111150` | `dat4`, `ev-cuts` | `56` runs (`ERP191790`), FIOCRUZ-MG Brazil wastewater, **`DNBSEQ-G400`**, `WGS\|RANDOM` | **CONFIRMED Non-Tn5 platform** (`DNBSEQ-G400`) | **VERIFIED / ZERO RESULTS REPORTED** *(pre-specified test omitted)* |
| `ERR16981134`, `ERR16981118`, `ERR16981121` | `dat4`, `ev-cuts` | `PRJEB111150` Brazil wastewater samples `1A`, `11E`, `12E`, `DNBSEQ-G400`, `47.1M`, `40.3M`, `40.3M` reads (`6.0–7.1 Gb` each) | **CONFIRMED Non-Tn5 platform** (`DNBSEQ-G400`) | **VERIFIED / ZERO RESULTS REPORTED** |
| `SRR28968994` | `dat5`, `ev-cuts` | `PRJNA1106840`, ***Bacillus* phage Adastra** (Kansas soil), `MiSeq`, `94.7k` reads / `57.0 Mb` | **CONFIRMED Tn5:** *"Illumina Nextera library preparation kit"* | **VERIFIED** *(uncorrected fit results omitted)* |
| `PRJNA932315` | `dat5`, `ev-cuts` | `125` runs (`94` *B. subtilis* + `31` ***Okubovirus SPO1***), Indiana Univ. (*"Coevolution with a seed bank"*, ISME J), `NextSeq 500` | Blank in XML; published ISME J study used Nextera/Tn5 | **VERIFIED** |
| `SRR23373753`, `SRR23373810`, `SRR23373833` | `dat5` **ONLY** | `PRJNA932315`, *Okubovirus SPO1* (`Ancestor`, `SNO-L1-T1`, `WLO-L1-T1`), `3.1–3.3M` reads (`234–250 Mb` each), `NextSeq 500` | Blank in XML | **VERIFIED / OMITTED FROM `ev-cuts` INPUTS** |
| `SRR32578187` | `dat5`, `ev-cuts` | `PRJNA1194496`, ***Acinetobacter* phage vB_AbaS-Bhz20** (Hamburg clinical wastewater), `NextSeq 2000`, `177.5k` reads / `50.6 Mb` | **CONFIRMED Tn5:** *"Illumina DNA Prep kit"* | **VERIFIED** |
| `SRR12622056` | `dat5`, `ev-cuts` | `PRJNA661296`, ***Acinetobacter* phage DMU1** (Des Moines activated sludge), `MiSeq`, `848.0k` reads / `256.1 Mb` | **CONFIRMED Tn5:** *"Nextera XT Kit"* | **VERIFIED** |
| `SRR19546428` | `dat5`, `ev-cuts` | `PRJNA844897`, Kansas *Andropogon gerardii* rhizosphere metagenome (`Sample_12`), `NovaSeq 6000`, `39.2M` reads / `11.8 Gb` | Blank in XML (`"Microbial DNA"`) | **VERIFIED** |
| `SRR37020607` | `dat5`, `ev-cuts` | **`PRJNA1415085`** (India: Mumbai: Malad wastewater!), `NovaSeq 6000`, `15.9M` reads / `4.79 Gb` | **CONFIRMED Tn5:** *"DNA was first tagmented..."* | **VERIFIED / UNDISCLOSED STUDY OVERLAP** *(belongs to primary test study `PRJNA1415085`)* |
| `SRR25891146` | `dat7`, `ev-windows` | `PRJNA1011357`, Mexico common carp (*Cyprinus carpio*) stool virome/metagenome, `NextSeq 500`, `48.5M` reads / `14.5 Gb` | **CONFIRMED Tn5:** *"Illumina DNA Prep Kit"* | **VERIFIED / ZERO RESULTS REPORTED** |
| `SRP228315`, `SRR14100002` | `dat9`, `ev-windows` | `PRJNA517804` (`105` algal runs); `SRR14100002` = ***Amphidinium carterae*** (`NMCA1314`), `HiSeq X Ten`, `38.7M` reads / `11.7 Gb` | **CONFIRMED Tn5:** *"Library prep kit: Nextera Library Preparation"* | **VERIFIED / ZERO RESULTS REPORTED** |
| `5JNH`, `5B6E` | `dat10` **ONLY** | RCSB PDB: ***Streptomyces rimofaciens* CMP 5-hydroxymethylase MilA** (`5JNH` apo `2.20 Å`; `5B6E` + hmCMP `1.80 Å`, DOI `10.1038/srep39675`) | **CMP (cytidine) hydroxymethylase (hmC), NOT hmU synthase** | **VERIFIED / NEVER MENTIONED IN PROSE OR METHODS** |
| `6AUJ` | `dat10` **ONLY** | RCSB PDB: ***Elizabethkingia anophelis* NUHP1 thymidylate synthase** (`1.70 Å`) | Canonical ThyA | **VERIFIED / NEVER MENTIONED IN PROSE OR METHODS** |
| `1W2Y` | `dat10` **ONLY** | RCSB PDB: ***Campylobacter jejuni* dimeric all-α dUTPase** with `dUpNHp` (`1.65 Å`, DOI `10.1016/j.jmb.2004.07.050`) | Dimeric dUTPase (DatZ/all-α NTPase fold) | **VERIFIED / NEVER MENTIONED IN PROSE OR METHODS** |
| `PF00709`, `PF00303` | `ev-census` **ONLY** | InterPro/Pfam: `PF00709` = *Adenylosuccinate synthetase* (`IPR001114`, PurA/PurZ); `PF00303` = *Thymidylate synthase* (`IPR023451` *TS/dCMP hydroxymethylase domain*, `cd00351`) | Exact families for PurZ and ThyA/hmU-synthase | **VERIFIED** *(not listed in `dat*`)* |

**Additional Unlisted Accessions & JGI Note:**
- **`dat11` (DOE JGI acknowledgment):** Appropriately covers **IMG/VR v4.1** (a DOE JGI resource; `10,697,916` is the `≥ 5 kb` contig subset out of `~15.68M` total UViGs in IMG/VR v4.1).
- **Missing accessions for core objects:** No accession, FASTA, or repository URL is provided for the assembled `225,747`-bp circular phage genome, the 4 environmental alternative-T phage references (`phiR1-37`, `SP10`, `ViI`, `M6` relatives), the 39 PurZ contigs, the nanopore Z-phage control, the NZ Z-only phage & 3 control contigs, the 8 related-synthase genomes tested for hmU cuts, or the reference proteins (`nACB2` synthase verified live on NCBI Protein as `WAW11718.1`, `370 aa`, annotated `"thymidylate synthase [Acinetobacter phage nACB2]"`).

---

## 4. Complete Bibliographic & Citation Fidelity Audit (Refs [1]–[10])

Every numbered reference was verified against Crossref, Europe PMC, and NCBI PubMed/PMC (with open-access full-text XML verification via NCBI `efetch`):

| Ref | Cited Citation | Verified Live Record (DOI / PMID / PMCID) | Citation Fidelity & Audit Notes |
|---:|---|---|---|
| **[1]** | Czernecki et al. 2021, *Nature Communications* | `10.1038/s41467-021-22626-x`, PMID `33893297`, `PMC8065100` (Vol. 12, 2420; Apr 23, 2021) | **VERIFIED EXACT.** Full text confirms S-2L PrimPol incorporates both A and Z; DatZ is a dATP-specific triphosphohydrolase sparing dZTP. |
| **[2]** | Flodman et al. 2020, *Frontiers in Microbiology* | `10.3389/fmicb.2020.604618`, PMID `33193286`, `PMC7653180` (Vol. 11, 604618; Oct 27, 2020) | **VERIFIED EXACT.** Full text confirms LC-MS of SP8 DNA shows `100%` 5hmdU replacing thymidine. |
| **[3]** | Kropinski et al. 2018, *Viruses* | `10.3390/v10050217`, PMID `29695085`, `PMC5977210` (Vol. 10, Iss. 5, 217; Apr 24, 2018) | **VERIFIED EXACT.** Full text confirms `~50%` hypermodified T in `ΦW-14` & `SP-15` and explicitly notes that enzymatic analyses are needed to distinguish hmU synthases from thymidylate synthases by sequence. |
| **[4]** | Yang et al. 2026, *Nucleic Acids Research* | `10.1093/nar/gkag1293`, PMID `43115033`, `PMC13820954` (Vol. 54, Iss. 22, gkag1293; **Nov 23, 2026**) | **VERIFIED CONTENT / MINOR DATE DISCREPANCY.** Full text confirms `116` domains, new polymerases, NDT, and co-occurrence of `PF00303` thymidylate synthase with candidate modified DNA without reporting hmU (`0` hits for `hmU`/`hydroxymethyl`). *Note:* NAR publication (`Nov 23, 2026`) post-dates `ev-census`'s claimed `Oct 24, 2026` literature cutoff, explainable by its `Oct 23, 2025` bioRxiv preprint (`10.1101/2025.10.22.683976`). |
| **[5]** | Yang et al. 2026, *Viruses* | `10.3390/v18020203`, PMID `41754546`, `PMC12944874` (Vol. 18, Iss. 2, 203; Feb 4, 2026) | **VERIFIED EXACT.** Full text confirms Q5 polymerase + pBR322 PCR gave `98.6%` dZ incorporation by LC-MS and tested `147` REases. |
| **[6]** | Danchin & Fang 2016, *Microbial Biotechnology* | `10.1111/1751-7915.12384`, PMID `27435445`, `PMC4993169` (Vol. 9, Iss. 5, pp. 530–540; Sep 2016) | **VERIFIED EXACT (SECONDARY CITATION).** Full text literally notes *E. coli* T→5-chlorouracil (Marliere et al. 2011) and *"four non-canonical nucleotides were shown to polymerize in vivo (Eremeeva et al., 2016)"*. Conjecture transparently qualifies *"as cited in [6]"*. |
| **[7]** | Cristofalo et al. 2019, *Biophysical Journal* | `10.1016/j.bpj.2019.01.027`, PMID `30795872`, `PMC6403411` (Vol. 116, Iss. 5, pp. 760–771; Mar 2019) | **VERIFIED EXACT.** Confirms DAP (Z) increases $T_m$, bending stiffness (persistence length), and induces non-B-form conformational shifts. |
| **[8]** | Rae 1973, *PNAS* | `10.1073/pnas.70.4.1141`, PMID `4515611`, `PMC433443` (Vol. 70, Iss. 4, pp. 1141–1145; Apr 1973) | **VERIFIED EXACT.** Confirms *Gyrodinium cohnii* DNA has `~37%` thymidylate replaced by hmU and melts as `35.6%` G+C vs actual `41.3%` G+C. |
| **[9]** | Karpen and DeHaseth 2015, *Biomolecules* | `10.3390/biom5020668`, PMID `25927327`, `PMC4496690` (Vol. 5, Iss. 2, pp. 668–678; Apr 28, 2015) | **VERIFIED EXACT.** Reviews `−11A` nontemplate base flipping into the σ70 hydrophobic pocket. |
| **[10]** | Sokolova et al. 2017, *Nucleic Acids Research* | `10.1093/nar/gkx264`, PMID `28402520`, `PMC5449584` (Vol. 45, Iss. 10, pp. 5958–5967; Jun 2, 2017) | **VERIFIED EXACT.** Demonstrates AR9 phage nvRNAP recognizes the template strand and requires uracil in late promoters. |

---

## 5. Summary of Actionable Remediation Items

1. **Report all pre-specified tests and phantom inputs** (`ERR12949664`, `ERR16981134`/`ERR16981118`/`ERR16981121`, `SRR11235434` + 4 runs, `SRR25891146`, `SRR14100002`, `ERR14964779`, `5JNH`/`5B6E`/`6AUJ`/`1W2Y`, SP10 co-fit weight, uncorrected fit weights, and Z + modified C/G search results), or remove unused accessions from `dat*` / `Inputs`.
2. **Reconcile `ev-operon` and `ev-census` transparently:** Move the missing catalytic/diagnostic residue (`Asp143`/`Asn177`) disclosure and the weak SPO1 alignment (`58` bits) into `ev-operon` main prose, and explain why `5JNH`/`5B6E` (CMP 5-hydroxymethylase MilA) were structural templates rather than an hmU synthase.
3. **Resolve the `PRJEB81436` contradiction:** Report both analyses of `PRJEB81436` (Z weight, hmU weight, and % explained) so readers can reconcile Fig. 2b (`0.80`) with `ev-cuts` Limitations (*"adding hmU to Z barely improved the fit"*).
4. **Publish full reproducibility identifiers:** Deposit/release the `225,747`-bp assembled phage genome, enumerate the exact 12 runs from `PRJNA1415085`, the runs from `PRJEB81436`, the reason `ERR14847234` (`W3_2`) was excluded from `PRJEB87631`, and all missing control/reference contig & protein accessions, plus complete `Outputs` tables (including Z weights for all 6 datasets, AT/TT window excesses, and error bars/cut counts on plots).

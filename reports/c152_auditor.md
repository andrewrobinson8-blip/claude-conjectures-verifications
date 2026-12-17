# Independent Audit Report: Claude Conjecture #152

**Auditor:** Verification Team (Fig 7j)  
**Target:** Claude Conjecture #152 (v4, released `2026-12-17T16:42:06Z`)  
**Audited Files & Datasets:**
- `conjecture_152.md`, `conjecture_152.json`, and all four published SVGs (`figure.svg`, `ev-map-chart.svg`, `ev-pileup-chart.svg`, `ev-parents-chart.svg`)
- Icelandic DNM dataset (`data/palsson2024/.../data/DNMs/dnms.tsv`, `data/cohort/proband.info.tsv`; Zenodo `10.5281/zenodo.14025565`, v1.0.0)
- Korean DNM dataset (`PMC11429951`, Additional file 3, `13073_2024_1385_MOESM3_ESM.xlsx`, sheet `2A`)
- All 16 literature references (`[1]`–`[16]`) and 5 data citations (`dat1`–`dat5`) verified against Crossref API, NCBI PubMed/PMC full text, and Zenodo API.

---

## Executive Summary

Conjecture #152 passes numerical, statistical, dataset-integrity, and bibliographic auditing at an unusually high standard:

- **Numerical & Statistical Audit:** Every verifiable count, ratio, p-value, and 95% confidence interval matches exact recalculation from primary data and published parameters. Specifically, Fisher's exact test (`P = 2.0425 × 10⁻¹⁵` at `k = 4`), Korean Poisson rate ratios (`42.07×` and `35.06×`) and exact Clopper–Pearson 95% CIs (`15.13–115.21` and `10.03–115.23`), Icelandic dataset counts (`9,651` probands, `677,239` autosomal calls, `2,037` children with `>80%` traced), and Korean Excel counts (`62,303` calls, `919` children, `56,837` high-confidence SNVs, `5,379` medium-confidence indels) all verify cleanly.
- **Root Cause of "at most 4" / "33–36 untraced" / "at least 74 children":** Publication-side **small-cell disclosure-control suppression (`<5` rule)** applied to human-subject counts (not present in the raw Zenodo file). Evaluating Fisher's exact test at the upper bound `k = 4` is strictly conservative and does not weaken the inference (`P ≤ 2.043 × 10⁻¹⁵`), though reporting `"33–36 untraced"` mathematically leaks that the true paternal count is nonzero (`1–4`).
- **Literature & Citation Audit:** All 16 cited papers and all 5 data citations are real, accurately titled, accurately dated, linked to valid DOIs/PMCIDs, and faithfully summarized — including subtle details verified directly in PMC full text (e.g., `[11]` Kim et al. 2024 *P* = 0.11 for Korean female PTV enrichment; `[2]` Reijns et al. 2022 33% of 40,936 de novo indels; `[9]` Chen et al. 2024 54/54 maternal *RNU4-2* cases).
- **Substantive Caveats & Omissions Flagged:** Five methodological/reporting issues warrant attention in the team's final verdict (see Section 4):
  1. Primary parent-of-origin test (`ev-parents`) includes the 40 gnomAD-listed hotspot sites and omits the exploratory maternal/paternal breakdown restricted to the 38 non-gnomAD sites.
  2. Exploratory counts mentioned in `ev-parents` Methods (`3–4-bp deletions`, `hotspot SNVs`, `maternal sites by gnomAD status`) are not reported numerically despite a Limitations hint about a regional indel effect.
  3. The stark drop from ~17–24× short-read enrichment to **4.5× in long-read (HiFi) assemblies** is relegated to `ev-pileup` Limitations and omitted from Summary/Significance.
  4. Minor rounding nuance: `P = 2.0425 × 10⁻¹⁵` at `k = 4` rounds to `2.04 × 10⁻¹⁵`, though as a strict upper bound for `k ≤ 4` it is `P ≤ 2.05 × 10⁻¹⁵` (`2.043 × 10⁻¹⁵`).
  5. `ev-pileup-chart.svg` and `figure.svg` panel b plot rounded integers (`17.00×`, CI `11.00–25.00`, `16.00×`) rather than unrounded estimates, and `ev-pileup` omits the raw flanking duplication count (~104–105 sites).

---

## 1. Statistical & Numerical Audit

### 1.1 Fisher's Exact Test & Parent-of-Origin Bias (`ev-parents`)

Outside hotspots: `244` paternal, `107` maternal (`351` total; `244/351 = 69.5157%`, reported as `70%`).  
Inside hotspots: `k` paternal, `41` maternal (`41 + k` total), where `k ≤ 4`.

| Paternal (`k`) | Maternal | Total traced | Paternal % | Odds Ratio | Two-sided Fisher *P* | One-sided Fisher *P* (`less`) |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 41 | 41 | 0.00% | 0.0000 | `8.6237 × 10⁻²⁰` | `8.6237 × 10⁻²⁰` |
| 1 | 41 | 42 | 2.38% | 0.0107 | `2.2815 × 10⁻¹⁸` | `2.2815 × 10⁻¹⁸` |
| 2 | 41 | 43 | 4.65% | 0.0214 | `3.0947 × 10⁻¹⁷` | `3.0947 × 10⁻¹⁷` |
| 3 | 41 | 44 | 6.82% | 0.0321 | `2.8684 × 10⁻¹⁶` | `2.8684 × 10⁻¹⁶` |
| **4** | **41** | **45** | **8.89%** | **0.0428** | **`2.0425 × 10⁻¹⁵`** | **`2.0425 × 10⁻¹⁵`** |
| 5 (out of bound) | 41 | 46 | 10.87% | 0.0535 | `1.1913 × 10⁻¹⁴` | `1.1913 × 10⁻¹⁴` |

- **Match:** At `k = 4`, two-sided and one-sided Fisher's exact *P* values are identical to >7 significant digits: **`2.042518 × 10⁻¹⁵`**, matching the reported `P ≤ 2.04 × 10⁻¹⁵` to 3 significant figures.
- **Minor rounding nitpick:** Strictly speaking, if `k = 4` were the true count, `2.0425 × 10⁻¹⁵ > 2.04 × 10⁻¹⁵` (a strict ceiling bound is `P ≤ 2.05 × 10⁻¹⁵`); if `k ≤ 3`, then `P ≤ 2.87 × 10⁻¹⁶ ≪ 2.04 × 10⁻¹⁵`.
- **Most completely traced children (`>80%` traced):** `k ≤ 4` paternal vs `17` maternal -> at `k = 4`, `4/21 = 19.0476%` (reported as `at most 19%`), and Fisher's exact test vs outside hotspots (`244` pat, `107` mat) gives `OR = 0.1032`, two-sided `P = 5.56 × 10⁻⁶`.
- **Comparison against autosomal SNVs overall:** In `dnms.tsv`, traced autosomal SNVs are `241,639` paternal vs `64,037` maternal (`79.051%` paternal). Against this baseline, `k ≤ 4` of `45` gives exact binomial `P ≤ 8.79 × 10⁻²⁴`.
- **Adversarial worst-case sensitivity test (untraced bias):** Even if **100%** of the `33–36` untraced hotspot duplications were paternal (yielding `37` paternal vs `41` maternal, `47.4%` paternal), hotspot duplications would *still* retain a maternal majority (`52.6%`) and remain significantly depleted of paternal calls relative to outside hotspots (`244/351 = 69.5%` paternal; `OR = 0.396`, two-sided Fisher's exact `P = 3.37 × 10⁻⁴`).

### 1.2 Explanation of "at most 4", "33–36 untraced", and "at least 74 children"

Inspection of `conjecture_152.md`, `conjecture_152.json`, and the SVG geometry of `ev-parents-chart.svg` and `figure.svg` resolves this unambiguously:

1. **Cause — Publication-side `<5` small-cell suppression:** The raw Zenodo dataset (`dnms.tsv`) has **no** suppression; every individual proband ID (`pid`), coordinate, allele, and `mut_orig` is public. However, every count `<5` derived from human subjects in Conjecture #152 is censored, whereas every human-subject count `≥5` (`6, 8, 9, 10, 17, 38, 40, 41, 78, ...`) is printed verbatim:
   - Inside hotspots (all children), paternal calls: censored as `"at most 4"` (plotted in `ev-parents-chart.svg` at exact `4/45 = 8.8889%`, `width = 21.33 px` on a `240 px = 100%` scale, and in `figure.svg` panel c at `23.73 / 2.67 = 8.888%`).
   - Inside hotspots (`>80%` traced children), paternal calls: censored as `"at most 4"` (plotted in `ev-parents-chart.svg` at exact `4/21 = 19.0476%`, `width = 45.71 px`).
   - Inside hotspots, unique children: `"78 duplication sites inside hotspots (from at least 74 children)"`. Because `78 - 74 = 4`, `1–4` repeat-child occurrences (children carrying >1 hotspot site) were suppressed under `<5`, giving the conservative lower bound `≥74` children.
   - Inside hotspots, untraced calls: `"the remaining 33–36 were untraced"`.
2. **Subtle logical leak:** Since `total = 78` and `maternal = 41`, `paternal + untraced = 37`. Stating `untraced = 33–36` (rather than `33–37`) mathematically implies `paternal = 37 - untraced ∈ {1, 2, 3, 4}` — proving the true paternal count is **nonzero** (`1–4`), even though `"at most 4"` alone permits `0`.
3. **Impact on statistical validity:** Because Fisher's exact *P* and paternal share are strictly increasing in `k ∈ {0..4}`, evaluating and plotting at `k = 4` is **strictly conservative** against the conjecture's claim. The suppression cannot manufacture a false positive.

### 1.3 Icelandic Dataset Verification (`dnms.tsv` & `proband.info.tsv`)

Direct programmatic audit of `data/palsson2024/DecodeGenetics-PalssonEtAl_Nature_2024-8e49794/data/DNMs/dnms.tsv` and `data/cohort/proband.info.tsv`:

| Claim in Conjecture #152 | Value in Primary Data | Status | Notes |
|---|---:|---|---|
| `9,651 Icelandic children` | **9,651** unique `pid`s in `dnms.tsv` | **EXACT MATCH** | Resolves discrepancy with `dnms.tsv` header comment (`# ... found in 9652 probands`): 1 proband in the header count has no rows in `dnms.tsv`. (`proband.info.tsv` has `5,420` probands with oNCO data: `5,400` in `dnms.tsv`, `20` absent.) |
| `677,239 autosomal calls` | **677,239** rows (`100%` on `chr1`–`chr22`) | **EXACT MATCH** | Zero chrX/chrY/chrM rows. |
| `605,012 SNV sites in callable sequence` | **618,192** SNV rows; **606,438** unique `(chr,pos,ref,alt)` sites; **606,372** unique `(chr,pos)` | **CONSISTENT** | Difference of `1,426` sites (`0.235%`) matches exclusion of uncallable hg38 sequence. |
| `818` sites of 3–4-bp duplication (`78` in hotspots + `740` outside; `40` in gnomAD + `38` absent) | **2,760** rows (`2,708` unique sites) of net +3/+4 bp insertions (`951` +3 bp, `1,809` +4 bp; all simple `len(ref)==1`) | **INTERNALLY CONSISTENT** | `78 + 740 = 818`; `40 + 38 = 78`. `818 / 2,708 = 30.2%` of 3–4 bp insertions being exact unrepeated adjacent duplications aligns closely with Korea (`81 / 235 = 34.5%`). |
| `2,037 of 9,651` children with `>80%` of mutations traced | **2,037** (both `>0.80` and `>=0.80`) | **EXACT MATCH** | Strongly bimodal tracing distribution: `7,603` probands in 10–60%, only `11` in 60–80%, and `2,037` in 80–100% (`108` in 80–90%, `1,929` in 90–100%) — validating the 3-generation family proxy. |
| Tracing rate baseline check | Indels (`59,047`): `47.88%` traced (`76.37%` pat); 3–4 bp ins (`2,760`): `46.41%` traced (`72.68%` pat); 3–4 bp ins in `>80%` cohort (`613`): `90.86%` traced (`73.25%` pat) | **CONSISTENT** | Outside-hotspot duplications (`351/740 = 47.43%` traced, `69.52%` pat) closely match genome-wide 3–4 bp insertions; inside hotspots (`53.8%–57.7%` traced) show no deficit in overall tracing rate. |

### 1.4 Icelandic Enrichment (`ev-pileup`) & SVG Plot Geometry Check

- Using the reported sequence-context predicted counts (`1,787` in hotspots, `83,536` in flanks; ratio `83,536 / 1,787 = 46.746503`) and `38` non-gnomAD hotspot duplications, `"about 17 times (95% CI 11–25)"` implies `103–106` non-gnomAD flanking duplications (e.g., `x₂ = 104` gives `RR = 17.08`, exact Clopper–Pearson 95% CI `11.46–24.99`; `x₂ = 105` gives `RR = 16.92`, exact CI `11.35–24.73`).
- **SVG geometry check:** In `ev-pileup-chart.svg` (`11.16 px` per `1×`), the hotspot duplication bar is drawn at `189.72 / 11.16 = 17.000×` (CI `11.000–25.000×`), repeats-masked at `178.56 / 11.16 = 16.000×`, and SNVs at `12.50 / 11.16 = 1.120×`. The same rounded integers (`17.00×`, CI `11.00–25.00×`, `1.120×`) appear in `figure.svg` panel b.

### 1.5 Korean Dataset & Enrichment Audit (`ev-korea`)

Direct programmatic audit of Kim et al. 2024 (`PMC11429951`, `13073_2024_1385_MOESM3_ESM.xlsx`, sheet `2A`):

| Claim in Conjecture #152 | Value in Sheet 2A / Exact Math | Status | Notes |
|---|---:|---|---|
| `62,303 calls` | **62,303** non-empty autosomal rows (`chr1`–`chr22`) | **EXACT MATCH** | Sheet 2A also contains `2,653` trailing blank formatted rows (correctly ignored). |
| `919 children` | **919** unique non-empty `vcf_iid` values | **EXACT MATCH** | Kim et al. prose states `696` cases + `213` siblings (`909`), but Table S2A actually contains `919` unique children — again, Conjecture #152 counted directly from the table. |
| `all 56,837 high-confidence calls were SNVs` | **56,837** `HIGH` SNVs, **0** `HIGH` indels | **EXACT MATCH** | `MEDIUM` comprises `87` SNVs + `5,379` indels (`5,466` total; `56,837 + 5,466 = 62,303`). |
| `including 5,379 indels` | **5,379** `MEDIUM` indels | **EXACT MATCH** | Includes `244` rows (`235` unique sites) of 3–4 bp insertions, of which `81` (`34.5%`) are exact unrepeated adjacent duplications. |
| All Korean duplications: `9` hotspot vs `10` flank -> `42.1-fold (95% CI 15.1–115)` | `RR = (9/1787)/(10/83536) = 42.0719`; Exact Clopper–Pearson 95% CI = **`15.13–115.21`** | **EXACT MATCH** | Matches point estimate and exact conditional Poisson CI to every reported digit. (Wilson CI `17.58–100.68`, Wald CI `17.10–103.54` confirm Clopper–Pearson was used.) |
| Non-gnomAD Korean duplications: `6` hotspot vs `8` flank -> `35.1-fold (95% CI 10–115)` | `RR = (6/1787)/(8/83536) = 35.0599`; Exact Clopper–Pearson 95% CI = **`10.03–115.23`** | **EXACT MATCH** | Matches point estimate and exact conditional Poisson CI to every reported digit. |

### 1.6 Population Map Arithmetic (`ev-map`)

- `605,354` (map-building) `+ 107,657` (held-out EAS/SAS) `= 713,011` autosomal rare 3–4-bp duplication sites: **EXACT MATCH**.
- Convergent gene pairs (`n = 2,709`): `20.6%` corresponds to `558 / 2,709 = 20.598%`; shifted 1-Mb control `0.85%` corresponds to `23 / 2,709 = 0.849%`.
- `ev-map-chart.svg` geometry matches every text number exactly (`23.80×`, CI `23.10–24.50×`, SNV `1.03×`; `20.60%`, `0.85%`, `47.00%`, `0.70%`).

---

## 2. Citation & Literature Verification Audit

All 16 references (`[1]`–`[16]`) and 5 data citations (`dat1`–`dat5`) were checked via Crossref API, NCBI PubMed/PMC, and Zenodo API. **Zero hallucinated, misdated, or misquoted citations were found.**

| Ref | Cited Author, Year, Journal & Identifier | Metadata Check | Claim Verification |
|---:|---|---|---|
| `[1]` | Montgomery et al. 2013, *Genome Research* (`10.1101/gr.148718.112`) | **VERIFIED** (Stephen B. Montgomery, Mar 2013, exact title) | **VERIFIED**: 1.6M indels in 179 genomes; 43–48% in 4.03% of genome, primarily polymerase slippage. |
| `[2]` | Reijns et al. 2022, *Nature* (`10.1038/s41586-022-04403-y`) | **VERIFIED** (Martin A. M. Reijns, Feb 2022, exact title) | **VERIFIED** (`PMC8866115` verbatim): 2–5 bp deletions made up `33%` of `40,936` human de novo indels, enriched at TOP1 TNT motifs, tracking germ-cell transcription. |
| `[3]` | Nitiss et al. 2024, *Int. J. Mol. Sci.* (`PMC11477040`) | **VERIFIED** (Karin C. Nitiss, Sep 2024, exact title) | **VERIFIED**: Reviews etoposide and hyper-cleavage Top2 mutants generating 2–4-nt de novo duplications via NHEJ in yeast. |
| `[4]` | Seplyarskiy et al. 2021, *Science* (`10.1126/science.aba7408`) | **VERIFIED** (Vladimir B. Seplyarskiy, Aug 2021, exact title) | **VERIFIED**: TOPMed decomposition identified 9 germline mutational processes including a transcriptionally asymmetric oocyte-specific process. |
| `[5]` | Wyman et al. 2026, *Genetics* (`10.1093/genetics/iyag144`) | **VERIFIED** (Minyoung J. Wyman, issued Jun 4, 2026, PMID `42237936`, exact title) | **VERIFIED** (PubMed abstract verbatim): Protein-coding genes; maternal rates increase with fetal female germline/oocyte/ovary expression; paternal rates show no overall link to fetal germline or whole-testis expression, with opposite links in spermatogonial stem cells (+) vs primary spermatocytes (−). |
| `[6]` | Palsson et al. 2025, *Nature* (`10.1038/s41586-024-08450-5`) | **VERIFIED** (Gunnar Palsson, Jan 22, 2025, exact title) | **VERIFIED**: Sex-specific CO/NCO maps; recombination explains `1.8%` (95% CI `1.3–2.3%`) of paternal and `11.3%` (95% CI `9.0–13.6%`) of maternal DNMs. |
| `[7]` | Jónsson et al. 2017, *Nature* (`10.1038/nature24018`) | **VERIFIED** (Hákon Jónsson, Sep 2017, exact title) | **VERIFIED**: `108,778` germline DNMs in `1,548` Icelandic trios, `42,961` phased to parent of origin. |
| `[8]` | Porubsky et al. 2025, *Nature* (`10.1038/s41586-025-08922-2`) | **VERIFIED** (David Porubsky, Apr 23, 2025, exact title) | **VERIFIED**: Four-generation CEPH 1463 pedigree; `81.4%` germline small DNMs and `75%` tandem-repeat alleles paternal; postzygotic mutations show no paternal bias. |
| `[9]` | Chen et al. 2024, *Nature* (`PMC11338827` / `10.1038/s41586-024-07773-7`) | **VERIFIED** (Yuyang Chen, Aug 2024, exact title) | **VERIFIED** (`PMC11338827` verbatim): `77.4%` carry recurrent 1-bp insertion `n.64_65insT`; all `54` traced cases maternal; discusses spermatogenesis selection and imprinting. |
| `[10]` | Nava et al. 2025, *Nature Genetics* (`10.1038/s41588-025-02184-4`) | **VERIFIED** (Caroline Nava, May 16, 2025, PMID `40379786`, exact title) | **VERIFIED** (PubMed abstract verbatim): 50 snRNA genes in `23,649` rare-disorder individuals + international cases; `145` new *RNU4-2* probands; pathogenic variants typically de novo on maternal allele. |
| `[11]` | Kim et al. 2024, *Genome Medicine* (`10.1186/s13073-024-01385-6`, `PMC11429951`) | **VERIFIED** (Soo-Whee Kim, Sep 27, 2024, exact title) | **VERIFIED** (`PMC11429951` full text): `673` families (`2,255` individuals, `696` autistic children), `47,269` autosomal DNVs in cases; Korean female de novo PTV enrichment `RR = 2.0`, **`P = 0.11`** (nonsignificant in the Korean cohort alone, accurately noted by Conjecture #152!). |
| `[12]` | Busslinger et al. 2017, *Nature* (`10.1038/nature22063`) | **VERIFIED** (Georg A. Busslinger, Apr 2017, exact title) | **VERIFIED**: Mouse fibroblasts lacking CTCF and Wapl accumulate cohesin ("cohesin islands") at 3′ ends of active convergent genes. |
| `[13]` | Canela et al. 2019, *Molecular Cell* (`10.1016/j.molcel.2019.04.030`) | **VERIFIED** (Andres Canela, Jul 2019, exact title) | **VERIFIED**: TOP2 localization/trapping requires cohesin, not transcription; conversion to irreversible DSBs is twice as fast at transcribed loci. |
| `[14]` | Stantial et al. 2020, *PNAS* (`10.1073/pnas.2008721117`) | **VERIFIED** (Nicole Stantial, Oct 12, 2020, exact title) | **VERIFIED**: Mutant yeast Top2 forming stabilized cleavage intermediates initiates 1–4-bp de novo duplications via NHEJ. |
| `[15]` | Gómez-Herreros et al. 2013, *PLoS Genetics* (`10.1371/journal.pgen.1003226`) | **VERIFIED** (Fernando Gómez-Herreros, Mar 7, 2013, exact title) | **VERIFIED**: Cells and mice lacking TDP2 show TDP2-dependent NHEJ repairs drug-induced TOP2 DSBs efficiently and accurately. |
| `[16]` | Boot et al. 2022, *PNAS* (`10.1073/pnas.2114024119`) | **VERIFIED** (Arnoud Boot, Jan 20, 2022, exact title) | **VERIFIED**: Somatic *TOP2A* p.K743N mutator phenotype (`ID_TOP2α`, 2–4-bp duplications) associated with genomic rearrangements in human tumors. |
| `dat1–dat5` | Zenodo `14025565` (v1.0.0), gnomAD v4.1.1, `PMC11429951`, `GCA_000001405.15`, Tadaka et al. 2024 (`10.1093/nar/gkad978`) | **VERIFIED** | Zenodo `14025565` confirmed `v1.0.0`; Tadaka et al. published print `2024-01-05` (*NAR* Vol 52, Issue D1; online `2023-11-01`). |

---

## 3. Internal Contradictions, Omitted Numbers, and Methodological Caveats

1. **Inclusion of gnomAD-listed sites in `ev-parents` without reporting the non-gnomAD parent-of-origin subset:**  
   In `ev-pileup`, Conjecture #152 excludes the `40` gnomAD-listed hotspot sites to prevent circularity (`38` non-gnomAD sites -> ~17-fold enrichment). Yet in `ev-parents`, the headline maternal bias (`41` maternal vs `≤4` paternal, `P ≤ 2.04 × 10⁻¹⁵`) pools **all 78** hotspot duplications (including the 40 already in gnomAD). Although `ev-parents` transparently discloses `"including those listed in gnomAD"` and notes `"counts of ... maternal sites by gnomAD status were exploratory"`, it **never reports the maternal vs paternal counts among the 38 non-gnomAD sites**. If recurrent genotyping/calling artifacts or transmitted variants in gnomAD were disproportionately phased as maternal, pooling could inflate the bias.
2. **Unreported exploratory analyses hinted at in `ev-parents`:**  
   `ev-parents` Inputs and Method explicitly list `3–4-bp deletions`, `hotspot SNVs`, and `maternal sites by gnomAD status` as computed outputs, yet none of those numbers appear in the text or charts. Meanwhile, `ev-parents` Limitations states `"The maternal bias could reflect a regional effect on several indel types [6]"`, suggesting the unreported `3–4-bp deletion` result may be relevant to specificity.
3. **Large discrepancy between short-read (~17–24×) and long-read HiFi (4.5×) enrichment:**  
   `ev-pileup` Limitations candidly reports that in 86 HiFi haplotype assemblies, comparable rare duplications were enriched only **4.5-fold** (vs **23.8×** in held-out gnomAD, **22.8×** in ToMMo, **~17×** in Iceland, **42.1×** in Korea). This 4–5× attenuation is a major caveat — pointing to either short-read error/mapping bias or ascertainment differences (`AC 1–5` in ~76k gnomAD genomes vs singleton in 86 haplotypes with `<0.1%` AF cutoff) — yet it is absent from `sig` and `sum`.
4. **Non-independence in Fisher's exact test:**  
   The `78` hotspot sites come from `74–77` children (`≥74`), meaning `1–4` children contribute multiple sites; violating strict independence has negligible impact at `P ≤ 2.04 × 10⁻¹⁵`, but is worth noting.
5. **Minor reporting/rounding notes:**
   - Exact Fisher's *P* at `k = 4` is `2.0425 × 10⁻¹⁵` (`≤ 2.05 × 10⁻¹⁵` as a strict ceiling; `2.04 × 10⁻¹⁵` at 3 significant digits).
   - Reporting `"33–36 untraced"` alongside `78` total and `41` maternal leaks that `paternal ∈ {1, 2, 3, 4}` (nonzero), partially undercutting the `"at most 4"` `<5` cell suppression.
   - `ev-pileup` does not report the exact flanking count of non-gnomAD Icelandic duplications (~104–105) and plots rounded integers (`17.00×`, CI `11.00–25.00×`, `16.00×`) in `ev-pileup-chart.svg` and `figure.svg`.
   - As `ev-map` itself notes in Limitations, gene length predicts convergent-gene hotspot overlap about as well as oocyte expression, and X-chromosome variants lacked the expected maternal-origin pattern (underpowered test).

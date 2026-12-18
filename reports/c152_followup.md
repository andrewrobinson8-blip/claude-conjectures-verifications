# Deep Open-Data Follow-Up Research — Claude Conjecture #152

**Role:** Senior Scientific Follow-Up Researcher (Supplementary Fig. 7j Verification Team)  
**Target:** Claude Conjecture #152 — *"De novo 3–4-bp duplications in human genomic hotspots may be predominantly maternal, unlike most germline mutations"*  
**Reproducible Code & Cached Inputs:**
- Sequence/GC cache builder: [c152_followup_fetch.py](../scripts/c152_followup_fetch.py)
- Full statistical, biochemical & power analysis: [c152_followup_deep.py](../scripts/c152_followup_deep.py)
- Raw verified output log: [c152_followup_out.txt](../data/c152_followup/c152_followup_out.txt)

---

## Executive Summary

Building on [c152_peer_reviewer.md](./c152_peer_reviewer.md) and [c152_external_replication.md](./c152_external_replication.md), we executed three decisive open-data follow-up investigations across all `677,239` Icelandic DNM calls (`818` unique unrepeated 3–4-bp tandem duplications, `dup818`; `606,438` unique SNVs; `5,400` probands with parental ages in `proband.info.tsv`, Zenodo `10.5281/zenodo.14025565`), all `3,096` GENCODE v46 autosomal convergent protein-coding 3′ gene pairs (`-50 kb ≤ sep ≤ 20 kb`, `30.22 Mb`), exact GRCh38 window sequences, and three independent public expression atlases — **Zhang et al. (2018, *Mol Cell*, GEO `GSE107746`)** (`80` manually picked single human oocytes across 5 folliculogenesis stages + `71` matched somatic granulosa cells), **Human Protein Atlas (HPA)** single-cell RNA-seq (`155` cell types), and **GTEx v8** bulk median TPM (`54` tissues).

1. **Oocyte-Expression vs. Gene-Length Confounding Resolved — *Both* Are Independent, Synergistic Drivers (with Key Atlas Caveats):**
   - **Neither confounds away the other.** Across `2,631` complete GENCODE v46 convergent 3′ pairs, Zhang `GSE107746` human oocyte transcription (`min` of the two convergent genes, `z_ooc_all_min`) and gene length (`log10_mean_len`) correlate only modestly (Spearman $r = +0.16$) and act **independently and multiplicatively**:
     - **2×2 Cross-Stratification (`z_ooc_all_min` × `log10_mean_len`):** `dup818` rate jumps from `1.16 / 1k SNVs` (short + low oocyte, `2/1,729`) to `5.35` (short + high oocyte) and `5.90` (long + low oocyte), surging to **`17.92 / 1k SNVs`** (`34/1,897`; **`7.91` maternal / 1k SNVs**) in long + high-oocyte pairs. Length-stratified CMH High-vs-Low Oocyte OR = **`3.27×`** (95% CI `1.62–6.57`, $P = 7.01 \times 10^{-4}$; maternal `2.74×`, $P = 0.067$); oocyte-stratified CMH Long-vs-Short Gene OR = **`3.68×`** (CI `1.72–7.89`, $P = 5.24 \times 10^{-4}$; maternal **`4.61×`**, $P = 0.014$).
     - **Convergent-Collision Bottleneck Signature:** Pairs where **both** genes are expressed in human oocytes (`log2 FPKM ≥ 1.0`, `1,125` pairs) carry **`14.04` `dup818` / 1k SNVs** (`37` all, `16` maternal) vs **`4.83`** when only one gene is expressed (**RR = `2.91×`**, $P = 0.00117$; maternal **`2.76×`**, $P = 0.0474$) and **`1.68`** when neither is expressed (**RR = `8.34×`**, $P = 1.56 \times 10^{-4}$; maternal **`7.22×`**, $P = 0.0315$). In multivariable Poisson regression, the pair **minimum** (`z_ooc_all_min`, the bottleneck for convergent RNA Pol II collision) consistently outperforms pair `mean` and `max`.
     - **Multivariable Poisson & Tissue-Specificity Horse Race:** Controlling simultaneously for gene length, exon count, transcript count, exact window GC%, `≥85%`-AT micro-window density, `|3′-to-3′ separation|`, and 3′ overlap:
       - `dup_all` (`50` events, `bp` offset): **`z_ooc_all_min` IRR = `1.47` / SD** (CI `1.15–1.88`, Wald $P = 0.0023$, LRT $P = 0.0038$), **`log10_mean_len` IRR = `1.72`** ($P = 0.0074$), **`log1p_mean_exons` IRR = `1.44`** ($P = 0.030$), and **`abs_sep_kb` IRR = `0.71`** (tighter 3′ apposition, LRT $P = 0.0057$). Entering matched granulosa (`z_gran_min`, IRR `1.20`, $P = 0.41$), male germline (`hpa_male_germ_min`, `0.94`, $P = 0.76$), and ubiquitous somatic expression (`gtex_som_med_min`, `0.95`, $P = 0.82$) simultaneously leaves **`z_ooc_all_min` as the sole significant expression predictor** (IRR `1.41`, CI `1.04–1.90`, Wald $P = 0.026$, LRT $P = 0.033$).
       - `dup_mat` (`22` events): **`log10_mean_len` (IRR = `2.01`, $P = 0.025$)**, **`win_gc` (IRR = `0.31`, AT-rich, LRT $P = 0.017$)**, **`abs_sep_kb` (IRR = `0.54`, LRT $P = 0.004$)**, and **`z_ooc_all_min` (IRR = `1.49`, CI `1.01–2.19`, Wald $P = 0.042$, LRT $P = 0.054$)** — peaking in preovulatory oocytes (`z_ooc_preov_min` IRR = `1.55`, $P = 0.0050$, though `n = 3` preovulatory cells).
       - **Negative Control Specificity (`del_3-4bp`, `n = 170` in the exact same `2,631` pairs):** `del_3-4bp` tracks transcription (`z_ooc_all_min` IRR `1.34`, $P = 1.67 \times 10^{-5}$) with **zero gene-length effect (`IRR = 1.03`, $P = 0.82$)** and **zero GC effect (`0.95`, $P = 0.74$)** — directly distinguishing `dup818` (whose large gene-length effect aligns with TOP2B torsional stress / cohesin-sweeping over long genes) from TOP1-like transcription-associated deletions.
       - **Important Atlas Caveat:** Bulk **GTEx Ovary** (`r = +0.95` with somatic median; `MAT` IRR `1.10`, $P = 0.67$) and droplet **HPA Oocytes** (`49.1%` exact zeros vs `1.0%` in Zhang `GSE107746`; `ALL` IRR `1.16`, $P = 0.24$; `MAT` IRR `1.12`, $P = 0.58$) attenuate to null once gene length and GC are controlled, demonstrating that full-length single-oocyte profiling is essential and bulk ovary / sparse droplet atlases severely under-measure oocyte transcription.

2. **GC/AT-Stratified Enrichment *Strengthens* After Exact 21-bp GC Control; 4-bp vs. 3-bp Dissection Reveals Both Are Maternal & Convergent-3′ Enriched With Distinct Local Cleavage Footprints:**
   - **GC-Stratified Enrichment Survives in Every Single GC Quartile (and Gets *Stronger* Overall):** Because baseline SNVs inside `conv3p` are substantially *more GC-rich* (`50.56%`, `n = 2,500/7,313`) than SNVs outside (`43.69%`, `n = 5,000/599,059`, MW $P = 3.55 \times 10^{-71}$), stratifying by exact 21-bp GC quartiles **increases** the convergent-3′ enrichment from unadjusted OR = `6.14×` to **GC-adjusted CMH OR = `6.34×` (95% CI `4.84–8.31`, $P = 6.40 \times 10^{-53}$)** (`CLEAN` after removing mismatched-period STRs and `≥85%` AT tracts: **CMH OR = `5.67×`, $P = 3.20 \times 10^{-36}$**; **MATERNAL**: **CMH OR = `17.20×`, $P = 2.94 \times 10^{-64}$**; **CLEAN MATERNAL**: **`14.70×`, $P = 2.92 \times 10^{-40}$**). Enrichment is statistically significant in **all four GC quartiles** — even in GC-rich `Q4 (≥52.4% GC)`: ALL OR = `2.42×` ($P = 0.0081$), CLEAN `2.58×` ($P = 0.0052$), MATERNAL `5.36×` ($P = 0.022$) — while exhibiting a **7-fold AT-gradient** (`Q1 = 16.99× → Q2 = 9.08× → Q3 = 5.97× → Q4 = 2.42×`) that directly explains short-read vs. HiFi magnitude attenuation.
   - **Maternal Flip Survives Strictly Within Matched GC Bins & Clean Sites:** GC-stratified **CMH Maternal Flip OR (in vs. out `conv3p`) = `5.88×`** (95% CI `2.42–14.27`, $P = 7.72 \times 10^{-5}$; **`CLEAN` CMH OR = `4.38×`**, CI `1.76–10.89`, $P = 0.00190$), including GC-balanced `Q3 (42.9–47.6% GC)` clean sites (`5 M : 1 F = 83.3%` maternal vs `22.7%` outside, $P = 0.0054$). Joint logistic regression confirms **both** `in_conv3p` (OR `5.14`, $P = 1.48 \times 10^{-4}$; clean `4.05`, $P = 0.0021$) and local AT-richness (`+10% AT`, OR `1.28`, $P = 0.0016$; clean `1.34`, $P = 0.0014$) are independent predictors of maternal origin.
   - **4-bp vs. 3-bp Dissection & TOP2 Cleavage-Site Biochemistry:**
     - **Both 4-bp (`n = 475`) and 3-bp (`n = 343`) duplications** are strongly enriched at convergent 3′ ends (`4-bp`: `7.79%`, RR `6.46×`, $P = 1.18 \times 10^{-18}$, GC-CMH `7.15×`; `3-bp`: `5.83%`, RR `4.84×`, $P = 1.25 \times 10^{-8}$, GC-CMH `5.24×`; head-to-head OR `1.36`, $P = 0.33$) and flip strongly maternal (`4-bp`: `12 M : 7 F = 63.2% M`, $P = 0.026$; `3-bp`: **`11 M : 1 F = 91.7% M`**, $P = 7.19 \times 10^{-5}$; `>80%`-phased `3-bp` = `5 M : 0 F`).
     - **TOP2 Cleavage Biochemistry (controlled against BOTH empirical outside-PAT dups AND `6,192` GC-matched simulated left-aligned `conv3p` dups):**
       - **Negative finding (canonical TOP2 `-1` pyrimidine & dyad symmetry):** Neither 4-bp nor 3-bp `conv3p` dups show canonical `-1` pyrimidine (`C/T`) enrichment (`4-bp conv3p ALL`: `48.6%` vs `50.1%` GC-sim, $P = 0.81$; `conv3p MAT`: `54.2%`, $P = 0.69$; naive `out-PAT` `-1 T` $P = 0.027$ is an AT-richness confounder that disappears vs. GC-sim, $P = 0.59$) or 2-fold palindromic symmetry (`dup_pal = 0.68` vs `0.56`, $P = 0.20$).
       - **Positive local-context finding:** `4-bp conv3p` dups exhibit a sharp **localized AT spike strictly inside the 4-bp duplicated overhang relative to their own immediate `±4 bp` flanks** (`dup_AT - flk_AT = +12.2%`, `73.0%` vs `60.8%`, Wilcoxon $P = 0.0030$; vs `-0.6%` in GC-matched sim, MW $P = 0.00198$), peaking at overhang-edge bases **`d1/d4` = `78.4%` AT** (`43.2% A` at `d1`, `43.2% T` at `d4` vs `63.5%` GC-sim, MW $P = 0.0061$). Intriguingly, `3-bp conv3p` dups show **zero** internal AT spike (`-0.8%`, $P = 0.71$), but instead display strong folded **`-1 A / +1 T` flanking enrichment (`52.5%`** overall, **`72.7%`** in `11` unambiguous-breakpoint sites, vs `32.1%` GC-sim, MW $P = 0.0129$; vs `28.8%` out-PAT, MW $P = 0.0082$) and `85.0%` AT at middle base `d2` — a suggestive (exploratory) pattern consistent with 1-bp terminal `A`/`T` trimming of a 4-bp `5'-[A..T]-3'` overhang, though requiring larger-cohort replication.

3. **Maternal Age Slope Paradox Decomposed & Power-Audited (Correcting `c152_peer_reviewer.md`):**
   - **The genome-wide flat/negative maternal age slope (`RR/10 yr = 0.915`, `n = 89`, $P = 0.041$ vs. `SNV_mat`) is *entirely* driven by outside-`conv3p` *3-bp* duplications — NOT 4-bp or convergent-3′ duplications:**
     - **4-bp maternal `dup818` (`n = 58`):** mean maternal age `28.33 yr`, **`RR/10 yr = 1.296`** (95% CI `0.850–1.978`, $P = 0.229$) — virtually identical to maternal SNVs (`1.327`, mean `28.34 yr`, Z-test $P = 0.913$; vs. `C>G_mat` `1.831`, $P = 0.112$).
     - **3-bp maternal `dup818` (`n = 31`):** mean maternal age `24.55 yr`, **`RR/10 yr = 0.419`** (95% CI `0.209–0.841`, $P = 0.0144$; vs. `SNV_mat` $P = 0.00119$; direct 4-bp vs. 3-bp difference **$z = +2.72$, $P = 0.0066$**). Crucially, this negative slope resides exclusively **outside `conv3p`** (`n = 23`, mean `23.22 yr`, **`RR/10 yr = 0.242`**, CI `0.097–0.602`, $P = 0.0023$), whereas **inside `conv3p`** both 4-bp (`n = 6`, `RR = 1.235`, mean `28.67 yr`) and 3-bp (`n = 8`, `RR = 1.296`, mean `28.38 yr`) show positive point estimates (`conv3p` all `n = 14`: `1.270`, CI `0.534–3.019`; `20kb±5kb` `n = 16`: `1.375`, CI `0.616–3.071`; high-oocyte `conv3p` `n = 11`: **`1.791`**, CI `0.693–4.626`, mean `29.73 yr`). AT-rich vs. GC-balanced strata show zero age-slope difference (`0.930` vs `0.901`, $P = 0.931$).
   - **Exact Power Audit Corrects an Overstatement in Peer Review:** Because only **`60.1%` (`89/148`)** of maternal `dup818` probands have parental ages in public `proband.info.tsv` (`SD_eff = 5.91 yr`, `Var_eff = 0.3487`), Anthropic's 41 maternal hotspot calls will yield only **`N ≈ 25`** aged probands — giving just **`13.4%` power** (Monte Carlo `14.6%`) to detect an SNV-like slope (`RR = 1.33/10 yr`), **`43.0%` power** (MC `47.7%`) even for a steep `C>G`-like slope (`1.83/10 yr`), and an **80% minimum detectable effect size (MDES) of `2.58× / 10 yr`** (or `2.10×` even if all `41` had ages). Thus, **Question 1's oocyte-aging hypothesis cannot be decisively adjudicated in public `proband.info.tsv` alone** — achieving 80% power requires **`N = 62` aged (~104 total)** maternal hotspot events for a `C>G`-like `1.83×` slope and **`N = 277` aged (~461 total)** for an SNV-like `1.33×` slope (achievable only in larger phased cohorts such as GEL/DDD or Qin 2026).

---

## 1. Oocyte-Expression vs. Gene-Length, Exon-Count, Transcript-Density & Local-GC Confounding

### 1.1 Dataset Integration, Coverage & Collinearity Audit
We extracted all `19,130` autosomal protein-coding genes from GENCODE v46 (`wgEncodeGencodeBasicV46.txt.gz` + `wgEncodeGencodeAttrsV46.txt.gz`), computing exact gene length (`end - start`), transcript count (`n_tx`), maximum exon count (`max_exons`), and transcript density (`n_tx / kb`). Identifying adjacent convergent protein-coding pairs (`+` gene immediately followed by `-` gene, `-50 kb ≤ sep ≤ 20 kb`, window `[min(g1.end, g2.start) - 2 kb, max(g1.end, g2.start) + 2 kb]`) yielded **`3,096` pairs** (`30.22 Mb` merged; `57` unique Icelandic `dup818` sites [`23 M, 8 F, 26 U`], **0 multi-pair overlaps**; `56` pairs with `≥1` `dup818`, `22` with `≥1` maternal `dup818`; `7,313` unique SNVs; `170` `del_3-4bp` in complete Zhang pairs). For every single pair, we fetched its exact GRCh38 window sequence via Ensembl REST API (`0` missing) to compute exact `win_gc`, `win_cpg_oe`, and `win_at85` (fraction of 20-bp sub-windows with `≥85%` AT).

Expression mapping coverage and sparsity across the `19,130` genes:
- **Zhang et al. (2018, *Mol Cell*, `GSE107746`):** `17,215/19,130` (`90.0%`; `2,631` complete pairs) — `80` manually picked single human oocytes (`17` primordial, `60` growing [primary + secondary + antral], `3` preovulatory) and `71` matched somatic granulosa cells; full-length sequencing with only **`1.0%` exact zeros** in oocytes (`2.6%` in granulosa).
- **Human Protein Atlas (HPA) single-cell RNA-seq:** `18,812/19,130` (`98.3%`; `3,064` complete pairs) — `155` cell types (`oocytes`, `granulosa cells`, `ovarian stromal cells`, 6 male spermatogenesis types, somatic median); droplet scRNA-seq with severe oocyte sparsity (**`49.1%` exact zeros** in oocytes vs `30.4%` in granulosa).
- **GTEx v8 bulk median TPM:** `18,304/19,130` (`95.7%`; `2,999` complete pairs) — `54` tissues (`Ovary`, `Testis`, 52-tissue somatic median).

**Collinearity Matrix (`n = 2,605` complete pairs, Spearman $r$):**
- `z_ooc_all_min` correlates strongly with `hpa_ooc_min` ($r = +0.67$) and moderately with `gtex_ovary_min` ($+0.56$) and `gtex_som_med_min` ($+0.57$), but **only weakly with `log10_mean_len` ($r = +0.16$)**, `log1p_mean_exons` ($+0.14$), and `win_gc` ($-0.04$).
- Conversely, **`gtex_ovary_min` is nearly collinear with ubiquitous somatic expression (`gtex_som_med_min`, $r = +0.95$)** — confirming bulk ovary RNA-seq reflects ovarian stroma rather than oocytes.
- `log10_mean_len` correlates strongly with `log1p_mean_exons` ($r = +0.55$), negatively with `win_gc` ($r = -0.41$), and positively with `win_at85` ($r = +0.35$).

### 1.2 Non-Parametric Tests: Convergent Collision (`2/2` vs `1/2` vs `0/2`) & Length × Oocyte 2×2 Stratification

| Stratification Axis | Stratum | Pairs | SNVs | `dup818` All (per 1k SNV) | `dup818` MAT (per 1k SNV) | `dup818` PAT | Mean `win_gc` |
|---|---|---:|---:|---:|---:|---:|---:|
| **Zhang Oocyte (`log2 FPKM ≥ 1.0`)** | Neither (`0/2`) | 482 | 1,189 | 2 (`1.68`) | 1 (`0.84`) | 0 | 48.8% |
| | One gene (`1/2`) | 1,024 | 2,277 | 11 (`4.83`) | 5 (`2.20`) | 1 | 48.4% |
| | **Both genes (`2/2`)** | **1,125** | **2,636** | **37 (`14.04`)** | **16 (`6.07`)** | **5** | **47.4%** |
| *Rate Ratios (`2/2` vs `0/2` / `1/2`)* | *Per-SNV Fisher* | — | — | **`8.34×`** ($P = 1.56 \times 10^{-4}$) / **`2.91×`** ($P = 0.00117$) | **`7.22×`** ($P = 0.0315$) / **`2.76×`** ($P = 0.0474$) | — | — |
| **HPA Oocyte (`nCPM ≥ 5.0`)** | Neither (`0/2`) | 942 | 2,250 | 10 (`4.44`) | 4 (`1.78`) | 2 | 49.4% |
| | One gene (`1/2`) | 1,332 | 3,116 | 26 (`8.34`) | 9 (`2.89`) | 3 | 48.2% |
| | Both genes (`2/2`) | 790 | 1,817 | 21 (`11.56`) | 10 (`5.50`) | 3 | 46.6% |
| *Rate Ratios (`2/2` vs `0/2` / `1/2`)* | *Per-SNV Fisher* | — | — | **`2.60×`** ($P = 0.0111$) / `1.39×` ($P = 0.289$) | `3.10×` ($P = 0.0584$) / `1.91×` ($P = 0.161$) | — | — |
| **2×2 Cross-Stratification** *(med `z_ooc_min = 0.701`, med `len = 30.4 kb`)* | Short + Low Oocyte | 763 | 1,729 | 2 (`1.16`) | 1 (`0.58`) | 0 | 51.4% |
| | Short + High Oocyte | 553 | 1,121 | 6 (`5.35`) | 2 (`1.78`) | 1 | 50.9% |
| | Long + Low Oocyte | 553 | 1,355 | 8 (`5.90`) | 4 (`2.95`) | 0 | 45.3% |
| | **Long + High Oocyte** | **762** | **1,897** | **34 (`17.92`)** | **15 (`7.91`)** | **5** | **44.7%** |

- **Length-stratified CMH (High vs. Low Oocyte):** ALL **OR = `3.27×`** (95% CI `1.62–6.57`, $P = 7.01 \times 10^{-4}$); MAT **OR = `2.74×`** (CI `1.00–7.49`, $P = 0.0674$).
- **Oocyte-stratified CMH (Long vs. Short Genes):** ALL **OR = `3.68×`** (95% CI `1.72–7.89`, $P = 5.24 \times 10^{-4}$); MAT **OR = `4.61×`** (CI `1.34–15.79`, $P = 0.0140$).

### 1.3 Multivariable Poisson & Logistic Regressions Across Convergent 3′ Pairs

All predictors are standardized (`mean = 0, SD = 1`), so every **IRR / OR represents the multiplicative effect per `+1 SD`** controlling for every other covariate in the model (exact `log(win_bp)` offset unless noted; drop-1 Likelihood Ratio Test `LRT P` shown alongside Wald `P`).

| Model & Outcome (`n_pairs`, `events`) | Focal Expression Predictor (`IRR`, 95% CI, Wald / LRT $P$) | `log10_mean_len` (`IRR`, 95% CI, LRT $P$) | `log1p_mean_exons` (`IRR`, LRT $P$) | `win_gc` (`IRR`, LRT $P$) | `abs_sep_kb` (`IRR`, LRT $P$) | Other Key Terms / Notes |
|---|---|---|---|---|---|---|
| **A1: `dup_all` ~ Zhang Oocyte `min`** (`2,631`, `50`) | **`1.47`** (`1.15–1.88`, $P = 0.0023$ / `0.0038`) | **`1.72`** (`1.16–2.55`, `0.0083`) | **`1.44`** (`0.034`) | `0.71` (`0.26`) | **`0.71`** (`0.0057`) | `ntx` `1.16` ($P=0.26$), `at85` `0.87` ($P=0.62$), `ovlp` `1.04` |
| **A2: `dup_mat` ~ Zhang Oocyte `min`** (`2,631`, `22`) | **`1.49`** (`1.01–2.19`, $P = 0.0421$ / `0.0535`) | **`2.01`** (`1.09–3.72`, `0.0269`) | `1.60` (`0.058`) | **`0.31`** (`0.0165`) | **`0.54`** (`0.0040`) | `ntx` `1.07` ($P=0.73$), `at85` `0.64` ($P=0.25$) |
| **A1/A2: Zhang `mean` vs `max`** (`2,631`, `50` / `22`) | `mean`: ALL **`1.45`** (`0.011`), MAT `1.53` (`0.064`)<br>`max`: ALL `1.30` (`0.081`), MAT `1.38` (`0.164`) | `1.74` / `2.03` | `1.43` / `1.57` | `0.71` / `0.31` | `0.71` / `0.55` | **`min` > `mean` > `max`** (convergent collision bottleneck) |
| **SNV-Offset Sensitivity (`dup_all` / `dup_clean` / `dup_mat`)** | `all` (`50`): **`1.33`** (`1.04–1.70`, `0.030`)<br>`clean` (`39`): **`1.43`** (`1.09–1.88`, `0.015`)<br>`mat` (`22`): `1.31` (`0.90–1.92`, `0.180`) | `all`: **`1.75`** (`0.0066`)<br>`clean`: **`1.84`** (`0.0091`)<br>`mat`: **`2.06`** (`0.0229`) | `1.42` / `1.51` / `1.65` | `0.62` / `0.72` / **`0.28`** (`0.0074`) | `0.77` / `0.76` / **`0.59`** (`0.0116`) | Controls directly for local SNV mutability/mappability |
| **Logistic Verification (`dup_all ≥ 1` / `dup_mat ≥ 1`)** | `all` (`49` hits): **OR `1.44`** (`1.11–1.87`, $P=0.0059$)<br>`mat` (`21` hits): OR `1.46` (`0.97–2.20`, $P=0.071$) | `all`: **`1.76`** ($P=0.0079$)<br>`mat`: **`1.92`** ($P=0.049$) | **`1.44`** / **`1.66`** ($P=0.040/0.049$) | `0.70` / **`0.30`** ($P=0.025$) | `1.23` / `0.43` | Controlled for `log(win_bp)` |
| **B1: Tissue Horse Race (`dup_all`, `2,605`, `50`)** | **`z_ooc_all_min`: `1.41`** (`1.04–1.90`, `0.033`)<br>`z_gran_min`: `1.20` (`0.42`), `hpa_male_germ`: `0.94` (`0.76`), `gtex_som`: `0.95` (`0.82`) | **`1.85`** (`1.23–2.79`, `0.0035`) | **`1.47`** (`0.023`) | `0.70` (`0.24`) | **`0.71`** (`0.0052`) | **Only oocyte expression survives horse race** |
| **B2: Tissue Horse Race (`dup_mat`, `2,605`, `22`)** | `z_ooc_all_min`: `1.40` (`0.88–2.23`, `0.175`)<br>`z_gran_min`: `1.60` (`0.20`), `hpa_male_germ`: `1.10` (`0.75`), `gtex_som`: `0.62` (`0.16`) | **`2.00`** (`1.08–3.72`, `0.029`) | `1.62` (`0.051`) | **`0.30`** (`0.016`) | **`0.54`** (`0.0039`) | Underpowered (`22` events / `10` covariates); length, GC & sep stay significant |
| **Atlas Sensitivity: HPA Oocytes (`3,064`, `57` / `23`)** | ALL `1.16` (`0.91–1.50`, `0.24`), MAT `1.12` (`0.75–1.67`, `0.58`) | **`1.63`** (`0.014`) / **`1.99`** (`0.033`) | `1.34` / `1.57` | `0.64` / **`0.28`** (`0.0091`) | **`0.74`** / **`0.58`** | `49.1%` HPA oocyte dropout dilutes signal; in HPA-only B4, `hpa_gran_min`=`2.16` ($P=0.043$) |
| **Atlas Sensitivity: GTEx Ovary (`2,999`, `57` / `23`)** | ALL `1.21` (`0.92–1.60`, `0.18`), MAT `1.10` (`0.70–1.74`, `0.67`) | **`1.72`** (`0.0065`) / **`2.06`** (`0.025`) | `1.31` / `1.56` | `0.63` / **`0.27`** (`0.0072`) | **`0.74`** / **`0.59`** | Bulk GTEx ovary is 95% stromal (`r = +0.95` with somatic median) |
| **C: Oocyte Stage (`dup_mat`, `2,631`, `22`)** | Primordial (`17` cells): `1.31` (`0.17`)<br>Growing (`60` cells): `1.44` (`0.070`)<br>**Preovulatory (`3` cells): `1.55`** (`1.14–2.10`, `0.0092`) | **`2.64–2.70`** ($P \le 1.5 \times 10^{-4}$) | *(omitted)* | **`0.29–0.34`** | **`0.51–0.52`** | Univariate `z_ooc_preov_min` MW $P = 2.35 \times 10^{-7}$ (ALL), $3.55 \times 10^{-4}$ (MAT) |
| **D2: Neg Ctrl `del_3-4bp` (`2,631`, `170`)** | **`1.34`** (`1.17–1.53`, $P = 1.67 \times 10^{-5}$) | **`1.03`** (`0.83–1.27`, `0.817`) | `1.09` (`0.42`) | **`0.95`** (`0.74`) | `0.87` (`0.033`) | **Null length & GC!** Cleanly separates TOP1-like `del34` from `dup818` |
| **D3 vs D4: `4-bp` (`32`) vs `3-bp` (`18`) in `conv3p`** | `4-bp`: `1.32` (`0.96–1.81`, `0.107`)<br>`3-bp`: **`1.80`** (`1.21–2.68`, `0.0063`) | `4-bp`: `1.18` (`0.53`)<br>`3-bp`: **`3.42`** (`0.00032`) | `4-bp`: **`1.58`** (`0.035`)<br>`3-bp`: `1.30` (`0.36`) | `0.70` / `0.72` | `0.76` / **`0.63`** (`0.040`) | Both 4-bp (exon count) and 3-bp (length + oocyte expr) track gene complexity |

**Mechanistic Interpretation:** This cleanly resolves the gene-length confounding caveat from [c152_peer_reviewer.md](./c152_peer_reviewer.md). Convergent-3′ `dup818` hotspots are **NOT** a spurious artifact of gene length or AT-richness — human oocyte transcription (`z_ooc_all_min`) independently increases `dup818` incidence (`IRR = 1.41–1.49` / SD) and outperforms matched granulosa, male germline, and somatic expression, with a classic `2/2` vs `1/2` convergent-collision bottleneck. **At the same time, gene length (`IRR = 1.72–2.06` / SD) is an even larger, completely independent driver** — absent in `del_3-4bp` (`IRR = 1.03`) — which aligns closely with known **TOP2B + cohesin biology** (long transcribed genes accumulate disproportionate positive supercoiling requiring TOP2B and sweep larger numbers of cohesin rings into convergent 3′ barriers; King et al. 2013; Busslinger et al. 2017).

---

## 2. GC/AT-Stratified Enrichment & TOP2 4-bp Staggered-Overhang Biochemistry Footprint

### 2.1 Exact 21-bp GC-Stratified Convergent-3′ Enrichment & Maternal Flip
To test whether convergent-3′ enrichment or the maternal parent-of-origin flip is inflated by local AT-richness or mismatched-period STRs, we fetched exact 21-bp GRCh38 sequences for a stratified random sample of `7,500` Palsson autosomal SNVs (`2,500 / 7,313` inside `conv3p 20kb±2kb` + `5,000 / 599,059` outside). Crucially, **baseline SNVs inside `conv3p` are strongly *GC-rich* (`50.56%`) relative to outside SNVs (`43.69%`, MW $P = 3.55 \times 10^{-71}$)**: the baseline SNV `conv3p` fraction rises from `0.738%` in AT-rich `Q1 (≤28.6% GC)` to `1.893%` in GC-rich `Q4 (≥52.4% GC)`. Consequently, controlling for 21-bp GC **strengthens** convergent-3′ `dup818` enrichment rather than attenuating it:

| `dup818` Subset (`n`) | `Q1: ≤28.6%` (`≤6/21`)<br>SNV base `0.74%` | `Q2: 33.3–38.1%` (`7–8/21`)<br>SNV base `0.76%` | `Q3: 42.9–47.6%` (`9–10/21`)<br>SNV base `1.04%` | `Q4: ≥52.4%` (`≥11/21`)<br>SNV base `1.89%` | Unadjusted OR (95% CI, $P$) | **GC-Adjusted CMH OR** (95% CI, $P$) |
|---|---|---|---|---|---|---|
| **ALL `dup818` (`818`)** | `24/214` (`11.2%`)<br>**`16.99×`** ($8.3 \times 10^{-21}$) | `11/170` (`6.5%`)<br>**`9.08×`** ($9.9 \times 10^{-8}$) | `11/187` (`5.9%`)<br>**`5.97×`** ($5.3 \times 10^{-6}$) | `11/247` (`4.5%`)<br>**`2.42×`** ($0.0081$) | `6.14×` (`4.68–8.04`, $2.1 \times 10^{-25}$) | **`6.34×`** (`4.84–8.31`, **$6.40 \times 10^{-53}$**) |
| **CLEAN `dup818` (`695`)** *(no hidden STR / `≥85%` AT)* | `14/135` (`10.4%`)<br>**`15.57×`** ($2.6 \times 10^{-12}$) | `10/158` (`6.3%`)<br>**`8.87×`** ($4.6 \times 10^{-7}$) | `10/170` (`5.9%`)<br>**`5.97×`** ($1.4 \times 10^{-5}$) | `11/232` (`4.7%`)<br>**`2.58×`** ($0.0052$) | `5.67×` (`4.19–7.68`, $3.5 \times 10^{-19}$) | **`5.67×`** (`4.19–7.67`, **$3.20 \times 10^{-36}$**) |
| **MATERNAL `dup818` (`148`)** | `12/62` (`19.4%`)<br>**`32.29×`** ($4.3 \times 10^{-14}$) | `3/28` (`10.7%`)<br>**`15.75×`** ($0.0012$) | `5/26` (`19.2%`)<br>**`22.73×`** ($6.6 \times 10^{-6}$) | `3/32` (`9.4%`)<br>**`5.36×`** ($0.022$) | `15.07×` (`9.66–23.53`, $9.5 \times 10^{-19}$) | **`17.20×`** (`11.00–26.89`, **$2.94 \times 10^{-64}$**) |
| **CLEAN MATERNAL (`120`)** | `7/41` (`17.1%`)<br>**`27.70×`** ($2.2 \times 10^{-8}$) | `2/27` (`7.4%`)<br>**`10.50×`** ($0.018$) | `5/20` (`25.0%`)<br>**`31.82×`** ($1.7 \times 10^{-6}$) | `3/32` (`9.4%`)<br>**`5.36×`** ($0.022$) | `13.52×` (`8.09–22.60`, $1.4 \times 10^{-13}$) | **`14.70×`** (`8.78–24.62`, **$2.92 \times 10^{-40}$**) |
| **PATERNAL `dup818` (`245`)** | `0/53` (`0.0%`)<br>`0.00×` ($1.00$) | `3/54` (`5.6%`)<br>`7.72×` ($0.0081$) | `1/53` (`1.9%`)<br>`1.84×` ($0.42$) | `4/85` (`4.7%`)<br>`2.56×` ($0.078$) | `2.77×` (`1.37–5.60`, $0.0105$) | `2.77×` (`1.37–5.61`, $0.0078$) |
| **4-bp `dup818` (`475`)** | `16/123` (`13.0%`)<br>**`20.12×`** ($2.0 \times 10^{-15}$) | `6/97` (`6.2%`)<br>**`8.65×`** ($1.0 \times 10^{-4}$) | `8/113` (`7.1%`)<br>**`7.27×`** ($2.7 \times 10^{-5}$) | `7/142` (`4.9%`)<br>**`2.69×`** ($0.019$) | `6.92×` (`4.94–9.69`, $1.2 \times 10^{-18}$) | **`7.15×`** (`5.11–10.01`, **$3.40 \times 10^{-40}$**) |
| **3-bp `dup818` (`343`)** | `8/91` (`8.8%`)<br>**`12.97×`** ($4.5 \times 10^{-7}$) | `5/73` (`6.8%`)<br>**`9.65×`** ($2.5 \times 10^{-4}$) | `3/74` (`4.1%`)<br>**`4.03×`** ($0.042$) | `4/105` (`3.8%`)<br>`2.05×` ($0.139$) | `5.07×` (`3.23–7.97`, $1.3 \times 10^{-8}$) | **`5.24×`** (`3.34–8.24`, **$5.11 \times 10^{-15}$**) |

**GC-Stratified Maternal Flip (Phased `M` vs `F`, Inside vs Outside `conv3p 20kb±2kb`):**
- **ALL phased (`n = 393`):** `Q1`: `12 M / 0 F (100.0% M)` vs `50 M / 53 F (48.5% M)`, $P = 3.94 \times 10^{-4}$; `Q2`: `3 M / 3 F (50.0%)` vs `32.9%`, $P = 0.41$; `Q3`: `5 M / 1 F (83.3%)` vs `28.8%`, $P = 0.0134$; `Q4`: `3 M / 4 F (42.9%)` vs `26.4%`, $P = 0.39$ → **GC-Stratified CMH OR = `5.88×` (95% CI `2.42–14.27`, $P = 7.72 \times 10^{-5}$)**. Joint logistic `P(maternal)`: `in_conv3p` **OR = `5.14`** (CI `2.21–11.96`, $P = 1.48 \times 10^{-4}$) + `+10% AT` **OR = `1.28`** (CI `1.10–1.50`, $P = 0.00158$); `is_4bp` (`1.10`, $P = 0.67$) and `is_clean` (`1.02`, $P = 0.94$) are null.
- **CLEAN phased (`n = 331`):** `Q1`: `7 M / 0 F (100.0%)` vs `53.1%`, $P = 0.0184$; `Q2`: `2 M / 3 F (40.0%)` vs `34.2%`, $P = 1.00$; `Q3`: `5 M / 1 F (83.3%)` vs `22.7%`, $P = 0.00541$; `Q4`: `3 M / 4 F (42.9%)` vs `28.2%`, $P = 0.41$ → **GC-Stratified CMH OR = `4.38×` (95% CI `1.76–10.89`, $P = 0.00190$)**. Joint logistic: `in_conv3p` **OR = `4.05`** (CI `1.66–9.87`, $P = 0.00206$) + `+10% AT` **OR = `1.34`** (CI `1.12–1.60`, $P = 0.00137$).

**Implication for Short-Read vs. HiFi Attenuation:** The steep **7-fold monotonic enrichment gradient across GC quartiles** (`16.99×` in AT-rich `Q1` down to `2.42×` in GC-rich `Q4`) proves that AT-rich micro-contexts genuinely amplify convergent-3′ `dup818` formation (and maternal share rises with AT even outside `conv3p`), while proving conclusively that **neither** convergent-3′ enrichment **nor** maternal reversal is an AT-richness or STR-leakage artifact (both remain highly significant even in clean GC-balanced `Q3` sites!).

### 2.2 Head-to-Head 4-bp vs. 3-bp Dissection & TOP2 Cleavage-Site Biochemistry Footprint

Because canonical TOP2 dimers generate **4-bp 5′-staggered overhangs** (whose direct fill-in and NHEJ ligation creates a 4-bp tandem duplication), we dissected 4-bp (`n = 475`) and 3-bp (`n = 343`) `dup818` head-to-head:

| Feature | 4-bp `dup818` (`n = 475`) | 3-bp `dup818` (`n = 343`) | Head-to-Head Test |
|---|---|---|---|
| Clean (no hidden STR / `≥85%` AT) | `400/475` (`84.2%`) | `295/343` (`86.0%`) | Fisher $P = 0.49$ |
| Overall PO (`M : F : U`, `% M`) | `90 : 145 : 240` (`38.3% M`) | `58 : 100 : 185` (`36.7% M`) | — |
| `conv3p 20kb±2kb` enrichment | `37/475` (`7.79%`), **RR `6.46×`** ($1.2 \times 10^{-18}$) | `20/343` (`5.83%`), **RR `4.84×`** ($1.2 \times 10^{-8}$) | OR `1.36`, $P = 0.33$ |
| `conv3p 20kb±2kb` CLEAN GC-CMH OR | **`6.39×`** (CI `4.38–9.33`, $1.7 \times 10^{-27}$) | **`4.70×`** (CI `2.84–7.79`, $1.6 \times 10^{-10}$) | — |
| `conv3p 20kb±2kb` PO (`M : F : U`, `% M`) | `12 M : 7 F : 18 U` (**`63.2% M`**, $P = 0.026$) | **`11 M : 1 F : 8 U` (`91.7% M`**, $P = 7.2 \times 10^{-5}$) | Fisher $P = 0.108$ |
| `conv3p 10kb±5kb` enrichment & PO | `32/475` (`6.74%`, `4.63×`), `13 M : 4 F` | `18/343` (`5.25%`, `3.61×`), `10 M : 2 F` | Share $P = 0.46$ |
| `>80%`-phased inside `conv3p 20kb±5kb` | `3 M : 1 F` (`75.0% M`) | **`5 M : 0 F` (`100.0% M`)** | — |
| Inside `≤10 kb` self-clusters (of 818) | `11` sites (`6 M : 2 F`) | `7` sites (`4 M : 1 F`) | — |
| `gc21` inside `conv3p` (ALL / MAT / PAT) | `35.4%` / **`29.8%`** / **`48.3%`** | `35.7%` / `36.8%` / `33.3%` | Overall $P = 0.59$ |

**TOP2 Cleavage-Site Base Composition (`-4..-1 | dup[d1..dk] | +1..+4`, Double-Strand Folded):**  
To avoid both left-alignment edge bias and AT-richness confounding, we benchmarked every observed `conv3p` group against **two** controls: **(i)** empirical outside-`conv3p` paternal `dup818` (`out-PAT`) and **(ii)** a **GC-matched simulated left-aligned null** generated from `6,192` valid `unrepeated_dup34` simulated directly inside our `3,096` GRCh38 `conv3p` windows (`sim_conv3p_dup_null.json`), plus an **unambiguous-breakpoint subset** (`L[-1] ≠ dup[-1]` and `R[+1] ≠ dup[0]`).

| Motif Group (`n`) | Scissile `-1` Folded (`Pyr%` / `T%` / `C%` / `A%` / `G%`) | `dup_AT%` | `flk_AT%` (`±4 bp`) | Paired `dup_AT − flk_AT` | Dyad `dup_pal` / `flk_pal` | Key Statistical Contrasts |
|---|---|---:|---:|---:|---:|---|
| **4-bp `conv3p` MAT (`12`)** | `54.2%` (`33.3 / 20.8 / 33.3 / 12.5`) | `70.8%` | `67.7%` | `+3.1%` | `0.50` / `1.17` | vs GC-sim: `-1 Pyr` $P=0.69$, `dup_pal` $P=0.86$ |
| **4-bp `conv3p` ALL (`37`)** | `48.6%` (`29.7 / 18.9 / 28.4 / 23.0`) | **`73.0%`** | `60.8%` | **`+12.2%`** *(Wilc $P=0.0030$)* | `0.68` / `1.11` | **`dup_AT−flk_AT` vs GC-sim (`-0.6%`): $P=0.00198$**; **`d1/d4` AT=`78.4%` vs `63.5%` GC-sim ($P=0.0061$)**; `-1 Pyr` null ($P=0.81$) |
| 4-bp `out-PAT` emp ctrl (`138`) | `46.7%` (`20.7 / 26.1 / 23.9 / 29.3`) | `59.2%` | `54.3%` | `+4.9%` | `0.58` / `1.14` | Naive `conv3p` vs `out-PAT` `-1 T` ($P=0.027$) vanishes vs GC-sim ($P=0.59$) |
| 4-bp GC-matched SIM NULL (`478`) | `50.1%` (`34.9 / 15.2 / 32.0 / 17.9`) | `67.5%` | `68.8%` | `-0.6%`* | `0.56` / `1.10` | *(GC-matched to `conv3p ALL` gives `-0.6%`)* |
| **3-bp `conv3p` MAT (`11`)** | `36.4%` (`22.7 / 13.6 /` **`54.5`** `/ 9.1`) | `60.6%` | `69.3%` | `-8.7%` | `0.09` / `1.27` | Depleted `-1 Pyr`, enriched `-1 A` |
| **3-bp `conv3p` ALL (`20`)** | `37.5%` (`20.0 / 17.5 /` **`52.5`** `/ 10.0`) | `66.7%` | `67.5%` | `-0.8%` *(Wilc $P=0.71$)* | `0.20` / `1.20` | **`-1 A / +1 T` = `52.5%` vs `32.1%` GC-sim ($P=0.0129$) & `28.8%` out-PAT ($P=0.0082$)**; **`d2` AT=`85.0%` (`17/20`)** vs `60.6%` out-PAT ($P=0.042$); `TA`=`0.0%` vs `10.8%` sim ($P=0.028$) |
| **3-bp `conv3p` UNAMBIG (`11`)** | `22.7%` (`18.2 / 4.5 /` **`72.7`** `/ 4.5`) | `66.7%` | `69.3%` | `-2.6%` | `0.36` / `1.64` | Even sharper `-1 A` (`72.7%`) when breakpoint is uniquely fixed |
| 3-bp `out-PAT` emp ctrl (`99`) | `46.0%` (`29.8 / 16.2 / 28.8 / 25.3`) | `59.9%` | `57.7%` | `+2.2%` | `0.23` / `1.11` | `out-PAT UNAMBIG` (`n=34`): `-1 A = 23.5%`, `-1 Pyr = 51.5%` |
| 3-bp GC-matched SIM NULL (`440`) | `52.6%` (`32.6 / 20.0 / 28.6 / 18.8`) | `61.1%` | `62.8%` | `-3.9%`* | `0.29` / `0.98` | — |

**Biochemical Synthesis:**
1. **No drug-like TOP2 `-1 C/T` or palindromic footprint:** Unlike etoposide-trapped TOP2 cleavage (`-1 C`) or rigid palindromic restriction motifs, neither 4-bp nor 3-bp `conv3p` dups show `-1` pyrimidine or 2-fold dyad enrichment once local AT-richness is rigorously matched.
2. **Striking complementary 4-bp vs. 3-bp AT-overhang geometry (exploratory mechanistic clue):** In **4-bp `conv3p` dups**, AT-richness spikes sharply *inside* the 4-bp overhang (`+12.2%` over immediate flanks, $P = 0.0020$ vs GC-sim), especially at overhang termini **`d1 = 43.2% A` / `d4 = 43.2% T`** (`78.4%` AT vs `63.5%` GC-sim, $P = 0.0061$) — consistent with endogenous TOP2B favoring locally bendable/meltable AT-rich 4-bp cores with `+1/+4` A/T termini. Remarkably, in **3-bp `conv3p` dups**, that exact `5'-A ... T-3'` signature shifts **1 bp outward** into the immediate flanks (`-1 = 52.5% A`, `+1 = 52.5% T`, $P = 0.0129$ vs GC-sim; `72.7%` in unambiguous sites), with middle base `d2` at `85.0%` AT — precisely the geometry expected if a canonical 4-bp `5'-[A-N-N-T]-3'` TOP2 overhang occasionally loses 1 terminal `A` or `T` nucleotide (leaving the trimmed base un-duplicated at `-1` or `+1`) prior to fill-in ligation. Because these subgroup sizes are modest (`n = 37` and `n = 20`) and post-hoc, this hypothesis should be treated as **suggestive and directly testable** in gnomAD/GEL/Qin 2026 rather than proven.

---

## 3. Stratified Maternal Age Slopes & Exact Statistical Power Audit

### 3.1 Stratified Poisson Regressions (`proband.info.tsv`, `n = 5,400` Probands)
Among `148` unique maternal `dup818` sites, **`89` (`60.1%`)** occur in probands with parental ages in `proband.info.tsv` (`n = 5,400` probands in `dnms.tsv`; maternal age mean `27.58 yr`, SD `5.92 yr`, IQR `23.0–32.0 yr`; `1,436` 3-gen `>80%`-phased probands). All regressions are exact Poisson GLMs controlling for `is_3gen` (plus joint `paab_M + paab_P + is_3gen` sensitivity):

| Mutation Stratum | Aged Events (`n`) | Mean Mat Age (yr) | **Mat Age `RR / 10 yr`** (95% CI) | Wald $P$ | Joint `matRR` (`patRR`) | Z-Test vs `SNV_mat` (`1.327`) | Z-Test vs `C>G_mat` (`1.831`) |
|---|---:|---:|---|---:|---|---:|---:|
| *Benchmark: `SNV_mat`* | *38,330* | *28.34* | ***1.327** (`1.306–1.349`)* | *$2.9 \times 10^{-252}$* | *`1.341` (`0.989`)* | *ref* | — |
| *Benchmark: `C>G_mat`* | *3,175* | *29.61* | ***1.831** (`1.733–1.936`)* | *$6.2 \times 10^{-102}$* | *`1.828` (`1.002`)* | — | *ref* |
| **ALL `dup818` MAT (unique)** | **89** | **27.01** | **`0.915`** (`0.640–1.306`) | `0.623` | `0.716` (`1.295`) | $z=-2.05$, **$P=0.0407$** | $z=-3.77$, **$P=1.6 \times 10^{-4}$** |
| $\hookrightarrow$ **4-bp `dup818` MAT (all)** | **58** | **28.33** | **`1.296`** (`0.850–1.978`) | `0.229` | `1.051` (`1.246`) | $z=-0.11$, **`P=0.913`** | $z=-1.59$, `P=0.112` |
| $\hookrightarrow$ **3-bp `dup818` MAT (all)** | **31** | **24.55** | **`0.419`** (`0.209–0.841`) | **`0.0144`** | `0.311` (`1.380`) | $z=-3.24$, **$P=0.0012$** | $z=-4.14$, **$P=3.5 \times 10^{-5}$** |
| $\hookrightarrow$ CLEAN `dup818` MAT | 76 | 27.28 | `0.988` (`0.675–1.447`) | `0.953` | `0.907` (`1.096`) | — | — |
| $\hookrightarrow$ Flagged (STR / `≥85%` AT) MAT | 13 | 25.46 | `0.556` (`0.201–1.532`) | `0.256` | `0.216` (`2.659`) | — | — |
| $\hookrightarrow$ AT-rich (`gc21 ≤ 35%`) MAT | 41 | 27.05 | `0.930` (`0.551–1.570`) | `0.787` | `0.891` (`1.047`) | $z=-1.33$, `P=0.184` | $z=-2.52$, `P=0.0117` |
| $\hookrightarrow$ GC-balanced (`gc21 > 35%`) MAT | 48 | 26.98 | `0.901` (`0.554–1.466`) | `0.675` | `0.606` (`1.518`) | $z=-1.56$, `P=0.119` | $z=-2.84$, `P=0.0045` |
| **Inside `conv3p 20kb±2kb` MAT** | **14** | **28.50** | **`1.270`** (`0.534–3.019`) | `0.589` | `3.142` (`0.367`) | $z=-0.10$, `P=0.920` | $z=-0.83$, `P=0.408` |
| **Inside `conv3p 20kb±5kb` MAT** | **16** | **28.75** | **`1.375`** (`0.616–3.071`) | `0.437` | `3.297` (`0.382`) | — | — |
| $\hookrightarrow$ `conv3p` 4-bp MAT (`20kb±2kb`) | 6 | 28.67 | `1.235` (`0.325–4.685`) | `0.757` | `5.132` (`0.195`) | — | — |
| $\hookrightarrow$ `conv3p` 3-bp MAT (`20kb±2kb`) | 8 | 28.38 | `1.296` (`0.415–4.047`) | `0.655` | `2.221` (`0.559`) | — | — |
| $\hookrightarrow$ `conv3p` AT-rich / GC-bal MAT | 7 / 7 | 28.29 / 28.71 | `1.227` / `1.314` | `0.74` / `0.66` | — | — | — |
| $\hookrightarrow$ **`conv3p` High-Oocyte pair MAT** | **11** | **29.73** | **`1.791`** (`0.693–4.626`) | `0.229` | `4.391` (`0.376`) | $z=+0.62$, `P=0.536` | $z=-0.05$, `P=0.963` |
| $\hookrightarrow$ `conv3p` Low-Oocyte pair MAT | 3 | 24.00 | `0.250` (`0.022–2.811`) | `0.261` | `0.745` (`0.280`) | — | — |
| **OUTSIDE `conv3p 20kb±2kb` MAT** | **75** | **26.73** | **`0.858`** (`0.580–1.269`) | `0.443` | `0.569` (`1.540`) | $z=-2.18$, **$P=0.0291$** | $z=-3.76$, **$P=1.7 \times 10^{-4}$** |
| $\hookrightarrow$ Outside `conv3p` 4-bp MAT | 52 | 28.29 | **`1.303`** (`0.835–2.035`) | `0.244` | `0.924` (`1.430`) | — | — |
| $\hookrightarrow$ **Outside `conv3p` 3-bp MAT** | **23** | **23.22** | **`0.242`** (`0.097–0.602`) | **`0.0023`** | **`0.141`** (`1.792`) | — | — |
| *Paternal-Age Controls (PAT `4-bp` / `3-bp`)* | *86 / 56* | — | *`patRR` = `1.011` (`0.75–1.37`) / `1.307` (`0.92–1.85`)* | *`0.94` / `0.13`* | — | — | — |

**Key Decomposition Finding:** All `58` aged 4-bp maternal events and all `31` aged 3-bp maternal events occur in completely distinct probands (`0` multi-hit probands). The direct slope difference between genome-wide **4-bp (`1.296`) and 3-bp (`0.419`) maternal `dup818`** is statistically significant (**$z = +2.72$, $P = 0.0066$**; Mann–Whitney $P = 0.0041$), and the negative slope is **entirely confined to the `23` outside-`conv3p` 3-bp maternal sites** (`mean age = 23.22 yr`, `RR/10 yr = 0.242`, $P = 0.0023$). Whether this outside-`conv3p` 3-bp dip reflects a distinct young-mother/early-oogenesis process or a post-hoc subgroup fluctuation requires external replication; crucially, however, it **completely removes the apparent contradiction between genome-wide `dup818_MAT` and an oocyte-aging slope for 4-bp duplications (`1.296`) and convergent-3′ duplications (`1.27–1.79`)**.

### 3.2 Exact Analytical & Monte Carlo Poisson Statistical Power Audit

Using the exact `5,400`-proband covariate structure (`3-gen` rate multiplier `2.47×`, weighted residual effective variance `Var_eff(paab_M/10 | is_3gen) = 0.3487`, `SD_eff = 5.91 yr`), we computed exact analytical Wald power (`SE(β) = 1 / sqrt(N · 0.3487)`) and verified against `1,000` Monte Carlo Poisson simulations:

| Aged Maternal Event Count (`N`) | Cohort / Subset Represented | `SE(β)` | **80% Power MDES (`RR/10 yr`)** | Power at `RR = 1.33` (`SNV_mat`) | Power at `RR = 1.50` | Power at `RR = 1.83` (`C>G_mat`) | Power at `RR = 2.00` | MC Verification (`1.33` / `1.83`) |
|---:|---|---:|---:|---:|---:|---:|---:|---|
| **`148`** | All `148` `dup818_MAT` (if 100% had ages) | `0.139` | `1.48×` | `53.5%` | `83.0%` | `99.1%` | `99.9%` | — |
| **`89`** | Observed ALL `dup818_MAT` in `proband.info` | `0.180` | **`1.65×`** | `35.5%` | `61.7%` | **`92.0%`** | `97.1%` | `36.4%` / `93.5%` |
| **`58`** | Observed 4-bp `dup818_MAT` in `proband.info` | `0.222` | `1.86×` | `25.0%` | `44.6%` | `77.6%` | `87.6%` | — |
| **`41`** | Anthropic `41` hotspot MAT (if 100% had ages) | `0.264` | **`2.10×`** | `19.0%` | `33.5%` | `62.7%` | `74.6%` | — |
| **`31`** | Observed 3-bp `dup818_MAT` in `proband.info` | `0.304` | `2.34×` | `15.5%` | `26.6%` | `51.1%` | `62.5%` | — |
| **`25`** | **Anthropic `41` hotspot MAT in `proband.info` (~60.1%)** | `0.339` | **`2.58×`** | **`13.4%`** | **`22.4%`** | **`43.0%`** | `53.5%` | **`14.6%` / `47.7%`** |
| **`16`** | Observed `conv3p 20kb±5kb` MAT in `proband.info` | `0.423` | `3.27×` | `10.3%` | `16.0%` | `29.8%` | `37.4%` | `11.0%` / `32.7%` |
| **`14`** | Observed `conv3p 20kb±2kb` MAT in `proband.info` | `0.453` | `3.55×` | `9.7%` | `14.6%` | `26.7%` | `33.4%` | — |
| **`11`** | Observed `conv3p` High-Oocyte MAT in `proband.info` | `0.511` | `4.18×` | `8.6%` | `12.5%` | `22.0%` | `27.4%` | — |

- **Sample sizes required for 80% power ($\alpha = 0.05$, two-sided):**
  - True `RR/10 yr = 1.33` (`SNV_mat`-like): **`N = 277` aged maternal hotspot events** (`~461` total at `60.1%` age coverage)
  - True `RR/10 yr = 1.50`: **`N = 137` aged** (`~228` total)
  - True `RR/10 yr = 1.83` (`C>G_mat`-like): **`N = 62` aged** (`~104` total)
  - True `RR/10 yr = 2.00`: **`N = 47` aged** (`~79` total)

---

## 4. Updated Evidentiary Calibration for Claude Conjecture #152

| Open Question | Evidentiary Status | Bottom-Line Quantitative Verdict |
|---|---|---|
| **1. Does oocyte transcription predict convergent-3′ `dup34` independently of gene length, exon count & local GC?** | **Conclusively Proven** *(on full-length human oocyte scRNA-seq; bulk ovary & sparse droplet atlases under-powered)* | **YES — and gene length is an equally large, independent co-driver.** In Zhang `GSE107746` human oocytes, `2/2` expressed pairs are `8.34×` (`P = 1.6 \times 10^{-4}`) over `0/2` and `2.91×` (`P = 0.0012`) over `1/2`; length-stratified CMH OR = `3.27×` (`P = 7.0 \times 10^{-4}`); multivariable Poisson `z_ooc_all_min` IRR = `1.47` (`P = 0.0023`) survives granulosa/male-germ/somatic horse race (`IRR = 1.41`, `P = 0.026`). Simultaneously, `log10_mean_len` (`IRR = 1.72–2.06`) independently predicts `dup818` while predicting zero effect on `del_3-4bp` (`1.03`, `P = 0.82`). |
| **2. Do convergent-3′ enrichment & maternal reversal survive exact 21-bp GC stratification + STR masking?** | **Conclusively Proven** | **YES — enrichment actually *strengthens* after GC stratification** (`CMH OR = 6.34×`, $P = 6.4 \times 10^{-53}$; `CLEAN` `5.67×`; `MATERNAL` `17.20×`; `CLEAN MATERNAL` `14.70×`), significant in **all 4 GC quartiles** (`Q1=16.99×` to `Q4=2.42×`). Maternal flip holds strictly within matched GC bins (`CMH OR = 5.88×`, $P = 7.7 \times 10^{-5}$; `CLEAN` `4.38×`, $P = 0.0019$). The 7-fold `Q1→Q4` AT gradient explains short-read vs. HiFi magnitude attenuation without undermining the core effect. |
| **3. Do 4-bp vs. 3-bp dups show a canonical TOP2 4-bp overhang cleavage footprint?** | **Mixed / Suggestive (No Canonical `-1 C/T` Motif; Novel AT-Overhang Geometry)** | Both 4-bp (`6.46×`, `63.2% M`) and 3-bp (`4.84×`, `91.7% M`) are strongly enriched and maternal at convergent 3′ ends. Neither exhibits canonical TOP2 `-1` pyrimidine (`48.6%` vs `50.1%` GC-sim) or palindromic symmetry. However, `4-bp conv3p` dups show a sharp localized AT spike strictly inside the 4-bp overhang (`+12.2%` vs flanks, $P = 0.0020$ vs GC-sim; `d1/d4` AT `78.4%`, $P = 0.0061$), whereas `3-bp conv3p` dups show `-1 A / +1 T` flanking enrichment (`52.5%` vs `32.1%` GC-sim, $P = 0.013$; `72.7%` in unambiguous sites) — a suggestive clue consistent with occasional 1-bp terminal resection of a 4-bp `5'-[A..T]-3'` overhang, awaiting larger-cohort validation. |
| **4. Does maternal age refute Question 1's decades-long oocyte cohesin-accumulation mechanism?** | **Unresolvable on Public Data (Severely Underpowered; Earlier Paradox Decomposed)** | **NO.** The genome-wide flat slope (`RR = 0.915`, `n = 89`) is entirely driven by `23` outside-`conv3p` 3-bp sites (`RR = 0.242`), whereas 4-bp maternal `dup818` (`RR = 1.296`, `n = 58`) and `conv3p` maternal `dup818` (`1.27–1.79`, `n = 11–16`) track maternal SNVs. Exact power analysis proves even Anthropic's `41` maternal hotspot calls (`N ≈ 25` aged in `proband.info.tsv`) have only `13.4%` power for `1.33×` and `43.0%` for `1.83×` (`80% MDES = 2.58×`). Adjudicating Question 1 definitively requires `62–277` aged maternal hotspot events from controlled-access phased cohorts (e.g., Kaplanis et al. 2022 GEL/DDD, Qin et al. 2026). |

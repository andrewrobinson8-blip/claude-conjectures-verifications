# Red-Team Adversarial Audit: Claude Conjecture #152

**Target:** *Conjecture #152 (v4): "De novo 3–4-bp duplications in human genomic hotspots may be predominantly maternal, unlike most germline mutations"*  
**Reproducible Script:** [`scripts/redteam.py`](../scripts/redteam.py)  
**Raw Data Audited:** Palsson et al. 2025 Icelandic cohort (`dnms.tsv`, `proband.info.tsv`, `oNCOs.tsv`, `maps.mat.tsv`, `maps.pat.tsv`), GRCh38 ±30-bp flanks (`hg38_flanks_ins34.json`), and Kim et al. 2024 Korean autism cohort (`korean_moesm3.xlsx`, Sheet 2A).

---

## Executive Verdict

We first recovered the **exact 818 autosomal 3–4-bp duplication sites** analyzed in Conjecture #152 (3–4-bp insertions duplicating an adjacent, previously unrepeated, aperiodic sequence: **833 calls → 818 unique sites**; `148` maternal, `245` paternal, `425` untraced). Subtracting the conjecture's published non-hotspot counts (`107` maternal, `244` paternal, `389` untraced = `740` sites) from our exact totals exposes the conjecture's small-cell censored hotspot count: **41 maternal, 1 paternal, and 36 untraced** (`41/42 = 97.6%` maternal; Fisher $P = 2.28 \times 10^{-18}$), rather than "at most 4 paternal."

We then subjected Conjecture #152 to **six adversarial attack vectors**. **The core maternal-bias observation in Icelandic 3–4-bp duplications SURVIVES every standard statistical/recombination/phasing/sibling confounder**, **BUT three major red-team attacks LANDED HARD** against the conjecture's **magnitude (17–42×)**, **purity (sequence/STR/gnomAD artifacts)**, and **proposed decades-long oocyte cohesin mechanism (Question 1)**:

| # | Adversarial Attack Vector | Outcome | Core Empirical Finding |
|---|---|---|---|
| **1** | **Palsson oNCO & Recombination Confounder** | **BOUNCED OFF** *(anti-correlated)* | Only `1/91` (`1.1%`) maternal dups colocalizes ≤10 kb with an oNCO (`0/17` in ≤50 kb clusters). Maternal dups lie in **lower** maternal NCO (`p=0.042`), DSB (`p=0.026`), and oNCO (`p=0.016`) map bins; zero chr8p/16p enrichment (`p=0.715`). |
| **2** | **Parental Age Confounding & Question 1 Cohesin Paradox** | **MIXED — LANDED HARD ON MECHANISM (Q1)** | Maternal age does **not** confound the signal — in fact maternal `dup818` shows **ZERO maternal age slope** (`RR/10yr = 0.960`, 95% CI `0.676–1.362`, `p=0.818`; unique sites `RR = 0.915`, significantly flatter than maternal `C>G` `RR=1.831`, `p=1.6×10⁻⁴`, maternal 3–4-bp STRs `RR=1.643`, `p=0.017`, and maternal SNVs `RR=1.327`, `p=0.041`). Clustered `≤50 kb` dups show a **negative** age slope (`RR=0.355`, `p=0.036`). Directly undermines decades-long oocyte cohesin decay/accumulation (Q1). |
| **3** | **Phasing / Ascertainment Bias & Untraced Calls** | **MOSTLY BOUNCED OFF** *(minor local bias)* | Hotspot vs. outside phasing (`42/78 = 53.8%` vs. `351/740 = 47.4%`) is non-significant (`p=0.287`). Local 50-kb 2-gen SNV phasing *is* slightly elevated around `dup818_MAT` (`39.5%` vs `36.8%`, `p=0.041`) and `dup818_c10k` (`52.8%`, `p=0.0068`). However, 3-gen (>80% phased) and 2-gen maternal shares match (`34.3%` vs `39.5%`, `p=0.298`), and **even if all 36 untraced hotspot calls were paternal (`41 M vs 37 F`), maternal enrichment survives (`p=3.37×10⁻⁴`)**. |
| **4** | **Twin / Sibling / Proband / Complex-Event Clustering** | **BOUNCED OFF** *(handled by dedup)* | `13/15` exact recurrent pairs (`833 → 818`) are **MZ twins** (87.5–100% shared DNMs) and `2/15` are maternal sibling/mosaic pairs (1.1% & 6.5% shared), properly eliminated by site deduplication. All `38/38` `≤50 kb` and `18/18` `≤10 kb` clustered sites occur in distinct probands. Same-proband complex DNMs (≤1 kb) are rarer in maternal (`0.68%`) than paternal (`2.04%`) dups. |
| **5** | **Control Indels, Sequence Context & Hidden STRs** | **SPLIT — LANDED ON GC/MOTIF/STR LEAKAGE; BOUNCED OFF ON CONTROL INDELS** | **Controls:** None of 9 control indel classes (`str_2plus`, `non_dup`, `del_1–5bp`, `ins_1–2,5bp`) shows a `≤10 kb` clustering maternal surge (`p=0.32–1.0`), whereas `dup818` jumps from `36.3%` to `76.9%` (`10 M vs 3 F`, `p=0.0060`). **Leakage & Context:** Maternal `dup818` are sharply AT-rich (`gc21=37.2%` vs `43.1%`, `p=1.7×10⁻⁴`; `polyAT5` `36.5%` vs `22.9%`, `p=0.0036`; TOP1 `TNT` `62.2%` vs `45.3%`, `p=0.0012`) and motif-skewed (`ATC` 65% M, `AAAC` 68% M vs `ACT` 0% M, `ACC` 9% M). **15.0% (`123/818`) leak into mismatched-period STRs** (e.g., `GAT` ins in `GATA` STRs) or `≥85%` AT tracts; removing them leaves `36.3%` M (`70%` in `≤10 kb` clusters). |
| **6** | **HiFi Long-Read Drop-off (17–42× → 4.5×), 51% gnomAD Circularity & Korean QC** | **LANDED HARD** *(biggest vulnerability)* | Enrichment drops monotonically with calling stringency: Korean 100%-`MEDIUM` (`35–42×`) → gnomAD/ToMMo (`23–24×`) → Iceland (`17×`) → HiFi long-read (`4.5×`), suggesting substantial short-read calling inflation. `40/78` (`51.3%`) Icelandic hotspot calls are in gnomAD, yet Conjecture #152 **omitted the maternal:paternal split for the 38 non-gnomAD hotspot calls**. Korean `gnomAD>0` 3–4-bp insertions show heavy `AC>1` (`57.3%`) and depressed `DP`/`AB`/`p_de_novo`, though two clean Korean calls (`AB=0.52–0.58, GQ=42–76`) genuinely land 132 bp and 583 bp from Icelandic maternal `dup818` sites. |

---

## Detailed Attack-by-Attack Findings

### Setup Verification: Exact Recovery of the 818 Duplication Sites

Among `677,239` autosomal DNMs in `9,651` Icelandic probands (`dnms.tsv`), there are `2,760` simple 3–4-bp insertions (`2,708` unique sites). Using ±30-bp GRCh38 flanking sequences (`hg38_flanks_ins34.json`), we partition these `2,708` unique sites cleanly into four mutually exclusive classes:

| 3–4-bp Insertion Subclass | Unique Sites | Mother | Father | Unknown | Maternal Share (Phased) | Phased Rate |
|---|---:|---:|---:|---:|---:|---:|
| **`dup_1copy_aperiodic` (Target 818)** | **818** | **148** | **245** | **425** | **37.7%** | **48.0%** |
| `dup_1copy_periodic` (e.g., `AAAA`, `ATAT`) | 87 | 9 | 32 | 46 | 22.0% | 47.1% |
| `str_2plus` (≥2 adjacent copies in hg38) | 1,130 | 139 | 401 | 590 | 25.7% | 47.8% |
| `non_dup` (inserted seq ≠ adjacent flank) | 673 | 48 | 235 | 390 | 17.0% | 42.1% |

*(Note: deduplicating the 833 calls of `dup_1copy_aperiodic` by prioritizing phased over unphased resolves the single `('mother', 'unknown')` MZ-twin pair at `chr1:65945344` as maternal, yielding exact totals `148 M + 245 F + 425 U = 818`.)*

Subtracting Conjecture #152's published outside-hotspot counts (`107 M, 244 F, 389 U = 740`) from the exact totals (`148 M, 245 F, 425 U = 818`) determines the exact inside-hotspot counts without ambiguity:
- **Inside hotspots (78 sites):** **41 maternal, 1 paternal, 36 untraced** (`97.6%` maternal among phased; Fisher exact vs. outside `p = 2.28 × 10⁻¹⁸`).

---

### Attack 1: The Palsson et al. oNCO & Recombination Confounder — **BOUNCED OFF**

Palsson et al. (2025) demonstrated that maternal non-crossover recombination (oNCOs) causes 11.3% of maternal DNMs and drives maternal DNM clustering and age dependence. We tested whether maternal 3–4-bp duplications colocalize with same-proband unambiguous oNCOs (`oNCOs.tsv`, `AO == 0`, restricted to the `5,400` probands overlapping `proband.info.tsv`), elevated 1-Mb maternal recombination map bins (`maps.mat.tsv` / `maps.pat.tsv`), or classic chr8p/chr16p maternal DNM hotspots.

1. **Same-proband oNCO colocalization:**
   - `SNV_mat` (benchmark, `n=38,330`): `0.14%` (54) inside oNCO (`≤0 kb`), `0.40%` (154) `≤10 kb`, `0.83%` (319) `≤100 kb`.
   - `dup818_mat` (`n=91`): **`1/91` (`1.10%`) `≤10 kb`**, `2/91` (`2.20%`) `≤100 kb` (vs. `dup818_pat`: `1/142` `≤10 kb`, `2/142` `≤100 kb`).
   - Spatially clustered `dup818_c50k` (`n=17`) and `dup818_c10k` (`n=9`): **`0/17` (0.0%) and `0/9` (0.0%) within 100 kb of any oNCO**.
2. **1-Mb Sex-Specific Recombination Maps (`maps.mat.tsv` & `maps.pat.tsv`):**
   Maternal `dup818` sites occur in **significantly LOWER** maternal recombination regions than paternal `dup818` sites:
   - Maternal NCO map (`mat_NCO`): `M = 0.02652` vs `F = 0.03065` (Mann-Whitney $P = 0.0416$).
   - Maternal DSB map (`mat_DSB`): `M = 0.13579` vs `F = 0.15545` ($P = 0.0262$).
   - Maternal oNCO map (`mat_oNCO`): `M = 0.00098` vs `F = 0.00116` ($P = 0.0162$).
   - Paternal CO map (`pat_CO`): `M = 0.82649` vs `F = 1.11459` ($P = 0.0083$).
3. **Classic Icelandic Maternal Hotspots (chr8p 0–25 Mb & chr16p 0–15 Mb):**
   While maternal `C>G` SNVs surge to `65.4%` maternal in chr8p/16p (`702 M vs 371 F`), `dup818` shows **no enrichment** (`2 M vs 5 F = 28.6%` inside vs `37.8%` outside, Fisher $P = 0.715$).

**Conclusion on Attack 1:** Completely refuted as a confounder. Whatever generates maternal 3–4-bp duplications is **orthogonal to — and spatially anti-correlated with — meiotic oNCO/DSB recombination**.

---

### Attack 2: Parental Age Confounding & The Question 1 Cohesin Paradox — **LANDED HARD ON MECHANISM**

Naive mean parental age comparisons across `mut_orig` are confounded by cohort structure: 3-generation probands (`>80%` phased, born in earlier decades) have younger mean parental ages (`26.6` yr maternal) than 2-generation probands (`27.9` yr maternal). We therefore fit **Poisson regressions** of per-proband mutation counts on maternal age (`paab_M / 10`), controlling for `is_3gen` (and jointly controlling for `paab_P / 10`), across all `5,400` probands with parental ages in `proband.info.tsv`:

| Mutation Class (in 5,400 probands) | Calls ($n$) | Maternal Age RR / +10 yr (95% CI) | $P$ (vs RR=1) | Joint `matRR` / `patRR` |
|---|---:|---|---:|---|
| `SNV_mat` (positive control) | 38,330 | **1.327** (1.306–1.349) | $<10^{-300}$ | 1.341 / 0.989 |
| `C>G_mat` (oocyte aging/oNCO control) | 3,175 | **1.831** (1.733–1.936) | $<10^{-100}$ | 1.828 / 1.002 |
| `del34_mat` (3–4-bp deletion control) | 962 | **1.183** (1.065–1.313) | 0.00165 | 1.167 / 1.014 |
| `str_mat` (3–4-bp STR expansion control) | 94 | **1.643** (1.189–2.271) | 0.00264 | 1.814 / 0.902 |
| `nondup_mat` (3–4-bp non-dup control) | 33 | 1.428 (0.823–2.478) | 0.205 | 1.924 / 0.730 |
| **`dup818_MAT` (all calls)** | **91** | **0.960** (0.676–1.362) | **0.818** | **0.743 / 1.309** |
| **`dup818_MAT` (unique sites)** | **89** | **0.915** (0.640–1.306) | **0.623** | **0.716 / 1.295** |
| **`dup818_c50k` (clustered ≤50 kb)** | **17** | **0.355** (0.136–0.932) | **0.0355** | **0.262 / 1.391** |
| **`dup818_c10k` (clustered ≤10 kb)** | **9** | **0.310** (0.079–1.209) | **0.0918** | **0.439 / 0.678** |
| `dup818_PAT` (paternal dup control) | 142 | 1.171 (0.891–1.538) | 0.257 | 1.140 / 1.028 |

Formal slope-difference Z-tests confirm that maternal `dup818` behaves fundamentally differently from age-accumulating oocyte mutations:
- `dup818_MAT` (unique, $n=89$) vs. `C>G_mat` (`1.831`): $z = -3.77$, **$P = 1.61 \times 10^{-4}$**.
- `dup818_MAT` (unique, $n=89$) vs. `str_mat` (`1.643`, matched $n=94$): $z = -2.39$, **$P = 0.0171$**.
- `dup818_MAT` (unique, $n=89$) vs. `SNV_mat` (`1.327`): $z = -2.05$, **$P = 0.0407$** (all calls: $z=-1.81, P=0.0697$).
- `dup818_c50k` ($n=17$, mean `paab_M = 24.41` vs `27.59`) vs. `SNV_mat` ($P = 0.0074$), vs. `C>G_mat` ($P = 8.78 \times 10^{-4}$), vs. `str_mat` ($P = 0.0032$).
- Furthermore, per-proband maternal oNCO burden (`oNCOs_M`) shows zero correlation with `dup818_MAT` (Spearman $r = +0.012$, $P = 0.379$; 3-gen $r = +0.003$, $P = 0.904$).

**Conclusion on Attack 2:** Maternal age does **not** confound the maternal bias. **However, this lands a direct mechanistic blow against Conjecture #152 Question 1** (*"The machinery that holds an egg's chromosomes together for decades may also expose them to mutation"*). Mutations accumulating over decades of oocyte dictyate arrest (maternal SNVs, C>G, oNCOs, and even maternal 3–4-bp STRs!) exhibit strong positive maternal age slopes (`1.33×–1.83×` per decade). The completely flat (`0.92–0.96×`) — and in clustered loci negative (`0.355×`) — maternal age slope argues **against** decades-long dictyate cohesin/TOP2 damage accumulation and points instead to an **age-independent window** (fetal oogenesis in utero, fixed-duration pre-ovulatory oocyte transcription burst, or early postzygotic cleavage) — or age-independent inherited/technical miscalls.

---

### Attack 3: Phasing / Ascertainment Bias & Untraced Sensitivity Bounds — **MOSTLY BOUNCED OFF**

Conjecture #152 observed `42/78` (`53.8%`, or up to `45/78 = 57.7%` under their `≤4` upper bound) phased inside hotspots vs. `351/740` (`47.4%`) outside. We tested whether read-backed phasing bias could manufacture the maternal excess:

1. **Hotspot vs. outside phasing rate difference is non-significant:** `42/78` (`53.8%`) vs `351/740` (`47.4%`), Fisher $P = 0.2865$.
2. **2-generation (read-backed) vs. 3-generation (haplotype-transmission) consistency:** In `dnms.tsv`, `2,037/9,651` probands (`21.1%`) have `>80%` DNMs phased (median `95.9%` SNV phasing via 3-gen transmission) versus `7,614` 2-gen probands (`36.8%` read-backed phasing). Across `dup818` calls:
   - 3-gen (`>80%` phased): `58 M, 111 F, 6 U` (`34.3%` maternal, `96.6%` phased).
   - 2-gen (`≤80%` phased): `92 M, 141 F, 425 U` (`39.5%` maternal, `35.4%` phased).
   - Difference between phasing methods: Fisher $P = 0.2984$ (no read-backed phasing artifact).
   - Notice also that inside hotspots, `17/41` (`41.5%`) maternal calls come from 3-gen probands — matching the exact expected 3-gen share of all phased calls (`0.211×0.966 / (0.211×0.966 + 0.789×0.354) = 42.1%`).
3. **One genuine (modest) local phasing bias detected:** In 50-kb windows surrounding `dup818_MAT`, 2-gen read-backed SNV phasing rate is modestly elevated (`529/1338 = 39.5%` vs `36.8%` genome-wide, Fisher $P = 0.0410$), rising to **`38/72 = 52.8%`** ($P = 0.0068$) around `dup818_c10k` clusters (likely reflecting slightly elevated local SNP heterozygosity/gene-richness).
4. **Adversarial Worst-Case Sensitivity Bounds:**
   - Even if **ALL 36 untraced hotspot duplications were paternal** (`41 M vs 37 F`, `52.6%` maternal), maternal enrichment over outside hotspots (`107 M vs 244 F`, `30.5%`) remains highly significant (**Fisher $P = 3.37 \times 10^{-4}$**).
   - In 3-generation families (`96.6%` phased), `17 M` vs at most `1 F` (or even the conjecture's `≤4 F` bound: `17 M vs 4 F` vs outside `41 M vs 110 F`) yields **Fisher $P = 2.96 \times 10^{-6}$**.

**Conclusion on Attack 3:** Phasing bias cannot explain the maternal dominance, though higher local heterozygosity slightly boosts 2-gen phasing in clustered regions.

---

### Attack 4: Monozygotic Twins, Siblings, Proband & Complex-Event Clustering — **BOUNCED OFF**

We audited all `833` calls (`818` unique sites) for hidden relatedness and multi-DNM clustering:
1. **15 exact-position recurrent sites (`833 → 818`):** Checking genome-wide DNM sharing between every recurrent proband pair revealed:
   - **13/15 pairs are monozygotic (MZ) twins** sharing **87.5%–100.0%** of all their DNMs (`48–106` shared DNMs per pair; two twin pairs, `P0B2C5/P047C5` and `P0EB3F/P0574D`, each share two distinct `dup818` sites).
   - **2/15 pairs are non-twin siblings / recurrent maternal sites:** `chr6:104265593:T:TGACA` (`P0428E` & `P0D4C2`, `3` shared DNMs = `6.5%`, likely maternal germline mosaicism) and `chr8:20377088:C:CTCTT` (`P0DD85` & `P0EF7D`, `1` shared DNM = `1.1%`, both maternal).
   - Because Conjecture #152 counted each site once (`818` unique sites), MZ twin inflation was completely neutralized.
2. **Spatial cluster proband independence:** All `38/38` `dup818` sites within `≤50 kb` of another `dup818` site — and all `18/18` within `≤10 kb` (`10 M, 3 F, 5 U`) — occur in **distinct probands**.
3. **Same-proband complex / MNM events:** Only `1/148` (`0.68%`) maternal `dup818` sites has another DNM within 1 kb in the same proband (vs. `5/245 = 2.04%` for paternal `dup818`), refuting complex-event artifacts.

---

### Attack 5: Control Mutation Classes, Sequence Context & Hidden STR Leakage — **SPLIT (LANDED ON CONTEXT/STRs; BOUNCED OFF ON CONTROLS)**

#### 5A. Control Indel Classes (Testing Conjecture #152's Regional Indel Warning)
Genome-wide, 3–4-bp deletions (`34.4%` M), 5-bp deletions (`38.9%` M), and 5-bp insertions (`35.5%` M) exhibit elevated baseline maternal shares comparable to non-hotspot `dup818` (`30.5%` M). However, testing spatial clustering (`≤10 kb` vs. `>10 kb` between unique sites) across **all 10 indel classes** reveals total specificity to `dup818`:

| Indel Class (Unique Sites) | Clustered ≤10 kb: $n$ (M / F, %M) | Unclustered >10 kb: $n$ (M / F, %M) | Fisher $P$ |
|---|---:|---:|---:|
| **`dup818` (3–4-bp aperiodic 1-copy dup)** | **18 (10 / 3, 76.9%)** | **800 (138 / 242, 36.3%)** | **0.00601** |
| `str_2plus` (3–4-bp STR expansion) | 12 (2 / 5, 28.6%) | 1,118 (137 / 396, 25.7%) | 1.0 |
| `non_dup` (3–4-bp non-dup insertion) | 10 (0 / 8, 0.0%) | 663 (48 / 227, 17.5%) | 0.359 |
| `del_1bp` | 1,740 (95 / 760, 11.1%) | 14,030 (852 / 6,046, 12.4%) | 0.319 |
| `del_2bp` | 303 (48 / 118, 28.9%) | 5,700 (821 / 2,032, 28.8%) | 1.0 |
| `del_3-4bp` | 816 (131 / 240, 35.3%) | 8,914 (1,502 / 2,873, 34.3%) | 0.733 |
| `del_5bp` | 54 (10 / 17, 37.0%) | 1,860 (340 / 537, 38.8%) | 1.0 |
| `ins_1bp` | 924 (82 / 333, 19.8%) | 9,710 (965 / 3,508, 21.6%) | 0.416 |
| `ins_2bp` | 60 (7 / 16, 30.4%) | 2,195 (235 / 750, 23.9%) | 0.462 |
| `ins_5bp` | 2 (0 / 1, 0.0%) | 475 (81 / 146, 35.7%) | 1.0 |

Similarly, within 10-kb and 50-kb windows around `dup818_MAT`, `del_3-4bp` shows **no maternal surge** (`33.3%` in 10 kb, `27.3%` in 50 kb vs `34.4%` bg; $P \ge 0.76$). Only regional SNVs in the 9 50-kb windows around `dup818_c10k` show a marginal maternal bump (`18 M / 37 F = 32.7%` vs `20.9%`, $P = 0.045$). Thus, the clustered maternal effect is **not** a generic regional indel artifact.

#### 5B. Strong Sequence-Context, AT-Richness & Motif Skew (LANDED!)
Comparing the 61-bp GRCh38 flanking sequences of the `148` maternal vs. `245` paternal `dup818` sites uncovers a striking sequence-composition divide **absent in `str_2plus` (`p=0.75`) and `non_dup` (`p=0.29`)**:
- **Local GC content (`gc21`):** Maternal `37.2%` vs Paternal `43.1%` (**MW $P = 1.72 \times 10^{-4}$**); `gc61`: `38.4%` vs `42.9%` ($P = 0.0016$); `gc_ins`: `34.1%` vs `40.4%` ($P = 0.0015$). Across `gc21` quartiles, `dup818` maternal share climbs monotonically from **`25.0%`** (GC `>52.4%`) to **`53.9%`** (GC `≤28.6%`).
- **Poly-A/T tracts (`A{5,}|T{5,}` in 61 bp):** `36.5%` in maternal vs `22.9%` in paternal ($P = 0.0036$; `42.1%` in `≤50 kb` clusters, $P = 0.039$).
- **TOP1 `TNT`/`ANA` motif overlap:** `62.2%` in maternal vs `45.3%` in paternal ($P = 0.0012$). In joint logistic regression (`gc21 + polyAT5 + top1_tnt + is_4bp`), `gc21` ($\beta=-1.61, P=0.050$), `polyAT5` ($P=0.091$), and `top1_tnt` ($P=0.096$) share collinear variance driven by AT-richness.
- **Extreme unit-motif skew:** Rotation-canonical `ATC`/`GAT` (`22 M vs 12 F = 64.7%` M), `AAAC`/`AACA`/`TGTT` (`17 M vs 8 F = 68.0%` M), `AAAG` (`64.3%` M), and `AAG` (`60.0%` M) dominate maternal duplications, whereas `ACT` (`0 M vs 14 F = 0.0%` M), `ACC` (`1 M vs 10 F = 9.1%` M), `ACAT` (`1 M vs 7 F = 12.5%` M), and `AGC` (`2 M vs 12 F = 14.3%` M) are overwhelmingly paternal.

#### 5C. 15.0% Hidden Mismatched-Period STR & Extreme-AT Leakage (LANDED!)
Inspecting the actual flanking sequences revealed a flaw in the "previously unrepeated" filter: checking only exact copies of the inserted $k$-mer fails whenever a 3-bp insertion lands inside a 4-bp STR (e.g., `GAT` inside `GATA` repeats at `chr12:12297024`, `chr18:35554040`, `chr21:44721312`) or adjacent to homopolymers/Alu poly-A tails (`chr3:41240429`, `chr3:41240661`, `chr4:5500653`, and Alu-embedded `chr10:72986347`). Overall, **`123/818` (`15.0%`)** of `dup818` sites overlap a period 1–6 tandem repeat (`100` sites) or `≥85%` AT 20-bp tract (`23` sites). Removing all `123` sites still leaves `695` clean sites at **`36.3%` maternal (`120 M vs 211 F`)** and **`7 M vs 3 F` (`70.0%`)** in `≤10 kb` clusters — so hidden STRs contaminate ~15% of calls (and 3/10 maternal `≤10 kb` sites) without explaining away the core signal.

---

### Attack 6: Long-Read Drop-off (17–42× → 4.5×), 51% gnomAD Circularity & Korean QC — **LANDED HARD**

This is Conjecture #152's **single largest unresolved vulnerability**:

1. **Monotonic Stringency-vs.-Enrichment Gradient:**
   - **Korean autism cohort** (100% `MEDIUM`-confidence Hail indels): **35.1×–42.1×**
   - **gnomAD held-out (EAS+SAS) & ToMMo** (Illumina short-read WGS): **22.8×–23.8×**
   - **Icelandic DNMs** (Illumina short-read WGS, gnomAD-excluded): **17×**
   - **HiFi long-read assemblies** (86 haplotypes, gold-standard against short-read indel/alignment artifacts): **4.5×**
   
   A **4–5× collapse** from short-read (`17–24×`) to long-read HiFi (`4.5×`) — coupled with a jump to `35–42×` in medium-confidence short-read calls — is difficult to reconcile with allele-frequency differences alone (especially since HiFi singletons were restricted to `<0.1%` gnomAD AF). Because AT-rich / poly-A/T / 3'-UTR regions (Attack 5B) are notoriously prone to Illumina short-read indel-calling and local-realignment biases, a major share of the `17–24×` short-read hotspot enrichment may reflect **shared short-read calling/mapping artifacts**, with true biological enrichment closer to HiFi's `~4.5×`.

2. **gnomAD Circularity (40/78 = 51.3%) and Unreported Non-gnomAD Parent-of-Origin Split:**
   - Over half (`40/78 = 51.3%`) of Icelandic hotspot de novo duplications were **already present in gnomAD v4.1.1**, despite hotspots spanning 6.65 Mb (~13.3M possible 3–4-bp dup positions, with ~42,500 gnomAD sites = ~0.32% site occupancy). While extreme sub-site hypermutability could elevate recurrence, `51.3%` exact-site overlap strongly warns of either recurrent short-read artifacts or missed rare inherited variants.
   - Crucially, Conjecture #152 excluded those `40` gnomAD sites when estimating enrichment (`ev-pileup`), **but retained all `78` sites when reporting `41 M vs ≤4 F` (`ev-parents`)**. Its own Methods (line 61) admit that *"counts of ... maternal sites by gnomAD status were exploratory"*, yet the maternal:paternal breakdown for the **38 non-gnomAD hotspot duplications** is conspicuously omitted from the conjecture.

3. **Direct Audit of `korean_moesm3.xlsx` (`ev-korea`):**
   - **Zero** of the `5,379` Korean indels passed `HIGH` confidence (`0` HIGH, `5,379` MEDIUM; median `p_de_novo = 0.427` vs `0.832` for `56,837` HIGH SNPs).
   - Among the `244` Korean 3–4-bp insertions, `24.6%` have cohort `AC > 1` (vs `3.7%` for HIGH SNPs). Stratifying by `gnomAD_AF` exposes stark QC degradation in gnomAD-listed calls: `gnomAD > 0` (`n=82`) has **`AC > 1 = 57.3%`**, lower depth (`DP = 30.3` vs `34.3`), lower allelic balance (`AB = 0.484` vs `0.500`), lower `p_de_novo` (`0.361` vs `0.476`), and lower call rate (`0.989` vs `0.999`) — indicative of polymorphic STR / inherited-call leakage.
   - **Fair counter-evidence discovered in `korean_moesm3.xlsx`:** Despite medium-confidence noise, **two clean, high-GQ, balanced-AB Korean 3–4-bp insertions** fall right next to Icelandic **maternal** `dup818` sites:
     - `chr6:111298786` (`T>TAACA`, *MFSD4B*, `AB=0.58, GQ=76`) — **132 bp** from Icelandic maternal `chr6:111298918` (`T>TCAAA`).
     - `chr5:38934838` (`T>TTTTA`, *OSMR*, `AB=0.52, GQ=42, gnomAD_AF=0.0`) — **583 bp** from Icelandic maternal `chr5:38935421` (`G>GTGTT`).
     This confirms genuine cross-population clustering at specific loci even for `gnomAD_AF=0` calls, while leaving the `35–42×` rate ratio suspect.

---

## Net Red-Team Assessment

1. **What survives adversarial attack:** The maternal bias of clustered 3–4-bp aperiodic duplications in Iceland (`41 M vs 1 F` in hotspots; `10 M vs 3 F` in `≤10 kb` de novo clusters) is **not** caused by Palsson oNCOs/recombination, maternal age confounding, phasing artifacts, MZ twins/siblings, complex MNM events, or a generic regional indel effect (none of 9 control indel classes reproduces it).
2. **What is broken or seriously weakened:**
   - **Question 1's decades-long oocyte cohesin/aging mechanism is empirically contradicted** by the completely flat maternal age slope (`RR/10yr = 0.915–0.960`, significantly below maternal `C>G`, `SNV`, and `STR` slopes; negative `0.355` in `≤50 kb` clusters).
   - **The 17–42× short-read enrichment magnitude is likely heavily inflated** relative to HiFi long reads (`4.5×`), compounded by strong AT-richness/poly-A/T bias (`p = 1.7×10⁻⁴`), `15%` hidden mismatched-period STR leakage, `51.3%` gnomAD overlap, and the undisclosed maternal:paternal ratio among the `38` non-gnomAD hotspot duplications.
   - **Essential decisive follow-ups required before accepting Conjecture #152:** (i) report the `M : F : U` split separately for the **38 non-gnomAD** vs **40 gnomAD-listed** Icelandic hotspot duplications; (ii) IGV/read-level validation of parental BAMs for the 41 maternal hotspot calls to rule out allele-dropout/missed maternal inheritance; and (iii) long-read trio/pedigree validation (e.g., Porubsky et al. 2025 / HPRC trios) to resolve the 4.5× vs 17–24× HiFi discrepancy.

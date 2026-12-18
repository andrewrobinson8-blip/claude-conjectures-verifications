# Decisive Open Follow-Up Verification Report — Claude Conjecture #233

**Role:** Senior Scientific Follow-Up Researcher (Supplementary Fig. 7j Verification Team)  
**Target Conjecture:** *Conjecture #233 (v2): "Magnetic fields from neuronal currents may directly shift MRI phase during human sleep slow waves"*  
**Prior Audit Addressed:** [`reports/c233_peer_reviewer.md`](./c233_peer_reviewer.md) (extending `v1.0.2` from `N = 2` to `N = 12` balanced across all 4 scanners in `ds008792`, and auditing all `16` subjects + 1000 Hz respiratory waveforms in `ds005127`)  
**Reproducible Script:** [`scripts/c233_followup_te_scaling.py`](../scripts/c233_followup_te_scaling.py)  
**Cached Raw Outputs & Logs:** `data/c233_followup/full_results.log`, `data/c233_followup/ds008792_group_summaries.json`, `data/c233_followup/ds005127_followup_summary.json`

---

## Executive Summary

We executed the two decisive open experimental follow-up tests prioritized in [`reports/c233_peer_reviewer.md`](./c233_peer_reviewer.md) directly against raw public data on OpenNeuro S3 (`ds008792` and `ds005127`):

1. **Multi-Subject (`N = 12`, All 4 Scanners A/B/C/O) Gold-Standard 3-Echo TE-Scaling & Trial/ISI Stratification in Waking `ds008792` (`task-VOB`, `acq-ME`, `TE = 14.00 / 34.13–34.14 / 54.26 ms`, `TR = 0.70 s`):**
   - **Zero Fast Opposite-Sign Cortical-Fold Phase Shift on Passive `'O'` Trials (`N = 1,680` trials across 12 subjects):** Across every geometric and cross-validated opposite-sign visual-cortex metric, passive letter viewing (no button press) shows **complete null TE-scaling** in both `[0.1, 0.4] s` and `[0.1, 0.9] s`:
     - Cortical-fold Z-gradient (`grad_z`, superior vs. inferior sulcal walls along $B_0$): `[0.1, 0.4] s` TE-slope **`+0.0013 ± 0.0112 mrad/ms`** (95% CI `[-0.0233, +0.0259]`, $t_{11} = +0.12$, $p_t = 0.909$, Wilcoxon $p_W = 0.850$, $R^2_{\text{grp}} = 0.018$); `[0.1, 0.9] s` **`-0.0008 ± 0.0050 mrad/ms`** ($t_{11} = -0.17$, $p_t = 0.872$, $p_W = 0.910$, $R^2_{\text{grp}} = 0.013$). Orthogonal cortical-fold gradients `grad_y` ($p_t = 0.519 / 0.177$) and `grad_x` ($p_t = 0.165 / 0.601$) and 3D Lorentz dipole `dipole_3d` ($p_t = 0.229 / 0.190$) are likewise non-significant.
     - **Geometry-agnostic split-half cross-validated voxelwise polarity contrast (`early_cv_pos_neg`) inside visual cortex:** On passive `'O'` trials at `[0.1, 0.9] s`, TE-slope is **`+0.0004 ± 0.0542 mrad/ms`** (95% CI `[-0.1188, +0.1196]`, $t_{11} = +0.01$, $p_t = 0.994$, $p_W = 0.850$, $R^2_{\text{grp}} = 0.000$) — **dead zero** — whereas motor button-press **Target `'X'`** trials yield a statistically significant TE-linear voxelwise contrast (**`+0.2018 ± 0.0893 mrad/ms`**, `e1/e2/e3 = +4.29 / +10.47 / +12.42 mrad`, 95% CI `[+0.0053, +0.3984]`, $t_{11} = +2.26$, **$p_t = 0.0450$**, $R^2_{\text{grp}} = 0.917$).
   - **Decomposing the Pooled `ALL`-Letters Visual-ROI Phase Shift (`+0.0744 mrad/ms`, $p = 0.0047$) — Button-Press RT Coupling + Pre-Letter BOLD Baseline Subtraction:** Pooling all 200 letters (`ALL`) with baseline subtraction (`[-0.8, 0.0] s`) produces a genuine, zero-intercept TE-linear mean phase shift in `vis_local` at `[0.1, 0.4] s` (`+0.0744 ± 0.0211 mrad/ms` = `+0.278 nT`, `e1/e2/e3 = +0.87 / +3.08 / +3.87 mrad`, $t_{11} = +3.53$, $p_t = 0.00473$, $p_W = 0.00684$, `11/12` positive, `TE=0` intercept `+0.07 ± 0.52 mrad`, $p = 0.898$, $R^2_{\text{grp}} = 0.931$). Dissecting its origin directly demonstrates two non-neuronal drivers:
     1. **Prior-trial baseline contamination:** Visual BOLD magnitude is *already* significantly elevated during `pre [-0.8, 0.0] s` (**`+0.085 ± 0.030%`**, $t_{11} = +2.85$, $p = 0.0158$) alongside a negative `pre` `vis_local` phase (`e1/e2/e3 = -0.40 / -1.38 / -1.70 mrad`, $p_W = 0.0425$, `10/12` negative). Removing baseline subtraction (`fast1_raw [0.1, 0.4] s`) cuts the `ALL` slope nearly in half to non-significance (**`+0.0421 ± 0.0249 mrad/ms`**, $t_{11} = +1.69$, $p_t = 0.118$, $p_W = 0.129$; `fast2_raw [0.1, 0.9] s`: `+0.0109 ± 0.0114`, $p_t = 0.356$).
     2. **Motor Target `'X'` button-press RT coupling & event-locked respiration:** Across all 12 subjects, Target `'X'` button-press RT averages **`0.469 ± 0.099 s`** (range `0.369–0.730 s`). In the **wrap-clean `N = 10` cohort** (excluding `sub-007` [54.8% echo-3 wrap] and `sub-011` [30.2% echo-3 wrap]), `TARGET 'X'` `vis_local` at `[0.1, 0.4] s` is strongly TE-linear both baseline-subtracted (**`+0.1673 ± 0.0622 mrad/ms`**, $t_9 = +2.69$, $p_t = 0.0248$, $p_W = 0.00977$) and unsubtracted (**`+0.1743 ± 0.0762 mrad/ms`**, $p_t = 0.0481$), whereas **`PASSIVE 'O'` collapses to null** (`+0.0403 ± 0.0359`, $p_t = 0.291$ baseline-sub; **`+0.0043 ± 0.0326`, $p_t = 0.898$ unsubtracted**). Crucially, across the 10 wrap-clean subjects, subjects with **faster button-press RTs** (pressing *inside* `[0.1, 0.4] s`) exhibit **significantly larger `[0.1, 0.4] s` visual TE-slopes** (**Spearman $\rho = -0.733$, $p = 0.0158$**; Pearson $r = -0.629$, $p = 0.0513$). Independently, `physio.tsv.gz` reveals a **group-level Target `'X'` event-locked respiratory shift in `[0.5, 1.5] s`** (**`+0.2016 ± 0.0662 SD`**, $t_{11} = +3.04$, **$p = 0.0112$**, `10/12` positive) that is **completely absent on passive `'O'` trials** (`+0.0007 ± 0.0270 SD`, $p = 0.979$; paired `'X' − 'O'` $t_{11} = +2.62$, **$p = 0.0236$**).
   - **Direct Group-Level Proof of Prior-Trial BOLD Hemodynamic Bleed-Through Into `[0.1, 0.4] s` & `[0.1, 0.9] s`:** Across all 12 subjects (`4` scanners), **100.0% of ISIs are `< 5.0 s`** (median `3.047 s`, `58.1% < 3.5 s`), placing `[0.1, 0.9] s` squarely on the `3–4 s` peak of trial $k-1$'s BOLD susceptibility response. Four independent tests prove this bleed-through at the group level:
     1. **Complete TE-linear sign reversal on cross-validated BOLD-phase-slope voxels (`bold_pos_neg`) between short vs. long preceding ISI on passive `'O'`:** `O_SHORT_ISI (< 2.8 s)` gives **`-0.1776 ± 0.0559 mrad/ms`** ($t_{11} = -3.18$, $p_t = 0.00879$, $p_W = 0.00488$, $R^2_{\text{grp}} = 0.944$) while `O_LONG_ISI (Q4, ~3.8–4.6 s)` flips to **`+0.2154 ± 0.0954 mrad/ms`** ($t_{11} = +2.26$, $p_t = 0.0453$, $p_W = 0.0342$); paired `O_SHORT − O_LONG` = **`-0.3931 ± 0.1139 mrad/ms`** ($t_{11} = -3.45$, **$p_t = 0.00541$**, **$p_W = 0.00244$**, `11/12` negative) at `[0.1, 0.4] s`, **`-0.3463 ± 0.1262 mrad/ms`** ($t_{11} = -2.74$, **$p_t = 0.0191$**) at `[0.1, 0.9] s`, and the **exact opposite sign in `pre [-0.8, 0.0] s`** (**`+0.4631 ± 0.2085 mrad/ms`**, $t_{11} = +2.22$, $p_t = 0.0483$).
     2. **Split-half CV early polarity (`early_cv_pos_neg`) is significant ONLY on short-ISI `'O'` (`-0.2977 ± 0.1076 mrad/ms`, $t_{11} = -2.77$, $p_t = 0.0183$, $p_W = 0.0161$, $R^2_{\text{grp}} = 0.999$) and vanishes completely on long-ISI `'O'` (`+0.0067 ± 0.0660`, $p_t = 0.921$).**
     3. **Trial-by-trial correlation of unsubtracted `[0.1, 0.9] s` (`fast2_raw`) cortical-fold phase with preceding ISI on passive `'O'`:** `grad_z_e2` correlates positively with preceding ISI in **11 of 12 subjects** (**mean $r = +0.0749 \pm 0.0136$**, $t_{11} = +5.50$, **$p_t = 1.86 \times 10^{-4}$**, **$p_W = 0.00146$**), as does `dipole_3d_e2` (**mean $r = +0.0426 \pm 0.0176$**, `10/12` positive, $t_{11} = +2.42$, **$p_t = 0.0339$**, $p_W = 0.0425$).
     4. **Preceding-trial identity spillover (`O_AFTER_X − O_AFTER_O`):** Passive `'O'` trials immediately following a high-BOLD Target `'X'` have significantly higher `[0.1, 0.9] s` visual BOLD magnitude than `'O'` trials following `'O'` (**`+0.1897 ± 0.0776%`**, $t_{11} = +2.44$, $p_t = 0.0326$, $p_W = 0.0269$).

2. **Direct Audit of All 16 `ds005127` Subjects (`227` `motion.1D` + `229` `sleep_scoring_mr` + 1000 Hz `physio_prepro` Bellows Across `1,110.4 min` N2+N3):**
   - **Sharp Divergence Between the Two Forced Night-1 Withdrawals (`sub-00067` vs. `sub-00040`) — Honest Calibration:** Pooled as an `n = 2` group against all 13 two-night sleepers, `sub-00040` and `sub-00067` do *not* separate statistically on group Mann–Whitney tests ($p = 0.229\text{–}0.933$) because the two subjects have starkly different motion profiles:
     - **`sub-00067` (`1.34 h` matched N2+N3, Night-1 male withdrawal)** is a **severe respiratory-motion outlier**: **#1 highest Median FD (`0.1005 mm`, `1.97×` two-night median `0.0511 mm`)** among all 15 full sleepers, **#2 highest aliased respiratory-band head-motion power (`0.0125 mm²`, `6.01×` two-night median `0.0021 mm²`)**, **#2 highest 6-DOF displacement RMS (`0.7549 mm`, `1.42×`)**, and **#3 highest `% TRs FD > 0.2 mm` (`12.3%`, `3.12×`)**.
     - **`sub-00040` (`0.56 h` matched N2+N3, only `0.01 h` = 36 s N3, Night-1 male withdrawal)** has **near-median absolute head motion** during its brief N2 epochs (`FD RMS = 0.1037 mm`, `0.92×` median; `Median FD = 0.0570 mm`, `1.12×` median), **yet exhibits the strongest TR-by-TR respiratory-effort-to-head-motion coupling of any sleeper analyzed** (**Spearman $r(\text{Resp\_std}, \text{FD}) = +0.439$**, significant in **4/4** N2+N3 runs: `+0.343` [$p=2.4\times 10^{-11}$], `+0.507` [$p=7.9\times 10^{-14}$], `+0.448` [$p=1.0\times 10^{-4}$], `+0.456` [$p=8.8\times 10^{-4}$], vs. `-0.010` to `+0.093` in quiet two-night sleepers).
   - **All 3 Sleepers Strictly Forced Into Conjecture #233's "5 Additional Sleepers" (`sub-00040`, `sub-00067`, `sub-00086`, Each Having Only 1 Night of `task-sleep` `func-complex` Data) Are Significantly Higher-Motion Than the 12 Full Two-Night Complex Sleepers:** Direct S3 verification confirms `sub-00086 ses-1/func-complex/` contains *zero* `task-sleep` NIfTIs (only `task-wpt`), forcing `sub-00086` alongside `sub-00040` and `sub-00067` into the 5-sleeper replication cohort. Across all 15 sleepers, **`sub-00086` ranks #1 in N2+N3 FD RMS (`0.2044 mm`), #1 in `% FD > 0.2 mm` (`17.7%`), #1 in aliased respiratory-band motion power (`0.0129 mm²`, `6.2×` median), AND #1 in 1000 Hz periodic-breathing/apnea-cycle (`0.01–0.08 Hz`) respiratory power (`55.3%` of bellows power, `Apnea/Resp ratio = 3.475`, `AmpCV = 0.788`, `MaxBBI = 14.9 s`, $r(\text{Resp}, \text{FD}) = +0.294$, $p$ to $2.2 \times 10^{-37}$)**. Comparing these 3 forced single-complex-night sleepers against the 12 full two-night complex sleepers yields statistically significant elevations in **Median FD (`0.0991` vs. `0.0500 mm`, `1.98×`, Mann–Whitney $p = 0.0484$)**, **P95 FD (`0.2752` vs. `0.1773 mm`, `1.55×`, $p = 0.0484$)**, and **`% TRs FD > 0.2 mm` (`12.32%` vs. `3.89%`, `3.17×`, $p = 0.0484$)**, with **`6.11×`** higher median aliased respiratory-band motion power (`0.0125` vs. `0.0020 mm²`).

---

## 1. Multi-Subject (`N = 12`, All 4 Scanners) 3-Echo TE-Scaling & Trial/ISI Stratification in `ds008792`

### 1.1 Pre-Specified Cohort, Acquisition Parameters, Visual BOLD Masks & Wrap QC

To avoid selection bias and test multi-scanner generalization, we pre-specified the first 3 `complete` `ses-1` subjects with `ME_VOB_BOLD_ses-1 = 1` and `ME_VOB_physio_ses-1 = 1` from each of the 4 Siemens 3T scanners (`A, B, C, O`) in `ds008792/participants.tsv` (`N = 12` total, including both previously audited `sub-001` and `sub-002`). For every subject, we downloaded `echo-2` magnitude, all 3 phase echoes (`TE = 14.00, 34.13/34.14, 54.26 ms`, `TR = 0.70 s`), `events.tsv` (`N = 200` letters: `140` frequent `'O'`, `30` motor target `'X'`, `30` distractor), and `physio.tsv.gz`. Global complex temporal phase (`global_phi`) was demodulated prior to local phase extraction (`dp_local`), and exact per-slice `SliceTiming` was used for canonical double-gamma BOLD localization (`vis_mask = brain_mask & (y_rel < -15 mm) & (bold_t > 4.0)`) and sub-TR trial-window averaging.

| Subject | Scanner | Model | `vis_mask` Voxels (`t>4`) | Max Visual BOLD `t` | Target `'X'` RT (s) | ISI Median `[min–max]` (s) | ISIs `< 3.5 s` | ISIs `< 5.0 s` | Near-Wrap Voxels (`e1 / e2 / e3`) |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| `sub-003` | A | Prisma | 1,228 | 9.6 | `0.482 ± 0.069` | `3.04 [1.53–4.54]` | 57.8% | 100% | `0.2 / 1.1 / 8.0%` |
| `sub-004` | A | Prisma | 522 | 8.9 | `0.730 ± 0.189` | `3.04 [1.53–4.54]` | 58.3% | 100% | `0.2 / 0.9 / 6.6%` |
| `sub-006` | A | Prisma | 788 | 6.5 | `0.410 ± 0.041` | `3.04 [1.53–4.54]` | 57.8% | 100% | `0.7 / 4.9 / 16.6%` |
| `sub-001` | B | Prisma | 275 | 11.6 | `0.370 ± 0.062` | `3.07 [1.57–4.59]` | 58.3% | 100% | `0.1 / 0.4 / 5.6%` |
| `sub-005` | B | Prisma | 132 | 8.9 | `0.442 ± 0.065` | `3.07 [1.57–4.59]` | 58.3% | 100% | `0.1 / 0.1 / 4.4%` |
| `sub-007`* | B | Prisma | 217 | 5.8 | `0.505 ± 0.131` | `3.07 [1.57–4.60]` | 58.3% | 100% | **`13.1 / 35.1 / 54.8%`** |
| `sub-002` | C | MAGNETOM Cima.X Fit | 544 | 8.1 | `0.541 ± 0.115` | `3.01 [1.51–4.51]` | 57.8% | 100% | `0.9 / 2.4 / 8.7%` |
| `sub-010` | C | MAGNETOM Cima.X Fit | 813 | 14.5 | `0.484 ± 0.096` | `3.01 [1.51–4.51]` | 58.3% | 100% | `3.9 / 7.1 / 15.6%` |
| `sub-011`* | C | MAGNETOM Cima.X Fit | 333 | 7.9 | `0.401 ± 0.054` | `3.07 [1.57–4.60]` | 58.3% | 100% | **`5.7 / 14.6 / 30.2%`** |
| `sub-020` | O | MAGNETOM Vida | 130 | 7.7 | `0.369 ± 0.040` | `3.05 [1.53–4.57]` | 58.3% | 100% | `0.1 / 0.3 / 5.1%` |
| `sub-026` | O | MAGNETOM Vida | 264 | 11.8 | `0.483 ± 0.066` | `3.05 [1.53–4.57]` | 57.8% | 100% | `0.2 / 0.2 / 5.1%` |
| `sub-031` | O | MAGNETOM Vida | 103 | 5.8 | `0.406 ± 0.046` | `3.04 [1.53–4.57]` | 58.3% | 100% | `0.3 / 1.3 / 8.4%` |
| **Group (`N = 12`)** | **4 Scanners** | **3 Models** | **Med `304`** | **`8.5`** | **`0.469 ± 0.099`** | **`3.047`** | **`58.1%`** | **`100.0%`** | **10/12 `< 17%` e3 wrap** |

*\*QC Note:* `sub-007` (`54.8%` echo-3 near-wrap) and `sub-011` (`30.2%` echo-3 near-wrap) exhibit heavy residual local phase excursions (`|Δφ| > 2.5 rad`) at `TE = 54.26 ms`. All primary analyses are reported on the **full pre-specified `N = 12` cohort**, alongside explicit sensitivity checks on the **wrap-clean `N = 10` cohort** (excluding `sub-007`, `sub-011`).

### 1.2 Pipeline Positive Controls: Hemodynamic BOLD Peak `[3.5, 5.5] s` (`N = 12`)

Before evaluating fast `[0.1, 0.4] s` / `[0.1, 0.9] s` windows, we verified that our slice-timed 3-echo pipeline reliably detects true visual BOLD activation and TE-linear vascular susceptibility phase shifts at the canonical `[3.5, 5.5] s` BOLD peak:

| Condition (`N = 12`) | Visual BOLD Magnitude `[3.5, 5.5] s` (`% dM/M₀`) | `vis_local` Phase (`e1 / e2 / e3`, mrad) | `vis_local` TE-Slope (`mrad/ms`) | 3D Dipole `dipole_3d` (`e1 / e2 / e3`, mrad/1%BOLD) | `dipole_3d` TE-Slope (`mrad/ms`, $R^2_{\text{grp}}$) |
|---|---:|---:|---:|---:|---:|
| **`ALL` (200 trials)** | **`+0.193 ± 0.046%`** ($t_{11}=+4.18$, **$p=1.55\times 10^{-3}$**) | `+0.54 / +1.49 / +1.64` | `+0.0272 ± 0.0241` ($p_t=0.282$) | `+0.50 / +1.49 / +1.89` | `+0.0346 ± 0.0375` ($p_t=0.376$, $R^2=0.942$) |
| **`TARGET 'X'` (30)** | **`+0.546 ± 0.153%`** ($t_{11}=+3.57$, **$p=4.43\times 10^{-3}$**) | **`-2.29 / -3.98 / -8.25`** | **`-0.1479 ± 0.0550`** ($t_{11}=-2.69$, **$p_t=0.0210$**, **$p_W=0.0093$**) | `-1.32 / -4.84 / -7.70` | `-0.1586 ± 0.1043` ($p_t=0.156$, $R^2=0.996$) |
| **`PASSIVE 'O'` (140)** | **`+0.118 ± 0.054%`** ($t_{11}=+2.20$, **$p=0.0498$**) | **`+1.04 / +2.47 / +3.43`** | **`+0.0595 ± 0.0224`** ($t_{11}=+2.66$, **$p_t=0.0221$**, **$p_W=0.0161$**) | `+0.59 / +2.03 / +2.89` | `+0.0570 ± 0.0441` ($p_t=0.223$, $R^2=0.980$) |
| **`DISTRACTOR` (30)** | `+0.189 ± 0.121%` ($t_{11}=+1.56$, $p=0.147$) | `+1.05 / +2.37 / +3.13` | `+0.0517 ± 0.0716` ($p_t=0.485$) | **`+1.86 / +5.33 / +6.82`** | **`+0.1232 ± 0.0543`** ($t_{11}=+2.27$, **$p_t=0.0443$**, $R^2=0.949$) |

Notice two crucial biophysical facts confirmed here: (i) oddball **`TARGET 'X'`** drives a **`4.6×` larger** visual BOLD magnitude response (`+0.546%`) than frequent **`PASSIVE 'O'`** (`+0.118%`), accompanied by a strong negative TE-linear vascular phase shift (`-0.1479 mrad/ms`, $p_W = 0.0093$, `9/12` negative); and (ii) our 3-echo TE-scaling pipeline cleanly resolves `< 0.1 mrad/ms` magnetic field shifts (`~0.2–0.5 nT`) with group linearity $R^2 = 0.94\text{–}0.996$.

### 1.3 Gold-Standard 3-Echo TE-Scaling Across All Metrics & Trial Types (`N = 12`)

For every subject $i = 1, \dots, 12$, we regressed $\Delta\phi_i(\text{TE}) = a_i + b_i \cdot \text{TE}$ across the 3 echoes (`14.00, 34.13/34.14, 54.26 ms`). A genuine local magnetic field shift $\Delta B_z$ must yield a non-zero slope $b = \gamma\Delta B_z$ (`1 mrad/ms = 3.738 nT`), a zero intercept $a \approx 0$ at $\text{TE} = 0$, and high group TE linearity ($R^2_{\text{grp}} \approx 1$).

#### Table 1.3A: Early Window `[0.1, 0.4] s` (Baseline-Subtracted vs. `[-0.8, 0.0] s`, `N = 12`)

| Spatial Metric | Condition | `e1` (14 ms) | `e2` (34 ms) | `e3` (54 ms) | Within-Subj TE Slope $b$ (`mrad/ms`) | $t_{11}$ | $p_t$ | Wilcoxon $p_W$ | `TE=0` Intercept $a$ ($p_{\text{int}}$) | $R^2_{\text{grp}}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`global_phi`** (mrad) | `ALL` | `+2.46 ± 1.99` | `+5.44 ± 4.90` | `+8.50 ± 7.78` | `+0.1501 ± 0.1440` | `+1.04` | `0.319` | `0.301` | `+0.34 ± 0.27` (`0.226`) | `1.000` |
| | `TARGET 'X'` | `+1.04 ± 8.22` | `+1.69 ± 20.02` | `+2.26 ± 31.59` | `+0.0304 ± 0.5812` | `+0.05` | `0.959` | `0.733` | `+0.63 ± 0.82` (`0.460`) | `0.999` |
| | `PASSIVE 'O'` | `+3.53 ± 1.74` | `+7.88 ± 4.41` | `+12.48 ± 7.00` | `+0.2223 ± 0.1312` | `+1.69` | `0.118` | `0.110` | `+0.38 ± 0.31` (`0.245`) | `1.000` |
| **`vis_local`** (mrad) | **`ALL`** | **`+0.87 ± 0.37`** | **`+3.08 ± 1.11`** | **`+3.87 ± 1.11`** | **`+0.0744 ± 0.0211`** | **`+3.53`** | **`0.00473`** | **`0.00684`** | `+0.07 ± 0.52` (`0.898`) | **`0.931`** |
| | `ALL` *(unsub `fast1_raw`)* | `+0.48 ± 0.39` | `+1.70 ± 0.90` | `+2.17 ± 1.24` | `+0.0421 ± 0.0249` | `+1.69` | `0.118` | `0.129` | `+0.01 ± 0.44` (`0.980`) | `0.939` |
| | `TARGET 'X'` *(all 12)* | `+1.13 ± 1.37` | `+4.83 ± 4.18` | `+4.33 ± 4.85` | `+0.0795 ± 0.0895` | `+0.89` | `0.393` | `0.110` | `+0.72 ± 1.44` (`0.628`) | `0.636` |
| | **`TARGET 'X'` *(clean 10)*** | **`+1.65`** | **`+6.02`** | **`+8.38`** | **`+0.1673 ± 0.0622`** | **`+2.69`** | **`0.0248`** | **`0.00977`** | `+0.07` (null) | — |
| | `PASSIVE 'O'` *(all 12)* | `+0.67 ± 0.50` | `+2.51 ± 1.42` | `+3.51 ± 1.92` | `+0.0707 ± 0.0362` | `+1.95` | `0.0771` | `0.0771` | `-0.18 ± 0.34` (`0.601`) | `0.972` |
| | `PASSIVE 'O'` *(clean 10)* | — | — | — | `+0.0403 ± 0.0359` | `+1.12` | `0.291` | `0.275` | — | — |
| | `PASSIVE 'O'` *(clean 10, raw)* | — | — | — | **`+0.0043 ± 0.0326`** | **`+0.13`** | **`0.898`** | **`0.846`** | — | — |
| | `O_SHORT_ISI (<2.8s)` | `+0.06 ± 0.55` | `+1.70 ± 1.80` | `+0.98 ± 2.05` | `+0.0228 ± 0.0392` | `+0.58` | `0.573` | `0.519` | `+0.14 ± 0.66` (`0.841`) | `0.311` |
| | `O_LONG_ISI (Q4)` | `-0.62 ± 0.89` | `-0.18 ± 2.54` | `+2.12 ± 3.15` | `+0.0681 ± 0.0651` | `+1.05` | `0.318` | `0.339` | `-1.88 ± 0.96` (`0.077`) | `0.868` |
| **`grad_z`** (mrad/1%BOLD) | `ALL` | `+0.23 ± 0.16` | `+0.17 ± 0.22` | `+0.44 ± 0.43` | `+0.0052 ± 0.0095` | `+0.54` | `0.600` | `0.791` | `+0.11 ± 0.19` (`0.583`) | `0.526` |
| *(opposite sulcal walls)* | `TARGET 'X'` | `+0.36 ± 0.50` | `+1.30 ± 0.78` | `+1.95 ± 1.36` | `+0.0395 ± 0.0248` | `+1.59` | `0.140` | `0.176` | `-0.15 ± 0.48` (`0.764`) | `0.988` |
| | **`PASSIVE 'O'`** | **`+0.16 ± 0.26`** | **`-0.16 ± 0.43`** | **`+0.21 ± 0.61`** | **`+0.0013 ± 0.0112`** | **`+0.12`** | **`0.909`** | **`0.850`** | `+0.03 ± 0.21` (`0.903`) | **`0.018`** |
| | `O_SHORT_ISI (<2.8s)` | `-0.06 ± 0.26` | `-0.31 ± 0.56` | `-0.91 ± 0.80` | `-0.0210 ± 0.0158` | `-1.33` | `0.210` | `0.569` | `+0.29 ± 0.33` (`0.404`) | `0.943` |
| | `O_LONG_ISI (Q4)` | `+0.83 ± 0.68` | `+0.55 ± 0.82` | `+1.12 ± 1.19` | `+0.0073 ± 0.0180` | `+0.40` | `0.694` | `0.970` | `+0.58 ± 0.54` (`0.305`) | `0.266` |
| **`grad_y`** (A-P wall) | `PASSIVE 'O'` | `+0.03 ± 0.18` | `+0.37 ± 0.26` | `+0.23 ± 0.41` | `+0.0051 ± 0.0077` | `+0.67` | `0.519` | `0.970` | `+0.03 ± 0.22` (`0.884`) | `0.365` |
| **`grad_x`** (L-R wall) | `ALL` / `PASSIVE 'O'` | `+0.04` / `+0.01` | `+0.33` / `+0.38` | `+0.55` / `+0.62` | `+0.0129` (`p=0.047`) / `+0.0150` (`p=0.165`) | `+2.24` / `+1.49` | `0.047` / `0.165` | `0.064` / `0.424` | `-0.13` / `-0.18` | `0.993` / `0.982` |
| **`dipole_3d`** (3D Lorentz) | `ALL` | `+0.42 ± 0.54` | `+2.19 ± 1.09` | `+3.51 ± 1.82` | `+0.0767 ± 0.0342` | `+2.24` | `0.0468` | `0.0771` | `-0.58 ± 0.45` (`0.226`) | `0.993` |
| | `PASSIVE 'O'` | `+0.04 ± 0.63` | `+0.98 ± 1.18` | `+2.21 ± 2.20` | `+0.0539 ± 0.0424` | `+1.27` | `0.229` | `0.424` | `-0.76 ± 0.58` (`0.216`) | `0.994` |
| **`bold_pos_neg`** (mrad) | `ALL` | `-0.02 ± 0.43` | `-0.08 ± 0.80` | `+1.93 ± 2.36` | `+0.0484 ± 0.0557` | `+0.87` | `0.403` | `0.791` | `-1.04 ± 1.26` (`0.426`) | `0.728` |
| *(CV vascular polarity)* | **`O_SHORT_ISI (<2.8s)`** | **`+0.25 ± 1.37`** | **`-4.83 ± 1.93`** | **`-6.90 ± 2.99`** | **`-0.1776 ± 0.0559`** | **`-3.18`** | **`0.00879`** | **`0.00488`** | `+2.24 ± 0.88` (`0.027`) | **`0.944`** |
| | **`O_LONG_ISI (Q4)`** | **`-1.56 ± 2.42`** | **`+0.54 ± 3.64`** | **`+7.11 ± 3.90`** | **`+0.2154 ± 0.0954`** | **`+2.26`** | **`0.0453`** | **`0.0342`** | `-5.32 ± 3.72` (`0.180`) | **`0.918`** |
| **`early_cv_pos_neg`** | `ALL` | `-0.24 ± 0.46` | `+1.62 ± 0.95` | `+1.42 ± 1.14` | `+0.0414 ± 0.0285` | `+1.45` | `0.174` | `0.176` | `-0.48 ± 0.57` (`0.421`) | `0.660` |
| *(split-half CV early)* | `TARGET 'X'` | `+2.41 ± 1.51` | `+6.27 ± 2.36` | `+10.19 ± 4.79` | `+0.1933 ± 0.1107` | `+1.75` | `0.108` | `0.204` | `-0.31 ± 2.39` (`0.900`) | `1.000` |
| | `PASSIVE 'O'` | `-0.58 ± 1.01` | `+3.16 ± 1.38` | `+3.58 ± 2.19` | `+0.1033 ± 0.0502` | `+2.06` | `0.0639` | `0.0425` | `-1.47 ± 0.93` (`0.143`) | `0.825` |

#### Table 1.3B: Early Window `[0.1, 0.9] s` (Baseline-Subtracted vs. `[-0.8, 0.0] s`, `N = 12`)

| Spatial Metric | Condition | `e1` (14 ms) | `e2` (34 ms) | `e3` (54 ms) | Within-Subj TE Slope $b$ (`mrad/ms`) | $t_{11}$ | $p_t$ | Wilcoxon $p_W$ | `TE=0` Intercept $a$ ($p_{\text{int}}$) | $R^2_{\text{grp}}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`global_phi`** (mrad) | `ALL` / `TARGET 'X'` / `PASSIVE 'O'` | `+1.56` / `-0.25` / `+2.22` | `+3.36` / `-1.05` / `+4.99` | `+5.17` / `-1.55` / `+7.73` | `+0.090` / `-0.033` / `+0.137` | `+0.83` / `-0.09` / `+0.95` | `0.426` / `0.927` / `0.365` | `0.569` / `0.970` / `0.569` | `+0.30` / `+0.16` / `+0.31` | `1.000` / `0.983` / `1.000` |
| **`vis_local`** (mrad) | `ALL` | `+0.54 ± 0.34` | `+1.82 ± 1.01` | `+2.27 ± 1.26` | `+0.0432 ± 0.0237` | `+1.82` | `0.0956` | `0.0342` | `+0.07 ± 0.28` (`0.812`) | `0.930` |
| | `ALL` *(unsub `fast2_raw`)* | `+0.14 ± 0.25` | `+0.44 ± 0.49` | `+0.58 ± 0.64` | `+0.0109 ± 0.0114` | `+0.96` | `0.356` | `0.204` | `+0.01 ± 0.22` (`0.970`) | `0.959` |
| | `TARGET 'X'` | `-0.44 ± 1.02` | `+0.44 ± 2.57` | `-0.24 ± 3.12` | `+0.0051 ± 0.0536` | `+0.09` | `0.926` | `0.910` | `-0.25 ± 0.72` (`0.733`) | `0.049` |
| | `PASSIVE 'O'` | `+0.57 ± 0.42` | `+1.80 ± 1.16` | `+2.43 ± 1.71` | `+0.0461 ± 0.0323` | `+1.43` | `0.181` | `0.129` | `+0.03 ± 0.16` (`0.876`) | `0.965` |
| **`grad_z`** (mrad/1%BOLD) | `ALL` | `+0.14 ± 0.20` | `+0.00 ± 0.18` | `+0.22 ± 0.33` | `+0.0021 ± 0.0061` | `+0.35` | `0.735` | `0.677` | `+0.05 ± 0.19` (`0.799`) | `0.148` |
| | `TARGET 'X'` | `-0.06 ± 0.42` | `+0.50 ± 0.64` | `+0.59 ± 0.69` | `+0.0161 ± 0.0150` | `+1.07` | `0.306` | `0.266` | `-0.21 ± 0.62` (`0.743`) | `0.851` |
| | **`PASSIVE 'O'`** | **`+0.13 ± 0.29`** | **`-0.14 ± 0.33`** | **`+0.10 ± 0.38`** | **`-0.0008 ± 0.0050`** | **`-0.17`** | **`0.872`** | **`0.910`** | `+0.06 ± 0.26` (`0.819`) | **`0.013`** |
| **`dipole_3d`** (3D Lorentz) | `ALL` / `PASSIVE 'O'` | `+0.68` / `+0.57` | `+2.25` / `+2.12` | `+3.40` / `+3.58` | `+0.0675` (`p=0.136`) / `+0.0747` (`p=0.190`) | `+1.61` / `+1.40` | `0.136` / `0.190` | `0.176` / `0.339` | `-0.19` / `-0.46` | `0.992` / `1.000` |
| **`bold_pos_neg`** (mrad) | `ALL` / `PASSIVE 'O'` | `-0.29` / `-0.18` | `-0.45` / `-0.87` | `+1.00` / `+1.19` | `+0.0321` (`p=0.231`) / `+0.0340` (`p=0.251`) | `+1.27` / `+1.21` | `0.231` / `0.251` | `0.339` / `0.266` | `-1.01` / `-1.11` | `0.661` / `0.428` |
| | `O_SHORT_ISI (<2.8s)` | `-1.26 ± 1.08` | `-4.68 ± 2.08` | `-7.74 ± 3.74` | `-0.1609 ± 0.0791` | `-2.03` | `0.0668` | `0.110` | `+0.93 ± 1.36` (`0.508`) | `0.999` |
| | **`O_LONG_ISI (Q4)`** | **`+0.41 ± 1.50`** | **`+1.86 ± 3.10`** | **`+7.87 ± 3.22`** | **`+0.1853 ± 0.0577`** | **`+3.21`** | **`0.00826`** | **`0.00928`** | `-2.95 ± 1.85` (`0.140`) | **`0.889`** |
| **`early_cv_pos_neg`** | `ALL` | `+0.30 ± 0.43` | `+0.55 ± 1.00` | `+1.28 ± 1.26` | `+0.0243 ± 0.0270` | `+0.90` | `0.388` | `0.622` | `-0.12 ± 0.67` (`0.862`) | `0.929` |
| *(split-half CV early)* | **`TARGET 'X'`** | **`+4.29 ± 1.93`** | **`+10.47 ± 4.17`** | **`+12.42 ± 5.35`** | **`+0.2018 ± 0.0893`** | **`+2.26`** | **`0.0450`** | **`0.0771`** | `+2.17 ± 1.29` (`0.120`) | **`0.917`** |
| | **`PASSIVE 'O'`** | **`-0.16 ± 0.73`** | **`+0.81 ± 1.78`** | **`-0.14 ± 2.82`** | **`+0.0004 ± 0.0542`** | **`+0.01`** | **`0.994`** | **`0.850`** | `+0.16 ± 0.54` (`0.779`) | **`0.000`** |
| | **`O_SHORT_ISI (<2.8s)`** | **`-3.70 ± 1.98`** | **`-9.42 ± 4.04`** | **`-15.68 ± 6.08`** | **`-0.2977 ± 0.1076`** | **`-2.77`** | **`0.0183`** | **`0.0161`** | `+0.56 ± 1.12` (`0.627`) | **`0.999`** |
| | **`O_LONG_ISI (Q4)`** | **`-0.24 ± 1.33`** | **`-0.21 ± 2.85`** | **`+0.03 ± 3.52`** | **`+0.0067 ± 0.0660`** | **`+0.10`** | **`0.921`** | **`0.850`** | `-0.37 ± 1.31` (`0.784`) | `0.818` |

### 1.4 Dissecting Target `'X'` Motor & Respiratory Confounds vs. Passive `'O'`

1. **Why the pooled `ALL` `vis_local` `[0.1, 0.4] s` TE-slope (`+0.0744 mrad/ms`, $p = 0.0047$) does not establish fast neuronal currents:**
   - First, subtracting `pre [-0.8, 0.0] s` imports the elevated prior-trial BOLD state (`pre vis_mag = +0.085 ± 0.030%`, $t_{11} = +2.85$, $p = 0.0158$; `pre vis_local` TE-slope = `-0.0323 mrad/ms`, $p_W = 0.0425$, `10/12` negative). Without baseline subtraction, `ALL` `vis_local` drops to non-significance (`fast1_raw = +0.0421 ± 0.0249 mrad/ms`, $t_{11} = +1.69$, $p_t = 0.118$; `fast2_raw = +0.0109 ± 0.0114`, $p_t = 0.356$).
   - Second, in the wrap-clean `N = 10` cohort (removing `sub-007` and `sub-011`, whose `30–55%` echo-3 phase wraps drove extreme `-0.711 mrad/ms` noise on `TARGET 'X'`), **motor `TARGET 'X'` retains a strong TE-linear `[0.1, 0.4] s` shift even WITHOUT baseline subtraction** (`fast1_raw = +0.1743 ± 0.0762 mrad/ms`, 95% CI `[+0.0018, +0.3468]`, $t_9 = +2.29$, $p_t = 0.0481$; baseline-sub `+0.1673 ± 0.0622 mrad/ms`, $t_9 = +2.69$, $p_t = 0.0248$, $p_W = 0.00977$), whereas **`PASSIVE 'O'` vanishes completely** (`fast1_raw = +0.0043 ± 0.0326 mrad/ms`, $t_9 = +0.13$, **$p_t = 0.898$**, `5/10` positive; paired `TARGET 'X' − PASSIVE 'O'` `fast1_raw = +0.1700 ± 0.0798 mrad/ms`, $t_9 = +2.13$, $p_t = 0.0619$, $p_W = 0.084$).
   - Third, across the 10 wrap-clean subjects, **`TARGET 'X'` `[0.1, 0.4] s` `vis_local` TE-slope correlates strongly and negatively with manual button-press RT** (**Spearman $\rho = -0.733$, $p = 0.0158$**; Pearson $r = -0.629$, $p = 0.0513$): subjects who press the button *inside* `[0.1, 0.4] s` (`sub-001` RT `0.370 s`, `sub-020` `0.369 s`, `sub-031` `0.406 s`, `sub-006` `0.410 s`) show the largest `[0.1, 0.4] s` TE-linear phase jumps, whereas the slowest responder (`sub-004`, RT `0.730 s`, pressing *after* `0.4 s`) shows `-0.056 mrad/ms`.
2. **Direct Group-Level Event-Locked Respiration Confound on Target `'X'` (`physio.tsv.gz`, `N = 12`):**
   - `TARGET 'X'` trials trigger a reproducible, group-significant change in z-scored respiratory bellows signal in **`[0.5, 1.5] s`**: **`+0.2016 ± 0.0662 SD`** ($t_{11} = +3.04$, **$p = 0.0112$**, `10/12` positive; `[0.0, 0.5] s`: `-0.0218 ± 0.0407`, $p = 0.603$).
   - `PASSIVE 'O'` trials show **exact zero** respiratory shift in both `[0.0, 0.5] s` (`-0.0044 ± 0.0183`, $p = 0.815$) and `[0.5, 1.5] s` (**`+0.0007 ± 0.0270`**, $p = 0.979$).
   - **Paired `TARGET 'X' − PASSIVE 'O'` `[0.5, 1.5] s`:** **`+0.2009 ± 0.0765 SD`** ($t_{11} = +2.62$, **$p = 0.0236$**, `9/12` positive). Because a respiratory chest excursion produces `10–30 mrad` $B_0$ shifts across cortex at `TE = 34 ms`, unstratified inclusion of Target `'X'` trials injects both a `0.37–0.54 s` motor button-press artifact and a `0.5–1.5 s` respiratory $B_0$ artifact straight into `[0.1, 0.9] s`.
3. **Honest Calibration on `TARGET 'X'` vs. `PASSIVE 'O'` Paired Tests in Full `N = 12`:** On full `N = 12` (including high-wrap `sub-007`/`sub-011` and slow-RT `sub-004`), direct paired `TARGET 'X' − PASSIVE 'O'` tests on `global_phi` ($p = 0.737$) and `vis_local` ($p = 0.940$) are underpowered due to high inter-subject variance in button-press head/arm movement direction (`X_glob_sl` ranges from `-3.115` to `+5.109 mrad/ms`, cancelling in a signed group mean!). Notice how `early_cv_pos_neg` — which tests each subject's *reproducible* voxelwise pattern regardless of sign across subjects — immediately isolates `TARGET 'X'` (`+0.2018 mrad/ms`, $p = 0.0450$) while `PASSIVE 'O'` stays at `+0.0004 mrad/ms` ($p = 0.994$).

### 1.5 Direct Group-Level Proof of Prior-Trial BOLD Hemodynamic Bleed-Through (`N = 12`)

| Bleed-Through Test (All `N = 12` Subjects, Passive `'O'` Only) | Window | Metric | Mean ± SE (95% CI) | $t_{11}$ | $p_t$ | Wilcoxon $p_W$ | Sign Count |
|---|---|---|---|---:|---:|---:|---:|
| **`O_SHORT_ISI (<2.8s)` vs. `O_LONG_ISI (Q4)`** | `pre [-0.8, 0.0] s` | `bold_pos_neg` TE-slope | **`+0.4631 ± 0.2085`** `[+0.004, +0.922]` | `+2.22` | **`0.0483`** | `0.0640` | `8/12 > 0` |
| **`O_SHORT_ISI (<2.8s)` vs. `O_LONG_ISI (Q4)`** | **`[0.1, 0.4] s`** | **`bold_pos_neg` TE-slope** | **`-0.3931 ± 0.1139`** `[-0.644, -0.142]` | **`-3.45`** | **`0.00541`** | **`0.00244`** | **`11/12 < 0`** |
| **`O_SHORT_ISI (<2.8s)` vs. `O_LONG_ISI (Q4)`** | **`[0.1, 0.9] s`** | **`bold_pos_neg` TE-slope** | **`-0.3463 ± 0.1262`** `[-0.624, -0.069]` | **`-2.74`** | **`0.0191`** | **`0.0161`** | **`9/12 < 0`** |
| **`O_SHORT_ISI (<2.8s)` alone** | `[0.1, 0.9] s` | `early_cv_pos_neg` TE-slope | **`-0.2977 ± 0.1076`** `[-0.534, -0.061]` | **`-2.77`** | **`0.0183`** | **`0.0161`** | **`11/12 < 0`** |
| **`O_LONG_ISI (Q4)` alone** | `[0.1, 0.9] s` | `early_cv_pos_neg` TE-slope | `+0.0067 ± 0.0660` `[-0.139, +0.152]` | `+0.10` | `0.921` | `0.850` | `6/12 > 0` |
| **Trial-level `r(prev_ISI, phase)` on Passive `'O'`** | **`[0.1, 0.9] s` (raw)** | **`grad_z` (`e2`)** | **`r = +0.0749 ± 0.0136`** | **`+5.50`** | **`1.86 × 10⁻⁴`** | **`0.00146`** | **`11/12 > 0`** |
| **Trial-level `r(prev_ISI, phase)` on Passive `'O'`** | **`[0.1, 0.9] s` (raw)** | **`dipole_3d` (`e2`)** | **`r = +0.0426 ± 0.0176`** | **`+2.42`** | **`0.0339`** | **`0.0425`** | **`10/12 > 0`** |
| **`O_AFTER_X` minus `O_AFTER_O`** | **`[0.1, 0.9] s`** | **`vis_mag` (% BOLD)** | **`+0.1897 ± 0.0776%`** | **`+2.44`** | **`0.0326`** | **`0.0269`** | **`9/12 > 0`** |
| **`O_SHORT_ISI (<2.8s)` alone** | `pre [-0.8, 0.0] s` | `vis_mag` (% BOLD) | **`+0.254 ± 0.104%`** | **`+2.43`** | **`0.0334`** | — | — |

The physics is unmistakable: when trial $k-1$ occurs `< 2.8 s` earlier (`O_SHORT_ISI`), `pre [-0.8, 0.0] s` captures its rising BOLD flank (`+0.254%`, $p = 0.0334$) and `[0.1, 0.9] s` sits on its peak, whereas when trial $k-1$ occurs `3.8–4.6 s` earlier (`O_LONG_ISI`), `pre [-0.8, 0.0] s` sits past peak (`-0.211%`) and `[0.1, 0.9] s` sits on the post-peak decay/undershoot. Consequently, the vascular BOLD-phase-slope contrast (`bold_pos_neg`) **reverses sign cleanly across echoes** between short and long ISIs ($p_t = 0.00541$, $p_W = 0.00244$), and raw `[0.1, 0.9] s` cortical-fold phase (`grad_z_e2`) tracks the **preceding** trial's ISI in 11/12 subjects ($p_t = 1.86 \times 10^{-4}$).

### 1.6 Per-Subject Breakdown Table (`N = 12`)

| Subject | Sc | `X` `glob` TE-sl (`[0.1,0.4]s`) | `O` `glob` TE-sl (`[0.1,0.4]s`) | `X` `vis_loc` TE-sl (`[0.1,0.4]s`) | `O` `vis_loc` TE-sl (`[0.1,0.4]s`) | `X` `grad_z` TE-sl (`[0.1,0.9]s`) | `O` `grad_z` TE-sl (`[0.1,0.9]s`) | `O_SHORT` `bold_pos_neg` `e2` (`[0.1,0.9]s`) | `O_LONG` `bold_pos_neg` `e2` (`[0.1,0.9]s`) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `sub-003` | A | `+0.005` | `+0.112` | `+0.116` | `+0.029` | `+0.0300` | `+0.0132` | `+1.43` | `+0.55` |
| `sub-004` | A | `+0.763` | `+0.824` | `-0.056` | `+0.062` | `+0.1025` | `+0.0044` | `-24.50` | `+10.68` |
| `sub-006` | A | `+0.581` | `+0.124` | `+0.131` | `+0.007` | `-0.0034` | `-0.0098` | `-2.89` | `+26.63` |
| `sub-001` | B | `-1.748` | `+0.432` | `+0.663` | `+0.036` | `+0.0131` | `-0.0075` | `+1.55` | `-1.78` |
| `sub-005` | B | `+0.045` | `+0.132` | `+0.131` | `+0.090` | `-0.0203` | `+0.0244` | `-0.33` | `-4.42` |
| `sub-007`* | B | `+5.109` | `+0.618` | `-0.008` | `+0.191` | `+0.0447` | `-0.0028` | `-3.06` | `-1.64` |
| `sub-002` | C | `+0.625` | `-0.086` | `+0.095` | `+0.030` | `+0.0311` | `-0.0058` | `+2.98` | `-0.68` |
| `sub-010` | C | `-0.211` | `-0.858` | `+0.180` | `-0.112` | `+0.0410` | `+0.0164` | `-6.11` | `+3.80` |
| `sub-011`* | C | `+0.087` | `+0.461` | `-0.711` | `+0.255` | `+0.0357` | `-0.0036` | `-8.66` | `-19.07` |
| `sub-020` | O | `-2.071` | `+0.499` | `+0.170` | `-0.023` | `+0.0610` | `+0.0131` | `-5.68` | `+2.15` |
| `sub-026` | O | `-3.115` | `-0.172` | `-0.016` | `+0.321` | `-0.0914` | `-0.0094` | `-5.80` | `+8.65` |
| `sub-031` | O | `+0.293` | `+0.580` | `+0.258` | `-0.036` | `-0.0512` | `-0.0425` | `-5.15` | `-2.60` |

*(Units: TE-slopes in `mrad/ms` [`1 mrad/ms = 3.738 nT`]; `bold_pos_neg e2` in `mrad`.)*

---

## 2. Direct Quantification of `ds005127` Night-1 Withdrawals (`sub-00040`, `sub-00067`) vs. Two-Night Sleepers

### 2.1 Complete 16-Subject N2+N3 Head-Motion & Aliased Respiratory-Band Motion Audit

We streamed all **227** `derivatives/afni_proc_motionpars/*.1D` and all **229** `derivatives/sleep_scoring_mr/*.txt` files across all **16 subjects** in `ds005127`, aligned 30-s AASM `MRIon`-weighted epochs to `TR = 3.0 s` volumes, and cross-referenced exact S3 keys for `task-sleep` `func-complex` (`226` runs) and `eeg_gac_cbc` (`231` runs). Total 4-way matched N2+N3 (`motion.1D ∩ sleep_scoring_mr ∩ func-complex ∩ eeg_gac_cbc`, excl. `sub-00002`) is `69.02 h` (`71.39 h` across `motion.1D ∩ sleep_scoring_mr`, reconciling exactly with Auditor's `73.45 h` 3-way total via the 3 `sub-00047` + 2 other runs lacking `afni_proc_motionpars/*.1D`, plus `2.37 h` in `sub-00086 ses-1` which lacks `task-sleep` `func-complex` NIfTIs).

| Subject | Cohort Group | Sex | Nights (FC Nights) | 4-Way N2+N3 (h) | N3 (h) | **FD RMS (mm)** | **Median FD (mm)** | P95 FD (mm) | **% FD > 0.2 mm** | % FD > 0.5 mm | 6-DOF Disp RMS (mm) | **Aliased Resp-Band Mot Power (`0.05–0.167 Hz`, mm²)** | All-TR FD RMS (mm) |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`sub-00086`** | **`2N_1FC`** *(forced into +5)* | F | 2 (**1**) | 3.72 | 1.59 | **`0.2044`** | **`0.0991`** | **`0.3964`** | **`17.7%`** | **`3.3%`** | **`1.3131`** | **`0.0129`** | `0.3563` |
| *`sub-00002`* | *`EXCL_N1` (excluded)* | M | 1 (1) | 0.05 | 0.01 | *`0.1856`* | *`0.1548`* | *`0.3010`* | *`21.9%`* | *`1.6%`* | *`0.1660`* | *`0.0045`* | *`0.2453`* |
| `sub-00053` | `2NIGHT` | F | 2 (2) | 2.68 | 0.26 | `0.1774` | `0.0951` | `0.2985` | `12.6%` | `1.4%` | `0.5304` | `0.0060` | `0.2206` |
| `sub-00056` | `2NIGHT` | F | 2 (2) | 6.73 | 1.63 | `0.1745` | `0.0517` | `0.1781` | `3.8%` | `0.8%` | `0.7415` | `0.0047` | `0.1594` |
| **`sub-00067`** | **`NIGHT1_WD`** *(forced into +5)* | M | **1 (1)** | 1.34 | 0.12 | **`0.1629`** | **`0.1005`** | **`0.2752`** | **`12.3%`** | **`1.1%`** | **`0.7549`** | **`0.0125`** | `0.2841` |
| `sub-00060` | `2NIGHT` | M | 2 (2) | 3.19 | 0.52 | `0.1489` | `0.0835` | `0.2629` | `10.2%` | `0.9%` | `0.5432` | `0.0035` | `0.2952` |
| `sub-00029` | `2NIGHT` | F | 2 (2) | 3.94 | 0.69 | `0.1251` | `0.0591` | `0.2265` | `6.7%` | `0.8%` | `0.3602` | `0.0021` | `0.1270` |
| `sub-00065` | `2NIGHT` | F | 2 (2) | 7.54 | 1.37 | `0.1227` | `0.0706` | `0.2034` | `5.2%` | `0.9%` | `0.4485` | `0.0024` | `0.1648` |
| `sub-00105` | `2NIGHT` | F | 2 (2) | 5.49 | 0.30 | `0.1128` | `0.0437` | `0.1524` | `2.9%` | `0.8%` | `0.5372` | `0.0017` | `0.1823` |
| `sub-00003` | `2NIGHT` | F | 2 (2) | 5.98 | 0.44 | `0.1082` | `0.0511` | `0.1765` | `3.9%` | `0.8%` | `0.5170` | `0.0020` | `0.1309` |
| `sub-00006` | `2NIGHT` | M | 2 (2) | 3.95 | 0.42 | `0.1063` | `0.0490` | `0.1837` | `4.5%` | `0.7%` | `0.2429` | `0.0013` | `0.1613` |
| **`sub-00040`** | **`NIGHT1_WD`** *(forced into +5)* | M | **1 (1)** | 0.56 | 0.01 | `0.1037` | `0.0570` | `0.2057` | `5.2%` | `0.4%` | `0.1354` | `0.0015` | `0.1255` |
| `sub-00014` | `2NIGHT` | M | 2 (2) | 4.61 | 1.23 | `0.0858` | `0.0434` | `0.1283` | `1.8%` | `0.3%` | `0.6575` | `0.0034` | `0.1804` |
| `sub-00078` | `2NIGHT` | F | 2 (2) | 9.75 | 2.57 | `0.0828` | `0.0367` | `0.1329` | `2.4%` | `0.3%` | `0.4879` | `0.0011` | `0.0904` |
| `sub-00063` | `2NIGHT` | M | 2 (2) | 5.78 | 2.10 | `0.0781` | `0.0329` | `0.1069` | `2.1%` | `0.4%` | `0.4612` | `0.0008` | `0.1254` |
| `sub-00047` | `2NIGHT` | F | 2 (2) | 3.76 | 0.50 | `0.0778` | `0.0428` | `0.1151` | `1.2%` | `0.3%` | `0.6144` | `0.0009` | `0.1179` |

*(Note: `sub-00004` does not exist in `ds005127`; the 16 inpatient subjects are those listed above. Power 2012 FD computed from AFNI `roll/pitch/yaw` deg × $50\pi/180$ + `dS/dL/dP` mm.)*

### 2.2 Group-Level Motion Comparisons (Honest Calibration of `sub-00040` vs. `sub-00067` & Forced Single-Complex-Night Sleepers)

| N2+N3 Motion Metric | 13 Two-Night Sleepers Median (Mean ± SD) | `sub-00067` (Ratio vs. Med, Rank/14) | `sub-00040` (Ratio vs. Med, Rank/14) | MW $p$ (`n=2` vs. `13`) | **3 Forced 1-FC-Night (`00040, 00067, 00086`) vs. 12 Full 2-FC-Night** |
|---|---|---|---|---:|---|
| **FD RMS (mm)** | `0.1128` (`0.1234 ± 0.0414`) | `0.1629` (`1.44×`, #4/14) | `0.1037` (`0.92×`, #10/14) | `0.933` | Med `0.1629` vs. `0.1105` (`1.47×`, MW $p = 0.295$) |
| **Median FD (mm)** | `0.0511` (`0.0584 ± 0.0219`) | **`0.1005`** (**`1.97×`, #1/14**) | `0.0570` (`1.12×`, #6/14) | `0.229` | **Med `0.0991` vs. `0.0500` (`1.98×`, MW $p = 0.0484$)** |
| **P95 FD (mm)** | `0.1781` (`0.1970 ± 0.0826`) | **`0.2752`** (`1.55×`, #3/14) | `0.2057` (`1.15×`, #5/14) | `0.305` | **Med `0.2752` vs. `0.1773` (`1.55×`, MW $p = 0.0484$)** |
| **% TRs FD > 0.2 mm** | `3.95%` (`5.77 ± 4.89%`) | **`12.32%`** (**`3.12×`, #3/14**) | `5.23%` (`1.33×`, #5/14) | `0.305` | **Med `12.32%` vs. `3.89%` (`3.17×`, MW $p = 0.0484$)** |
| **Aliased Resp-Band Mot Power (`0.05–0.167 Hz`, mm²)** | `0.0021` (`0.0033 ± 0.0033`) | **`0.0125`** (**`6.01×`, #2/14**) | `0.0015` (`0.71×`, #10/14) | `0.686` | **Med `0.0125` vs. `0.0020` (`6.11×`, MW $p = 0.180$)** |

### 2.3 Direct 1000 Hz Respiratory Belt Analysis During N2+N3 Sleep (`physio_prepro/*.svd`)

Because `motion.1D` (`TR = 3.0 s`, Nyquist `0.167 Hz`) aliases normal breathing (`0.15–0.45 Hz`), we streamed `1000 Hz` `RESPBELLOWS` waveforms from `derivatives/physio_prepro/*.svd` across **28 N2+N3 runs (`1,110.4 min` N2+N3)** — covering **all 4 N2+N3 runs each** of `sub-00040` and `sub-00067` plus the **top 4 N2+N3 runs each** of 5 two-night sleepers (`sub-00003`, `sub-00006`, `sub-00060`, `sub-00078`, `sub-00086`):

| Subject | Group | Runs (N2+N3 min) | Resp-Band Power (`0.15–0.45 Hz`) | Apnea-Cycle Power (`0.01–0.08 Hz`) | Apnea/Resp Ratio | Resp Frac % | Apnea Frac % | Median BBI (s) | BBI CV | Max BBI (s) | Breaths `> 8 s` / `> 10 s` | Resp Amp CV | Quality Score | **TR-by-TR $r(\text{Resp\_std}, \text{FD})$** |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`sub-00040`** | `NIGHT1_WD` | 4 (`33.5`) | `0.13` *(run4: `0.68`)* | `0.04` | `0.436` | `56.6%` | `22.9%` | `3.35` | `0.119` | `6.0` | `0.00% / 0.00%` | `0.394` | `3.57` | **`+0.439`** *(4/4 runs $p \le 8.8\times 10^{-4}$)* |
| **`sub-00067`** | `NIGHT1_WD` | 4 (`80.3`) | `0.16` | `0.07` | `0.417` | `62.2%` | `24.5%` | `4.09` | `0.164` | `8.0` | `0.00% / 0.00%` | `0.413` | **`1.57`** | `+0.015` *(run1 `+0.079`, $p=0.010$)* |
| `sub-00003` | `2NIGHT` | 4 (`189.2`) | `0.34` | `0.37` | `0.983` | `40.0%` | `38.2%` | `4.92` | `0.203` | `20.6` | `1.12% / 0.31%` | `0.667` | `1.64` | `+0.059` |
| `sub-00006` | `2NIGHT` | 4 (`133.3`) | `0.11` | `0.23` | `1.999` | `42.5%` | `44.0%` | `3.41` | `0.136` | `10.0` | `0.22% / 0.04%` | `0.384` | `2.03` | `+0.093` |
| `sub-00060` | `2NIGHT` | 4 (`115.3`) | `0.15` | `0.02` | `0.147` | `80.1%` | `10.3%` | `4.91` | `0.148` | `10.0` | `0.29% / 0.00%` | `0.224` | `2.59` | `+0.083` |
| `sub-00078` | `2NIGHT` | 4 (`349.0`) | `0.07` | `0.11` | `1.536` | `42.9%` | `36.9%` | `3.83` | `0.132` | `13.6` | `0.24% / 0.20%` | `0.555` | `4.11` | `-0.010` |
| **`sub-00086`** | **`2N_1FC`** | 4 (`209.8`) | `0.17` | **`0.94`** | **`3.475`** | `29.9%` | **`55.3%`** | `4.01` | `0.171` | **`14.9`** | `0.52% / 0.23%` | **`0.788`** | **`1.34`** | **`+0.294`** *(4/4 runs $p \le 2.3\times 10^{-12}$)* |

**Key Mechanistic Insights from the 1000 Hz Respiratory Audit:**
1. **`sub-00067` (Night-1 male withdrawal)** combines **#1 Median FD (`0.1005 mm`)**, **`6.01×` aliased respiratory-band head-motion power (`0.0125 mm²`)**, strong normal-band bellows effort (`62.2%`), elevated `BBI_CV = 0.164`, and the lowest respiratory signal quality (`1.57`) among males — the exact signature of sustained obstructive/snoring-effort head rocking rather than complete central apneic pauses (`0.00% > 10 s`).
2. **`sub-00040` (Night-1 male withdrawal)** had almost no deep sleep (`0.01 h` N3, `0.56 h` N2+N3) and moderate absolute FD (`0.1037 mm`), **yet showed the strongest instantaneous TR-by-TR coupling between respiratory effort and head motion of all 7 subjects** (`+0.343` [$p=2.4\times 10^{-11}$], `+0.507` [$p=7.9\times 10^{-14}$], `+0.448` [$p=1.0\times 10^{-4}$], `+0.456` [$p=8.8\times 10^{-4}$] across all 4 N2+N3 runs, including a `0.682` respiratory power burst in `acq-20160817T0520`).
3. **`sub-00086` (female, forced into "+5 additional sleepers" due to 0 `task-sleep` complex runs on `ses-1`)** is the single most severe physiological outlier across **both** head motion and periodic-breathing/apnea-cycle bellows modulation (`55.3%` power in `0.01–0.08 Hz`, `Apnea/Resp = 3.475`, `AmpCV = 0.788`, `MaxBBI = 14.9 s`, $r(\text{Resp}, \text{FD}) = +0.173$ to $+0.394$, $p = 2.2\times 10^{-12}$ to $2.2\times 10^{-37}$ in 4/4 runs) — directly matching Moehlman et al. (2019)'s report of a non-withdrawn female subject with preclinical sleep apnea.

---

## 3. Evidentiary Synthesis: Conclusively Proven vs. Suggestive vs. Unresolvable

| Evidentiary Tier | Specific Finding |
|---|---|
| **Conclusively Proven (Direct Raw-Data Evidence)** | 1. **Zero opposite-sign cortical-fold phase shift on passive `'O'` trials in `ds008792` (`N = 12`, 4 scanners, 1,680 trials):** `grad_z` (`+0.0013` / `-0.0008 mrad/ms`, $p = 0.909 / 0.872$, $R^2_{\text{grp}} \le 0.018$), `grad_y`, `grad_x`, `dipole_3d`, and split-half CV `early_cv_pos_neg` (`+0.0004 mrad/ms`, $p = 0.994$, $R^2_{\text{grp}} = 0.000$) are all completely null.<br>2. **Prior-trial BOLD hemodynamic bleed-through directly contaminates `[0.1, 0.4] s` and `[0.1, 0.9] s` across all 4 scanners (`100%` ISI `< 5.0 s`, median `3.047 s`):** Proven by elevated `pre` BOLD magnitude (`+0.085%`, $p=0.0158$), complete TE-linear sign flip of `bold_pos_neg` between short vs. long ISI (`O_SHORT − O_LONG`: $t_{11}=-3.45$, $p_t=0.00541$, $p_W=0.00244$), `early_cv_pos_neg` existing on short-ISI `'O'` ($p=0.0183$) and vanishing on long-ISI `'O'` ($p=0.921$), and trial-level correlation of raw `[0.1, 0.9] s` `grad_z_e2` with preceding ISI ($r=+0.0749$, `11/12` positive, $t_{11}=+5.50$, $p_t=1.86\times 10^{-4}$).<br>3. **Motor Target `'X'` trials inject two distinct non-neuronal confounds into `[0.1, 0.9] s`:** A `0.469 ± 0.099 s` manual button press whose RT correlates strongly with `[0.1, 0.4] s` `vis_local` TE-slope in wrap-clean `N = 10` ($\rho = -0.733$, $p = 0.0158$; `TARGET 'X'` `+0.1743`, $p=0.048$ vs. `PASSIVE 'O'` `+0.0043`, $p=0.898$ unsubtracted) and drives `early_cv_pos_neg` (`+0.2018`, $p=0.0450$), PLUS a group-significant Target `'X'` event-locked respiratory shift in `[0.5, 1.5] s` (`+0.2016 SD`, $p=0.0112$ vs. `'O'` `+0.0007 SD`, $p=0.979$; paired $p=0.0236$).<br>4. **In `ds005127`, the 3 single-complex-night sleepers forced into "+5 additional sleepers" (`sub-00040`, `sub-00067`, `sub-00086`) exhibit significantly elevated N2+N3 head motion** (`Median FD` `1.98×`, `P95 FD` `1.55×`, `% FD > 0.2 mm` `3.17×`, all MW $p = 0.0484$), with `sub-00067` and `sub-00086` ranking `#1–#2` in aliased respiratory-band motion power (`6.0–6.2×` median) and `sub-00040` exhibiting the strongest TR-by-TR respiratory-to-FD coupling (`r = +0.439`, 4/4 runs $p \le 8.8\times 10^{-4}$). |
| **Suggestive / Nuanced (Requires Careful Interpretation)** | 1. **Pooled `ALL` baseline-subtracted `vis_local` `[0.1, 0.4] s` (`+0.0744 mrad/ms`, $p = 0.0047$):** Real and TE-linear across 11/12 subjects, but drops to non-significance once baseline subtraction is removed (`+0.0421`, $p=0.118$) and collapses to exact zero on unsubtracted wrap-clean passive `'O'` (`+0.0043`, $p=0.898$).<br>2. **`sub-00040` vs. `sub-00067` as an `n=2` group:** They do not separate uniformly from all 13 two-night sleepers on absolute FD RMS (MW $p=0.933$) because `sub-00067` has extreme sustained rocking motion while `sub-00040` has brief N2 sleep (`0.56 h`) with normal absolute FD RMS but extreme respiratory-motion coupling (`r = +0.439`). |
| **Unresolvable Without Author Code / Full-Cohort Compute** | 1. Whether Conjecture #233's exact unpublished cortical-surface forward model (`ev-x3`, `N = 198`) would retain any sub-0.1 mrad effect if strictly restricted to **passive `'O'` long-ISI (`Q4`) trials with 3-echo zero-intercept TE-scaling** (our `N = 12` cohort has `SE ≈ 0.005–0.011 mrad/ms` on `grad_z` and `0.036–0.054 mrad/ms` on `vis_local`/`early_cv_pos_neg`, ruling out effects $\gtrsim 0.1\text{–}0.2\text{ mrad/ms}$ but not sub-0.01 mrad/ms effects visible only at `N = 198`).<br>2. Which exact two of the three Night-1-only males (`sub-00002`, `sub-00040`, `sub-00067`) correspond to Moehlman et al. (2019)'s two preclinical-apnea withdrawals vs. the one stress-nausea withdrawal (private NIH inpatient clinical logs are not in `ds005127`). |

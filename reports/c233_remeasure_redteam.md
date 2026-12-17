# Independent Re-Measurement & Adversarial Red-Team Audit of Conjecture #233

**Target Conjecture:** *Conjecture #233 (v2): "Magnetic fields from neuronal currents may directly shift MRI phase during human sleep slow waves"*  
**Audited Public Datasets:** OpenNeuro [`ds005127`](https://openneuro.org/datasets/ds005127) (NIH 3T simultaneous 65-ch EEG + complex EPI overnight sleep, $N=16$ total / $15$ full sleepers) & OpenNeuro [`ds008792`](https://openneuro.org/datasets/ds008792) (MAFIL/CEITEC 3T multi-scanner single-echo & 3-echo waking visual oddball letter task, $N=211$ subjects)  
**Verification Scripts:** [`scripts/c233_verify.py`](../scripts/c233_verify.py), [`scripts/c233_ds008792_deep.py`](../scripts/c233_ds008792_deep.py), [`scripts/c233_swap_and_cohort.py`](../scripts/c233_swap_and_cohort.py)

---

## Executive Verdict

**VERDICT: NOT REFUTED ON THERMAL-NOISE PHYSICS ALONE, BUT SEVERELY UNDERMINED BY UNRESOLVED NON-NEURONAL CONFOUNDERS & INTERNAL CONTROL FAILURES (HIGH RISK OF ARTIFACT / FALSE POSITIVE — DO NOT ACCEPT AS PROVEN DIRECT NEURONAL CURRENT IMAGING).**

Our independent physics calculations, dataset-wide metadata audit, and direct raw-data re-measurement on **two N3-rich complex sleep runs from `ds005127`** (`sub-00086`, `sub-00078`; 16.6 min combined N2/N3) and **two 3-echo waking letter-task runs from `ds008792`** (`sub-001` Scanner B, `sub-002` Scanner C) establish six core findings:

1. **Thermal Averaging Physics Is Marginally Plausible, But Systematic Confounders Are $10^2\text{–}10^3\times$ Larger:** At `ds005127`'s exact $\text{TE} = 36.0\text{ ms}$, $\gamma\,\text{TE} = 9.631\text{ mrad/nT}$ ($1\text{ mrad} = 0.1038\text{ nT}$). A realistic frontal slow wave ($Q = 50\text{–}300\text{ nA}\cdot\text{m}$ or sulcal dipole sheet $q = 0.2\text{–}1.0\text{ nA}\cdot\text{m/mm}^2$) produces $\Delta B_z \approx 0.01\text{–}0.28\text{ nT}$ ($\Delta\phi \approx 0.1\text{–}2.7\text{ mrad}$). Over 39 h ($46{,}800$ TRs) and $100\text{–}500$ independent voxels, pure thermal phase noise averages down to $\text{SE} \approx 0.004\text{–}0.009\text{ mrad}$ ($0.4\text{–}1.0\text{ pT}$). Thus **thermal noise does not refute the conjecture — unmodeled sub-mrad systematic confounders do**, because empirical single-TR cortical phase fluctuations in `ds005127` are **$43.5\text{–}83.6\text{ mrad}$ ($4.5\text{–}8.7\text{ nT}$)** in frontal gray matter and **$72.7\text{–}125.9\text{ mrad}$ ($7.6\text{–}13.1\text{ nT}$)** near frontal sinuses, while empirical slice-averaged respiratory $B_0$ amplitude is **$26.1\text{–}26.9\text{ mrad}$ ($2.7\text{–}2.8\text{ nT}$)**.
2. **Faraday Induction + Static-$B_0$-Gradient Co-Artifact Explains Zero-Lag Phase Shifts Without Magnitude Changes:** A tiny **$5\text{–}10\ \mu\text{m}$** ($0.004^\circ\text{–}0.007^\circ$) 1 Hz head micro-movement inside the 3 T bore simultaneously induces **$11.8\text{–}23.6\ \mu\text{V}$** in a $100\text{ cm}^2$ EEG wire loop ($50\ \mu\text{m} \to 117.8\ \mu\text{V}$, exact slow-wave band & amplitude!) AND shifts frontal MRI phase by **$1.1\text{–}11.3\text{ mrad}$ ($0.12\text{–}1.17\text{ nT}$)** at zero lag in a $10\text{–}50\text{ Hz/cm}$ static $B_0$ gradient.
3. **Conjecture #233's Flagship "Swapped-EEG" Control ($0.59 \to 0.01 \pm 0.02$) Fails Against Non-Periodic Micro-Motion & Faraday Co-Artifacts:** Replicating the exact cardiac+respiratory phase-matched EEG swap directly on real `sub-00086` physiological traces (`physio.svd`), a periodic cardiac/respiratory artifact survives (`+0.884 -> +0.855`), **but a real head-motion co-artifact (`motion.1D`) collapses from `+0.982 -> +0.072`, and an irregular $10\ \mu\text{m}$ micro-motion + Faraday EMF co-artifact collapses from `+0.883 -> -0.191`**. The swap control provides **zero evidence** against slow-wave-locked micro-motion or Faraday induction.
4. **Direct `ds005127` Data Confirm Significant Head-Motion, EMG, Linear-Gradient, and Delayed Hemodynamic Coupling to Slow Waves:** In `sub-00086` ($N=147$ N2/N3 TRs), frontal slow-wave RMS envelope correlates highly significantly with **4 of 6 head-motion DOFs** ($r=+0.340, p=2.5\times 10^{-5}$; $r=-0.280, p=5.9\times 10^{-4}$; $r=+0.324, p=6.3\times 10^{-5}$; $r=-0.262, p=1.3\times 10^{-3}$) and global linear phase gradients $g_x$ ($r=+0.210, p=0.011$) and $g_y$ ($r=+0.163, p=0.049$); in ultra-still `sub-00078` ($N=185$ N2/N3 TRs), instantaneous frontal slow-wave voltage still correlates with framewise displacement ($r=+0.146, p=0.047$). Chin EMG ($0.5\text{–}2\text{ Hz}$) correlates directly with frontal slow waves at 250 Hz in both sleepers ($r=+0.197$ and $+0.121$). Instantaneous A-P linear phase gradient slopes are **$+95\text{ to }+264\text{ mrad}/100\ \mu\text{V}$** — confirming the conjecture's buried admission of *"a much larger movement-like phase gradient"*. Both sleepers also exhibit delayed Fultz et al. (2019) slow-wave-envelope phase shifts peaking at **$+3\text{ to }+9\text{ s}$** (`+15.9 mrad` in `sub-00086`, `+6.7 mrad` in `sub-00078`).
5. **Three Damaging Internal Control Failures Buried Inside Conjecture #233's Own Numbers:**
   - **White-Matter Confounding Collapse:** Adding a smooth map of white-matter currents (no cortical pyramidal layers!) absorbs **79.2%** of the held-out frontal slope (`0.48 ± 0.05` $\to$ `0.10 ± 0.11`, $Z=0.91$, **$p=0.363$, non-significant**).
   - **3.33$\sigma$ Signal in a Physically Impossible Unsensed Direction:** MRI phase is physically blind to $B_\perp$ ($\Delta|B| = B_\perp^2/(2B_0) \approx 1.7\times 10^{-21}\text{ T}$), yet Conjecture #233's 15-sleeper all-channel model yields a **highly significant slope of `0.20 ± 0.06` ($Z=3.33, p=0.00086$) in an unsensed magnetic direction** — while the sensed $B_z$ slope jumps $2.4\times$ to `1.43 ± 0.12` ($Z=3.58, p=3.4\times 10^{-4}$ *above* 1.0).
   - **4.2$\times$ Inter-Subject Variance Overdispersion & Inconclusive Strict Control:** Between-subject SE (`0.15`) is **$4.2\times$ larger** than combined scanner-noise SE (`0.035`, implied subject $\text{CV}=71\%$), the *"strictest artifact control was inconclusive in held-out adults"*, and in `ds008792`, *"another field model found no similar shift in 61 held-out adults"*.
6. **Direct Multi-Echo Audit of `ds008792` Exposes Two Severe Experimental Confounds in the Waking Letter-Task Replication:**
   - **100% Trial-Overlap BOLD Bleed-Through:** In `ds008792` `task-VOB`, **100.0% of inter-stimulus intervals are $<5.0\text{ s}$** (median $3.01\text{–}3.07\text{ s}$, min $1.51\text{ s}$; 58% $<3.5\text{ s}$). Thus the **`[0.1, 0.9] s` window after letter $k$ sits squarely on top of the 3–4 s peak BOLD susceptibility response of letter $k-1$**!
   - **Target `'X'` Motor Button-Press Co-Timing (`0.27–0.54 s`):** Target `'X'` trials trigger a right-hand motor button press right inside the conjecture's `[0.1, 0.4] s` window (`sub-001` RT $= 0.370 \pm 0.061\text{ s}$, `sub-002` RT $= 0.541 \pm 0.113\text{ s}$). In `sub-001`, Target `'X'` trials show a TE-linear **`-59.1 mrad` (`-6.5 nT`, $R^2_{\text{TE}}=1.000, p=0.055$) global $B_0$ shift** and **`+21.4 mrad` (`+2.3 nT`, $p=0.031, R^2_{\text{TE}}=0.999$) local visual phase jump** at `[0.1, 0.4] s` — whereas passive `'O'` trials show **no fast phase or cortical-fold gradient response** in either `sub-001` or `sub-002` (and fail linear TE scaling: $R^2_{\text{TE}} = 0.02\text{–}0.47$).

---

## 1. First-Principles Biophysical & Electromagnetic Physics Audit

Exact sequence parameters were extracted directly from OpenNeuro S3 JSON sidecars and NIfTI-1 headers:
- **`ds005127` (NIH Sleep):** Siemens Skyra 3.0 T, `HeadNeck_20` (16 active elements), `%CustomerSeq%/dezwart\amri_ep2d_bold`, **$\text{TE} = 36.0\text{ ms}$**, **$\text{TR} = 3.000\text{ s}$**, flip angle $90^\circ$, $96 \times 72 \times 50$ matrix, $2.5 \times 2.5 \times 2.4\text{ mm}$ voxels, `slice_code = 5` (Siemens even-interleaved ascending `1, 3, ..., 49, 0, 2, ..., 48`, `slice_duration = 0.060 s`). Complex k-space reconstructed offline via Gadgetron (`complex64`).
- **`ds008792` (MAFIL/CEITEC Waking VOB):** 211 subjects across 4 Siemens 3.0 T scanners (`A, B, C, O`; e.g., Prisma and MAGNETOM Cima.X Fit), CMRR MB-EPI (`cmrr_mbep2d_bold`), single-echo ($\text{TR}=1.02\text{ s}, \text{TE}=30\text{ ms}$, MB=3) and **3-echo multi-echo** ($\text{TR}=0.70\text{ s}$, **$\text{TE} = [14.00, 34.13, 54.26]\text{ ms}$**, MB=6, 48 slices, `part-mag` + `part-phase`).

### 1.1 Exact Larmor Phase-to-Field Calibration

Using $\gamma = 2.6752218744 \times 10^8\text{ rad}\cdot\text{s}^{-1}\cdot\text{T}^{-1}$ ($42.5775\text{ MHz/T}$):

| Dataset / Sequence | Echo Time $\text{TE}$ (ms) | $\gamma\,\text{TE}$ ($\text{mrad/nT}$) | $1\text{ mrad}$ in $\Delta B_z$ (nT) | Expected Ratio vs Echo-1 |
|---|---:|---:|---:|---:|
| `ds005127` Sleep EPI | 36.00 | **9.6308** ($0.5518^\circ$/nT) | **0.1038 nT** (103.8 pT) | — |
| `ds008792` VOB SE | 30.00 | 8.0257 | 0.1246 nT | — |
| `ds008792` VOB ME Echo-1 | 14.00 | **3.7453** | 0.2670 nT | 1.000 |
| `ds008792` VOB ME Echo-2 | 34.13 | **9.1305** | 0.1095 nT | 2.438 |
| `ds008792` VOB ME Echo-3 | 54.26 | **14.5158** | 0.0689 nT | 3.876 |

### 1.2 Order-of-Magnitude Comparison: Neuronal $\Delta B_z$ vs. 3T MRI Noise & Confounders

| Physical Source (at $B_0 = 3.0\text{ T}$, $\text{TE} = 36.0\text{ ms}$) | Implied $\Delta B_z$ (nT) | Implied $\Delta\phi$ (mrad) | Scale vs. $0.1\text{ nT}$ Neuronal Signal |
|---|---:|---:|---:|
| **Neuronal frontal slow wave** ($Q=100\text{ nA}\cdot\text{m}$, $r=2\text{–}3\text{ cm}$) | $0.011\text{–}0.025$ | $0.11\text{–}0.24$ | $0.11\text{–}0.25\times$ |
| **Neuronal frontal slow wave** ($Q=100\text{–}300\text{ nA}\cdot\text{m}$, $r=1\text{ cm}$) | $0.100\text{–}0.300$ | $0.96\text{–}2.89$ | $1.0\text{–}3.0\times$ |
| **Cortical sulcus dipole sheet** (Murakami–Okada $q=0.2\text{–}1.0\text{ nA}\cdot\text{m/mm}^2$) | $0.056\text{–}0.277$ | $0.53\text{–}2.67$ | $0.56\text{–}2.8\times$ |
| **Thermal phase noise** ($\text{tSNR}=50$, single voxel/TR) | $2.08$ | $20.0$ | $21\times$ |
| **Empirical `ds005127` Frontal GM phase std** (`sub-00078` / `sub-00086`) | **$4.52\text{–}8.68$** | **$43.5\text{–}83.6$** | **$45\text{–}87\times$** |
| **Empirical `ds005127` High-$\nabla B_0$/Sinus phase std** (`sub-00078` / `sub-00086`) | **$7.55\text{–}13.07$** | **$72.7\text{–}125.9$** | **$76\text{–}131\times$** |
| **Empirical `ds005127` slice-mean Respiratory $B_0$ amplitude** (`physio.svd`) | **$2.71\text{–}2.79$** | **$26.1\text{–}26.9$** | **$27\text{–}28\times$** |
| **Peak cortical Respiratory $B_0$ shift** ($1\text{–}5\text{ Hz}$) | $23.5\text{–}117.4$ | $226\text{–}1131$ | $235\text{–}1174\times$ |
| **Empirical `ds008792` BOLD deoxy-Hb dipole phase** (per 1% BOLD, `sub-001`) | **$1.60$** | **$14.6$** (at 34 ms) | **$16\times$** |
| **Head micro-motion $\Delta x = 10\ \mu\text{m}$** in $10\text{–}50\text{ Hz/cm}$ frontal $\nabla B_0$ | **$0.23\text{–}1.17$** | **$2.26\text{–}11.31$** | **$2.3\text{–}12\times$** |
| **Head micro-motion $\Delta x = 50\ \mu\text{m}$** in $10\text{–}50\text{ Hz/cm}$ frontal $\nabla B_0$ | **$1.17\text{–}5.87$** | **$11.31\text{–}56.55$** | **$12\text{–}59\times$** |

### 1.3 Faraday Induction Co-Artifact Mechanism (Zero-Lag EEG–MRI Phase Coupling)

Inside a static $B_0 = 3.0\text{ T}$ field, a sub-millimeter head rotation $\Delta\theta = \Delta x / R_{\text{head}}$ ($R_{\text{head}} = 8\text{ cm}$) oscillating at slow-wave frequency $f = 1.0\text{ Hz}$ induces an electromotive force $\mathcal{E} = B_0 A_{\text{loop}} (2\pi f)\Delta\theta$ across a frontal EEG wire loop ($A_{\text{loop}} = 100\text{ cm}^2 = 0.01\text{ m}^2$) **simultaneously** with a static-$B_0$-gradient phase shift $\Delta\phi = 2\pi (\nabla f_0 \cdot \Delta\mathbf{x})\,\text{TE}$:

- **$\Delta x = 5\ \mu\text{m}$** ($\Delta\theta = 0.0036^\circ$): EEG Faraday EMF = **$11.8\ \mu\text{V}$** | Frontal MRI $\Delta\phi = 1.13\text{–}5.65\text{ mrad}$ ($0.12\text{–}0.59\text{ nT}$)
- **$\Delta x = 10\ \mu\text{m}$** ($\Delta\theta = 0.0072^\circ$): EEG Faraday EMF = **$23.6\ \mu\text{V}$** | Frontal MRI $\Delta\phi = 2.26\text{–}11.31\text{ mrad}$ ($0.23\text{–}1.17\text{ nT}$)
- **$\Delta x = 50\ \mu\text{m}$** ($\Delta\theta = 0.0358^\circ$): EEG Faraday EMF = **$117.8\ \mu\text{V}$** | Frontal MRI $\Delta\phi = 11.31\text{–}56.55\text{ mrad}$ ($1.17\text{–}5.87\text{ nT}$)

Crucially, this mechanism: (i) operates in the exact $0.5\text{–}2.0\text{ Hz}$ slow-wave band, (ii) shifts MRI phase **instantaneously (zero hemodynamic lag)**, (iii) is **too tiny ($5\text{–}50\ \mu\text{m}$) for standard 2.5 mm fMRI rigid-body realignment (`motion.1D`) to track completely**, (iv) produces smooth whole-brain / white-matter phase patterns and strong phase gradients relative to magnitude changes, and (v) **completely bypasses periodic cardiac/respiratory EEG-swap controls** (proven empirically in Section 3.3).

### 1.4 Thermal Averaging Check (Fairness Assessment)

For 39 hours of NREM sleep ($N_{\text{TR}} = 46{,}800$ volumes at $\text{TR}=3\text{ s}$) and $\sigma_\phi = 20\text{ mrad}$ per voxel per TR:
- Single voxel: $\text{SE} = 0.0925\text{ mrad}$ ($9.6\text{ pT}$).
- Spatial template projection over $100\text{–}500$ effectively independent voxels: $\text{SE} = 0.0041\text{–}0.0093\text{ mrad}$ ($0.43\text{–}0.96\text{ pT}$).

**Honest conclusion on thermal physics:** Averaging 39–64 hours of 3T EPI *can* in principle drive random thermal noise below $0.01\text{ mrad}$ ($1\text{ pT}$). Therefore, the conjecture cannot be dismissed on random thermal SNR alone; its validity rests entirely on whether **non-neuronal phase confounders ($10^2\text{–}10^3\times$ larger than the target signal)** were genuinely eliminated.

---

## 2. Dataset-Wide Provenance & Sleep-Hours Audit (`ds005127` & `ds008792`)

We audited all 229 sleep scoring `.txt` files across all **16 subjects** in `ds005127` directly from OpenNeuro S3:

| Cohort Subset | Subjects | Scored Runs | N3 (h) | N2 (h) | N1 (h) | **N2+N3 (h)** | **N1+N2+N3 (h)** | REM (h) | Wake (h) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| All subjects (`ds005127`) | 16 | 229 | 15.33 | 60.55 | 25.01 | **75.88** | **100.88** | 12.71 | 36.22 |
| `sub-00002` (incomplete: 1 EEG deriv) | 1 | 2 | 0.01 | 0.04 | 0.22 | 0.05 | 0.27 | 0.00 | 0.15 |
| **15 full sleepers (excl. `sub-00002`)** | **15** | **227** | **15.32** | **60.51** | **24.79** | **75.83** | **100.61** | **12.71** | **36.07** |

This independently verifies Conjecture #233's cohort accounting: `ds005127` indeed has 15 usable sleepers (`sub-00002` has only 0.05 h N2+N3 and 1 artifact-corrected EEG run), and 64 h of usable NREM in 15 sleepers (39 h in 10 adults) closely matches the 75.8 h raw N2+N3 minus ~15% motion/arousal/unusable segments.

In `ds008792`, `participants.tsv` confirms **211 subjects** scanned across **4 scanners** (`ses-1`: A=37, B=90, C=56, O=28; `ses-2`: A=40, B=98, C=52, O=21), matching the conjecture's 198 waking adults (`119 + 79`) on four 3T scanners.

---

## 3. Direct Raw-Data Re-Measurement & Adversarial Red-Teaming on `ds005127`

We downloaded two compact, N3-rich complex-valued sleep runs from two distinct sleepers (complete with `func-complex` `complex64` NIfTI, 65-ch 250 Hz `eeg_gac_cbc`, `physio_prepro` `.svd`, `afni_proc_motionpars` 6-DOF `.1D`, and AASM sleep scoring):
- **Run 1 (`sub-00086_ses-2_task-sleep_acq-20170208T2347` — on FAQ whitelist):** 167 TRs (8.35 min), **7.35 min N2+N3** (77 N2, 70 N3 TRs; 95th-pct N3 frontal slow-wave amplitude = **$67.5\ \mu\text{V}$** vs $20.2\ \mu\text{V}$ in Wake).
- **Run 2 (`sub-00078_ses-1_task-sleep_acq-20170307T2358`):** 228 TRs (11.40 min), **9.25 min N2+N3** (120 N2, 65 N3 TRs; 0 Wake TRs; 95th-pct N3 frontal slow-wave amplitude = **$61.7\ \mu\text{V}$** vs $22.4\ \mu\text{V}$ in N1).

### 3.1 Exact Synchronization & Empirical Slice-Timing Verification

- EEG `R128` volume triggers matched $\text{TR} = 3.00000\text{ s}$ with $\text{std} = 0.000\text{ ms}$ in both runs.
- Regressing per-slice global brain phase onto respiratory belt phase (`physio.svd`) across 4 candidate slice orders empirically confirmed `slice_code = 5` (`alt_inc2`: `1, 3, ..., 49, 0, 2, ..., 48`, $60\text{ ms/slice}$) as the highest-$R^2$ slice order in both sleepers (`sub-00086`: $R^2 = 0.2871$, resp amplitude = **$26.09\text{ mrad} = 2.71\text{ nT}$**; `sub-00078`: $R^2 = 0.3093$, resp amplitude = **$26.91\text{ mrad} = 2.79\text{ nT}$**).

### 3.2 Confounder Coupling: Head Motion, Linear Phase Gradients & EMG Track Sleep Slow Waves

| Confounder Test (NREM N2+N3 TRs) | `sub-00086` ($N=147$ TRs) | `sub-00078` ($N=185$ TRs, ultra-still) |
|---|---|---|
| **6-DOF Motion explaining linear phase gradients ($R^2$)** | $g_0$: 0.301, **$g_x$: 0.626**, **$g_y$: 0.678**, $g_z$: 0.355 | $g_0$: 0.207, **$g_x$: 0.411**, **$g_y$: 0.563**, $g_z$: 0.218 |
| **Frontal SW RMS envelope vs. 6-DOF head motion** | **4/6 DOFs significant:** col-1 $r=+0.340$ ($p=2.5\times 10^{-5}$), col-2 $r=-0.280$ ($p=5.9\times 10^{-4}$), col-4 $r=+0.324$ ($p=6.3\times 10^{-5}$), col-5 $r=-0.262$ ($p=1.3\times 10^{-3}$) | col-3 **$r=+0.153$ ($p=0.037$)**; FD $r=-0.137$ ($p=0.063$) |
| **Frontal SW RMS envelope vs. linear phase gradients** | **$g_x$: $r=+0.210$ ($p=0.011$)**, $+35.4\text{ mrad}/100\mu\text{V}$; **$g_y$: $r=+0.163$ ($p=0.049$)**, $+54.4\text{ mrad}/100\mu\text{V}$ | $g_y$: $r=-0.117$ ($p=0.113$), $-24.5\text{ mrad}/100\mu\text{V}$ |
| **Instantaneous Frontal SW vs. Framewise Disp (FD)** | $r=+0.047$ ($p=0.569$) | **$r=+0.146$ ($p=0.0467$)** |
| **Instantaneous Frontal SW vs. A-P phase gradient ($g_y$)** | Slope **$+264.3\text{ mrad}/100\ \mu\text{V}$** ($r=+0.116$) | Slope **$+94.9\text{ mrad}/100\ \mu\text{V}$** ($r=+0.069$) |
| **250 Hz Frontal SW ($0.5\text{–}2\text{ Hz}$) vs. Chin EMG** | **$r = +0.1967$** | **$r = +0.1210$** |
| **250 Hz Frontal SW vs. EOG (`E1-E2`) / ECG** | EOG $r=-0.112$, ECG $r=-0.098$ | EOG $r=-0.008$, ECG $r=-0.080$ |

**Key Takeaway:** Even in just 7–9 minutes of NREM sleep, head motion explains **41–68%** of linear MRI phase gradients, frontal slow waves are coupled to 6-DOF head motion, framewise displacement, and chin EMG, and instantaneous A-P phase gradients reach **$95\text{–}264\text{ mrad}/100\ \mu\text{V}$** (two orders of magnitude larger than a neuronal dipole). Furthermore, a pure linear phase gradient (`g0, gx, gy, gz`) shares **$R^2 = 8.6\text{–}9.0\%$** spatial variance with a frontal A-P Biot-Savart dipole!

### 3.3 Tissue-Compartment & Lag Profile Results (Honest Power Caveat + Fultz Hemodynamic Phase Cascade)

In slice-timed voxelwise regressions of MRI phase on instantaneous frontal slow waves (`CLEAN`: respiration 2 harmonics + 6-DOF motion regressed):
- **Honest power note:** With 16.6 min of N2/N3 sleep across 2 runs, voxelwise RMS slopes are $6\text{–}25\text{ mrad}/100\ \mu\text{V}$ in gray/white matter — above the predicted $0.1\text{–}1.0\text{ mrad}$ neuronal scale — and compartment `mean|t|` sits near the Gaussian null ($0.798$):
  - `sub-00086`: Frontal GM `mean|t| = 0.767` (RMS `24.3 mrad/100uV`), **Deep WM `0.846`** (`12.1`), **CSF `0.812`** (`11.1`), **High-$\nabla B_0$/Sinus `0.872`** (`71.5` — **$2.9\times$ larger RMS than Frontal GM!**).
  - `sub-00078`: Frontal GM `mean|t| = 0.656` (RMS `9.4 mrad/100uV`), Deep WM `0.654` (`6.5`), CSF `0.689` (`8.9`), High-$\nabla B_0$/Sinus `0.687` (`25.5` — **$2.7\times$ larger RMS than Frontal GM!**).
- **Lag profile (`-15 s` to `+15 s`):**
  - Instantaneous SW shows **no zero-lag spike** in either sleeper (`sub-00086`: lag 0 `FrGM |t| = 0.767`, `BS_Bz_r = +0.003`; `sub-00078`: lag 0 `FrGM |t| = 0.656`, `BS_Bz_r = -0.001`), consistent with single-run noise dominating sub-mrad effects.
  - **Crucially, the Slow-Wave ENVELOPE (delta power) reproduces the delayed Fultz et al. (2019) neurovascular/CSF phase cascade peaking at $+3\text{ to }+9\text{ s}$ in BOTH sleepers:**
    - `sub-00086`: Frontal GM phase jumps from `-4.68 mrad` (lag 0) to **`+15.91 mrad` (+3 s) and `+12.24 mrad` (+6 s)** alongside BOLD magnitude drop `-0.34%` to `-0.61%` and CSF phase `-6.61 mrad` (+6 s).
    - `sub-00078`: Frontal GM phase rises from `-3.29 mrad` (lag 0) to **`+5.86 mrad` (+6 s) and `+6.67 mrad` (+9 s)** alongside CSF phase **`+8.19 mrad` (+3 s)**.

### 3.4 Empirical Falsification of the Cardiac+Respiratory EEG-Swap Control

Conjecture #233 highlights as a headline control (Fig. 1c, Fig. 3) that replacing each scan's EEG with EEG from the same point in another cardiac and respiratory cycle collapses the phase slope from **`0.59` to `0.01 ± 0.02`**. We implemented this exact torus-nearest-neighbor `(cardiac_phase, resp_phase)` swap directly on `sub-00086`'s real `physio.svd` traces ($N=167$ TRs):

| Co-Artifact Signal Model (tested on real `sub-00086` cardiac/resp phases) | Unswapped Slope | Swapped Slope | Caught by Swap? |
|---|---:|---:|---|
| **Model A:** Periodic cardiac + respiratory artifact | `+0.8838` | `+0.8548` | **YES** (persists) |
| **Model B:** Irregular $10\ \mu\text{m}$ micro-motion + Faraday EMF (**non-neuronal**) | `+0.8831` | **`-0.1913`** | **NO (collapses!)** |
| **Model C:** Real `sub-00086` head motion (`motion.1D` col-1) co-artifact | `+0.9816` | **`+0.0716`** | **NO (collapses!)** |

**Result:** Non-periodic head micro-movements and Faraday-induced EEG–MRI co-artifacts **collapse to $\approx 0$ under the cardiac/respiratory EEG swap** — behaving **identically** to Conjecture #233's claimed neuronal signature (`0.59 -> 0.01`).

---

## 4. Direct Multi-Echo Re-Measurement & Red-Teaming on `ds008792` (Waking Letter Task)

Conjecture #233's strongest independent-site replication claim (`ev-x3`, Fig. 5b) is that waking adults viewing letters without EEG in `ds008792` show a cortical-fold opposite-sign phase shift at **`0.1–0.4 s` (`345 µV·mm` per 1% BOLD)** and **`0.1–0.9 s` (`329` / `324 µV·mm`)**, vs `33 µV·mm` pre-letter.

We downloaded the full **3-echo (`TE = 14.00, 34.13, 54.26 ms`, `TR = 0.70 s`)** `task-VOB` runs (all 3 phase echoes + echo-2 magnitude + `events.tsv` + 5 kHz `physio.tsv.gz`) from **two subjects on two different 3T scanners** (`sub-001` Siemens Prisma Scanner B; `sub-002` Siemens MAGNETOM Cima.X Fit Scanner C) and applied wrap-safe complex global-phase demodulation + exact sub-TR slice-timed trial-by-trial regression.

### 4.1 Experimental Design Confound #1: 100% Trial-Overlap BOLD Bleed-Through Into `[0.1, 0.9] s`

Direct inspection of `events.tsv` (`N = 200` letters/run) reveals rapid jittered presentation:
- `sub-001`: ISI min = **$1.567\text{ s}$**, median = **$3.069\text{ s}$**, max = **$4.587\text{ s}$** (**58.3% $< 3.5\text{ s}$**, **100.0% $< 5.0\text{ s}$**).
- `sub-002`: ISI min = **$1.514\text{ s}$**, median = **$3.014\text{ s}$**, max = **$4.514\text{ s}$** (**57.8% $< 3.5\text{ s}$**, **100.0% $< 5.0\text{ s}$**).

Because the hemodynamic BOLD susceptibility response peaks at $3.5\text{–}5.0\text{ s}$, the **`[0.1, 0.9] s` window after trial $k$ directly overlaps the peak BOLD susceptibility phase shift from trial $k-1$** ($3.1\text{–}3.9\text{ s}$ earlier!). Any imperfect linear deconvolution or HRF nonlinearity leaks delayed vascular susceptibility phase straight into the `[0.1, 0.9] s` window.

### 4.2 Experimental Design Confound #2: Target `'X'` Button-Press Motion Inside `[0.1, 0.4] s` + Multi-Echo TE-Scaling Results

In `task-VOB`, `frequent 'O'` ($N=140$) and `distractor` ($N=30$) require **no motor response**, whereas `target 'X'` ($N=30$) requires a **motor button press right inside `[0.1, 0.9] s`** (`sub-001` RT = **$0.370 \pm 0.061\text{ s}$**; `sub-002` RT = **$0.541 \pm 0.113\text{ s}$**).

| Subject / Trial Condition | Window | Global $B_0$ Phase (e1 / e2 / e3, mrad) | Visual Local Phase (e1 / e2 / e3, mrad) | TE Linear $R^2$ (Local) | Cortical-Fold Z-Grad (e1 / e2 / e3, mrad/1%BOLD) | TE Linear $R^2$ (Z-Grad) |
|---|---|---:|---:|---:|---:|---:|
| **`sub-001` TARGET `'X'` (button press @ 0.37 s)** | **`[0.1, 0.4] s`** | **`-23.8 / -59.1 / -94.2`** ($p=0.054$, $R^2=1.000$) | **`+8.7 / +21.4 / +35.4`** (**$p=0.031$**) | **0.999** | `+1.16 / +2.54 / +4.88` ($p=0.10$) | 0.979 |
| `sub-001` FREQUENT `'O'` (no button press) | `[0.1, 0.4] s` | `+5.8 / +14.6 / +23.3` ($p=0.34$) | `-1.05 / -2.27 / +0.41` ($p=0.58$) | **0.296** | `+0.08 / +0.08 / -0.52` ($p=0.90$) | 0.748 (neg!) |
| `sub-001` ALL LETTERS ($N=200$) | `[0.1, 0.4] s` | `-0.6 / -1.4 / -2.3` ($p=0.91$) | `+0.87 / +2.41 / +6.56` ($p=0.49$) | 0.934 | `+0.48 / +0.72 / +0.65` ($p=0.23$) | **0.474** |
| `sub-001` ALL LETTERS ($N=200$) | `[0.1, 0.9] s` | `-2.5 / -6.0 / -9.2` ($p=0.55$) | `-0.29 / -0.65 / -0.41` ($p=0.85$) | **0.107** | `+0.16 / +0.00 / -0.17` ($p=0.99$) | 0.999 (null) |
| `sub-001` TARGET `'X'` (BOLD peak) | `[3.5, 5.5] s` | `-1.6 / -4.7 / -8.3` ($p=0.83$) | Mag **`+1.06%`** ($p=3.6\times 10^{-4}$); 3D Dipole **`-5.5/-14.6/-20.2`** ($p=0.049$) | **0.982** | `-0.03 / -0.32 / +0.40` ($p=0.69$) | 0.354 |
| `sub-002` TARGET `'X'` (button press @ 0.54 s) | `[0.1, 0.4] s` | `+5.2 / +16.3 / +30.3` ($p=0.23$, $R^2=0.996$); Resp $p=0.089$ | `-1.20 / +1.85 / +2.64` ($p=0.65$) | 0.897 | `-3.83 / -3.50 / -7.94` ($p=0.39$) | 0.689 |
| `sub-002` FREQUENT `'O'` (no button press) | `[0.1, 0.4] s` | `-0.9 / -3.3 / -4.7` ($p=0.51$) | `-0.04 / +0.19 / +1.17` ($p=0.93$) | 0.883 | `+2.16 / +0.96 / +2.37` ($p=0.56$) | **0.020** |
| `sub-002` ALL LETTERS ($N=200$) | `[0.1, 0.9] s` | `-1.3 / -3.8 / -6.7` ($p=0.26$) | `+0.50 / +0.65 / +1.40` ($p=0.66$) | 0.871 | `+2.06 / +0.63 / +1.77` ($p=0.67$) | **0.037** |

**Key Findings on `ds008792`:**
1. In `sub-001`, the **only** statistically significant fast `[0.1, 0.4] s` TE-linear phase shift occurs on **button-press `TARGET 'X'` trials** (`+21.4 mrad = +2.34 nT` local visual, $p=0.031$, $R^2_{\text{TE}}=0.999$, alongside a `-59.1 mrad = -6.47 nT` global $B_0$ shift) — an effect **$>20\times$ too large** to be a visual evoked neuronal magnetic field and **completely absent** on passive `'O'` trials (`-2.27 mrad, p=0.58`)!
2. Across `ALL LETTERS` and passive `'O'` trials in **both** subjects, neither the 3D susceptibility dipole projection nor the cortical-fold opposite-wall Z-gradient shows any consistent TE-linear `[0.1, 0.4] s` or `[0.1, 0.9] s` signal (TE-scaling $R^2 = 0.020\text{–}0.474$ on Z-gradient).
3. Meanwhile, at the BOLD peak (`[3.5, 5.5] s` on `sub-001` Target `'X'`, where visual BOLD magnitude peaks at `+1.06%`, $p=0.00036$), the **3D deoxyhemoglobin susceptibility dipole projection** directly detects a TE-linear **`-14.58 mrad per 1% BOLD`** ($p=0.049, R^2_{\text{TE}}=0.982$) vascular susceptibility phase signal!

---

## 5. Internal Statistical & Methodological Audit of Conjecture #233's Own Numbers

Even taking every number reported in `conjecture_233.md` at face value, five internal anomalies and buried admissions directly challenge a neuronal-current interpretation:

1. **White-Matter Confounding Destroys the Held-Out Frontal Effect ($79.2\%$ Absorbed, $p = 0.363$):**  
   In the held-out 3 adults (`ev-phase`), the frontal-source slope drops from **`0.48 ± 0.05`** ($Z=9.60$) to **`0.10 ± 0.11`** ($Z=0.91$, two-sided **$p=0.363$, not significant**) once a *"smooth map of white matter currents"* is included. White matter contains myelinated axons, not aligned cortical pyramidal dipole sheets — a smooth white-matter phase map absorbing 79% of the signal is the textbook fingerprint of a **smooth macroscopic $B_0$ / rigid-body micro-motion field**.
2. **Statistically Significant $3.33\sigma$ Signal in a Physically Impossible Unsensed Direction:**  
   MRI phase only senses the magnetic field component parallel to $B_0$ ($B_z$); perpendicular components $B_x, B_y \sim 0.1\text{ nT}$ shift $|B|$ by $B_\perp^2/(2B_0) \approx 1.7\times 10^{-21}\text{ T}$ ($11$ orders of magnitude smaller!). Yet in `ev-specificity`, Conjecture #233's 15-sleeper all-channel source model reports **`0.20 ± 0.06` ($Z=3.33, p=0.00086$)** for unsensed direction 2 — proving statistically significant spatial/artifact leakage — while the sensed $B_z$ slope inflates **$2.4\times$** from `0.59` to **`1.43 ± 0.12`** ($Z=3.58, p=3.4\times 10^{-4}$ *above* the physical prediction of `1.0`).
3. **$4.2\times$ Inter-Subject Overdispersion:**  
   The 7-adult development slope (`0.56 ± 0.05`) and 3-adult held-out slope (`0.48 ± 0.05`) report scanner-noise-only SEs (combined $\text{SE}_{\text{noise}} \approx 0.0354$), whereas the all-10-adult SE is **`0.15`** — **$4.2\times$ larger** than scanner noise, implying a between-subject standard deviation of $\text{SD} \approx 0.474$ ($\text{CV} = 71\%$). Large subject-to-subject dispersion is expected for subject-dependent head/sinus $B_0$ gradients and EEG-cap motion coupling.
4. **Inconclusive Strict Artifact Control & Post-Hoc Selection Pressure:**  
   Conjecture #233 explicitly notes: *"A much larger movement-like phase gradient tracked the waves, and the strictest artifact control was inconclusive in held-out adults"*, *"570 further tests... reused data already seen, and the corrections in the final analysis were post hoc"*, *"The network test was chosen after the results in the original ten adults were known"*, and in `ds008792`, *"Another field model found no similar shift in 61 held-out adults"*.
5. **Single-Site Sleep Data & Missing Multi-Echo Verification:**  
   All sleep EEG-fMRI data come from a single NIH Skyra scanner and single echo time ($\text{TE}=36\text{ ms}$). Remarkably, `ds008792` *has* 3-echo phase data (`TE = 14.0, 34.13, 54.26 ms`), yet Conjecture #233 does **not** report a multi-echo zero-intercept $\Delta\phi \propto \text{TE}$ linearity test — nor a stratification separating passive `'O'` trials from button-press `'X'` trials!

---

## 6. Decisive Falsification Criteria (What Would Actually Prove or Refute Conjecture #233)

To definitively resolve Conjecture #233 beyond confounder doubt, any future verification must pass **four decisive tests** that were either failed, inconclusive, or omitted:
1. **Multi-Echo Zero-Intercept TE-Linearity Test on `ds008792` (Stratified by Passive `'O'` vs. Target `'X'`):** On all 198 subjects of `ds008792`, show that the claimed `[0.1, 0.4] s` cortical-fold shift persists on **passive `'O'` trials alone** (excluding Target `'X'` button presses), after explicit prior-trial BOLD deconvolution, AND scales linearly with $\text{TE} = [14.0, 34.13, 54.26]\text{ ms}$ with **zero intercept**.
2. **Phantom / Post-Mortem / Awake-Head-Nod Control in Simultaneous EEG-fMRI:** Have subjects perform tiny instructed or passively induced ($10\text{–}50\ \mu\text{m}$) 1 Hz head micro-movements in the scanner with EEG cap on, and test whether the exact Conjecture #233 pipeline produces a spurious `0.5–1.5` slope (and collapses under cardiac/respiratory EEG swap!).
3. **White-Matter & Unsensed-Direction Nullity:** Demonstrate in held-out sleep subjects that the frontal/network slope survives inclusion of smooth white-matter and movement-gradient regressors *simultaneously* while both unsensed magnetic directions ($B_x, B_y$) are statistically indistinguishable from zero ($|Z| < 1.5$).
4. **Independent-Site Multi-Echo Sleep EEG-fMRI Replication** (e.g., `ds006163` when released, or an independent 3T/7T multi-echo sleep dataset) confirming linear TE scaling ($\Delta\phi \propto \text{TE}$) of the zero-lag slow-wave phase shift.

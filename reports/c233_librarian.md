# Librarian Literature & Novelty Audit: Conjecture #233

**Conjecture:** *"Magnetic fields from neuronal currents may directly shift MRI phase during human sleep slow waves."* (Version 2, released 2026-12-17)  
**Datasets audited:** OpenNeuro `ds005127` v2.0.3 (Picchioni, Duyn, & de Zwart; NIH AMRI `16-N-0031 sleep1`) and `ds008792` v1.0.1 (Mikl et al., MAFIL/CEITEC).  
**Literature cutoff:** December 2026 (PubMed, Europe PMC, bioRxiv/medRxiv, OpenNeuro GraphQL).

---

## Executive Verdict on Novelty

| Category | Assessment |
|---|---|
| **(c) Genuinely Novel** | **Yes — the specific empirical claim and analysis have NOT been previously published** (through Dec 2026). No prior paper or preprint has regressed 3T MRI phase images against EEG-forward-modeled magnetic fields ($B_z$) during human NREM sleep slow waves, analyzed `ds005127`'s `func-complex` phase data, tested individual functional-network $B_z$ forward models on sleep MRI phase, or reported sulcal-wall phase sign reversals in `ds008792`. |
| **(b) Closely Related but Distinct** | Direct MRI phase detection of slow LFP currents *in vitro* (Petridou et al. 2006; Sundaram et al. 2016 turtle cerebellum), *in vivo* human ncMRI claims for other rhythms (Konn et al. 2004 alpha; Sundaram et al. 2010 epileptic spikes; Truong et al. 2019 spin-lock alpha; Chow et al. 2021 awake eyes-closed delta/theta without simultaneous EEG), and extensive sleep EEG-fMRI magnitude/BOLD/CSF studies using `ds005127` (Moehlman et al. 2019; Picchioni et al. 2022; Yang et al. 2024–2026; Liu et al. 2025; Bolt et al. 2025) and Fultz/Lewis et al. (2019–2026). |
| **(a) Already Known / Previously Refuted / Established Confounds** | (1) The biophysical mechanism ($\Delta\phi = \gamma \Delta B_z \mathrm{TE}$) and the specific theoretical prediction that high-amplitude *spontaneous* oscillations (rather than evoked potentials) represent the most favorable case for human ncMRI (~0.1–0.2° phase shift; Konn et al. 2003; Luo et al. 2011). (2) A 25-year history of null replications and retractions in human/animal direct neuronal-current MRI (Chu et al. 2004 — *by the exact same NIH lab that deposited `ds005127`*; Parkes et al. 2007; Mandelkow et al. 2007 — *a co-author on `ds005127`*; Tang et al. 2008; Luo et al. 2009; the 2023–2025 DIANA non-replications & retraction of Toi et al. 2022; and Capiglioni et al. 2026). (3) **Zero-lag spurious EEG–MRI correlations from micro-head motion in $B_0$** (Fellner et al. 2016; Masterton et al. 2007; Mullinger et al. 2013; Daniel et al. 2019) and massive physiological $B_0$ phase noise (1–50 nT at 3T; Raj et al. 2001; Van de Moortele et al. 2002; Hagberg et al. 2012). |

**Bottom line:** Conjecture #233 is **genuinely novel as an unexamined empirical claim**, **not** previously reported or scooped in the `ds005127` or sleep neuroimaging literature. However, it enters a field with an extraordinary base rate of false positives and retractions, and its own admitted caveats (*white-matter smooth currents explain most of the held-out frontal slope; a much larger movement-like phase gradient tracks the waves; strictest artifact control inconclusive; waking letter-task held-out failure*) map directly onto well-documented zero-lag artifact mechanisms in the simultaneous EEG-fMRI literature.

---

## 1. History of Direct Neuronal-Current MRI (ncMRI / DIANA / Spin-Lock / Lorentz) Through 2026

### 1.1 Foundational Theory, Phantoms, and *In Vitro* Proof-of-Principle
* **Bodurka & Bandettini (2002), *Magn Reson Med* 47:1052–1058** (`10.1002/mrm.10159`, PMID `12111950`): Demonstrated phantom MRI phase detection of transient $\Delta B_0$ fields down to ~0.2 nT (spin-echo/gradient-echo phase shift $\Delta\phi = \gamma \Delta B_z \mathrm{TE}$).
* **Konn, Gowland, & Bowtell (2003), *Magn Reson Med* 50:40–49** (`10.1002/mrm.10494`, PMID `12815677`): Extended current-dipole model in a conducting sphere; experimentally detected $0.11 \pm 0.05\text{ nT}$ (6.3 nAm dipole over $3\times3\times2\text{ mm}^3$) in a phantom. Calculated a minimum detectable dipole of ~4.5 nAm — comparable to evoked activity and an order of magnitude smaller than spontaneous synchronized rhythms.
* **Bandettini, Petridou, & Bodurka (2005), *Appl Magn Reson* 29:65–88**: Landmark critical review ("*Direct detection of neuronal activity with MRI: Fantasy, possibility, or reality?*") cataloging SNR limits, geometric phase cancellation within voxels, and physiological noise dominance.
* **Petridou et al. (2006), *PNAS* 103:16015–16020** (`10.1073/pnas.0603219103`, PMID `17038505`): Direct MR detection of spontaneous cortical activity in *bloodless* organotypic rat brain cultures at 3T and 7T, abolished by tetrodotoxin (TTX).
* **Sundaram et al. (2016), *NeuroImage* 132:477–490** (`10.1016/j.neuroimage.2016.01.059`, PMID `26899788`): Widely judged the strongest direct proof-of-principle (Roth 2023). In an isolated, bloodless turtle cerebellum at 4.7T (GE-EPI, TE = 26 ms, TR = 100 ms), slow mGluR-mediated neuronal currents produced MR phase shifts of **0.27–0.37°** ($\Delta B_z \approx \mathbf{0.67\text{–}0.93\text{ nT}}$) matching concurrent LFP waveforms and enabling current-source inversion.

### 1.2 Human *In Vivo* Claims vs. Null Replications (2003–2021)
* **Positive claims:**
  * **Xiong, Fox, & Gao (2003), *Hum Brain Mapp* 20:41–49** (`10.1002/hbm.10124`, PMID `12953305`): Claimed ~1% magnitude "magnetic-source MRI" (msMRI) activation during a visuomotor task at 100 ms temporal resolution.
  * **Konn et al. (2004), *Magn Reson Imaging* 22:1413–1427** (`10.1016/j.mri.2004.10.012`, PMID `15707791`): Single-slice 3T EPI (25 Hz) eyes-closed vs. eyes-open; reported elevated alpha-band MRI phase power consistent with direct detection in 3 of 4 volunteers (no evoked signal detected).
  * **Sundaram et al. (2010), *Magn Reson Med* 64:1728–1738** (`10.1002/mrm.22561`, PMID `20806355`): Concurrent EEG + fast GE-EPI ("eMRI") in epilepsy patients; reported large MR magnitude and phase deflections concurrent with high-amplitude interictal epileptiform spikes (temporal derivative relationship between MR phase and scalp EEG).
  * **Truong et al. (2019), *Magn Reson Med* 81:3462–3475** (`10.1002/mrm.27654`, PMID `30652351`): Spin-lock MRI (NEMO) at 3T; phantom detection threshold 0.06 nT; reported task-modulated alpha-band (8–12 Hz) signals in 8 volunteers.
  * **Chow et al. (2021), *IEEE Access* 9:142921–142937** (`10.1109/ACCESS.2021.3120711`): Claimed direct detection of axonal magnetic fields corresponding to delta and theta waves in 15 awake eyes-closed humans using 3T GE-EPI + Fourier filtering, *without* simultaneous EEG or independent validation against physiological noise.
* **Null replications & critiques:**
  * **Chu, de Zwart, van Gelderen, Fukunaga, Kellman, Holroyd, & Duyn (2004), *NeuroImage* 23:1059–1067** (`10.1016/j.neuroimage.2004.07.003`, PMID `15528106`): **Crucially authored by the exact NIH lab (`de Zwart`, `van Gelderen`, `Duyn`) that acquired and deposited `ds005127`.** Found zero rapid ncMRI signal during visual evoked responses at 3T ($n=8$, averaged $t < 0.05$ vs. BOLD $t = 6.15 \pm 0.90$ and MEG $t = 7.90 \pm 2.28$), concluding sensitivity is at least an order of magnitude too low.
  * **Parkes et al. (2007), *Magn Reson Med* 57:411–416** (`10.1002/mrm.21129`, PMID `17260380`): Failed to replicate Xiong et al. (2003) and found no ncMRI signal for steady-state VEPs.
  * **Mandelkow et al. (2007), *NeuroImage* 37:149–163** (`10.1016/j.neuroimage.2007.04.034`, PMID `17544703`): **Crucially authored by Hendrik Mandelkow, a co-author on `ds005127`'s Moehlman et al. (2019) and Picchioni et al. (2022).** Found no sign of alpha waves in simultaneous EEG-MRI coherence; instead, cardiac pulsation / ballistocardiogram brain-displacement harmonics contaminated *both* EEG and MRI signals up to $\ge 10\text{ Hz}$ ("Heart beats brain").
  * **Tang, Avison, Gatenby, & Gore (2008), *Magn Reson Imaging* 26:484–489** (`10.1016/j.mri.2007.09.003`, PMID `18180125`): Failed to detect magnetic field dephasing during ERP generation.
  * **Luo et al. (2009), *NeuroImage* 47:1268–1276** (`10.1016/j.neuroimage.2009.06.017`, PMID `19539040`): Null result even in a bloodless intact turtle brain at 9.4T during visually evoked LFPs (below 0.1% magnitude and 0.1° phase thresholds).
  * **Lorentz effect imaging** (Truong, Wilbur, & Song 2006, *J Magn Reson*, PMID `16343959`) was shown by mechanical modeling (**Roth & Basser 2009**, *Magn Reson Med* 61:59–64, `10.1002/mrm.21772`, PMID `19097218`) to produce sub-nanometer displacements too small for in vivo neural detection.
  * **Roth (2023), *Sensors* 23(3):1337** (`10.3390/s23031337`, PMID `36772381`): Comprehensive review concluding direct MRI sensing is proven only under ideal/in vitro conditions (Sundaram et al. 2016) and remains unproven for routine human neuroimaging.

### 1.3 Recent ncMRI & DIANA Controversies (2022–2026)
* **Toi et al. (2022), *Science* 378:160–168** (`10.1126/science.abh4340`, PMID `36227975` — **RETRACTED**): Claimed millisecond-resolution Direct Imaging of Neuronal Activity (DIANA) in anesthetized mice at 9.4T.
* **Independent failures to replicate DIANA (2023–2025):**
  * **Hodono et al. (2023), *Imaging Neurosci* 1:1–15** (`10.1162/imag_a_00013`, PMID `40799711`): Five visual paradigms in humans at 7T; no replicable DIANA signal (white-matter control ROIs showed equally large ~0.02% fluctuations).
  * **Choi et al. (2024), *Science Advances* 10(13):eadl0999** (`10.1126/sciadv.adl0999`, PMID `38536912`; Bandettini, Menon, Kim): 1,050 trials in anesthetized mice at 15.2T; flat baseline, no DIANA signal without subjective outlier-trial preselection.
  * **Phi Van, Sen, & Jasanoff (2024), *Science Advances* 10(13):eadl2034** (`10.1126/sciadv.adl2034`, PMID `38536916`): Showed DIANA-like peaks arise from pulse-sequence/specimen non-idealities even when neural activity is absent.
  * **Cloos et al. (2024), *Imaging Neurosci* 2:1–16** (`10.1162/imag_a_00136`, PMID `40800388`): Null result in rats at 7.0T and 17.2T despite clear BOLD responses.
  * **Keum et al. (2025), *bioRxiv*** (`10.1101/2025.08.31.673005`): Original group's follow-up showing DIANA peaks match **pseudo-steady-state (PSS) frequency-offset oscillations** in Bloch simulations, preceding full retraction of Toi et al. (2022).
* **Spin-lock / SIRS updates (2024–2026):**
  * **Jin et al. (2024), *Epilepsia Open*** (`10.1002/epi4.13001`, PMID `38970780`): Tested 3T SIRS at 120/240 Hz in 35 first-seizure epilepsy patients vs. 31 controls (90–94% specificity, 17–40% sensitivity).
  * **Capiglioni et al. (2026), *Hum Brain Mapp*** (`10.1002/hbm.70624`, PMID `42565248`; bioRxiv `10.64898/2026.02.17.706369`): Benchmark human 8 Hz visual stimulation study pairing MEG with 3T balanced REX and SIRS spin-lock MRI ($n=13$). MEG estimated local occipital magnetic field amplitudes of **~0.07 nT**, whereas phantom detection limits were **0.2 nT (REX)** and **0.6 nT (SIRS)**, yielding **no consistent in vivo activation**.

---

## 2. Prior Studies on `ds005127`, Sleep Slow Waves, BOLD/CSF, and MRI Phase

### 2.1 `ds005127` (`AMRI 16-N-0031 sleep1`) Publication & Data Audit
* **Primary methodological paper:** **Moehlman et al. (2019), *J Neurosci Methods* 316:83–98** (`10.1016/j.jneumeth.2018.09.019`, PMID `30243817`; Picchioni, Duyn, de Zwart, Mandelkow, Özbay, Chang, van Gelderen). Describes the two-night natural-sleep simultaneous 61-channel EEG + 3T fMRI protocol (Siemens Skyra, custom `%CustomerSeq%/dezwart\amri_ep2d_bold`, **TE = 36 ms**, **TR = 3.0 s**).
* **Why `func-complex` exists in `ds005127`:** Per the official `ds005127` v2.0.3 `FAQ` (updated through 2026-10-27), all 16 subjects have a `func-complex/` folder re-reconstructed from raw multi-coil k-space using **Gadgetron** several years after the 2016–2017 acquisition to preserve image phase. The depositors explicitly note: *"Most or all commonly used packages for processing functional MRI data expect magnitude data as input, so for most researchers the func-complex version does not add anything."*
* **All papers using or citing `ds005127` / Moehlman et al. (2019) (36 Europe PMC citations through Dec 2026):**
  * **Özbay et al. (2019), *Commun Biol* 2:425** (`10.1038/s42003-019-0659-0`, PMID `31754651`): Sympathetic vascular activity drives global fMRI magnitude signals.
  * **Duyn, Özbay, Chang, & Picchioni (2020), *Curr Opin Behav Sci* 33:160–167** (`10.1016/j.cobeha.2019.12.007`, PMID `32613032`): Review warning that autonomic vascular/respiratory physiology in sleep strongly confounds fMRI inference.
  * **Picchioni et al. (2022), *NeuroImage* 249:118888** (`10.1016/j.neuroimage.2022.118888`, PMID `35017126`): Showed autonomic arousals and K-complexes/slow waves drive CSF pulsations via cerebral vascular tone.
  * **Yang et al. (2024), *eLife*** (`10.7554/eLife.98739`, PMID `39331523`), **Yang et al. (2025), *Imaging Neurosci*** (`10.1162/imag.a.1026`, PMID `41278584`), **Yang et al. (2026), *Imaging Neurosci*** (`10.1162/imag.a.1333`, PMID `42582841`): HMM sleep state dynamics, REM thalamocortical connectivity, and individual fingerprinting — all using **magnitude BOLD** only.
  * **Liu et al. (2025), *npj Biol Timing Sleep*** (`10.1038/s44323-024-00017-x`, PMID `41776265`): Slowly propagating multi-second BOLD waves across sleep stages.
  * **Bolt et al. (2025), *Nat Neurosci*** (with Picchioni, Duyn, Chang): Autonomic physiological coupling of the global BOLD fMRI signal.
  * **Verdict:** **Zero** published papers or preprints have analyzed `ds005127`'s `func-complex` MRI phase images for neuronal currents or slow-wave phase shifts.

### 2.2 Fultz et al. (2019) & Laura Lewis Lab Sleep Slow-Wave Studies (2019–2026)
* **Fultz et al. (2019), *Science* 366:628–631** (`10.1126/science.aax5440`, PMID `31672896`): Simultaneous EEG + fast fMRI (TR = 367 ms) showed NREM slow waves precede global cortical BOLD drops (~6–8 s lag) coupled to 4th-ventricle CSF inflow waves (via T1 inflow contrast, *not* phase-encoded neuronal fields).
* **Williams et al. (2023), *PLoS Biol* 21(3):e3002035** (`10.1371/journal.pbio.3002035`, PMID `36996009`): Visual stimulation drives coupled neural-hemodynamic-CSF waves during wakefulness.
* **Levitt, Zeng, Yang, Jacob, & Lewis (2026), *Sci Transl Med*** (`10.1126/scitranslmed.aea5469`, PMID `42715349`): Closed-loop auditory stimulation phase-locked to sleep slow waves inside MRI causally enhances CSF flow waves.
* **Key timing distinction:** Hemodynamic (BOLD) and CSF flow waves lag neural slow waves by **several seconds** (consistent with Conjecture #233's zero-lag argument against BOLD/CSF flow as the *sole* explanation), **whereas mechanical/susceptibility/motion effects occur at exact zero lag** (see Section 3).

---

## 3. Biophysics: Expected Slow-Wave $\Delta B_z$ vs. 3T Physiological & EEG-Motion Phase Artifacts

At $\mathrm{TE} = 36\text{ ms}$ (as in `ds005127`), the Larmor phase shift is $\Delta\phi = \gamma \Delta B_z \mathrm{TE} \approx 9.63 \times 10^{-3}\text{ rad/nT} \approx \mathbf{0.55^\circ\text{ per nT}}$ (or $1\text{ Hz} = 23.5\text{ nT} \Rightarrow 13.0^\circ$).

| Signal / Confound Source | Typical Magnitude in Human Brain at 3T | Phase Shift at TE = 36 ms | Lag vs. EEG Slow Wave | Key Literature |
|---|---|---|---|---|
| **Neuronal currents — evoked potentials** | $\sim 0.01\text{–}0.07\text{ nT}$ (voxel-avg) | $\le 0.02^\circ\text{–}0.04^\circ$ ($\le 0.7\text{ mrad}$) | **0 s** | Cassarà et al. 2008 (`10.1016/j.neuroimage.2007.08.048`); Luo et al. 2011 (`10.1002/mrm.22764`); Capiglioni et al. 2026 (`10.1002/hbm.70624`) |
| **Neuronal currents — synchronized spontaneous / slow waves** | $\sim 0.1\text{–}0.4\text{ nT}$ (optimistic; up to ~0.9 nT in turtle cerebellum) | $\sim 0.05^\circ\text{–}0.2^\circ$ ($1\text{–}3.5\text{ mrad}$) | **0 s** | Konn et al. 2003 (`10.1002/mrm.10494`); Blagoev et al. 2007 (`10.1016/j.neuroimage.2007.04.033`); Luo et al. 2011; Sundaram et al. 2016 (`10.1016/j.neuroimage.2016.01.059`) |
| **Respiration-induced $B_0$ shifts (RIROs)** | $\sim 0.6\text{–}1.7\text{ Hz} \approx \mathbf{14\text{–}40\text{ nT}}$ at 3T (1.45–4 Hz at 7T) | $\mathbf{8^\circ\text{–}22^\circ}$ ($140\text{–}380\text{ mrad}$) | Periodic (~0.2–0.3 Hz), *plus* aperiodic sighs/arousals | Raj et al. 2001 (`10.1088/0031-9155/46/12/318`); Van de Moortele et al. 2002 (`10.1002/mrm.10145`); Brosch et al. 2002 (`10.1109/tbme.2002.1010854`) |
| **Residual physiological phase instability (post-RETROICOR/DORK)** | $\sim \mathbf{5\text{ nT}}$ (0.0017 ppm at 3T even after 20 mm spatial HPF) | $\ge \mathbf{0.27^\circ}$ ($\ge 5\text{ mrad}$ per TR) | Broadband | Hagberg et al. 2012 (`10.1016/j.neuroimage.2011.10.095`, PMID `22079450`) |
| **Macrovascular BOLD susceptibility phase (pial veins / fQSM)** | $\sim \mathbf{1\text{–}10\text{ nT}}$ near oriented veins | $\sim 0.5^\circ\text{–}5^\circ$ ($10\text{–}100\text{ mrad}$) | **+3–8 s** (hemodynamic lag) | Menon 2002 (`10.1002/mrm.10041`); Nencka & Rowe 2007 (`10.1016/j.neuroimage.2007.03.075`); Balla et al. 2014 (`10.1016/j.neuroimage.2014.06.011`); Özbay et al. 2016 (`10.1016/j.neuroimage.2016.05.013`) |
| **Aperiodic micro-head motion in static $B_0$ + EEG lead induction** | **Tens of nT** (spatial $B_0$ gradient shift + simultaneous Faraday voltage in EEG loops!) | **Degrees** (smooth spatial phase gradient!) | **EXACT 0 s!** | **Fellner et al. 2016** (`10.1016/j.neuroimage.2016.03.031`, PMID `27012498`); Masterton et al. 2007 (`10.1016/j.neuroimage.2007.02.060`); Mullinger et al. 2013 (`10.1016/j.neuroimage.2012.12.070`); Jorge et al. 2015 (`10.1016/j.neuroimage.2015.07.020`); van der Meer et al. 2016 (`10.1016/j.neuroimage.2015.10.064`); Daniel et al. 2019 (`10.1002/hbm.24396`) |

### Crucial Literature Warning on Zero-Lag Artifacts in Simultaneous EEG-fMRI
Conjecture #233 argues that its cardiac/respiratory-phase-matched EEG swap rules out physiological artifacts (slope drops $0.59 \to 0.01 \pm 0.02$). **The EEG-fMRI artifact literature shows this control has a major blind spot:**
1. **Aperiodic head micro-motion (<0.2 mm) creates exact zero-lag EEG–MRI phase coupling:** Fellner et al. (2016, *NeuroImage*, PMID `27012498`) demonstrated that tiny in-scanner head movements (<0.2 mm) induce substantial low-frequency (<20 Hz, strongest in delta/slow-wave bands) Faraday voltages ($\mathcal{E} = -d\Phi/dt$) in EEG leads *at the exact same instant* that head displacement/rotation through static $B_0$ inhomogeneities produces smooth spatial phase gradients across the brain. Because these micro-movements (swallowing, respiratory-depth sighs, sleep twitches, jaw/neck relaxation, micro-arousals, or slow-wave-locked autonomic shifts) are **aperiodic**, swapping EEG across cardiac/respiratory cycles destroys the correlation *just as it would for a true slow wave*!
2. **Conjecture #233's own limitations explicitly flag this signature:**
   * *"A smooth map of white matter currents explained most of the slope in held-out adults, leaving 0.10 ± 0.11 for the frontal source."* (True cortical currents should NOT reside in white matter; smooth bulk $B_0$/motion gradients do!)
   * *"A much larger movement-like phase gradient tracked the waves, and the strictest artifact control was inconclusive in held-out adults."*
3. **Why the individual functional-network test (`ev-x3`) still warrants careful scrutiny:** Vascular anatomy (large pial draining veins, Menon 2002; Balla et al. 2014) and tissue-air/susceptibility interfaces follow individual cortical folding/network geometry, and functional networks are themselves derived from BOLD magnitude correlations that are coupled to autonomic/respiratory/CSF dynamics during sleep (Özbay et al. 2019; Picchioni et al. 2022; Bolt et al. 2025). Meanwhile, in the waking letter-task dataset (`ds008792`, no EEG, 4 scanners), Conjecture #233 admits that alternative field models disagreed and a 61-subject held-out test found no similar shift.

---

## 4. Open-Access Datasets for External Replication

A systematic audit of OpenNeuro, Figshare, and *Data in Brief* / *Scientific Data* reveals a **critical bottleneck for external sleep replication**:

| Dataset | Modality & Paradigm | MRI Phase Included? | Sample Size & Scanner | Suitability for Replicating C233 |
|---|---|---|---|---|
| **OpenNeuro `ds005127`** (v2.0.3, Picchioni, Duyn, & de Zwart; Moehlman et al. 2019) | Simultaneous 61-ch EEG + overnight sleep fMRI | **YES** (`func-complex/`, Gadgetron re-reconstructed, all 16 subjects) | $N=16$, 2 nights, 3T Siemens Skyra, TE=36 ms, TR=3 s | **Discovery dataset** used in C233 (10 + 5 sleepers). |
| **OpenNeuro `ds003768`** (v1.0.13, Gu et al. 2023, *Data in Brief*, PMID `37006395`) | Simultaneous 32-ch EEG + rest/sleep fMRI | **NO** (magnitude `bold.nii.gz` only — verified in `sub-01/func`) | $N=33$, 3T Siemens Prisma Fit, TR=2.1 s | **Cannot replicate C233** (lacks phase images). |
| **OpenNeuro `ds006163`** ("AMRI sleep2", Picchioni, Duyn, & de Zwart, 2019–2024) | Simultaneous EEG + overnight sleep fMRI | Expected (same pipeline as `ds005127`) | Larger NIH cohort | **Not yet public** (embargoed until ~Sept 2028 per `ds005127` README). |
| **Fultz et al. (2019) Figshare** (`10.6084/m9.figshare.9992054`) | Simultaneous EEG + fast fMRI sleep | **NO** (ROI-averaged magnitude/CSF/EEG time series only) | $N=13$, 3T | **Cannot replicate C233** (no 3D/4D phase volumes). |
| **OpenNeuro `ds008792`** (v1.0.1, Mikl et al. 2026, MAFIL/CEITEC) | Waking fMRI (VOB letter oddball, VFT, SFO) — **no EEG** | **YES** (`part-mag` + `part-phase`, single- and multi-echo) | $N\approx 211$, 4× 3T Siemens scanners | Already used in C233 (`ev-x3`); waking only, no EEG, inconsistent across models. |
| **OpenNeuro `ds006947`** (v1.0.1, Caltech, 2026) | Waking audiovisual movie fMRI + physio/pupillometry — **no EEG** | **YES** (complex-valued partial-brain BOLD) | $N=3$, short-TR | Waking only, no EEG; partial-brain testbed for task-evoked sulcal phase. |
| **OpenNeuro `ds006206`** (v2.2.0, 2026) | Waking rest (eyes open/closed) 3D-EPI at 10.5T — **no EEG** | **YES** (unprocessed phase data) | $N=5$, 10.5T | Waking only, no EEG; potential eyes-closed alpha phase test at 10.5T. |

**Conclusion on external datasets:** **`ds005127` is currently the ONLY publicly available simultaneous EEG-fMRI human sleep dataset containing MRI phase images.** True out-of-site replication in human sleep will require either (a) requesting pre-release access to NIH `sleep2` (`ds006163`), (b) obtaining raw complex/phase k-space reconstructions from existing sleep EEG-fMRI cohorts (e.g., Laura Lewis's lab or Xiao Liu's `ds003768` lab if raw k-space was archived), or (c) acquiring new simultaneous EEG-fMRI sleep data with **carbon-wire loops (CWL)** or optical motion tracking (van der Meer et al. 2016; Daniel et al. 2019) and multi-echo phase acquisition to separate genuine $\Delta B_z \propto \mathrm{TE}$ neuronal phase from TE-independent motion/inflow/hardware phase offsets!

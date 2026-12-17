# Feedback for Claude Conjecture #233

**Conjecture:** [Magnetic fields from neuronal currents may directly shift MRI phase during human sleep slow waves](https://conjectures.claude.com/genome-gazing/233)  
**Full Report:** [Peer Review](../reports/c233_peer_reviewer.md)  
**Verified Length:** 3,450 characters

```text
Peer-review feedback on Conjecture #233 (v2):

Strengths: Analyzing ds005127's func-complex MRI phase for sleep slow waves is genuinely novel; all 12 citations + depositors' papers are real and accurate; SVG bar heights match prose (<0.001 units); and 39–64 h averaging can drive random thermal noise below 0.01 mrad (<1 pT). However, auditing ds005127, ds008792, all 5 SVGs, and internal statistics identifies five concrete issues blocking a direct neuronal-current conclusion:

1. Control failures & EEG-swap blind spot to micro-motion/Faraday artifacts:
- A smooth white-matter map collapses the held-out frontal slope by 79% (0.48±0.05 -> 0.10±0.11, p=0.36). In the 15-sleeper model (tuned on 7/15), an unsensed transverse direction (perp to B0, suppressed >=10^10x at 3T) yields 0.20±0.06 (Z=3.33, p=0.00086; t_14 p=0.0049) while the sensed slope overshoots 1.0 (1.43±0.12).
- A 5–10 um, 1 Hz head micro-movement induces 11.8–23.6 uV Faraday EMF in a 100 cm^2 EEG loop and 1.1–11.3 mrad frontal phase at zero lag (Fellner et al. 2016). Replicating the cardiac+respiratory EEG swap on real ds005127 (sub-00086) physio traces shows real head motion (+0.98 -> +0.07) and irregular 10 um Faraday micro-motion (+0.88 -> -0.19) collapse like C233's 0.59 -> 0.01; the swap cannot exclude aperiodic motion/Faraday artifacts.

2. Undisclosed Night-1 apnea withdrawals & hardware confounds (ds005127):
- Auditing all 16 subjects (73.45 h matched N2+N3 across 217 runs excl. sub-00002) against Moehlman et al. (2019) proves adding 5 sleepers to 10 two-night adults forces inclusion of Night-1-only males sub-00040 (0.56 h N2+N3) and sub-00067 (1.34 h)—at least one (possibly both) withdrawn for preclinical apnea causing "uncorrectable respiratory artifact in the EEG data due to the excessive movement"—plus sub-00086 (1 complex night). Also unmentioned: active ~1 Hz helium cryo-pump (Moehlman 2019) and unpopulated "SliceTiming": 0.00000 in bold.json (50 interleaved slices, TR=3 s).

3. Withheld negative/movement controls:
- ev-replication Outputs lists a lateralized-wave movement test omitted from text/figures. Also unreported: magnitude of the "much larger movement-like phase gradient", numeric result of the "inconclusive" strictest control, 3-adult held-out brightness slope (ev-specificity Outputs), 570 prespecified tests, and null 61-adult estimate. (ev-replication Data/Inputs also erroneously lists Waking visual fMRI.)

4. Missing TE-scaling test & VOB confounds in waking ds008792 (ev-x3):
- ds008792 has 3-echo phase (TE=14.0, 34.13, 54.26 ms; 210 subjects), yet ev-x3 omits SE vs ME and the decisive zero-intercept dPhi proportional to TE test.
- In task-VOB, 100% of ISIs are <5.0 s (median ~3.0 s), putting [0.1, 0.9] s atop prior-trial peak BOLD susceptibility phase, and ev-x3 omits whether button-press Target 'X' trials (RT 0.37–0.54 s, inside [0.1, 0.4] s) were excluded. Reconcile "61 people held out" (dat3) vs "79" (ev-x3) and define "uV·mm per 1% brightness".

5. Figure error-bar mixing & CI anomalies:
- Figs. 1b, 1c, and 3 mix ±1 SE and 95% CI whiskers on shared axes (under "95% interval" in Fig. 3), making 10 sleepers (0.67±0.15 SE; t_9 CI [0.33, 1.01]) appear narrower than 5 sleepers (0.39–0.88 CI). Fig. 2 mixes noise-only (±0.05) and between-subject (±0.15) SEs. Fig. 5 omits 6 CIs from prose (incl. 0.12 [0.06, 0.18] average-network residual) and plots a narrower 95% CI for n=5 (0.51–0.77) than n=10 (0.47–0.74).
```

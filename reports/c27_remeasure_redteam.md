# Re-Measurer & Methodological Controls Report — Claude Conjecture #27

**Target Conjecture:** *Conjecture #27 (v1, released `2026-12-17T16:19:00Z`): "A wastewater phage may replace both adenine and thymine in its DNA with modified bases"*  
**Reproducible Script:** [`scripts/c27_verify.py`](../scripts/c27_verify.py)  
**Structured Numerical Outputs:** `data/c27/c27_results.json`  
**Primary Data Verified Live:** Wairoa, New Zealand wastewater Tn5-tagmented metagenome (`ERR14847235`, `2.40M` scanned reads + `160 MB/mate` targeted contig streaming), Logan/ENA assembled target phage arms (`ERR14847235_831` `90,811 bp`, `ERR14847235_76667` `85,144 bp`), co-assembled GC-matched unmodified NZ controls (`nz_long_controls.fa`, `1,527` cuts), cultured reference Tn5 cut matrices (`DMU1_Z` `SRR12622056` `117,725` cuts; `Adastra_hmU` `SRR28968994` `91,431` cuts), complete operon translations (`operon_proteins.faa`), and NCBI/PDB reference enzymes (`E. coli` `PurA`/`ThyA`, `S-2L`/`PhiVC8` `PurZ`, `1W2Y`, `5JNH`/`5B6E` `MilA`, `6AUJ`, `nACB2`, `ΦW-14`, `SPO1`).

---

## 1. Executive Summary

Independent live re-measurement **strongly corroborates the empirical Tn5 cut-site superposition phenomenon (`ev-cuts`, `ev-windows`)** on the confirmed `PurZ + PF00303` wastewater phage genome in Wairoa, New Zealand (`ERR14847235`), while uncovering **three decisive biochemical and statistical caveats** on the proposed thymine-modification enzyme (`hmUS_26538`) and operon interpretation (`ev-operon`, `ev-census`):

1. **Confirmed Simultaneous Near-Unit `Z + hmU` Tn5 Signature Across Both Phage Arms (`175.96 kb`, `1,680` cuts):** Against co-assembled GC-matched unmodified control contigs from the *exact same* `ERR14847235` library (`40.6%` GC vs. `40.6%` target), pooled `ERR14847235_831` (`90.8 kb`, carrying `PurZ_21051` + `hmUS_26538`) + `ERR14847235_76667` (`85.1 kb`) yield **`w_Z = 0.993 ± 0.074`** and **`w_hmU = 0.832 ± 0.078`** (`19-bp` window: `R² = 78.4%`, $r = 0.886$ vs. `45.0%` Z-only and `25.1%` hmU-only; adding hmU over Z: **$F(1,74) = 114.3, P = 1.15 \times 10^{-16}$**; adding Z over hmU: **$F(1,74) = 182.7, P = 1.13 \times 10^{-21}$**). On the core `9-bp` TSD (`36` features), `Z + hmU` reaches **`R² = 85.2%`** ($r = 0.924$; `w_Z = 0.797 ± 0.093`, `w_hmU = 0.922 ± 0.083`). All **`8/8` (`100%`) independent `25-kb` genomic windows** carry both `w_Z = 0.69–1.16` (median `0.98`) and `w_hmU = 0.47–0.93` (median `0.83`), whereas co-assembled non-target contigs (`ERR14847235_84780`, `73606`, `286652`) are completely null (`R² = -0.01 to 0.07`).
2. **Active-Site Audit Exposes Dual Missing Catalytic Residues in `hmUS_26538` (`S-R-A-I-P-C-S` vs. Universal `D-[I/V/R]-P-C-N`):** While `PurZ_21051` cleanly carries the diagnostic Z-synthase **`Asp13→Ser13`** substitution (`SSGK` vs. *E. coli* `PurA` `DEGK`) with intact P-loop/catalytic residues (`Gly15`, `Lys16`, `His41`, `Thr42`), direct BLOSUM62 active-site alignment of `hmUS_26538` (`348 aa`) against *E. coli* `ThyA`, `nACB2` (`WAW11718.1`), `ΦW-14` (`YP_003359084.1`), and `SPO1` (`YP_002300412.1`) proves `hmUS_26538` carries **`S-R-A-I-P-C-S`** (`Ala143`, `Cys146`, **`Ser147`**) + intact `Asp169`/`Asn177` — lacking **both** the conserved **`Asp143`** (acknowledged only indirectly in `ev-census` Limitations) **and** **`Asn147`** (`D-[I/V/R]-P-C-N`) shared across all three reference hmU synthases (`nACB2`, `ΦW-14`, `SPO1`).
3. **Homology & Pathway Ambiguity (`nACB2`/`ΦW-14` vs. `SPO1`, `DutZ`, Zero Downstream Hypermodification Genes, Zero IMG/VR Co-Occurrences):** Our local BLOSUM62 bit-score hierarchy independently reproduces Conjecture #27's ranking (`nACB2` `179.1` bits > `ΦW-14` `153.3` bits >> `SPO1` `82.0` bits ≈ `MilA` CMP-hmC synthase `72.0` bits > *E. coli* `ThyA` `63.2` bits / `6AUJ` `57.8` bits). Crucially, both top hits (`nACB2` → $\alpha$-dapT per Li et al. 2026; `ΦW-14` → $\alpha$-putT) synthesize *hypermodified* thymidines rather than plain 5hmU, yet scanning all 14 operon ORFs against `nACB2`, `ΦW-14`, and `SPO1` detects **zero downstream hypermodification enzymes** (`Pplase2`/`DADT`/`α-putT`). Moreover, `dUTP_25928` (`1W2Y` dimeric dUTPase `96.3` bits, `32.4%` ID) is already standard in Z-only `PurZ` operons (`DutZ`, Poubanne/Yang 2026), `6/8` (`75%`) PurZ-negative relatives fail the `<0.3` hmU cut weight, and IMG/VR v4.1 (`10,697,916` contigs) yields **`0`** co-occurrences (`expected = 1.52`, exact hypergeometric `P(0) = 0.2194`).

---

## 2. Live Re-Measurement of Tn5 Cut-Site Deconvolution (`ev-cuts`, `ev-windows`)

### 2.1 Primary Data & Unmodified Baseline Verification
Streaming `ERR14847235` (Wairoa, NZ wastewater, Nextera/Tn5) directly from ENA and mapping exact unique `21-mer` read starts onto `nz_long_controls.fa` (`1,527` GC-matched cuts at `40.6%` GC, matching target `40.6%` GC) recovers the textbook `9-bp` palindromic Tn5 target-site duplication (`p0 = 10` through `pos 18`, center `pos 14`):
- **Unmodified NZ GC-matched controls (`1,527` cuts):** `pos 10` `G = +1.073`, `T = -1.340`; `pos 14` (center) `A/T = +0.371/+0.356`, `C/G = -0.872/-0.704`; `pos 18` `C = +0.943`, `A = -0.998`.
- **Cultured Z-only phage `DMU1` (`SRR12622056`, `117,725` cuts):** Dramatically attenuates `pos 10 G` (`+1.073 → +0.341`) and flips `pos 10 A` (`-0.310 → +0.421`), with mirror reversal at `pos 18` (`C: +0.943 → +0.302`, `T: -0.218 → +0.355`).
- **Cultured hmU-only phage `Adastra` (`SRR28968994`, `91,431` cuts):** Strongly deepens central `pos 14` GC exclusion (`C: -0.872 → -1.823`, `G: -0.704 → -1.833`) while keeping `pos 10 G` (`+0.916`) and `pos 18 C` (`+0.807`) high.

### 2.2 Per-Contig & Pooled Phage Deconvolution (`ERR14847235`)
Target `PurZ_21051` and `hmUS_26538` both map on `ERR14847235_831` (`90,811 bp`, `+` strand). Running OLS deconvolution of $\Delta\mathrm{log}_2(\text{O/E}) = \mathrm{Target} - \mathrm{NZ\_GCM\_Ctrl}$ against $(\Delta_Z[\text{DMU1}], \Delta_{\text{hmU}}[\text{Adastra}])$ across the `19-bp` window (`-5..+13`, `76` features) cleanly separates the two confirmed phage arms from co-assembled unmodified contigs:

| Contig / Pool | Length (bp) | GC | Cuts (`Unique`) | `Z`-only `w_Z` (`R²`) | `hmU`-only `w_hmU` (`R²`) | **`Z + hmU` `w_Z` ± SE** | **`Z + hmU` `w_hmU` ± SE** | **`Z + hmU` `R²` (`r`)** |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`ERR14847235_831`** (`PurZ+hmUS`) | `90,811` | `40.0%` | `839` (`774`) | `0.897` (`43.6%`) | `0.692` (`22.9%`) | **`0.971 ± 0.088`** | **`0.794 ± 0.093`** | **`74.2%`** (`0.861`) |
| **`ERR14847235_76667`** (Arm 2) | `85,144` | `41.3%` | `841` (`772`) | `0.907` (`39.9%`) | `0.741` (`23.3%`) | **`0.986 ± 0.094`** | **`0.845 ± 0.100`** | **`71.3%`** (`0.844`) |
| **Pooled Phage Arms (`831+76667`, 19 bp)** | **`175,955`** | **`40.6%`** | **`1,680` (`1,546`)** | **`0.915` (`45.0%`)** | **`0.728` (`25.1%`)** | **`0.993 ± 0.074`** | **`0.832 ± 0.078`** | **`78.4%`** (`0.886`) |
| **Pooled Phage Arms (Core `9-bp` TSD)** | **`175,955`** | **`40.6%`** | **`1,680` (`1,546`)** | `0.806` (`31.2%`) | `0.927` (`53.1%`) | **`0.797 ± 0.093`** | **`0.922 ± 0.083`** | **`85.2%`** (`0.924`) |
| `ERR14847235_84780` (non-target) | `37,366` | `42.5%` | `215` | `-0.051` (`-0.5%`) | `0.137` (`1.9%`) | `-0.039` | `0.133` | `2.2%` |
| `ERR14847235_73606` (non-target) | `35,162` | `43.7%` | `163` | `-0.183` (`1.7%`) | `0.256` (`4.4%`) | `-0.161` | `0.239` | `7.1%` |
| `ERR14847235_286652` (non-target) | `30,523` | `43.3%` | `159` | `-0.038` (`-1.4%`) | `0.035` (`-1.5%`) | `-0.035` | `0.031` | `-1.3%` |

- **Nested F-tests on pooled `831+76667` (`19-bp`, `n = 76` features):** Adding `hmU` over `Z` yields **`F(1, 74) = 114.3, P = 1.15 × 10⁻¹⁶`**; adding `Z` over `hmU` yields **`F(1, 74) = 182.7, P = 1.13 × 10⁻²¹`**.
- **25-kb Genomic Sliding Windows (`ev-windows` independent replication):** Every single `25-kb` window across both arms (**`8/8 = 100%`**) displays simultaneous strong `Z` and `hmU` weights:
  - `ERR14847235_831`: `w0` (`178` cuts: `w_Z=1.157, w_hmU=0.931, R²=78.0%`), `w1` (`158` cuts: `0.901, 0.841, 57.7%`), `w2` (`253` cuts: `1.115, 0.774, 77.7%`), `w3` (`216` cuts: `1.017, 0.758, 67.0%`).
  - `ERR14847235_76667`: `w0` (`259` cuts: `0.905, 0.929, 55.4%`), `w1` (`255` cuts: `0.939, 0.826, 63.0%`), `w2` (`268` cuts: `1.047, 0.900, 67.2%`), `w3` (`93` cuts: `0.686, 0.472, 27.6%`).
- **Interpretation:** This decisively rules out GC bias, kit/batch artifacts (controls come from the *exact same* `ERR14847235` library), chimeric two-segment assembly, and a 50:50 two-phage mixture (whose expected weights sum to `~1.0` with each `≤ 0.5`, versus observed sum `1.825`!). **Caveat:** Linear additivity of two separate single-modified references (`w_Z ≈ 1.0`, `w_hmU ≈ 0.83`) is an *empirical proxy*—because no cultured `Z + hmU` standard exists, Tn5 cut profiles alone cannot distinguish plain `5hmU` from a closely related thymine derivative or prove 100% stoichiometry without direct LC-MS/MS nucleoside spectroscopy.

---

## 3. Operon Architecture & Active-Site Catalytic Residue Audit (`ev-operon`, `ev-census`)

Direct BLOSUM62 local alignments of the 14 operon ORFs in `operon_proteins.faa` (`ERR14847235_831`) against reference enzymes confirm:

### 3.1 `PurZ_21051` (`391 aa`) — Verified Authentic `PurZ`
- Aligns cleanly to *E. coli* `PurA` (mature `Asp13` position in `DEGK` motif: `PurA = D13-E14-G15-K16` → **`PurZ_21051 = S13-S14-G15-K16`**), conserving the diagnostic **`Asp13→Ser13`** PurZ signature alongside catalytic `His41`/`Thr42`, while matching canonical Z-synthases (`S-2L`, `PhiVC8`).

### 3.2 `hmUS_26538` (`348 aa`) — Active-Site Paradox & Hypermodified-T Reference Ambiguity
- **Bit-score hierarchy (reproduced):**
  - `nACB2` (`WAW11718.1`, $\alpha$-dapT pathway per Li et al. 2026 *NAR*): **`179.1` bits** (`42.4%` ID over `238 aa`; Conjecture #27: `181` bits).
  - `ΦW-14` (`YP_003359084.1`, $\alpha$-putT pathway): **`153.3` bits** (`33.7%` ID over `338 aa`; Conjecture #27: `142` bits).
  - `SPO1` (`YP_002300412.1`, plain 5hmU): **`82.0` bits** (`27.8%` ID over `259 aa`; Conjecture #27: `58` bits).
  - `MilA` (`5JNH` / `5B6E`, CMP/dCMP **hmC** synthase): **`72.0` bits** (only `10` bits below `SPO1`!).
  - Canonical `ThyA`: *E. coli* `ThyA` **`63.2` bits**; *E. anophelis* `6AUJ` **`57.8` bits**.
- **Exact Active-Site Loop Comparison (Decisive Red-Team Finding):**

| Enzyme | Known Product | `143–147` Loop (*E. coli* `ThyA` num.) | `Asp169` | `Asn177` (U vs C) |
|---|---|---|---|---|
| *E. coli* `ThyA` | dTMP (ordinary T) | `M A L A P C H` (`Leu143`, `Cys146`, `His147`) | `D` | `N` |
| `nACB2` (`WAW11718.1`) | 5hmU → $\alpha$-dapT | `K D I P C N` (**`Asp143`**, `Cys146`, **`Asn147`**) | `D` | `N` |
| `ΦW-14` (`YP_003359084.1`) | 5hmU → $\alpha$-putT | `K D V P C N` (**`Asp143`**, `Cys146`, **`Asn147`**) | `D` | `N` |
| `SPO1` (`YP_002300412.1`) | 5hmU (plain) | `K D R - P C N` (**`Asp143`**, `Cys146`, **`Asn147`**) | `D` | `N` |
| **Wastewater `hmUS_26538`** | **Unverified** | **`S R A I P C S`** (**`Ala143`**, `Cys146`, **`Ser147`**) | **`D`** | **`N`** |

  Thus `hmUS_26538` retains the catalytic nucleophile (`Cys146`), proton-transfer `Asp169`, and uracil-binding `Asn177` (favoring dUMP over dCMP), **yet mutates BOTH canonical hmU-synthase active-site residues (`Asp143→Ala` and `Asn147→Ser`)** — directly explaining why `6/8` (`75%`) PurZ-negative phages encoding related synthases failed the `<0.3` hmU Tn5 threshold and why biochemical activity cannot be inferred from sequence alone without expression/HPLC-MS validation.

### 3.3 `dUTP_25928` & Downstream Hypermodification Scan
- `dUTP_25928` (`202 aa`) hits dimeric dUTPase `1W2Y` at **`96.3` bits** (`32.4%` ID over `225 aa`), whereas **Poubanne et al. (2026) & Yang et al. (2026)** proved `DutZ`/dUTPase-family hydrolases are already standard components of Z-only `PurZ` operons (hydrolyzing dATP/dGTP/dUTP), so its presence is not independent evidence of dTTP exclusion.
- Scanning all 14 operon ORFs (`operon_proteins.faa`) against `nACB2`, `ΦW-14`, and `SPO1` proteomes finds **zero downstream hypermodification enzymes** (`Pplase2`, `DADT`, pyrophosphorylases, or glycosyltransferases; only `orf1_11142` matches `SPO1` `YP_002300417.1` at `191.8` bits and `dUTP_25928` matches `ΦW-14` `YP_003359086.1` at `39.7` bits).

---

## 4. Census & Statistical Bounds (`ev-census`)

- **IMG/VR v4.1 (`N = 10,697,916` contigs; `2,998` `PurZ`, `5,410` `hmU` synthase):** Expected co-occurrences under independence = **`1.5161`**, exact hypergeometric **`P(0) = 0.2194`** — zero co-occurrences does not statistically prove mutual incompatibility, though it fails Conjecture #27's pre-specified `≥ 5` genome prediction.
- **PurZ-negative related-synthase test (`2/8` pass, `6/8 = 75%` fail `<0.3` hmU weight):** Exact two-sided binomial vs. `50%` = `0.2891`, underscoring that this `PF00303` subfamily (`A-I-P-C-S` / `nACB2`-like) is a noisy sequence predictor of `hmU` modification.

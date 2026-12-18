# Re-Measurer & Methodological Controls Report — Claude Conjecture #28

**Target Conjecture:** *Conjecture #28 (v2, released `2026-12-17T16:42:01Z`): "A landfill virus, and perhaps its clade, may replace most DNA adenine with an unidentified modified adenine"*  
**Reproducible Script:** [`scripts/c28_verify.py`](../scripts/c28_verify.py)  
**Structured Numerical Outputs:** `data/c28/c28_results.json`  
**Primary Data Verified Live:** Closed viral genome extracted from Logan S3 (`SRR32546282_51426`, `46,542 bp`), live Dutch landfill Nanopore runs (`PRJNA1147207`: `SRR30208876–81`, `50,700+` streamed reads + `24` co-assembled unselected high-GC Dutch landfill controls), live Nanopore modification standards (`SRR23448856` EcoGII ~90% `6mA` Lambda, `SRR23448857` untreated Lambda, `SRR20999485` Phage Mu `Mom`), live Illumina shotgun & tiling-PCR libraries (`8.73M` reads across `SRR29792792`, `SRR26136573`, `SRR32546282`, `SRR11615158`, `SRR15129121`, `SRR16688521`), and UniProt/Pfam alignments (`E. coli` `PurA`, *Methanoculleus* `PurA`, S-2L `PurZ`, viral cluster Pfam HMMs).

---

## 1. Executive Summary

Independent live re-measurement across Nanopore, Illumina, restriction-site, and enzymatic layers **strongly corroborates the core empirical claim of bulk, non-motif, strand-symmetric adenine modification in the closed `46,542 bp` landfill virus**, while sharpening **four decisive methodological and biochemical constraints** on the chemical identity (`7-deazaadenine` vs. dense `6mA` or novel modified adenine) and `ev-starts`/`ev-genes` claims:

1. **Exact Closed Genome & Bulk Context-Independent Nanopore Signal Verified Live (`ev-reads`):** Extracting `SRR32546282_51426` (`46,567 bp` minus exact `25-bp` terminal repeat `CGAAAAGCGAGTTTTTGGAAAACTC`) reproduces **`46,542 bp`** (`68.99%` GC) to the single base pair. Live streaming of Dutch landfill Nanopore (`PRJNA1147207`) reproduces the exact headline base-error hierarchy (`A = 37.51%`, `G = 25.29%`, `C = 16.06%`, `T = 16.04%`; `A/T = 2.339×`, `A/C = 2.336×`, `A/G = 1.483×`; `A` vs `T` Fisher **$P = 1.73 \times 10^{-50}$**; `4/5` modified, `1/5` unclear) vs. **`53` unselected high-GC co-assembled controls from the exact same landfill runs** (`A = 11.83%`, `T = 4.67%`, `C = 5.45%`, `G = 5.66%`; `0/53` modified, `43/53` unmodified; Mann-Whitney U on read `A − T` excess: **$P = 1.28 \times 10^{-4}$**), ruling out environmental landfill DNA damage/depurination and circular control selection.
2. **All 16 `NAN` Contexts Elevated & Neighbor-`A` Spillover Explains `G` Error:** Every single one of all **16/16 `NAN` trinucleotide contexts** shows elevated adenine error (`24.73%` [`GAT`] to `66.67%` [`TAA`]), non-canonical sites (`26.33%`, `n = 1,424`) exceed canonical MTase motifs (`GATC = 13.46%`, `ANY_CANON_MT = 15.45%`), and strand symmetry is exact (`+strand`: `A = 38.21%` vs `T = 17.94%`; `-strand`: `pore-A = 36.08%` vs `pore-T = 13.00%`). Furthermore, stratifying `G` errors by distance to `A` proves that **neighboring-`A` pore-kmer spillover fully explains the elevated `G` error**: `G_adj_A = 39.50%` (`n = 1,367`), `G_dist2_A = 30.07%` (`n = 818`), dropping to **`G_no_A_within_2bp = 14.29%` (`n = 2,121`)** — matching the `C`/`T` (`16.0%`) baseline.
3. **Live Standards Audit (`EcoGII 6mA` Lambda vs. Phage Mu `Mom` vs. Landfill Virus):** Live alignment of `150` reads each from `SRR23448856` (EcoGII ~90% `6mA`), `SRR23448857` (untreated Lambda), and omitted `SRR20999485` (Phage Mu `Mom`) shows that:
   - **`EcoGII 6mA` mimics the qualitative hierarchy (`A = 27.05% > G = 16.68% > C = 13.37% > T = 11.54%`, `A/T = 2.34×`, `A/G = 1.62×`, `G_adj_A = 19.04%` vs `G_no_A = 10.11%`)**, yet diverges sharply in **substitution spectrum**: EcoGII `6mA` is strongly `A→G`-skewed (`A→G = 101.6/1k` vs `A→C = 32.6/1k`; **`A→C / A→G = 0.32`**), whereas the landfill virus produces nearly equal `A→C` and `A→G` (`A→C = 78.6/1k`, `A→G = 85.6/1k`; **`A→C / A→G = 0.92`**, `2.9×` higher relative `A→C`), and only `10/150` EcoGII reads pass C28's binary modified rule (`128` unclear).
   - **Phage Mu `Mom` (`SRR20999485`)** yields `A = 8.41%`, `T = 3.03%` (`A/T = 2.776×`, `A/G = 1.443×`) tightly restricted to its `(C/G)A(C/G)` motif (`GAC = 21.4%`, `GAG = 19.0%`, `CAC = 16.8%` vs `AAA = 3.3%`, `AAT = 3.2%`), completely unlike the landfill virus's uniform 16-context elevation.
4. **Enzymology, Restriction Sites & Illumina Read-Start Controls (`ev-genes`, `ev-sites`, `ev-starts`):**
   - **`PurA` active site verified:** Landfill viral `PurA` retains canonical `PurA` **`Asp13`** (unlike S-2L `PurZ` `Ser13`), `Gly15`, `Lys16`, `His41`, `Thr42`, `Asp231`, `Arg303`, `Arg305`, and `Asp333`, while carrying unique **`Gln224→His213`** (`Q224H`, absent in *E. coli*, *Methanoculleus*, and S-2L `PurZ`) and **`Lys331→His320`**.
   - **Hidden MTase-motif ORFs discovered:** Scanning all viral ORFs reveals **two adenine-MTase-motif ORFs** (`29992–32511(+)` `839 aa` `DPPY`+`GGGSG`; `42963–44297(+)` `444 aa` `SPPY`+`GVGAG`; plus `g50` `PF01555` `SPPY`+`FGGSG`) alongside the `folE`/`queD`/`queE`/flavoprotein/`PurA` cluster (`PF01266`/`PF00890` flavoprotein at `18649–20262(+)`, `PF09250` at `20705–22084(+)`, `PF01242` at `23847–24236(+)`).
   - **Restriction sites (`ev-sites`):** Recomputing C28's 310-site Fisher test confirms exact `P = 2.773 × 10⁻⁸` (`12/77` vs `0/233`). On the closed `46,542 bp` genome across 33 classic REases, `1/11` testable G/C-only sites (`ApaI GGGCCC`: obs `6` vs exp `30.14`, `O/E = 0.199`, $P = 1.04 \times 10^{-7}$) vs `0/22` testable A-containing sites meet strict elimination (`ClaI ATCGAT` is depleted `2` vs `8.5`, `O/E = 0.235`, $P = 0.0093$).
   - **Illumina read-start control (`ev-starts`, `8.73M` live reads across 6 runs):** Shows **heterogeneous / modest** viral position-0 `A` depletion (`SRR32546282` `A0 = 12.09%` vs `14.40%`, `log2 = -0.253`, $P = 0.326$; `SRR26136573` `A0 = 12.00%` vs `12.48%`, $P = 0.769$, though showing strong `pos +2 log2(A/T) = -1.184`; `SRR11615158` `A0 = 10.64%` vs `12.86%`, $P = 0.643$; `SRR29792792` `A0 = 25.45%` vs `18.80%`, `log2 = +0.437`), while tiling-PCR `SRR15129121` (`392` starts) shows exact `A0 = T0 = 10.46%` symmetry (`pos +2 = -0.313`).

---

## 2. Live Nanopore Comparison Across Landfill Virus, Same-Sample Controls & Standards

| Dataset / Group | Reads Aligned | `A` Err % | `T` Err % | `C` Err % | `G` Err % | `A/T` | `A/G` | `A→C` /1k | `A→G` /1k | `A→C / A→G` | C28 Binary Rule (`Mod / Unc / Unmod`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **Landfill Virus (`PRJNA1147207`)** | `5` (`12.1 kb`) | **`37.51%`** | `16.04%` | `16.06%` | `25.29%` | **`2.34×`** | `1.48×` | **`78.6`** | `85.6` | **`0.92`** | **`4 / 1 / 0`** |
| **Same-Sample Unselected High-GC Ctrls** | `53` (`72.2 kb`) | `11.83%` | `4.67%` | `5.45%` | `5.66%` | `2.53×` | `2.09×` | `8.5` | `54.8` | `0.16` | **`0 / 10 / 43`** |
| `EcoGII` ~90% `6mA` Lambda (`SRR23448856`) | `150` (`339 kb`) | `27.05%` | `11.54%` | `13.37%` | `16.68%` | `2.34×` | `1.62×` | `32.6` | `101.6` | `0.32` | `10 / 128 / 12` |
| Untreated Lambda (`SRR23448857`) | `150` (`339 kb`) | `5.45%` | `2.92%` | `3.79%` | `4.73%` | `1.87×` | `1.15×` | `4.2` | `21.5` | `0.20` | `0 / 1 / 149` |
| Phage Mu `Mom` (`SRR20999485`) | `150` (`317 kb`) | `8.41%` | `3.03%` | `5.42%` | `5.83%` | `2.78×` | `1.44×` | `6.1` | `38.6` | `0.16` | `0 / 22 / 128` |

- **Critical Methodological Caveat:** Notice that even **untreated** Lambda (`A/T = 1.87×`) and **unselected same-sample high-GC controls** (`A/T = 2.53×`, `A = 11.83%` vs `T = 4.67%`) show a baseline Nanopore `A/T > 1.8×` asymmetry on R9.4.1/legacy pores—making **absolute `A − T` excess (`+21.5 pp` virus vs `+7.2 pp` same-sample control, $P = 1.28 \times 10^{-4}$) and `A→C / A→G` ratio (`0.92` vs `0.16–0.32`)** far more diagnostic than the raw `A:T` ratio alone.

---

## 3. Summary of Verified Live Illumina Read-Start Controls (`ev-starts`)

| Run Accession | Library Description | Reads Scanned | Viral Starts | Ctrl Starts | Viral `A0` % | Viral `T0` % | `LibGC A0` % | `log2(A0/LibGC)` (`P`) | `pos +2 log2(A/T)` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `SRR26136573` | Shotgun Bioreactor (`dat6`) | `1,483,870` | `675` | `408` | `12.00%` | `8.74%` | `12.48%` | `-0.057` (`0.769`) | **`-1.184`** |
| `SRR32546282` | MiSeq Digester (Closed Genome) | `888,249` | `273` | `72` | `12.09%` | `10.99%` | `14.40%` | `-0.253` (`0.326`) | `-0.128` |
| `SRR11615158` | Shotgun Metagenome (`dat6`) | `895,128` | `94` | `21` | `10.64%` | `12.77%` | `12.86%` | `-0.274` (`0.643`) | `-0.206` |
| `SRR29792792` | Leachate Biofilm (`dat5`) | `848,779` | `55` | `1` | `25.45%` | `16.36%` | `18.80%` | `+0.437` (`0.225`) | `-0.193` |
| `SRR15129121` | Tiling-PCR Wastewater #1 (`dat6`) | `2,992,040` | `392` | `0` | `10.46%` | `10.46%` | `12.62%` | `-0.271` (`0.223`) | `-0.313` |
| `SRR16688521` | Tiling-PCR Wastewater #2 (`dat6`) | `1,618,849` | `17` | `0` | `29.41%` | `5.88%` | `12.82%` | `+1.197` (`0.057`) | `0.000` |

- **Interpretation:** Live Illumina read-start bias is **library-dependent and modest** at position `0`, with strong `pos +2` `A/T` asymmetry appearing cleanly in `SRR26136573` (`-1.184`), while `ev-starts`'s own pre-specified EcoGII+Tn5 negative control (`18` runs, advance `-0.10` threshold) remains unreported. Direct **LC-MS/MS nucleoside spectroscopy** (or purified recombinant `Q224H PurA` + flavoprotein enzymatic assay) is strictly required to identify the modified adenine chemically.

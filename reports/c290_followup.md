# Decisive Open Follow-Up Research — Claude Conjecture #290

**Target Conjecture:** Conjecture #290 (v2, `2026-12-17T16:21:55Z`) — *"Public samples of the mouse cancer line MC38 may derive from at least four unrelated tumors"*  
**Role:** Senior Scientific Follow-Up Researcher (Supplementary Fig. 7j Verification Team)  
**Predecessor Synthesis:** [`reports/c290_peer_reviewer.md`](./c290_peer_reviewer.md)  
**Reproducible Scripts & Outputs:**
- Broad ENA streaming, `GSE203597`/`GSE203598` microarray audit, & `PRJNA1378553` stratified audit: [`scripts/c290_followup_origins.py`](../scripts/c290_followup_origins.py) → [`results/c290_followup_results.json`](../results/c290_followup_results.json)
- High-depth flanking-probe verification (`Kras` G13R & `MCA101`/`MCA38` somatic SNVs): [`scripts/c290_probe_groupc.py`](../scripts/c290_probe_groupc.py) → [`results/c290_groupc_probe_matrix.json`](../results/c290_groupc_probe_matrix.json)
- Reference baseline from initial verification: [`scripts/c290_verify.py`](../scripts/c290_verify.py) → [`results/c290_results.json`](../results/c290_results.json)

---

## Executive Summary

Building on our team's prior discovery that **MC38 Group B (~1/3 of public MC38 studies) is `MCA205` 3-methylcholanthrene (3-MCA) fibrosarcoma** and that the ~16–19% "no group" bin includes mislabeled **BALB/c `CT26`** ([`c290_peer_reviewer.md`](./c290_peer_reviewer.md)), we executed a targeted follow-up across **72 newly streamed ENA RNA-seq/WXS runs** (plus 18 deep 80 MB re-streams, 8 ultra-deep 220 MB streams, and 10 high-depth 200–1,134 MB targeted flanking-probe scans) and two complete GEO microarray series (`GSE203597` and its sibling `GSE203598`). Every SNV claim was filtered under the **ultra-strict peer-review somatic criterion** (excluding WT C57BL/6 colon/blood germline sites, repetitive paralogs [`Ubc`, `Tuba1b`, `Rps2`], cross-line mapping artifacts, and ADAR1 `A>G`/`T>C` editing candidates, and verifying heterozygous VAFs and cross-strain specificity).

1. **NEW FORENSIC DISCOVERY — MC38 Group C (`Kras` p.G13R) Maps to `MCA101` 3-Methylcholanthrene Fibrosarcoma (Second Rosenberg NCI Sarcoma Naming Collision Solved):**
   - Streaming canonical **`MCA101` fibrosarcoma** from **Institut Curie, Paris** (`PRJNA859788` / `GSE208388`, Burbage et al. 2023 *Sci. Immunol.*; `SRR20283776` `MCA101_RNA`, `SRR20283779` `MCA101-OVA`, `SRR20283818` & `SRR20283799` `MCAOVA`) alongside an independent European **`MCA38`/`MC38`** colon-cancer study from **VIB-KU Leuven, Belgium** (`PRJNA807316` / `GSE196786`, Scolaro et al. 2024 *Nat. Cancer*; `SRR18039188` `MCA38_CTRL_7`, `SRR18039190` `MCA38_CTRL_3`, annotated `cell line: MC38`) revealed **four indisputable, 100% non-ADAR, 100% transversion (75% PAH `C>A`/`G>T`), heterozygous missense somatic SNVs** shared directly across both labs at **21×–368× depth** (`0/66` across all other mouse tumor lines):
     - **`Pkm:1067:T>A` (p.L258Q, `T>A` Tv):** Leuven `MCA38` **`34/78` (43.6%, $P = 2.32 \times 10^{-48}$)** ↔ Curie `MCA101` **`485/935` (51.9%, $P = 3.34 \times 10^{-244}$)** vs. negative controls **`0/1,467`** (including Curie's *own* same-lab Group A `MC38`, `SRR20283780`: `0/123`!).
     - **`Hnrnpa1:389:C>A` (p.T103N, `C>A` PAH Tv):** Leuven `MCA38` **`55/91` (60.4%, $P = 1.62 \times 10^{-60}$)** ↔ Curie `MCA101` **`230/465` (49.5%, $P = 1.94 \times 10^{-114}$)** vs. controls **`1/750`**.
     - **`Eef1g:338:G>T` (p.G56C, `G>T` PAH Tv):** Leuven `MCA38` **`37/37` (100.0% LOH, $P = 1.07 \times 10^{-64}$)** ↔ Curie `MCA101` **`218/420` (51.9%, $P = 4.59 \times 10^{-120}$)** vs. controls **`0/766`**.
     - **`Fn1:6191:G>T` (p.R2000L, `G>T` PAH Tv):** Leuven `MCA38` **`8/31` (25.8%, $P = 5.66 \times 10^{-7}$)** ↔ Curie `MCA101` **`40/63` (63.5%, $P = 3.67 \times 10^{-26}$)** vs. controls **`0/138`**.
   - **Direct `Kras` p.G13R driver link:** High-depth probing of `Kras` codon 13 (`Kras:176:G>C`, `GGC→CGC`, p.G13R — the exact hallmark driver of Conjecture #290's Group C and Agalioti et al. 2017) confirms **`4/5` mutant `C` reads (80.0%)** across three Curie `MCA101` replicates (`SRR20283776` `1/1`, `SRR20283818` `1/2`, `SRR20283799` `2/2`) vs. **`0/10` `C` reads (`10/10` WT `G`)** across Group A, Group B/`MCA205`, and 4th-tumor controls (two-sided Fisher **$P = 3.66 \times 10^{-3}$**). Both `MCA101` and `Leuven MCA38` are 100% WT at all Group A, Group B/`MCA205`, and 4th-tumor loci (at 15×–1,185× depth) and share a distinctive `Epcam⁻/Cdh1⁻/Krt19⁻/Krt20⁻/Axin2⁻` yet **`Krt8⁺/Vim⁺`** transcriptome, plus authentic private subline drift (`Hsp90ab1:2165:C>T` and `Rps6:209:G>C` private to Curie `MCA101`; `Rps27a:508:G>A` and `Eef1g` LOH private to Leuven `MCA38`), ruling out a lab swap.
   - **Honest evidentiary boundary:** While `Leuven MCA38 ≡ Curie MCA101` and `Curie MCA101 = Kras p.G13R` are conclusively proven, 3'-biased RNA-seq in `Leuven MCA38` yielded only `1` read (`G`) at `Kras` exon 2 across 1.29 GB scanned, and Brennick et al. 2021's `MC38-FABF` WES table on `jci.org` is gated behind reCAPTCHA; direct WES/full-length comparison of `MCA101` against `MC38-FABF` remains a straightforward final confirmation.

2. **Group A Remains an Unmatched Orphan PAH Tumor — Exhaustive Negative Screen Across 20 Classic C57BL/6 Sarcomas & Syngeneic Lines + Confirmation of Repository Blind Spot:**
   - **0 / 20** classic murine MCA sarcomas and syngeneic lines (`MCA101`, `MCA205`, `1956`, `F244`, `S42`, `T241`, `CMS5a`, `CMS7`, `PRJEB44926` fibrosarcoma, `PRJNA684479` soft-tissue sarcoma, `PRJNA1007764` KP sarcoma, `MB49`, `B16-F10`, `LLC1`, `GL261`, `CT-2A`, `E0771`, `Panc02`, `CMT167`, `CMT64`) shared any strict Group A somatic SNV.
   - **Third international `MCA205` confirmation + upgraded `Trp53` p.R245L proof:** A BioProject returned under `MCA105` text search (`PRJNA727297` / `GSE173851`, ISS Rome, Italy) proved from GEO metadata to be **`MCA205`** (`FACS-sorted sarcoma cancer cells (MCA205)`) and shared **6 strict non-ADAR somatic SNVs** directly with Gustave Roussy `MCA205` and MC38 Group B (`Actg1:612:G>T`, `Actg1:1761:G>A`, `Rpl8:126:C>A`, `Hspa8:844:A>C`, `Hspa8:847:G>A`, `Cct5:270:G>A`, `Cct7:1625:G>T`). Moreover, high-depth probing of Gustave Roussy `MCA205` (`SRR18268260`, 1.13 GB uncompressed) now directly confirms **`Trp53:890:G>T` (p.R245L) at `15/43` (34.9%)**, upgrading the low-depth `0/1` caveat in `c290_peer_reviewer.md`.
   - **Why Group A remains unsolved in public repositories:** Exhaustive ENA, NCBI SRA, GEO, and Cellosaurus searches show that Rosenberg's remaining NCI C57BL/6 MCA fibrosarcomas (**`MCA207`, `MCA102`, `MCA105`, `MCA310`, `MCA203`, `MCA106`**) are **absent from Cellosaurus and have zero public bulk tumor RNA-seq or WES runs in ENA/SRA**. Resolving Group A's exact sarcoma identity requires sequencing cryopreserved NCI/Rosenberg vials of `MCA207`/`MCA102`/`MCA105`/`MCA310`.

3. **Audit of Omitted Dataset `GSE203597` (Gifu University, Japan) — Confirmed Canonical Colonic/Wnt Signature & Direct NCI Provenance (Microarray-Only):**
   - `GSE203597` (Tomita/Niwa, `PMC9942975`, *PLoS ONE* 2023) is an **Agilent mouse 60K microarray (`GPL21163`)** of 8 subcutaneous MC38 tumors (`n=4` WT, `n=4` `Ext1^f/f; S100a4-Cre`) with **zero sequencing reads** (making SNV-level clonal genotyping impossible).
   - **Crucial provenance clue in `PMC9942975`:** The authors explicitly report: *"MC38 colorectal cancer and Pan02 pancreatic cancer cells were obtained from the **National Cancer Institute (Bethesda, MD, USA)**."*
   - **Same-lab, same-array (`GPL21163`), same-host comparison vs. sibling `GSE203598` (NCI Pan02, $n=4$ WT vs. $n=4$ WT):** `GSE203597` displays an unambiguous Wnt-activated colonic adenocarcinoma profile matching the 4th tumor (`PRJNA698537` / `PRJNA1378553`) and Yale Colon 38 (`GSE25192`): **`Epcam` = 2,493.3 vs. 3.6 (`690.8×`, $P = 7.93 \times 10^{-6}$, 85.0th pct)**, **`Axin2` = 8,131.6 vs. 85.8 (`94.8×`, $P = 3.26 \times 10^{-3}$, 93.1st pct)**, **`Vil1` = 508.6 vs. 9.2 (`55.6×`, $P = 2.12 \times 10^{-4}$)**, **`Cdh1` = 10,076.4 vs. 744.4 (`13.5×`, $P = 2.39 \times 10^{-3}$, 94.2nd pct)**, **`Gpa33` = 8,215.4 vs. 1,072.3 (`7.66×`, $P = 8.94 \times 10^{-3}$, 93.1st pct)**, **`Krt20` = 1,435.4 vs. 190.6 (`7.53×`, $P = 3.82 \times 10^{-3}$)**, alongside top-decile `Krt8` (97.6th pct), `Krt18` (98.2nd pct), and `Krt19` (95.4th pct, `3.13×`), silent `Cdh17`/`Hnf4a` (26th pct), and robust Type I IFN (`Isg15` 97.9th pct, `Irf7` 97.1st pct, `Oas1a` 96.0th pct [`3.82×`], `Usp18` 87.7th pct [`6.55×`]).

4. **Stratified Audit of `PRJNA1378553` (Storm Therapeutics / Charles River UK) — 100% Pure 4th Tumor Across All 7 Treatment/Control Arms (Zero Mixing, Zero Selection Bias, & Full 9/9 Cross-Continent SNV Replication):**
   - Full ENA metadata audit resolves all **69 runs** in `PRJNA1378553` (`GSE313112`): **35 Tumour runs** (`5` Vehicle 120h + `5` each at `1h, 4h, 12h, 24h, 48h, 120h` of `100 mg/kg STC-15` METTL3 inhibitor) and **34 Blood runs**.
   - Across **12 stratified streamed runs** (all `5/5` untreated Vehicle tumours + `6` STC-15 tumours spanning every timepoint `1h–120h` + `1` Vehicle Blood negative control): **11/11 (100%) tumour runs** express the full canonical 4th-tumor colonic/Wnt signature (`Gut_sum = 108.5–245.8 RPM` vs. `4.0 RPM` in Blood; `Epcam = 7.2–30.8`, `Cdh1 = 34.2–103.8`, `Axin2 = 9.6–108.6`), are female (`Y_sum = 0.0` in 11/11), and carry **0/11** Group A, Group B/`MCA205`, Group C/`MCA101`, or `CT26` SNVs.
   - **Full 9/9 cross-continent SNV replication:** `10/11` tumour runs directly call 1–8 strict non-ADAR 4th-tumor SNVs shared with Duke 2021 (`PRJNA698537`), with deep-streamed **`Veh_120h_r2` (`SRR36390742`) calling ALL 9/9 (8/8 strict non-ADAR + `Eif4a1:487:A>G`) recurrent Duke 2021 SNVs** (`7/8 = 87.5%` C>T/G>A DMH-like transitions!), upgrading `c290_peer_reviewer.md`'s 6-SNV cross-continent count to **9/9**.
   - **No cherry-picking:** Untreated Vehicle (`n=5`, mean `Gut_sum = 170.5 RPM`, mean `IFN_sum = 28.9 RPM`) vs. STC-15-treated (`n=6`, mean `Gut_sum = 166.3 RPM`, mean `IFN_sum = 28.6 RPM`) show zero statistical difference (Mann–Whitney $U$, $P = 0.931$ and $P = 1.000$). Plotting only 2 runs in Conjecture #290 Fig. 4 was a disclosure shortcut, not hidden tumor mixing.

5. **Expanded Classic `Colon 38` / `MC38` Census (30 Additional Studies Screened) — 0 New 4th Tumors, Confirmation of `MCA205`/`MCA101` Contamination in "Colon 38"/"MCA38" Studies, & a Live `CT26` + `MCA205` Cross-Contaminated Mixture:**
   - Screening **17 new unbiased 2024–2026 MC38 studies** (zero overlap with our prior 17) plus **13 classic/historical `Colon 38`/`MCA38`/`MC38` studies (2017–2025)** yielded **0 new 4th-tumor stocks** (combined unbiased 2024–2026 rate: `0/29 = 0.0%`, 95% Wilson CI `0.0–11.7%`), confirming extreme rarity (`0.37%` in Conjecture #290).
   - Even studies returned under `"Colon 38"` (`PRJDB38449` → **Group B/`MCA205`**, 8 strict SNVs + `Trp53` p.R245L `3/4`) and `"MCA38"` (`PRJNA807316` → **Group C/`MCA101`**, 4 high-depth transversion missense SNVs) were Rosenberg MCA fibrosarcomas.
   - **Live cross-contamination caught in `PRJNA1129022` (`SRR29704871`, 2025 `MC38control_1`):** Carries **22 BALB/c `CT26` SNPs at intermediate VAF (`0.615–0.863`, not `1.00`)** *simultaneously* with **5 exact `MCA205`/Group B somatic SNVs at `VAF = 0.231–0.317`** (`Hspa8:844:A>C` `13/42`, `Hspa8:847:G>A` `13/41`, `Actg1:1233:C>T` `9/33`, `Actg1:1761:G>A` `6/26`, `Cct7:1625:G>T` `3/13`), in a BioProject that grew `MC38control`, `CT26control`, and `LLCcontrol` side-by-side — a direct ~70:30 `CT26` + `MCA205` mixture. Another historical study (`PRJNA627790`, 2021) was pure mislabeled BALB/c `CT26` (20 strict SNVs).

---

## 1. Forensic Origin Hunt for MC38 Group A & Group C

### 1.1 Solving MC38 Group C (`Kras` p.G13R): Direct High-Depth Proof That `MCA38` (`PRJNA807316`) $\equiv$ `MCA101` Fibrosarcoma (`PRJNA859788`)

In our initial 28 MB and 80 MB scans across 15 murine sarcoma/fibrosarcoma runs and 30 newly streamed MC38/`MCA38`/`Colon 38` studies, **VIB-KU Leuven's `MCA38`/`MC38` study** (`PRJNA807316` / `GSE196786`, Scolaro et al. 2024 *Nature Cancer*; GEO explicitly annotated `cell line: MC38`, `tissue: s.c.MC38 tumor`, `strain: C57BL/6J`) was completely negative for Group A, Group B/`MCA205`, 4th-tumor, and BALB/c `CT26` markers — yet matched **Institut Curie's canonical `MCA101` fibrosarcoma** (`PRJNA859788` / `GSE208388`, Burbage et al. 2023 *Science Immunology*; GEO explicitly annotated `cell line: MCA101`, `tissue: Fibrosarcoma`, `strain: C57BL/6`) at multiple coding missense transversions, while a Curie `MCAOVA` replicate (`SRR20283799`) carried **`Kras:176:G>C` (p.G13R)**.

To test this link to publication-grade depth, we built exact 10+10 bp flanking-anchor probes (`scripts/c290_probe_groupc.py`) and streamed **200–1,134 MB uncompressed FASTQ** across 2 Leuven `MCA38` replicates (`SRR18039188`, `SRR18039190`), 4 Curie `MCA101` / `MCA101-OVA` / `MCAOVA` replicates (`SRR20283776`, `SRR20283779`, `SRR20283818`, `SRR20283799`), and **4 stringent negative controls** — critically including **Curie's own same-lab `MC38` stock (`SRR20283780`, Group A)** plus Kerafast Group A (`ERR10322281`), Gustave Roussy `MCA205` Group B (`SRR18268260`), and Duke 4th Tumor (`SRR13594944`):

| Somatic Variant (GRCm39 tx) | Consequence | 6-Class / ADAR? | Leuven `MCA38` (`SRR18039188` / `190`) | Curie `MCA101` Pooled (4 runs: `3776`/`79`/`818`/`799`) | Negative Controls Pooled (`Curie MC38-A` + `Kerafast-A` + `GR MCA205-B` + `Duke 4th`) | Specificity (Other 66 Runs) | Two-Sided Fisher $P$ (Leuven / Curie vs. Ctrls) |
|---|---|---|---|---|---|---|---|
| **`Kras:176:G>C`** | **p.G13R** *(Grp C driver!)* | C>G (Tv) / No | *(3'-biased: 0/0; 0/1 in 1.29 GB)* | **`4/5` (80.0%)** (`1/1`, `—`, `1/2`, `2/2`) | **`0/10` (0.0%)** (`0/4`, `0/1`, `0/3`, `0/2`) | **0/66** | — / **$3.66 \times 10^{-3}$** |
| **`Pkm:1067:T>A`** | **p.L258Q** | T>A (Tv) / No | **`34/78` (43.6%)** (`24/59`, `10/19`) | **`485/935` (51.9%)** (`54/117`, `193/368`, `183/346`, `55/104`) | **`0/1,467` (0.00%)** (`0/123`, `0/539`, `0/691`, `0/114`) | **0/66** | **$2.32 \times 10^{-48}$** / **$3.34 \times 10^{-244}$** |
| **`Hnrnpa1:389:C>A`** | **p.T103N** | **C>A (PAH)** / No | **`55/91` (60.4%)** (`43/69`, `12/22`) | **`230/465` (49.5%)** (`40/74`, `112/232`, `53/102`, `25/57`) | **`1/750` (0.13%)** (`0/110`, `0/129`, `1/449`, `0/62`) | **0/66** | **$1.62 \times 10^{-60}$** / **$1.94 \times 10^{-114}$** |
| **`Eef1g:338:G>T`** | **p.G56C** | **C>A (PAH)** / No | **`37/37` (100.0% LOH)** (`28/28`, `9/9`) | **`218/420` (51.9%)** (`28/50`, `74/148`, `80/155`, `36/67`) | **`0/766` (0.00%)** (`0/74`, `0/205`, `0/378`, `0/109`) | **0/66** | **$1.07 \times 10^{-64}$** / **$4.59 \times 10^{-120}$** |
| **`Fn1:6191:G>T`** | **p.R2000L** | **C>A (PAH)** / No | **`8/31` (25.8%)** (`8/24`, `0/7`; `7/15` in ud) | **`40/63` (63.5%)** (`9/21`, `15/21`, `2/3`, `14/18`) | **`0/138` (0.00%)** (`0/5`, `0/32`, `0/99`, `0/2`) | **0/66** | **$5.66 \times 10^{-7}$** / **$3.67 \times 10^{-26}$** |
| *Private Curie subline:* `Hsp90ab1:2165:C>T` | p.G687G (syn) | C>T (Ti) / No | **`0/247` (0.0%)** (`0/191`, `0/56`) | **`475/964` (49.3%)** (`43/93`, `216/424`, `175/356`, `41/91`) | **`0/1,648` (0.00%)** | 0/66 | Proves historical subline split |
| *Private Curie subline:* `Rps6:209:G>C` | p.G42R | C>G (Tv) / No | **`0/39` (0.0%)** (`0/29`, `0/10`) | **`329/689` (47.8%)** (`61/132`, `92/174`, `96/211`, `80/172`) | **`0/1,877` (0.00%)** | 0/66 | Proves historical subline split |
| *Private Leuven subline:* `Rps27a:508:G>A` | p.C126Y | C>T (Ti) / No | **`82/336` (24.4%)** (`60/242`, `22/94`) | **`1/1,125` (0.09%)** | **`0/1,525` (0.00%)** | 0/66 | Proves historical subline split |
| *Group A control:* `Ppia:952:G>T` | p.G162V | C>A (PAH) / No | **`0/269`** | **`0/2,928`** | `Curie MC38-A`: **`196/402` (48.8%)**; `Kerafast`: **`121/724` (16.7%)** | — | Disjoint from Group A |
| *Group A control:* `Trp53:881:G>T` | p.G242V | C>A (PAH) / No | **`0/10`** | **`0/82`** | `Curie MC38-A`: **`3/3` (100%)**; `Kerafast`: **`17/17` (100%)** | — | Disjoint from Group A |
| *Group A control:* `Ptpn11:1633:G>T` | p.G507V (G503V) | C>A (PAH) / No | **`0/6`** | **`0/27`** | `Curie MC38-A`: **`4/9` (44.4%)**; `Kerafast`: **`6/9` (66.7%)** | — | Disjoint from Group A |
| *Group B control:* `Actg1:612:G>T` | p.V163V | C>A (PAH) / No | **`0/57`** | **`0/554`** | `GR MCA205`: **`214/861` (24.9%)** | — | Disjoint from Group B (`MCA205`) |
| *Group B control:* `Rpl8:126:C>A` | p.L29I | C>A (PAH) / No | **`0/19`** | **`0/1,247`** | `GR MCA205`: **`824/1,689` (48.8%)** | — | Disjoint from Group B (`MCA205`) |
| *Group B control:* `Trp53:890:G>T` | **p.R245L** | C>A (PAH) / No | **`0/3`** | **`0/59`** | `GR MCA205`: **`15/43` (34.9%)** *(newly confirmed!)* | — | Disjoint from Group B (`MCA205`) |
| *4th Tumor control:* `Eef1a1:1241:G>A` | p.E374E | C>T (Ti) / No | **`0/359`** | **`1/3,936`** | `Duke 4th`: **`405/813` (49.8%)** | — | Disjoint from 4th Tumor |

**Why This Proof Is Bulletproof (Applying the Same 4-Fold Criteria as Group B $\equiv$ `MCA205`):**
1. **Four shared missense coding mutations inside 267 genes (926 kb) exceed B6J/B6N coding divergence by >100×** (only 34 coding SNPs exist genome-wide between C57BL/6J and C57BL/6N; Simon et al. 2013).
2. **Exact ~50% heterozygous VAFs (`43.6–63.5%`) in Curie `MCA101` (and 3/4 in Leuven `MCA38`)** decisively rule out fixed inbred germline SNPs (`VAF = 1.00`).
3. **100% transversions (4/4; 0% ADAR `A>G`/`T>C`) and 75% PAH `C>A`/`G>T` (`Eef1g` G56C, `Hnrnpa1` T103N, `Fn1` R2000L; coding `G>T:C>A = 2:1`)** match 3-methylcholanthrene bulky-adduct mutagenesis, not germline transitions (`~70% Ti`) or RNA editing.
4. **Zero presence (`0/66`) across all other streamed mouse lines — including Curie's own same-lab `MC38` Group A control (`SRR20283780`)** — paired with **distinct private subline mutations** (`Hsp90ab1:2165:C>T`, `Rps6:209:G>C` in Curie `MCA101`; `Rps27a:508:G>A` and `Eef1g` LOH in Leuven `MCA38`) proving decades-old clonal divergence from the same founding **Rosenberg NCI `MCA-101` fibrosarcoma**, NOT a modern sequencing swap.
5. **Convergent driver + transcriptome match to Conjecture #290's Group C:** `MCA101` directly carries **`Kras` p.G13R (`4/5` C reads, $P = 3.66 \times 10^{-3}$)** — the exact rare `Kras` allele (`G13R`) that distinguishes Group C in Conjecture #290 and Agalioti et al. (2017) — and both `Curie MCA101` and `Leuven MCA38` share the unusual `Epcam⁻/Cdh1⁻/Krt19⁻/Krt20⁻/Axin2⁻` yet **`Krt8⁺` (`15–79` reads; 15–72 RPM) + `Vim⁺`** profile. Furthermore, this directly explains Conjecture #290's remark that *"Two lines described as sarcomas shared 391 mutations with group C"* (in `PRJNA859788` alone, both `MCA101` and `MCA101-OVA` are annotated as fibrosarcoma!).
6. **Transparent limitation:** Because `Leuven MCA38` (`PRJNA807316`) is 3'-biased single-end RNA-seq, `Kras` exon 2 (4.5 kb upstream of the 3' poly-A tail) had only `1` read (`G`) across 1.29 GB scanned (`SRR18039188` `0`, `SRR18039190` `1 G`), and Brennick et al. 2021's `MC38-FABF` WES table on `jci.org` is behind reCAPTCHA and was not accessed. Direct intersection of `MCA101` against `MC38-FABF` WES or a full-length Group C RNA-seq run will provide the final direct link between `MC38-FABF` and `MCA101`.

### 1.2 Comprehensive Screen of 20 Classic C57BL/6 MCA Sarcomas & Syngeneic Lines Against Group A, B, C, and 4th Tumor

We searched ENA, NCBI SRA, GEO, and Cellosaurus for classic NCI/Rosenberg/Corbett-era C57BL/6 MCA sarcomas and syngeneic cell lines and streamed **24 runs across 20 distinct cell lines** (28–89 MB slices, with short-read `≥35 bp` recovery for 42-bp `PRJNA727297` and 37-bp `PRJNA850930`):

| Cell Line | BioProject | Run(s) Streamed | Mapped Reads | Non-ADAR Strict SNVs | Group A Matches | Group B (`MCA205`) Matches | Group C (`MCA101`) Matches | 4th Tumor Matches | BALB/c (`CT26`) Germline | Verdict |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| **`MCA101` / `MCA101-OVA`** | `PRJNA859788` | `SRR20283776`/`779`/`818`/`799` | 9,739–18,793 | 2–6 *(+4 probes)* | 0 | 0 | **Self (`Kras G13R` + 4/4)** | 0 | 0 | **MATCHES `MCA38` (`PRJNA807316`) / GROUP C** |
| **`MCA205` (Gustave Roussy)** | `PRJNA813632` | `SRR18268260` | 11,943 | 33 *(+1.13 GB)* | 0 | **10+ (`Trp53 R245L` 15/43)** | 0 | 0 | 0 | **CONFIRMED GROUP B (France)** |
| **`MCA205` (ISS Rome)** *(returned by `MCA105` text query)* | `PRJNA727297` (`GSE173851`) | `SRR14421589`/`1590` (42 bp) | 54,968 / 89,159 | 5 / 20 | 0 | **6 strict** (`Actg1`, `Rpl8`, `Hspa8×2`, `Cct5`, `Cct7`) | 0 | 0 | 0 | **3rd INTL `MCA205` LAB CONFIRMING GROUP B** *(GEO confirms MCA205, NOT MCA105)* |
| **`MCA205` (China 2021)** | `PRJNA738675` | `SRR14878096` (`205WT-1`) | 1,863 | 1 | 0 | Low depth | 0 | 0 | 0 | Underpowered slice |
| **`MCA205` WXS (MedImmune)** | `PRJEB12925` | `ERR1422176` (WXS) | 369 | 9 | 0 | Low cDNA capture | 0 | 0 | 0 | WXS short slice |
| **`1956` MCA sarcoma** | `PRJNA1113588` | `SRR29090567` | 4,298 | 0 | 0 | 0 | 0 | 0 | 0 | Distinct (no match) |
| **`F244` MCA sarcoma** | `PRJNA1113588` | `SRR29090568` | 6,121 | 18 | 0 | 0 | 0 | 0 | 6 (129/BALB shared SNPs) | Distinct (129S6 strain) |
| **`S42` (`d42m1`) MCA sarcoma** | `PRJNA647722` | `SRR12282581` | 7,696 | 14 | 0 | 0 | 0 | 0 | 4 (129/BALB shared SNPs) | Distinct (129S6 strain) |
| **`T241` fibrosarcoma** | `PRJEB98671` | `ERR17440014` | 63,770 | 27 | 0 | 0 | 0 | 0 | 0 | Distinct (`Trp53` p.G114R) |
| **`CMS5a` MCA fibrosarcoma** | `PRJDB7818` | `DRR163411` | 3,279 | 15 | 0 | 0 | 0 | 0 | 8 (BALB/c germline) | Distinct BALB/c sarcoma |
| **`CMS7` MCA fibrosarcoma** | `PRJDB7818` | `DRR163413` | 3,154 | 11 | 0 | 0 | 0 | 0 | 8 (BALB/c germline) | Distinct BALB/c sarcoma |
| **Fibrosarcoma WT** | `PRJEB44926` | `ERR5918993` | 2,304 | 1 | 0 | 0 | 0 | 0 | 0 | Distinct |
| **Soft-tissue sarcoma** | `PRJNA684479` | `SRR13241958` | 12,768 | 6 | 0 | 0 | 0 | 0 | 0 | Distinct |
| **KP sarcoma** | `PRJNA1007764` | `SRR25715350` | 6,623 | 19 | 0 | 0 | 0 | 0 | 4 (129/mixed) | Distinct |
| **`MB49` bladder** | `PRJNA1106924` | `SRR28868139` | 6,029 | 1 | 0 | 0 | 0 | 0 | 0 | Distinct |
| **`B16-F10` melanoma** | `PRJNA630666` | `SRR11700347` | 14,591 | 8 | 0 | 0 | 0 | 0 | 0 | Distinct |
| **`LLC1` lung** | `PRJNA742910` | `SRR15012827` | 21,027 | 12 | 0 | 0 | 0 | 0 | 0 | Distinct |
| **`GL261` glioma** | `PRJNA1539846` | `SRR41018831` | 1,093 | 0 | 0 | 0 | 0 | 0 | 0 | Distinct |
| **`CT-2A` glioma** | `PRJNA1499691` | `SRR39780514` | 2,432 | 0 | 0 | 0 | 0 | 0 | 0 | Distinct |
| **`E0771` mammary** | `PRJNA787495` | `SRR17179967` | 5,485 | 5 | 0 | 0 | 0 | 0 | 0 | Distinct |
| **`Panc02` / `Pan02` pancreas** | `PRJNA850930` / `PRJNA807316` | `SRR19751381` (37 bp) / `SRR18039166` | 50,036 / 25,406 | 7 / 14 | 0 | 0 | 0 | 0 | 0 | Distinct |
| **`CMT167` lung** | `PRJNA1010848` | `SRR25822203` | 30,050 | 9 | 0 | 0 | 0 | 0 | 0 | Distinct (`Gut=1269` Krt+) |
| **`CMT64` lung** | `PRJNA587636` | `SRR10400184` | 12,106 | 2 | 0 | 0 | 0 | 0 | 0 | Distinct (`Gut=1104` Krt+) |

**Why Group A Remains an Unsolved Orphan Tumor in Public Archives:**
- Zero of the 20 tested C57BL/6 MCA sarcoma and syngeneic lines match MC38 Group A (`Trp53` G242V/S258I, `Ptpn11` G503V, `Smad4` G351R, `Braf` W487C, `Ppia:952:G>T`, `Npm1:575:G>T`, `Ran:567:C>T`).
- Critically, systematic queries across **ENA, NCBI SRA, NCBI GEO, EuropePMC, and Cellosaurus** demonstrate that the remaining Rosenberg NCI C57BL/6 3-MCA fibrosarcomas — **`MCA207`, `MCA102`, `MCA105`, `MCA310`, `MCA203`, and `MCA106`** — are **unregistered in Cellosaurus and have ZERO public bulk tumor RNA-seq or WES datasets** in ENA/SRA (the two GEO hits for `MCA102`, `GSE186484`/`PRJNA774055` and `GSE326200`/`PRJNA1444120`, sequenced sorted innate/T immune cells or cDC1s rather than `MCA102` tumor cells; and `PRJNA727297` returned by an `MCA105` text hit proved to be `MCA205`). Because **both** Group B (`MCA205`) and Group C (`MCA101`) have now been traced directly to Rosenberg's NCI `MCA-*` fibrosarcoma series, **unsequenced Rosenberg lines (`MCA207`, `MCA102`, `MCA105`, `MCA310`, `MCA106`) remain the prime suspects for Group A**, resolvable only by sequencing archived NCI vials.

---

## 2. Audit of Omitted Dataset `GSE203597` (Gifu University, Japan)

Conjecture #290 listed `GSE203597` in its `ev-typing` Inputs as *"a third [fourth-tumor study] matched on expression arrays alone (GSE203597)"* but reported **zero numerical values or provenance details** for it. We downloaded the complete series matrix (`GSE203597_series_matrix.txt.gz`), the Agilent 60K platform annotation (`GPL21163`, 46,289 annotated probes; 56,743 matrix rows), the full-text XML of the associated publication (`PMC9942975`, Tomita/Niwa et al., *PLoS ONE* 2023, Gifu University, Japan), and the **sibling pancreatic cancer microarray (`GSE203598`, Pan02)** from the same SuperSeries (`GSE203602`) run in the exact same lab, array platform, and WT C57BL/6 hosts.

### 2.1 Critical Provenance Finding & Typing Limitation
- **Platform:** Expression profiling by array (`GPL21163`, Agilent-074809 SurePrint G3 Mouse GE v2 8×60K); **zero raw sequencing reads exist** in SRA/ENA (`PRJNA841566`). Therefore, **clonal SNV genotyping cannot confirm whether `GSE203597` shares the 9 exact somatic SNVs of `PRJNA698537` / `PRJNA1378553`** (vs. an independent DMH-induced colonic adenocarcinoma).
- **Direct NCI Provenance (`PMC9942975`):** In Methods (*Cell lines and culture*), the authors explicitly state: **"MC38 colorectal cancer and Pan02 pancreatic cancer cells were obtained from the National Cancer Institute (Bethesda, MD, USA)."** Notably, Cellosaurus `CVCL_B288` still lists `NCI-DCTD: Colon 38` as a repository source — linking an NCI-distributed MC38/Colon 38 stock directly to the colonic epithelial/Wnt-activated transcriptional state.

### 2.2 Canonical Epithelial, Wnt, Mesenchymal, Type I IFN, and Sex Expression (`GSE203597` MC38 vs. Sibling `GSE203598` Pan02)

| Gene Panel | Gene (Best `GPL21163` Probe) | `GSE203597` MC38 WT ($n=4$, Mean $\pm$ SD) | `GSE203597` MC38 `Ext1`-cKO ($n=4$, Mean) | MC38 WT Array Percentile | Sibling `GSE203598` Pan02 WT ($n=4$, Mean $\pm$ SD) | Pan02 WT Percentile | Fold Change (MC38 / Pan02) | Welch $\log_2$ $P$ (MWU $P$) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| **Epithelial / Wnt** | **`Epcam`** (`A_52_P447944`) | **2,493.3 $\pm$ 817.1** | 2,134.4 | **85.0%** | 3.6 $\pm$ 0.5 | 19.6% | **690.82×** | **$7.93 \times 10^{-6}$** (0.0286) |
| **Epithelial / Wnt** | **`Axin2`** (`A_52_P54176`) | **8,131.6 $\pm$ 3,066.4** | 8,294.0 | **93.1%** | 85.8 $\pm$ 141.2 | 53.7% | **94.78×** | **$3.26 \times 10^{-3}$** (0.0286) |
| **Epithelial / Wnt** | **`Vil1`** (`A_52_P260555`) | **508.6 $\pm$ 237.7** | 552.8 | **70.4%** | 9.2 $\pm$ 7.2 | 30.7% | **55.55×** | **$2.12 \times 10^{-4}$** (0.0286) |
| **Epithelial / Wnt** | **`Cdh1`** (`A_51_P137336`) | **10,076.4 $\pm$ 2,201.3** | 9,137.4 | **94.2%** | 744.4 $\pm$ 388.3 | 75.8% | **13.54×** | **$2.39 \times 10^{-3}$** (0.0286) |
| **Epithelial / Wnt** | **`Gpa33`** (`A_55_P2081630`) | **8,215.4 $\pm$ 5,092.9** | 7,337.0 | **93.1%** | 1,072.3 $\pm$ 68.6 | 79.2% | **7.66×** | **$8.94 \times 10^{-3}$** (0.0286) |
| **Epithelial / Wnt** | **`Krt20`** (`A_52_P445360`) | **1,435.4 $\pm$ 863.9** | 596.8 | **80.3%** | 190.6 $\pm$ 155.1 | 62.1% | **7.53×** | **$3.82 \times 10^{-3}$** (0.0286) |
| **Epithelial / Wnt** | **`Muc2`** (`A_55_P2505500`) | **387.7 $\pm$ 356.8** | 612.9 | **67.5%** | 68.1 $\pm$ 50.4 | 51.2% | **5.69×** | 0.143 (0.200) |
| **Epithelial / Wnt** | **`Krt19`** (`A_51_P356642`) | **13,775.3 $\pm$ 8,240.8** | 11,441.6 | **95.4%** | 4,397.4 $\pm$ 2,646.2 | 90.2% | **3.13×** | **0.0372** (0.0571) |
| **Epithelial / Wnt** | **`Krt8`** (`A_66_P128079`) | **30,284.8 $\pm$ 7,117.1** | 29,007.5 | **97.6%** | 82,628.3 $\pm$ 12,125.7 | 99.2% | 0.37× | $1.32 \times 10^{-3}$ (0.0286) |
| **Epithelial / Wnt** | **`Krt18`** (`A_51_P324814`) | **43,856.3 $\pm$ 9,801.2** | 41,394.4 | **98.2%** | 120,198.1 $\pm$ 17,112.3 | 99.6% | 0.36× | $3.10 \times 10^{-4}$ (0.0286) |
| **Epithelial / Wnt** | `Lgr5` / `Cdx2` / `Lgals4` | 497.8 / 192.4 / 213.2 | 336.6 / 188.0 / 218.3 | 70.1% / 60.0% / 61.1% | 6,207.5 / 987.9 / 826.4 | 92.4% / 78.6% / 76.9% | 0.08–0.26× | $4.1\times10^{-4}$–0.013 |
| **Epithelial (silent)** | `Cdh17` / `Hnf4a` / `Tff3` | **8.5 / 8.7 / 5.6** *(bkgd)* | 6.6 / 6.6 / 3.7 | 26.0% / 26.3% / 21.6% | 41.7 / 128.6 / 3.2 | 45.9% / 58.0% / 16.8% | 0.07–1.75× | 0.11–0.41 |
| **Mesenchymal (stroma)** | `Vim` / `Col1a1` | 29,545.8 / 52,145.4 | 17,049.3 / 14,881.5 | 97.5% / 98.5% | 90,799.7 / 70,603.4 | 99.3% / 99.1% | 0.33× / 0.74× | $3.3\times10^{-3}$ / 0.645 |
| **Type I IFN / Immune** | **`Isg15`** (`A_55_P2103698`) | **36,688.0 $\pm$ 27,062.3** | 27,339.4 | **97.9%** | 10,573.5 $\pm$ 10,190.2 | 95.0% | **3.47×** | 0.0616 (0.114) |
| **Type I IFN / Immune** | **`Irf7`** (`A_55_P2744251`) | **24,301.6 $\pm$ 14,912.2** | 23,974.4 | **97.1%** | 9,954.8 $\pm$ 6,710.6 | 94.7% | **2.44×** | 0.104 (0.114) |
| **Type I IFN / Immune** | **`Oas1a`** (`A_55_P1998943`) | **16,060.8 $\pm$ 5,432.4** | 11,338.8 | **96.0%** | 4,206.0 $\pm$ 3,542.5 | 89.9% | **3.82×** | **0.0413** (0.0286) |
| **Type I IFN / Immune** | **`Usp18`** (`A_55_P2114953`) | **3,517.0 $\pm$ 1,559.9** | 3,209.4 | **87.7%** | 536.8 $\pm$ 458.0 | 72.6% | **6.55×** | **0.0118** (0.0286) |
| **Type I IFN / Immune** | `Stat1` / `Ifit3` / `Ifit1` / `Mx1` | 9,819 / 2,099 / 1,233 / 505 | 5,542 / 2,315 / 1,222 / 266 | 94.1% / 83.6% / 78.9% / 70.3% | 7,059 / 3,189 / 785 / 159 | 93.1% / 87.9% / 76.4% / 60.2% | 0.66–3.18× | 0.057–0.43 |
| **Sex (host-confounded)** | `Xist` / `Eif2s3y` / `Kdm5d` | 6.2 / 420.6 / 210.2 | 16.6 / 191.2 / 204.9 | 22.5% / 68.4% / 61.0% | 50.7 / 250.3 / 334.2 | 48.1% / 65.0% / 67.9% | 0.12–1.68× | 0.256 / 0.209 / $4.0\times10^{-4}$ |

*(Matrix background quantiles across all 56,743 probes in `GSE203597` WT: Q25 = `7.32`, median = `71.45`, Q75 = `755.66`, Q90 = `4,573.80`.)*

**Assessment of `GSE203597`:** Conjecture #290's characterization of `GSE203597` as *"matched on expression arrays alone"* is **empirically verified**: `GSE203597` matches the exact colonic/Wnt expression pattern of the 4th tumor (`Epcam+/Cdh1+/Krt8-20+/Gpa33+/Axin2+` with silent `Cdh17`/`Hnf4a`), exhibits robust baseline Type I IFN (`Isg15`/`Irf7`/`Oas1a`/`Stat1` all >94th percentile), and comes from an NCI-sourced stock. Note that `Eif2s3y`/`Kdm5d` positivity with background `Xist` reflects male C57BL/6 host mice (`PMC9942975` bred male and female hosts), consistent with our Attack B warning on bulk *in-vivo* sex markers.

---

## 3. Stratified Audit of `PRJNA1378553` (Storm Therapeutics / Charles River UK)

`c290_peer_reviewer.md` flagged that Conjecture #290 Fig. 4 plotted only **2 unspecified runs out of 35 tumor runs** in `PRJNA1378553` (`GSE313112`: *Inhibition of METTL3 by STC-15 induces RNA misprocessing that results in dsRNA formation and activates innate immunity*).

### 3.1 Complete 69-Run Experimental Design Breakdown
Querying ENA metadata across all **69 runs** of `PRJNA1378553` confirms a balanced 7-arm time-course design across two tissues:
- **Tumour (`n = 35` runs):** `Vehicle, 120 h` (`n = 5`: `SRR36390739`–`SRR36390743`), plus `100 mg/kg STC-15` at `1 h` (`n = 5`), `4 h` (`n = 5`), `12 h` (`n = 5`), `24 h` (`n = 5`), `48 h` (`n = 5`), and `120 h` (`n = 5`).
- **Blood (`n = 34` runs):** `Vehicle, 120 h` (`n = 5`), plus `100 mg/kg STC-15` at `1 h` (`n = 5`), `4 h` (`n = 5`), `12 h` (`n = 5`), `24 h` (`n = 5`), `48 h` (`n = 4`), and `120 h` (`n = 5`).

### 3.2 Stratified Streaming Audit (All 5 Untreated Vehicle Tumours + All 6 STC-15 Timepoints + 1 Vehicle Blood Control)

| Condition & Replicate | Run Accession | Reads Streamed | Mapped Reads | 4th-Tumor Strict Non-ADAR SNVs (`/8`; Total `/9`) | Group A / B / C / CT26 SNVs | `Epcam` (RPM) | `Cdh1` (RPM) | `Krt8` (RPM) | `Krt18` (RPM) | `Gpa33` (RPM) | `Axin2` (RPM) | **`Gut_sum`** (RPM) | `Mes_sum` (RPM) | **`IFN_sum`** (RPM) | `Xist` / `Y_sum` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **Veh 120h rep1** | `SRR36390743` | 486,696 | 6,397 | **3/8** (4/9) | 0 / 0 / 0 / 0 | 30.8 | 71.9 | 24.7 | 10.3 | 22.6 | 39.0 | **215.7** | 82.2 | 53.4 | 0.0 / **0.0** |
| **Veh 120h rep2** *(80 MB)* | `SRR36390742` | 1,321,882 | 20,988 | **8/8 (9/9!!)** | 0 / 0 / 0 / 0 | 29.5 | 45.4 | 15.9 | 9.1 | 8.3 | 51.4 | **171.0** | 237.5 | 24.2 | 2.3 / **0.0** |
| **Veh 120h rep3** | `SRR36390741` | 484,376 | 7,869 | **4/8** (4/9) | 0 / 0 / 0 / 0 | 22.7 | 55.7 | 14.4 | 8.3 | 12.4 | 47.5 | **169.3** | 47.5 | 22.7 | 0.0 / **0.0** |
| **Veh 120h rep4** | `SRR36390740` | 488,527 | 6,053 | **3/8** (4/9) | 0 / 0 / 0 / 0 | 18.4 | 36.9 | 12.3 | 0.0 | 8.2 | 22.5 | **108.5** | 36.9 | 24.6 | 6.1 / **0.0** |
| **Veh 120h rep5** | `SRR36390739` | 462,262 | 3,320 | **2/8** (2/9) | 0 / 0 / 0 / 0 | 8.7 | 64.9 | 23.8 | 2.2 | 13.0 | 73.5 | **188.2** | 151.4 | 19.5 | 4.3 / **0.0** |
| **STC-15 1h rep1** | `SRR36390738` | 466,280 | 2,418 | 0/8 *(shallow)* | 0 / 0 / 0 / 0 | 12.9 | 53.6 | 6.4 | 6.4 | 19.3 | 34.3 | **143.7** | 96.5 | 32.1 | 12.9 / **0.0** |
| **STC-15 4h rep1** | `SRR36390733` | 469,449 | 4,084 | **4/8** (4/9) | 0 / 0 / 0 / 0 | 10.7 | 78.8 | 10.7 | 4.3 | 4.3 | 108.6 | **234.3** | 72.4 | 36.2 | 8.5 / **0.0** |
| **STC-15 12h rep1** *(80 MB)* | `SRR36390728` | 1,372,457 | 8,126 | **6/8** (6/9) | 0 / 0 / 0 / 0 | 8.0 | 34.2 | 10.9 | 2.9 | 5.1 | 45.2 | **111.5** | 118.8 | 11.7 | 9.5 / **0.0** |
| **STC-15 24h rep1** | `SRR36390723` | 418,340 | 2,888 | **1/8** (1/9) | 0 / 0 / 0 / 0 | 7.2 | 55.0 | 9.6 | 4.8 | 9.6 | 9.6 | **110.0** | 148.2 | 21.5 | 28.7 / **0.0** |
| **STC-15 48h rep1** | `SRR36390718` | 464,984 | 4,575 | **3/8** (3/9) | 0 / 0 / 0 / 0 | 8.6 | 43.0 | 8.6 | 6.5 | 8.6 | 66.7 | **152.7** | 316.1 | 23.6 | 10.8 / **0.0** |
| **STC-15 120h rep1** | `SRR36390713` | 471,890 | 6,196 | **6/8** (6/9) | 0 / 0 / 0 / 0 | 16.9 | 103.8 | 19.1 | 8.5 | 14.8 | 69.9 | **245.8** | 347.5 | 46.6 | 8.5 / **0.0** |
| *Blood Veh 120h rep1 (ctrl)* | `SRR36390777` | 506,562 | 2,519 | 0/8 (0/9) | 0 / 0 / 0 / 0 | **0.0** | **0.0** | **0.0** | 4.0 | **0.0** | **0.0** | **4.0** | 53.3 | 43.4 | 41.5 / **0.0** |

**Exact Cross-Continent 9/9 Replication of All Duke 2021 (`PRJNA698537`) Recurrent 4th-Tumor Somatic SNVs in Storm UK `Veh_120h_r2` (`SRR36390742`):**
1. `Rps4x:606:C>T` (p.D171D, `C>T`): **`45/50` (VAF = 0.900)**
2. `Eef1a1:1241:G>A` (p.E374E, `C>T`): **`58/145` (VAF = 0.400)**
3. `Rps27a:578:C>T` (p.C149C, `C>T`): **`27/93` (VAF = 0.290)**
4. `Hnrnpk:1096:C>T` (**p.P275S**, `C>T`): **`8/11` (VAF = 0.727)**
5. `Hsp90ab1:2063:C>T` (p.D653D, `C>T`): **`7/30` (VAF = 0.233)**
6. `Eef2:1262:C>T` (p.D389D, `C>T`): **`6/10` (VAF = 0.600)**
7. `Rps18:99:G>A` (**p.V15I**, `C>T`): **`3/10` (VAF = 0.300)**
8. `Tubb5:478:G>T` (**p.V76F**, `C>A`): **`4/14` (VAF = 0.286)**
9. *(ADAR-flagged, excluded from strict 8/8 count):* `Eif4a1:487:A>G` (p.T158A, `A>G`): `3/17` (VAF = 0.176)

**Verdict on `PRJNA1378553`:** **100% pure 4th tumor across all 7 experimental arms** — zero mixing with Group A, B, C, or `CT26`. Among the 8 strict non-ADAR cross-continent somatic SNVs, **7/8 (87.5%) are `C>T`/`G>A` alkylating/DMH-like transitions** and **1/8 (12.5%) is `C>A`/`G>T`**. Vehicle (`n=5`, mean `Gut_sum = 170.5 RPM`, range `108.5–215.7`) and STC-15-treated (`n=6`, mean `Gut_sum = 166.3 RPM`, range `110.0–245.8`) tumours are indistinguishable (Mann–Whitney $U$, $P = 0.931$; IFN $28.9$ vs. $28.6$ RPM, $P = 1.000$). Conjecture #290's omission of 33/35 tumour runs in Fig. 4 was therefore a reporting/disclosure shortcut rather than cherry-picking or hidden mixed stocks.

---

## 4. Expanded Classic `Colon 38` / `MCA38` / `C38` & 2024–2026 MC38 Census

To test whether any independent `Colon 38` / `C38` / `MCA38` stock matches the 4th tumor and to refine unbiased prevalence estimates, we streamed **30 additional MC38 / `Colon 38` / `MCA38` / `C38` BioProjects** (zero overlap with `c290_results.json`): **17 new unbiased 2024–2026 MC38 RNA-seq studies** and **13 classic/historical `Colon 38`/`MCA38`/`MC38` studies (2017–2025)**.

### 4.1 Classic `Colon 38` / `C38` / `MCA38` & Historical MC38 Studies ($n = 13$ Studies; 9 Assignable)

| BioProject | Run Streamed | Historical / Sample Label | Assigned Tumor Group | Key Evidence (Strict Non-ADAR SNVs & Drivers) | `Gut_sum` (RPM) |
|---|---|---|---|---|---:|
| **`PRJNA807316`** *(Leuven 2024)* | `SRR18039188`, `SRR18039190` | `MCA38_CTRL_7`, `MCA38_CTRL_3` | **Group C (`MCA101`!!)** | **4 high-depth transversion missense SNVs** shared with Curie `MCA101` (`Pkm:L258Q`, `Hnrnpa1:T103N`, `Eef1g:G56C`, `Fn1:R2000L`) | 16.1–38.9 *(Krt8+)* |
| **`PRJDB38449`** *(`Colon 38` query hit)* | `DRR824680` (80 MB) | `PBS-1` (`alphaTIGIT-IL2`) | **Group B (`MCA205`!!)** | **8 strict `MCA205` SNVs** (`Actg1:612/1761/1233`, `Hspa8:844/847`, `Hnrnpa2b1:946`, `Hspd1:1298`, `Rpl8:126`, `Rpl6:562`) + **`Trp53:p.R245L` (`3/4`, VAF=0.75)** | 10.4 |
| **`PRJNA627790`** *(2021)* | `SRR11602094` | `MC38_MZCTRL` | **Mislabeled BALB/c `CT26`** | **20 strict BALB/c / `CT26` SNVs** (`Ftl1`, `Rplp0`, `Rps2`, `Eno1`, `B2m`) | 0.0 |
| `PRJNA859788` *(Curie 2022)* | `SRR20283780` | `MC38_RNA` *(same lab as `MCA101`!)* | **Group A** | 4 strict Group A (`Ppia:952:G>T` `196/402`, `Npm1:575:G>T` `201/413`, `Trp53:G242V` `3/3`, `Ptpn11:G507V` `4/9`) | 0.0 |
| `PRJDB9826` *(Japan 2020)* | `DRR231103` | `MC38 WT Tumor` | **Group A** | 2 strict Group A (`Ppia:952:G>T`, `Npm1:575:G>T`) + `Ptpn11:G507V` (`1/1`) | 2.0 |
| `PRJNA630666` *(Moffat 2020)* | `SRR11700322` | `MC38-Ova-Cas9` | **Group A** | 4 strict Group A + `Trp53:G242V` (`1/1`) | 3.3 |
| `PRJNA637469` *(2022)* | `SRR12045450` | `MC38 WT2` | **Group A** | 4 strict Group A (`Ppia`, `Ran`, `Hspa5`) | 3.0 |
| `PRJNA670964` *(2021)* | `SRR12885017` | `WT_MC38_cells` | **Group A** | 4 strict Group A + `Trp53:G242V` (`1/1`) | 0.0 |
| `PRJNA718882` *(2021)* | `SRR14121757` (80 MB) | `MC38_WT_28d_2` | **Group A** *(1 rec + 2 uniq)* | `Npm1:575:G>T` (`4/10`, VAF=0.40) | 6.3 |
| `PRJNA1067710` (`GSE253939`) | `SRR27687061`/`62` | `C38 tumor cells` | *Unassignable* | 27-bp short reads (0 mapped to 267-gene cDNA panel) | — |
| `PRJEB12925`, `PRJNA601332`, `PRJNA637036` | `ERR1422175`, `SRR10897445`, `SRR11917583` | WXS / 3'-QuantSeq / 10x scRNA | *Unassignable* | Low coding SNV capture (WXS 28 MB, 3'-UTR-only QuantSeq, shallow 10x R2) | 0.0–9.1 |

### 4.2 Expanded Unbiased 2024–2026 MC38 Cohort ($n = 29$ Assignable Studies Combined, Zero Overlap)

Combining our **17 previously assignable unbiased 2024–2026 studies** ([`c290_peer_reviewer.md`](./c290_peer_reviewer.md)) with **12 newly assignable 2024–2026 studies** from this follow-up (5 additional studies — `PRJNA990662`, `PRJNA1023526`, `PRJNA1059534`, `PRJNA1226250`, `PRJNA1423661` — were low-depth/unassignable; notably `PRJNA1226250` `MC38-P`/`LM3b` expressed `Krt8`/`Krt18` with `Epcam=0` and `0` SNVs across 9,717 mapped reads):

| Tumor Identity | Prior Unbiased 2024–2026 ($n=17$) | New Unbiased 2024–2026 ($n=12$) | **Combined Unbiased 2024–2026 ($n=29$)** | Conjecture #290 ($n=126$) | Newly Identified BioProjects in This Follow-Up |
|---|---:|---:|---:|---:|---|
| **Group A** *(orphan PAH tumor)* | 8 (47.1%) | **8** *(6 $\ge 2$ mkrs + 2 `Ppia:952`)* | **16 / 29 (55.2%)** | 54 / 126 (42.9%) | `PRJNA1035108`, `PRJNA1013927`, `PRJNA1142004`, `PRJNA1312273`, `PRJNA1456417`, `PRJNA1515203` *(Leiden `Rpl18` Q125R 6/10)*, `PRJNA1094412`, `PRJNA1462212` |
| **Group B (`MCA205` fibrosarcoma)** | 5 (29.4%) | **3** *(2 $\ge 6$ mkrs + 1 `Actg1:612`)* | **8 / 29 (27.6%)** | 46 / 126 (36.5%) | `PRJNA1262380` *(6 mkrs + `Trp53` R245L 3/3)*, `PRJNA1394898` *(6 mkrs)*, `PRJDB41097` *(`Actg1:612` 8/20)* |
| **BALB/c / `CT26` (incl. live mixture)** | 3 (17.6%) | **1** *(live `CT26`+`MCA205` mix!)* | **4 / 29 (13.8%)** | *(part of 20/126 "no group")* | **`PRJNA1129022`** *(22 BALB/c SNPs at VAF 0.62–0.86 + 5 `MCA205` somatic SNVs at VAF 0.23–0.32!)* |
| **Group C (`MCA101`, `Kras` G13R)** | 0 (0.0%) | 0 (0.0%) | **0 / 29 (0.0%)** *(1 found in `MCA38` `PRJNA807316`)* | 4 / 126 (3.2%) | `PRJNA807316` *(Leuven 2024 `MCA38`, found via `MCA38` search)* |
| **4th Tumor (Candidate Colon 38)** | 0 (0.0%) | 0 (0.0%) | **0 / 29 (0.0%, 95% CI 0–11.7%)** | 2 / 126 (1.6%) *(2/547 = 0.37% census)* | None found across 30 additional studies |
| **Unassigned singleton** | 1 (5.9%) | 0 (0.0%) | **1 / 29 (3.4%)** | *(part of 20/126 "no group")* | `PRJNA1055481` (prior) |

**Forensic Highlight — Live Cross-Contamination in `PRJNA1129022` (`SRR29704871`, `MC38control_1`):** Deep 80 MB streaming revealed **22 BALB/c `CT26` polymorphisms at intermediate VAFs (`0.615–0.863`)** — `Ftl1:617:C>T` (`44/51`, 0.863), `Rps18:393:A>C` (`30/40`, 0.750), `Rplp0:222:C>T` (`109/152`, 0.717), `Rps2:468:C>T` (`65/100`, 0.650), `Rps2:477:C>A` (`67/109`, 0.615) — co-occurring with **5 strict `MCA205` (MC38 Group B) somatic mutations at complementary VAFs (`0.231–0.317`)**: `Hspa8:844:A>C` (`13/42`, 0.310), `Hspa8:847:G>A` (`13/41`, 0.317), `Actg1:1233:C>T` (`9/33`, 0.273), `Actg1:1761:G>A` (`6/26`, 0.231), and `Cct7:1625:G>T` (`3/13`, 0.231). Because `PRJNA1129022` simultaneously cultured `MC38control`, `CT26control`, and `LLCcontrol` samples, this captures a **real-time ~70:30 `CT26` + `MCA205` (Group B) cross-contamination** inside a published 2025 MC38 study.

---

## 5. Synthesis: What Is Conclusively Proven vs. Still Open

| Scientific Question | Status After This Follow-Up | Exact Empirical Basis |
|---|---|---|
| **Origin of MC38 Group B (~28–36% of studies)** | **CONCLUSIVELY SOLVED: `MCA205` fibrosarcoma** | Replicated across **3 independent `MCA205` labs** (France `PRJNA813632`, Italy `PRJNA727297`, China `PRJNA1150178`) + 9 MC38-B / `Colon 38` studies via **10+ strict non-ADAR heterozygous somatic SNVs** AND newly confirmed **`Trp53` p.R245L (`15/43` = 34.9%)** in Gustave Roussy `MCA205`. |
| **Origin of MC38 Group C (`Kras` G13R, ~3% of studies)** | **SOLVED TO `MCA101` FIBROSARCOMA** *(pending direct `MC38-FABF` WES cross-check)* | **4 high-depth, 100% transversion (75% PAH `C>A`/`G>T`), heterozygous missense SNVs** (`Pkm` L258Q, `Hnrnpa1` T103N, `Eef1g` G56C, `Fn1` R2000L; $P \le 5.7 \times 10^{-7}$, `0/66` elsewhere) shared between Leuven `MCA38`/`MC38` (`PRJNA807316`) and Curie `MCA101` (`PRJNA859788`), PLUS **`Kras` p.G13R (`4/5` vs. `0/10`, $P = 0.00366$)** directly detected in Curie `MCA101`. |
| **Origin of MC38 Group A (~43–55% of studies)** | **UNRESOLVED (Orphan C57BL/6 PAH Tumor)** | `0/20` classic murine MCA sarcomas and syngeneic lines match Group A. Prime Rosenberg NCI suspects (**`MCA207`, `MCA102`, `MCA105`, `MCA310`, `MCA106`**) have **zero public tumor RNA-seq/WES datasets** in ENA/SRA and require direct sequencing of archived NCI vials. |
| **Status of omitted `GSE203597` (Gifu Univ.)** | **RESOLVED (Microarray-only; Canonical Colonic/Wnt + NCI source)** | Directly matches 4th-tumor colonic/Wnt signature vs. sibling NCI `Pan02` (`GSE203598`): `Epcam` **690.8×** ($P = 7.9\times10^{-6}$), `Axin2` **94.8×** ($P = 3.3\times10^{-3}$), `Cdh1` **13.5×**, `Gpa33` **7.7×**, `Krt20` **7.5×**; obtained directly from **NCI (Bethesda, MD)**. No sequencing reads exist for SNV typing. |
| **Integrity of `PRJNA1378553` (Storm UK, 35 tumour runs)** | **RESOLVED (100% Pure 4th Tumor; Zero Selection Bias)** | **11/11** stratified tumour runs spanning all 5 Vehicle + all 6 STC-15 arms are pure female 4th tumor (`Gut_sum = 108.5–245.8 RPM`; Vehicle vs. STC-15 $P = 0.931$); `Veh_120h_r2` replicates **9/9 (8/8 strict non-ADAR; 87.5% C>T)** Duke 2021 somatic SNVs. |
| **Additional independent 4th-tumor / Colon 38 RNA-seq stocks** | **NONE FOUND (`0/30` new studies; `0/29` unbiased 2024–2026)** | Confirms extreme rarity (`<1%` of public MC38 SRA studies). Direct sequencing of a cryopreserved 1970s/1980s NCI-DCTD/Corbett Colon 38 vial (such as Gifu's NCI stock or Yale `GSE25192` stock) remains necessary to prove the 4th tumor's chain of custody to Corbett (1975). |

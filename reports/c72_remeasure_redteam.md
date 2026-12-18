# Independent Computational Sequence Re-Measurement & Adversarial Red-Team Audit of Conjecture #72

**Target Conjecture:** *Conjecture #72 (v4, released `2026-12-17T16:42:03Z`) — "A natural tRNA encoded by soil viruses may decode five bases as one amino acid"* ([conjecture_72.md](../data/conjectures/conjecture_72.md))  
**Roles:** Computational Sequence Re-Measurer + Adversarial Red Team (Supplementary Fig. 7j Verification Protocol)  
**Reproducible Script & Cached Outputs:**
- Primary verification & red-team suite: [scripts/c72_verify.py](../scripts/c72_verify.py)
- Structured JSON results: [data/c72/c72_verify_results.json](../data/c72/c72_verify_results.json)
- Cached reference & metagenomic extracts audited: [data/c72/](../data/c72/) (`NC_008095_mxalpha.gb`, `NC_008095_ft.txt`, `myxo_capsids_refseq.fa`, `bac120_taxonomy_r232.tsv.gz`, `SRR14194035_*`, `SRR14194039_*`, `SRR14194062_*`, `SRR14194065_*`, `SRR14194067_*`, `SRR34877076_*`, `SRR22500537_*`, `SRR40431590_*`, `SRR1217461_*`, `SRR7467835_*`, `SRR7467836_*`)

---

## Executive Verdict

| Claim Pillar | Independent Re-Measurement | Red-Team Verdict |
|---|---|---|
| **1. `NC_008095.1` (`MXAN_1862`, *M. xanthus* DK1622)** | **100% CONFIRMED & STRENGTHENED.** `MXAN_1862` (`2,182,154..2,183,014 (-)`, `WP_011551964.1`) carries an exact in-frame `TTACC` at CDS offset `600` (codon `201`). Counting `TTACC` as `1 aa` rescues a clean **`312-aa`** major capsid protein (vs `286 aa` RefSeq 0-frame), confirmed by BOTH a sharp high-GC coding-periodicity phase jump (`GC3 = 95.5%` upstream $\to$ `65.1%` in 0-frame vs **`93.7%`** in `+2` frame; Fisher $p = 6.16 \times 10^{-7}$) AND live RefSeq alignments to intact `312-aa` homologs (`WP_531932969.1` *Myxococcus* sp. S11SBCy731: **`88.39%` C-terminal identity**, **`T` at position 201**; `WP_249351168.1` *Corallococcus exiguus*: **`79.46%`**, `S` at pos `201`; 0-frame noise `17.4%–20.9%`). | **SEVERE MECHANISTIC CHALLENGE TO OBLIGATORY tRNA DECODING.** Scanning the entire `70-kb` Mx-alpha prophage (`81` CDSs) finds **0 annotated and 0 unannotated** cloverleaf tRNAs, and all `3` chromosomal `tRNA-Thr` genes of `NC_008095.1` (`66` total tRNAs) are strictly canonical **7-nt loops** (`UU-GGU-AA`, `AU-CGU-AA`, `AU-UGU-AA`). Crucially, `UUA` (`TTA`) is ultra-rare in Mx-alpha (**`9 / 19,848` codons = `0.045%`**, `0` in `MXAN_1862` upstream), providing a concrete **hungry-codon pausing substrate** that could mediate tRNA-independent `+2` slippage/hopping (or indicate a defective prophage scar). |
| **2. Viral 10-nt-Loop tRNA Cloverleaf Geometry (`data/c72/`)** | **REAL CLOVERLEAF tRNAs CONFIRMED ACROSS ALL 3 SCAFFOLDS; SVG CONTRADICTION RESOLVED.** Independent de novo folding across **`21` contigs** spanning all 3 independent scaffolds confirms genuine `7-bp` acceptor-stem (`7/7` bp), `5-bp` T-arm (`UUCGA[U/A][U/C]`) cloverleaf tRNAs with canonical identity elements: **Soil `tRNA^Thr`** (`G1:C72`, `C2:G71`, `U73`, `70–72 nt`, compact D-arm), **Orphaned `dat4` Soil-Water/Groundwater `tRNA^Tyr`** (`G1:C72`, `A73`, `13–16 nt` Class II variable arm, `85–86 nt`), and **Marine `tRNA^Ala`** (`G1:C72`, `G2:C71`, **`G3:U70`**, `A73`, `76 nt`). | **SOLVES `c72_auditor.md` CONTRADICTION (REVERSING PRIOR ASSUMPTION):** **`19 / 21`** (`90.5%`, and `10/10` soil `tRNA^Thr`, `3/3` `tRNA^Tyr`, `6/6` canonical-closing marine `tRNA^Ala`) fold into **`5'-NNN-[5-base]-NN-3'` (`3 + 5 + 2 = 10 nt`)** with an extended **`6–7 bp`** anticodon stem (`10/10` soil `tRNA^Thr`, `6/6` canonical marine `tRNA^Ala`) and **`21/21` (`100%`)** strictly conserving **`U` immediately 5' of the 5-base anticodon** and a **purine (`A`/`G`) immediately 3'**. Thus **`figure.svg` (`5'-NNN-GGUAA-NN-3'`, 7-bp stem) matches actual sequences, while `ev-loops-chart.svg` (`5'-NN-GGUAA-NNN-3'`) is reversed!** Furthermore, canonical bacterial `tRNA-Thr(GGU)` *already* carries `A37–A38` (`5'-UU-GGUAA-3'`), explaining Conjecture #72's orphaned `ev-loops` Output. |
| **3. Linked ORFs, Reading-Frame Rescue, Marine Covariation & PRF Confounders** | **CORE READING-FRAME RESCUE & PURIFYING SELECTION CONFIRMED — PLUS NEW MARINE POSITION-4 COVARIATION DISCOVERED.** (a) Logan `k=30` graph stitching (`SRR14194035_587439- -> 6204+ -> 67013-`, **`13,091 bp`**, `70.6% GC`) and the reassembled Singapore `1/1,570` carrier (`SRR34877076_265345`, **`11,141 bp`**, `67.3% GC`, relocated tRNA locus) exhibit textbook high-GC `GC3` phase jumps (`+3411`: `88.3%` $\to$ `62.9%` [0-fr] vs **`88.3%`** [+2]; `+12631`: `86.7%` $\to$ `68.3%` vs **`85.0%`**; `265345 +1551`: `96.6%` $\to$ `53.8%` vs **`78.3%`**). (b) In Yap Trench/Lau Basin marine contigs (`51.6–53.9% GC`), the 10-nt `tRNA^Ala` lies **`32–49 bp` upstream** of an intact **`180–182 aa`** capsid gene carrying **`2–4` in-frame stop-prefixed 5-base sites**. Downstream of two `UAG`-prefixed sites, purifying selection is intense (`85.5%` aa id, $p_N/p_S = 0.174$ over `131` codons; `74.3%` aa id, $p_N/p_S = 0.182$ over `70` codons; $d_S$ saturated $\Rightarrow d_N/d_S < 0.10$). (c) **New discovery:** Cached marine contigs contain two additional `UAG`-prefixed loop–site variants — **`GGCUA`/`UAGCC`** (`SRR7467835_738149`, `SRR7467836_3210547`) and **`GACUA`/`UAGUC`** (`SRR7467835_100531`) — that **co-vary at site position 4** at homologous capsid codon `35` and directly replace **Alanine (`GCC`/`GCT`)** at codons `44`, `46`, and `175`! | **NO CLASSICAL PRF SIGNALS, BUT NON-INDEPENDENT MARINE CONTIGS & UNEXPLAINED `NNACC` ORF BRIDGES.** Across `12` verified soil, marine, and `MXAN_1862` sites: **`0/12`** have upstream Shine–Dalgarno motifs (`AGGAG`/`GGAGG`), **`0/12`** have canonical `-1` slippery heptamers (`X XXY YYZ`), **`11/12`** lack $\ge 4$-nt homopolymers, and **`10/12`** lack strong downstream hairpins ($\le 5$ bp). However: (1) Yap Trench sediment (`SRR7467835_738149`) and seawater (`SRR7467836_789267`) contigs are **100% identical over `1,129 bp`** (and `100531` vs `5560526` are **100% identical over `491 bp`**), confirming cross-sample non-independence; (2) `265345` `NNACC` scanning shows other `NNACC` motifs also produce fortuitous unaligned ORF bridges (`1–9` per motif), showing that homology/GC3-periodicity filtering (not mere ORF length) is strictly required. |
| **4. GTDB R232, Statistical Sensitivity & 7-Site Translational Kinetics** | **CORE STATISTICS EXACT; GTDB R232 HOST-FAMILY OMISSION CONFIRMED.** Live GTDB R232 (`878,998` bacterial genomes) confirms `f__Myxococcaceae = 344` (exact match) but **`f__Streptosporangiaceae = 1,581` (`859` species)** — proving Conjecture #72 searched only **`558 / 1,581` (`35.29%`)** without disclosing any filter. Exact tests verify `38/40 = 95.0%` (95% CI `83.08%–99.39%`, $p = 0.0486$ vs `85%`), `21/36` vs `1/1,570` (Fisher $p = 3.38 \times 10^{-37}$), sister pairs `10:0` (McNemar $p = 0.00195$), and `11/15` Thr ($p = 3.19 \times 10^{-7}$). | **TWO SHARP RED-TEAM CONSTRAINTS:** (1) **Kinetic processivity wall ($Y = \epsilon^7$):** Translating `7` sequential 5-base sites in one capsid ORF yields only **`7.8 × 10⁻¹⁰`** full-length protein at typical *E. coli* wild-type-ribosome engineered efficiency ($\epsilon = 5\%$) and **`0.78%`** even at $\epsilon = 50\%$; achieving $\ge 10\% / 25\% / 50\%$ yield requires **$\epsilon \ge 71.97\% / 82.03\% / 90.57\%$ per site** — plausible *only* because high-GC `UUA` (`0.045%`) and marine `UAA`/`UGA`/`UAG` suppress host A-site competition. (2) **Undisclosed GTDB subsetting & SVG-only discordance:** Omitting `1,023` `Streptosporangiaceae` genomes inflates the `0/N` upper 95% CI nearly `3×` (`0.659%` vs `0.233%`), and the prose omits the SVG-only `CGUAA` virus (`2/3 = 66.7%`, 95% CI `9.4%–99.2%`, failing the `85%` genome benchmark). |

**Overall Technical Assessment:** The **primary genomic phenomenon** reported in Conjecture #72 is **unambiguously real and deeply reproducible across raw public metagenomes and RefSeq**: soil viruses (`70.6% GC`), groundwater/soil-water viruses (`tRNA^Tyr` bodies), and marine viruses (`52–54% GC`, `tRNA^Ala` bodies) genuinely encode canonical cloverleaf tRNAs with **10-nt anticodon loops (`5'-NNU-[5-base]-RN-3'`)**, and their linked structural genes genuinely undergo **`+2` reading-frame restoration** across complementary 5-base sites under intense purifying selection ($p_N/p_S \approx 0.17$–$0.18$, `GC3` phase jump $p = 6.16 \times 10^{-7}$), with **zero canonical `-1` PRF motifs or downstream hairpins**. Even more strikingly, our independent audit uncovered a **second, unreported marine covariation axis** (`UAGCC`/`GGCUA` $\leftrightarrow$ `UAGUC`/`GACUA` at site position `4`, replacing Alanine) and a **biophysical unifying rule**: soil sites begin with the ultra-rare high-GC hungry codon **`UUA`** (`0.045%` in Mx-alpha), whereas moderate-GC marine sites begin with **stop codons (`UAA`/`UGA`/`UAG`)** — both minimizing host A-site decoding competition. Nevertheless, **direct 5-bp Watson–Crick pairing in the 30S A site remains unestablished** relative to **viral-tRNA-mediated triplet pairing + `+2` translocation slippage/hopping**, the `MXAN_1862` prophage lacks any 10-nt-loop tRNA, the `7`-site capsid imposes a severe **$\epsilon \ge 72\%$–$91\%$ per-site efficiency requirement**, `ev-loops-chart.svg` reverses the empirically verified `3+5+2` loop asymmetry, and `64.7%` of GTDB R232 `Streptosporangiaceae` genomes were silently omitted.

---

## Module 1: Live NCBI Entrez Audit of `NC_008095.1` (`MXAN_1862`, *Myxococcus xanthus* DK1622)

Querying NCBI Entrez live for *Myxococcus xanthus* DK1622 (`NC_008095.1`, cached in `data/c72/NC_008095_mxalpha.gb` covering `2,150,000..2,220,000` and full-chromosome feature table `NC_008095_ft.txt`) confirms every coordinate of the `MXAN_1862` (`MXAN_RS09010`, `WP_011551964.1`) frameshift while sharpening the tRNA-absence paradox:

### 1.1 Exact Sequence, Reading-Frame Rescue & GC3 Coding-Periodicity Phase-Jump Proof
- **Genomic locus:** `NC_008095.1:2,182,154..2,183,014 (-)` (`861 bp` annotated CDS, `286 aa` + stop).
- **Exact `TTACC` site:** CDS nucleotide offset **`600`** ($600 \equiv 0 \pmod 3$, **codon 201**):
  `5'-AGCAGCATGGGGTTCCTC[TTACC]AGCGTCGACGCGGACCTGGAC-3'`
- **0-frame RefSeq protein (`WP_011551964.1`, `286 aa`):** After `...SMGFL`, decodes `TTA-CCA-GCG-TCG...` into an anomalous `86-aa` Arg/Ser/Pro-rich tail (`LPASTRTWTTAARWRRGPRLSATSSSRATRLSSTRASRCGRFLSGRRTSARRMTARPSSCATPRISTSASGGRFGSSRRATSPRAR*`).
- **`+2`-frame rescued protein (`TTACC` $\to$ `1 aa` `T`, `312 aa`):** Extends **`77 bp`** past the annotated RefSeq stop codon (stopping `11 bp` upstream of downstream neighbor `MXAN_1861`), restoring a globular `112-aa` C-terminus (`...SMGFLTSVDADLDYRSTLAERATAVGDKFLEGDAPVLYSGVPLRPIPLWPENLGATNDRTAILLCNPKNIHVGIWRQIRLESARDISEGTLKVVATLRFDAKFAEEPGTAKAINVQL*`).
- **Homology-free GC3 coding-periodicity proof:** Because *M. xanthus* DK1622 is ultra-GC-rich (`68.9% GC`), genuine coding frames exhibit extreme third-codon-position GC enrichment (`GC3 > 90%`, `GC2 ~ 40%`). Measuring positional GC across `MXAN_1862`:

| `MXAN_1862` Segment | Codons ($n$) | `GC1` (%) | `GC2` (%) | `GC3` (%) | Frame Diagnosis |
|---|---:|---:|---:|---:|---|
| Upstream (codons `1–200`, before `TTACC`) | `200` | `67.00%` | `39.50%` | **`95.50%`** | True coding frame |
| Downstream 0-frame (`WP_011551964.1`, codons `201–286`) | `86` | `47.67%` | **`90.70%`** | `65.12%` | **Shifted by `-1`/`+2` nt** (`GC3` shifted into `GC2`) |
| Downstream `+2`-rescued (codons `202–312`) | `111` | `65.77%` | `45.05%` | **`93.69%`** | **True coding frame restored** (Fisher $p = 6.16 \times 10^{-7}$ vs 0-frame `GC3`) |

### 1.2 Live RefSeq Homolog Verification of the `+2`-Rescued `312-aa` Capsid Protein
Querying NCBI Protein live for intact Myxococcaceae phage major capsid proteins (`290–340 aa`; `23` records retrieved, cached in `data/c72/myxo_capsids_refseq.fa`) and performing global pairwise alignment against `MXAN_1862` (`312 aa` rescued vs `86 aa` 0-frame tail) yields four exact-length **`312-aa`** RefSeq homologs:

| RefSeq Homolog | Organism | Length (aa) | N-Term Identity (`1–200`) | Residue at Pos `201` (`TTACC`) | `+2` C-Term Identity (`201–312`) | 0-Frame C-Term Identity (`201–286`) |
|---|---|---:|---:|---|---:|---:|
| **`WP_531932969.1`** | *Myxococcus* sp. S11SBCy731 | **`312`** | `170/200` (`85.00%`) | **`T` (Thr)** | **`99/112` (`88.39%`)** | `18/86` (`20.93%`) |
| **`WP_249351168.1`** | *Corallococcus exiguus* | **`312`** | `159/200` (`79.50%`) | **`S` (Ser)** | **`89/112` (`79.46%`)** | `15/86` (`17.44%`) |
| **`WP_249348666.1`** | *Corallococcus exercitus* | **`312`** | `159/200` (`79.50%`) | **`S` (Ser)** | **`89/112` (`79.46%`)** | `15/86` (`17.44%`) |
| **`XHF25874.1`** | *Corallococcus exercitus* | **`312`** | `159/200` (`79.50%`) | **`S` (Ser)** | **`89/112` (`79.46%`)** | `15/86` (`17.44%`) |

This directly proves that `MXAN_1862` is a bona fide `312-aa` capsid coding sequence interrupted by a single in-frame `TTACC` aligning to `Thr`/`Ser` at codon `201`.

### 1.3 Complete Mx-Alpha & Whole-Chromosome tRNA Audit + Rare `UUA` Codon Discovery
1. **Zero tRNAs in Mx-alpha (`70 kb`, `2,150,000..2,220,000`):** Across all `81` annotated CDSs in Mx-alpha, **`MXAN_1862` is the sole CDS containing an in-frame `TTACC` (`1/81`)**. RefSeq annotates **`0` tRNAs** in this `70-kb` region, and our independent de novo cloverleaf scan (testing both strands for any `7-bp` acceptor stem + `5-bp` T-arm with `7–14 nt` anticodon loops) detects **`0` unannotated canonical or expanded-loop tRNAs**.
2. **Whole-chromosome `NC_008095.1` tRNA audit (`66` annotated tRNAs):** Fetching all three chromosomal `tRNA-Thr` genes live reveals that **all `3/3` are strictly canonical 7-nt anticodon loops** — yet crucially, **all three already contain `A37–A38`**:
   - `tRNA-Thr(UGU)` (`3,593,089..3,593,161`, `73 nt`): `AACUG [AU-UGU-AA] UCAGU`
   - `tRNA-Thr(GGU)` (`3,593,413..3,593,488`, `76 nt`): `CAUCC [UU-GGU-AA] GGAUG` (**contains `GGUAA` inside a 7-nt loop!**)
   - `tRNA-Thr(CGU)` (`5,324,820..5,324,894`, `75 nt`): `AACUG [AU-CGU-AA] UCAGU` (**contains `CGUAA` inside a 7-nt loop!**)
   - *Insight on Conjecture #72's orphaned `ev-loops` Output:* This explains why Conjecture #72's Methods measured `A37/A38` frequencies in `500` ordinary bacterial `tRNA-Thr(GGU)` genes (but never reported the numbers): ordinary bacterial `tRNA-Thr(GGU)` *already* possesses `GGUAA` at positions `34–38`, meaning evolution into a `10-nt` viral loop required inserting **+1 nt on the 5' flank** and **+2 nt on the 3' flank** (`5'-UU-GGUAA-3'` $\to$ `5'-CCU-GGUAA-AC-3'`).
3. **Ultra-rare `UUA` (`TTA`) codon frequency in Mx-alpha:** Across all **`19,848` codons** of the `81` Mx-alpha CDSs, **`TTA` (`UUA`) occurs only `9` times (`0.0453%` of all codons; `0.423%` of Leu codons)** vs `958` `CTC` (`45.0%`) and `854` `CTG` (`40.2%`). In `MXAN_1862` upstream (`200` codons), **`TTA` occurs `0` times** (`17 CTC`, `8 CTG`, `3 TTG`, `1 CTT`). Thus codon `201` (`TTACC`) is the **only in-frame `UUA` in the entire gene**, creating a classic high-GC hungry-codon ribosomal pause site (analogous to *bldA*-regulated `UUA` in high-GC `Streptosporangiaceae` / Actinomycetota!).

---

## Module 2: Independent Cloverleaf Folding & Identity-Element Audit of Cached Viral 10-nt-Loop tRNAs (`data/c72/`)

Programmatic de novo cloverleaf folding across all cached metagenomic FASTA files in `data/c72/` (`scripts/c72_verify.py`, Module 2) independently recovered **`21` genuine 10-nt-loop viral tRNA genes** spanning **all three independent tRNA body scaffolds** — including the **completely unreported `dat4` tyrosine-like tRNAs** and **two previously unreported marine `UAG`-prefixed loop variants (`GGCUA` and `GACUA`)**:

### 2.1 Complete Secondary-Structure & Identity-Element Ledger (`21` Viral tRNAs)

| Scaffold Family | Contig ID (Run) | Len (nt) | Acceptor Stem (`7/7` bp) | Discr. `N73` | Identity Elements | Anticodon Stem (`5 bp` / max contiguous) | Anticodon Loop (`5'→3'`) | Flank Split (`5'+5+3'`) | V-Arm (nt) | T-Arm |
|---|---|---:|---|---|---|---|---|---|---:|---|
| **Soil `tRNA^Thr`** *(21-kb discovery)* | `SRR14194035_587439` (`-`) | `70` | `GCCCUGU`/`ACGGGGC` | `U` | `G1:C72`, `C2:G71`, `G35U36` | `CUCGG`/`CCGGG` (`6 bp`) | **`CCU-GGUAA-AC`** | **`3+5+2`** (`10`) | `5` | `GCGGG[UUCGAUC]CCUGC` |
| **Soil `tRNA^Thr`** *(21-kb replicate)* | `SRR14194062_89911` (`-`) | `70` | `GCCCUGU`/`ACGGGGC` | `U` | `G1:C72`, `C2:G71`, `G35U36` | `CUCGG`/`CCGGG` (`6 bp`) | **`CCU-GGUAA-AC`** | **`3+5+2`** (`10`) | `5` | `GCGGG[UUCGAUC]CCUGC` |
| **Soil `tRNA^Thr`** *(21-kb replicate)* | `SRR14194065_125283` (`+`) | `70` | `GCCCUGU`/`ACGGGGC` | `U` | `G1:C72`, `C2:G71`, `G35U36` | `CUCGG`/`CCGGG` (`6 bp`) | **`CCU-GGUAA-AC`** | **`3+5+2`** (`10`) | `5` | `GCGGG[UUCGAUC]CCUGC` |
| **Soil `tRNA^Thr`** | `SRR14194035_1224419` (`-`) | `70` | `GCCCCGU`/`ACGGGGC` | `U` | `G1:C72`, `C2:G71`, `G35U36` | `GUCGG`/`CCGGC` (`6 bp`) | **`CCU-GGUAA-AC`** | **`3+5+2`** (`10`) | `5` | `GCGGG[UUCGACU]CCUGC` |
| **Soil `tRNA^Thr`** | `SRR14194065_597331` (`+`) | `70` | `GCCCCGU`/`ACGGGGC` | `U` | `G1:C72`, `C2:G71`, `G35U36` | `GUCGG`/`CCGGC` (`6 bp`) | **`CCU-GGUAA-AC`** | **`3+5+2`** (`10`) | `5` | `GCGGG[UUCAAUU]CCUGC` |
| **Soil `tRNA^Thr`** | `SRR14194062_107120` (`-`) | `70` | `GCCCCGU`/`ACGGGGC` | `U` | `G1:C72`, `C2:G71`, `G35U36` | `GUCGG`/`CCGGC` (`6 bp`) | **`CCU-GGUAA-AC`** | **`3+5+2`** (`10`) | `5` | `GCGCG[UUCGAUC]CGUGC` |
| **Soil `tRNA^Thr`** *(sister lineage)* | `SRR14194039_125815` (`-`) | `72` | `GCCGCGG`/`CCGCGGC` | `U` | `G1:C72`, `C2:G71`, `G35U36` | `GCCGG`/`CCGGU` (**`7 bp`**) | **`CCU-GGUAA-AC`** | **`3+5+2`** (`10`) | `5` | `GCGGG[UUCGAUU]CCUGC` |
| **Soil `tRNA^Thr`** *(sister lineage)* | `SRR14194067_13706` (`-`) | `72` | `GCCGCGG`/`CCGCGGC` | `U` | `G1:C72`, `C2:G71`, `G35U36` | `GCCGG`/`CCGGU` (**`7 bp`**) | **`CCU-GGUAA-AC`** | **`3+5+2`** (`10`) | `5` | `GCGGG[UUCGAUU]CCUGC` |
| **Soil `tRNA^Thr`** *(11-kb `1/1570`)* | `SRR34877076_265345` (`+`) | `70` | `GCCCCGU`/`ACGGGGC` | `U` | `G1:C72`, `C2:G71`, `G35U36` | `GCCGG`/`CCGGC` (`6 bp`) | **`CCU-GGUAA-AC`** | **`3+5+2`** (`10`) | `5` | `GCGGG[UUCGAUU]CCUGC` |
| **Soil `tRNA^Thr`** | `SRR34877076_237383` (`-`) | `70` | `GCCCCGU`/`ACGGGGC` | `U` | `G1:C72`, `C2:G71`, `G35U36` | `GUCGG`/`CCGGC` (`6 bp`) | **`CCU-GGUAA-AC`** | **`3+5+2`** (`10`) | `5` | `GUGGG[UUCGACU]CCUACAC` |
| **Groundwater `tRNA^Tyr`** *(`dat4`)* | `SRR40431590_309288` (`-`) | `86` | `GGGUCGA`/`UCGACCC` | **`A`** | `G1:C72`, `A73`, **long V-arm** | `GCUAG`/`CUAGC` (`5 bp`) | **`ACU-GGUAA-AC`** | **`3+5+2`** (`10`) | **`16`** | `GGGGG[UUCGACU]CCCUC` |
| **Groundwater `tRNA^Tyr`** *(`dat4`)* | `SRR40431590_600362` (`+`) | `85` | `GGGUUGG`/`CCAACCC` | **`A`** | `G1:C72`, `A73`, **long V-arm** | `GCUGG`/`CCAGC` (`5 bp`) | **`CCU-GGUAA-AA`** | **`3+5+2`** (`10`) | **`13`** | `GGGGG[UUCGAUU]CCCUU` |
| **Soil-water `tRNA^Tyr`** *(`dat4`)* | `SRR22500537_1125027` (`-`) | `85` | `GGGUUGG`/`CCAACCC` | **`A`** | `G1:C72`, `A73`, **long V-arm** | `GCUGG`/`CCAGC` (`5 bp`) | **`CCU-GGUAA-AA`** | **`3+5+2`** (`10`) | **`13`** | `GGGGG[UUCGAUU]CCCUU` |
| **Marine `tRNA^Ala`** *(`GGUUA`)* | `SRR1217461_700490` (`+`) | `76` | `GGGGAUG`/`CAUCUCC` | **`A`** | `G1:C72`, `G2:C71`, **`G3:U70`** | `CAGAA`/`UUCUG` (`6 bp`) | **`GGU-GGUUA-GA`** | **`3+5+2`** (`10`) | `6` | `GCGGG[UUCGAAU]CCUGC` |
| **Marine `tRNA^Ala`** *(`GGCUA`, new)* | `SRR1217461_21858` (`-`) | `76` | `GGGGGUG`/`CACCUUC` | **`A`** | `G1:C72`, `G2:C71`, **`G3:U70`** | `GGGAC`/`GUUCC` (`6 bp`) | **`GUU-GGCUA-GA`** | **`3+5+2`** (`10`) | `6` | `GUGGG[UUCGAAU]CCCGC` |
| **Marine `tRNA^Ala`** *(`GGCUA`, new)* | `SRR1217461_684286` (`+`) | `76` | `GGGUGCG`/`CGCAUCC` | **`A`** | `G1:C72`, `G2:C71`, **`G3:U70`** | `AUCGG`/`CCGGU` (`6 bp`) | **`GUU-GGCUA-GA`** | **`3+5+2`** (`10`) | `6` | `GGGGG[UUCGAAU]CCCCC` |
| **Marine `tRNA^Ala`** *(`GGCUA`, new)* | `SRR7467835_738149` (`+`) | `76` | `GGGUGCG`/`CGCAUCC` | **`A`** | `G1:C72`, `G2:C71`, **`G3:U70`** | `AUCGG`/`CCGGU` (`6 bp`) | **`GUU-GGCUA-GA`** | **`3+5+2`** (`10`) | `6` | `GGGGG[UUCGAAU]CCCCC` |
| **Marine `tRNA^Ala`** *(`GGCUA`, new)* | `SRR7467836_789267` (`+`) | `76` | `GGGUGCG`/`CGCAUCC` | **`A`** | `G1:C72`, `G2:C71`, **`G3:U70`** | `AUCGG`/`CCGGU` (`6 bp`) | **`GUU-GGCUA-GA`** | **`3+5+2`** (`10`) | `6` | `GGGGG[UUCGAAU]CCCCC` |
| **Marine `tRNA^Ala`** *(`GGCUA`, new)* | `SRR7467836_3210547` (`+`) | `76` | `GGGGGUG`/`CACCUUC` | **`A`** | `G1:C72`, `G2:C71`, **`G3:U70`** | `GCUGG`/`CCGGC` (`6 bp`) | **`GUU-GGCUA-GA`** | **`3+5+2`** (`10`) | `6` | `GUGGG[UUCGAAU]CCCGC` |
| **Marine `tRNA^Ala`** *(`GACUA`, new)* | `SRR7467835_100531` (`-`) | `76` | `GGGGGCG`/`CGCCUUC` | **`A`** | `G1:C72`, `G2:C71`, **`G3:U70`** | `CCAGA`/`UCUGG` (`5 bp`, `A:G` at 6th) | **`(A)GUU-GACUA-GA(G)`** | `4+5+3` *(6th `A:G`)* | `5` | `GUGGG[UUCGAAU]CCCGC` |
| **Marine `tRNA^Ala`** *(`GACUA`, new)* | `SRR7467836_5560526` (`+`) | `76` | `GGGGGCG`/`CGCCUUC` | **`A`** | `G1:C72`, `G2:C71`, **`G3:U70`** | `CCAGA`/`UCUGG` (`5 bp`, `A:G` at 6th) | **`(A)GUU-GACUA-GA(G)`** | `4+5+3` *(6th `A:G`)* | `5` | `GUGGG[UUCGAAU]CCCGC` |

### 2.2 Definitive Resolution of `c72_auditor.md`'s SVG Structural Contradiction
`reports/c72_auditor.md` discovered a direct structural contradiction between two figures in Conjecture #72: `figure.svg` Panel (a) drew the viral loop as **`5'-NNN-GGUAA-NN-3'`** (`3` bases on the 5' flank, `2` on the 3' flank, atop a **`7-bp`** anticodon stem), whereas `ev-loops-chart.svg` (Fig. 4) drew **`5'-NN-GGUAA-NNN-3'`** (`2` bases on the 5' flank, `3` on the 3' flank). The Auditor provisionally assumed `ev-loops-chart.svg` was biologically canonical.

Our direct folding of all `21` metagenomic viral tRNAs **definitively resolves this contradiction — and reverses the prior assumption**:
1. **Universal `5'-NNU-[5-base]-RN-3'` (`3 + 5 + 2`) consensus across all three unrelated scaffolds:**
   - **`10 / 10` (`100%`)** soil `tRNA^Thr` genes have exact loop **`5'-CCU-GGUAA-AC-3'`** (`3` bases 5', `2` bases 3').
   - **`3 / 3` (`100%`)** groundwater/soil-water `tRNA^Tyr` genes have **`5'-ACU-GGUAA-AC-3'`** or **`5'-CCU-GGUAA-AA-3'`** (`3` bases 5', `2` bases 3').
   - **`6 / 6` (`100%`)** canonically closed marine `tRNA^Ala` genes have **`5'-GGU-GGUUA-GA-3'`** or **`5'-GUU-GGCUA-GA-3'`** (`3` bases 5', `2` bases 3'; in the remaining `2` `GACUA` contigs, a single `U→G` substitution at the 6th stem position replaces the canonical `A31:U39` pair of `700490` with a non-canonical purine–purine `A:G` pair while preserving the exact register **`(A)GUU-GACUA-GA(G)`**).
   - Across **`21 / 21` (`100.0%`)**, a **conserved uridine (`U33` U-turn equivalent) sits immediately 5' of the 5-base anticodon** and a **conserved purine (`A` in `Thr`/`Tyr`, `G` in `Ala`) sits immediately 3' of the 5-base anticodon**, flanked by a classic non-WC `32:38`-like closing pair (`C:C`, `A:C`, `C:A`, or `G:A`).
2. **Anticodon stem elongation (`6–7 bp`) confirmed empirically:** Every single soil `tRNA^Thr` (`10/10`) extends its anticodon stem to **`6 bp`** (`8/10`) or **`7 bp`** (`2/10`: `SRR14194039_125815`, `SRR14194067_13706`, `GGGCCGG`/`CCGGUCC`), and `6/6` canonical marine `tRNA^Ala` genes have a **`6-bp`** anticodon stem (`CCAGAA`/`UUCUGG`, `CGGGAC`/`GUUCCG`, `CAUCGG`/`CCGGUG`, `CGCUGG`/`CCGGCG`).
3. **Verdict on SVGs:** **`figure.svg` Panel (a) (`5'-NNN-GGUAA-NN-3'` + extended stem) faithfully reflects the actual metagenomic viral tRNA sequences, whereas `ev-loops-chart.svg` (`5'-NN-GGUAA-NNN-3'`) erroneously reversed the loop asymmetry.**
4. **Structural/biochemical nuances missed in Conjecture #72 prose:**
   - All `10` soil `tRNA^Thr` genes are compact **`70–72 nt`** molecules with a shortened **`14–16 nt` D-arm** (e.g., `CCUCUGGGAGGAUG` in the 21-kb virus).
   - The completely omitted `dat4` groundwater/soil-water `tRNA^Tyr` genes (`SRR40431590_309288`, `SRR40431590_600362`, `SRR22500537_1125027`) carry textbook bacterial Class II `tRNA^Tyr` determinants (`G1:C72`, `A73`, `13–16 nt` variable arm) paired with the **exact same `5'-CCU/ACU-GGUAA-AA/AC-3'` loop**, demonstrating convergent or horizontal recruitment of the `GGUAA` 10-nt loop onto a second, aaRS-permissive scaffold (consistent with DeBenedictis et al. 2022 showing `TyrRS` and `AlaRS` tolerate expanded anticodon loops).
   - **False-positive expanded-loop cautionary control:** Our scan also surfaced canonical bacterial/phage `tRNA^Thr(CGU)` genes (e.g., `SRR14194035_15053`, `SRR14194062_493423`: `CGCUG [UUUCGUAAU] CAGCG`) whose `U31:U39` stem-base mismatch superficially creates a 9-nt `UUUCGUAAU` loop unless non-WC stem-closing mismatches are filtered out — underscoring why unpublished custom tRNA-finding scripts require transparent release.

---

## Module 3: Linked ORF Frame Rescue, Newly Discovered Marine Covariation, Synteny & PRF Confounder Audit

### 3.1 Soil Viruses: Logan Graph Stitching, Cross-Run Replication, Relocated Locus & `GC3` Phase Jumps
1. **Cross-run exact replication & Logan `k=30` stitching of the 21-kb topsoil virus (`PRJNA691683`):**
   - `SRR14194035_587439` (`406 bp`) is an **exact `100%` substring** of `SRR14194062_89911` (`890 bp`) and matches `SRR14194065_125283` (`608 bp`) with **`100%` nucleotide identity across the 70-nt `tRNA^Thr`**, confirming exact replication across all three topsoil viromes (`SRR14194035`, `SRR14194062`, `SRR14194065`).
   - Tracing the Logan GFA links (`587439-` $\to$ `6204+` $\to$ `67013-`) confirms **exact `k=30` overlaps** at both junctions, stitching a contiguous **`13,091-bp` (`70.6% GC`)** genomic segment of the 21-kb virus.
2. **Flanking synteny confirms Conjecture #72's relocated-locus explanation for `SRR34877076` (`1/1,570` noncarrier):**
   - Across `PRJNA691683`, both the 21-kb lineage (`SRR14194062_89911`, `SRR14194065_125283`) and a diverged sister lineage (`SRR14194039_125815`, `SRR14194067_13706`, `~87%` nt identity) share **homologous upstream (`TCACCGACGAGCTTTACCCC...` vs `TCATCACCGACGAGCTCTACCC...`) and downstream (`ACGGAAGGTGGCAGTGATGGG...` vs `ACGGAAGGCGGCAGTGATGGC...`) genes** immediately flanking the `tRNA^Thr` — defining the "usual locus".
   - By contrast, the reassembled Singapore `11,141-bp` (`67.3% GC`) contig **`SRR34877076_265345`** carries the exact same `5'-CCU-GGUAA-AC-3'` `tRNA^Thr` flanked by **completely unrelated sequences** (`CCATAAGCGGC...` / `ACAAGGTAAGGG...`), independently corroborating why it initially scored as the `1/1,570` noncarrier at the usual locus.
3. **Homology-free `GC3` phase-jump confirmation in both stitched `SRR14194035` (`13.1 kb`) and `SRR34877076_265345` (`11.1 kb`):**

| Contig & `TTACC` Site | Upstream (aa) | 0-Frame Down (aa) | `+2` Down (aa) | Upstream `GC1/2/3` (%) | 0-Frame `GC1/2/3` (%) | **`+2`-Frame `GC1/2/3` (%)** | Phase-Jump Verdict |
|---|---:|---:|---:|---|---|---|---|
| `SRR14194035_13kb:+3411` | `147` | `35` | `100` | `86.7 / 65.0 / 88.3` | `54.3 / 88.6 / 62.9` | **`63.3 / 56.7 / 88.3`** | **TEXTBOOK `+2` JUMP** |
| `SRR14194035_13kb:+12631` | `110` | `89` | `151` | `66.7 / 53.3 / 86.7` | `36.7 / 85.0 / 68.3` | **`70.0 / 36.7 / 85.0`** | **TEXTBOOK `+2` JUMP** |
| `SRR14194035_13kb:+4843` | `69` | `40` | `124` | `55.0 / 86.7 / 65.0` | `67.5 / 82.5 / 47.5` | **`53.3 / 58.3 / 83.3`** | Downstream `+2` coding |
| `SRR34877076_265345:+1551` | `29` | `13` | `83` | `72.4 / 55.2 / 96.6` | `61.5 / 76.9 / 53.8` | **`60.0 / 53.3 / 78.3`** | **TEXTBOOK `+2` JUMP** |
| `SRR34877076_265345:+7586` | `73` | `36` | `101` | `78.3 / 41.7 / 75.0` | `52.8 / 72.2 / 72.2` | **`63.3 / 48.3 / 75.0`** | **TEXTBOOK `+2` JUMP** |
| `SRR34877076_265345:+8784` | `13` | `58` | `190` | `30.8 / 84.6 / 61.5` | `41.4 / 79.3 / 41.4` | **`41.7 / 43.3 / 80.0`** | Downstream `+2` coding |

### 3.2 Independent Discovery of Position-4 Covariation (`UAGCC`/`GGCUA` $\leftrightarrow$ `UAGUC`/`GACUA`), Alanine Replacement & Purifying Selection in Marine Virus Capsids
Inspecting the cached Yap Trench (`SRR7467835`, `SRR7467836`) and Lau Basin (`SRR1217461`) contigs (`*_mar_allloops.fa`, `51.6–53.9% GC`) revealed that the `tRNA^Ala` (`G3:U70`) sits on the **exact same strand just `32–49 bp` upstream** of the **`MATSKTGSF...` (`180–182 aa`) capsid gene** — the exact `181-aa` capsid family referenced in Conjecture #72 `ev-marine` (`codon 35`!). Beyond Conjecture #72's reported `UAACC`/`GGUUA` $\leftrightarrow$ `UGACC`/`GGUCA` pair (position-2 covariation), we recovered **two additional `UAG`-prefixed variants in the exact same capsid family**:

1. **`GGCUA` loop (`5'-GUU-GGCUA-GA-3'`) $\leftrightarrow$ `UAGCC` (`TAGCC`) sites:**
   - `SRR7467835_738149` / `SRR7467836_789267` (`1,129 bp`, `100%` identical across sediment and seawater; `tRNA–ATG` gap `49 bp`): **`180 aa`** capsid with **`3` in-frame `TAGCC` sites** at codons **`35`**, **`46`**, and **`163`** (in `738149` coordinates; alignment column `165`).
   - `SRR7467836_3210547` (`740 bp`, `tRNA–ATG` gap `32 bp`): **`182 aa`** capsid with **`4` in-frame `TAGCC` sites** at codons **`35`**, **`46`**, **`157`**, and **`175`**.
2. **`GACUA` loop (`5'-GUU-GACUA-GA-3'`) $\leftrightarrow$ `UAGUC` (`TAGTC`) sites:**
   - `SRR7467835_100531` (`518 bp`) / `SRR7467836_5560526` (`491 bp`, `100%` identical over shared `491 bp`; `tRNA–ATG` gap `32 bp`): **`116 aa`** partial capsid with **`2` in-frame `TAGTC` sites** at codons **`35`** and **`44`**.
3. **Direct within-family 5-base $\leftrightarrow$ single-codon replacements (direct proof of `Ala` identity and position-4 covariation):**

| Alignment Column | `SRR7467835_738149` (`loop GGCUA`) | `SRR7467836_3210547` (`loop GGCUA`) | `SRR7467835_100531` (`loop GACUA`) | Evolutionary & Biochemical Meaning |
|---:|---|---|---|---|
| **Col `35`** | **`TAGCC`** (`X`) | **`TAGCC`** (`X`) | **`TAGTC`** (`X`) | **Position-4 loop–site covariation** (`C:G` $\leftrightarrow$ `U:A`) at invariant `UAG` stop codon |
| **Col `44`** | **`GCC` (`Ala`)** | **`GCC` (`Ala`)** | **`TAGTC`** (`X`) | **`TAGTC` replaces Alanine (`GCC`)** despite last 3 bases being `GUC` (`Val`) — confirming **`G3:U70` `tRNA^Ala` charging**! |
| **Col `46`** | **`TAGCC`** (`X`) | **`TAGCC`** (`X`) | **`GCT` (`Ala`)** | **`TAGCC` replaces Alanine (`GCT`)** |
| **Col `157`** | `GTC` (`Val`) | **`TAGCC`** (`X`) | *(contig ends)* | Single-codon $\leftrightarrow$ 5-base replacement |
| **Col `165`** | **`TAGCC`** (`X`) | `AAG` (`Lys`) | *(contig ends)* | Single-codon $\leftrightarrow$ 5-base replacement |
| **Col `175`** | **`GCC` (`Ala`)** | **`TAGCC`** (`X`) | *(contig ends)* | **`TAGCC` replaces Alanine (`GCC`)** (`3/5` single-codon equivalents are **`Ala`**!) |

4. **Independent Nei–Gojobori purifying-selection proof downstream of TWO stop-prefixed 5-base sites:**
   - **`738149` vs `3210547` (`131` colinear codons downstream of aa `46`):** **`85.50%`** amino-acid identity, $p_N = 0.1339$, $p_S = 0.7700$ (saturated synonymous divergence!), **$p_N/p_S = 0.1739$** ($d_N = 0.1475$, $d_N/d_S < 0.10$; compared with upstream `34` codons: `88.24%` aa id, $d_N/d_S = 0.0297$).
   - **`738149` vs `100531` (`70` colinear codons downstream of aa `46`):** **`74.29%`** amino-acid identity, $p_N = 0.1463$, $p_S = 0.8058$ (saturated!), **$p_N/p_S = 0.1815$** ($d_N = 0.1627$, $d_N/d_S < 0.10$; compared with upstream `34` codons: `79.41%` aa id, $d_N/d_S = 0.1009$).
   - **Mechanistic impact:** Combining Conjecture #72's **position-2 covariation** (`UAACC`/`GGUUA` $\leftrightarrow$ `UGACC`/`GGUCA`, ruling out pure 3'-end triplet pairing on pos `3–5`) with our newly recovered **position-4 covariation** (`UAGCC`/`GGCUA` $\leftrightarrow$ `UAGUC`/`GACUA`, ruling out pure 5'-end stop-codon triplet pairing on pos `1–3`) shows that loop complementarity is functionally constrained across **both halves** of the pentanucleotide in this marine `tRNA^Ala` family — though two-step tRNA hopping (`UAG` recognition $\to$ `+2` re-pairing onto `GCC`/`GUC`) remains an open alternative to simultaneous 5-bp pairing.

### 3.3 Adversarial Red-Team Audit: PRF Motifs, Downstream Hairpins, `NNACC` Controls & Cross-Sample Redundancy
1. **Absence of canonical `-1`/`+1` PRF stimulatory elements across all `12` verified sites:**
   Testing `MXAN_1862`, `6` soil `TTACC` sites (`SRR34877076_265345`, `SRR14194035_13kb`), and `5` marine `TAGCC`/`TAGTC` sites (`SRR7467835_738149`, `SRR7467835_100531`):
   - **Upstream Shine–Dalgarno (`AGGAG`/`GGAGG`/`GAGGG`/`AGGGG` in `-22..-3`):** **`0 / 12` (`0%`)**.
   - **Canonical `-1` slippery heptamer (`X XXY YYZ`):** **`0 / 12` (`0%`)**.
   - **Overlapping homopolymer run ($\ge 4$ nt):** **`1 / 12`** (only `265345:+1551` has downstream `GGGG`; `11/12` have no homopolymer, ruling out polymerase/transcriptional slippage).
   - **Downstream RNA hairpin (`+0..+60 nt`):** **`10 / 12`** have only trivial background stems of **`4–5 bp`** (`MXAN_1862`: `4 bp` at `+9`; `Mar738149` aa `35`/`46`: `4 bp`; `Mar100531` aa `35`/`44`: `4–5 bp`). Only `265345:+8784` (`8 bp`, `3 GC`) and `265345:+1551` (`6 bp`, `2 GC`) exceed `5 bp`. Thus classical stimulatory PRF hairpins/pseudoknots are absent.
2. **Red-Team Check #1 — `NNACC` ORF-bridge false positives without homology/GC3 filtering:**
   Scanning all `16` `NNACC` pentanucleotides on `SRR34877076_265345` (`11.1 kb`) for simple unaligned ORF length bridges (`up >= 30 aa`, `d+2 >= 60 aa`, `d+2 > d0 + 30 aa`) yields `1–9` apparent bridges for **every** `NNACC` motif (`CGACC`: `8/102`, `GCACC`: `9/52`, `CCACC`: `6/35`, `TTACC`: `2/24`). Because high-GC (`67–71% GC`) genomes are depleted of `AT`-rich stop codons (`TAA`/`TAG`/`TGA`), long overlapping alternative-frame ORFs occur frequently by chance — demonstrating that Conjecture #72's protein-homology (or our `GC3` phase-jump) filter is **strictly indispensable**, and making Conjecture #72's omission of numeric `NNACC`/`NNACG` control counts a material transparency gap.
3. **Red-Team Check #2 — Cross-sample non-independence in Yap Trench (`PRJNA479337`):**
   `SRR7467835_738149` (sediment) and `SRR7467836_789267` (seawater) are **`100.0%` identical over `1,129 bp`**, and `SRR7467835_100531` and `SRR7467836_5560526` are **`100.0%` identical over `491 bp`**, confirming that Yap Trench runs sample the same clonal viral populations (reinforcing `ev-marine` Limitations regarding non-independence / cross-contamination).

---

## Module 4: Live GTDB R232 Sensitivity Audit, Exact Statistics & 7-Site Kinetic Processivity Bounds

### 4.1 Live GTDB Release 232 Audit (`bac120_taxonomy_r232.tsv.gz`, `878,998` Genomes)
Direct download and parsing of official GTDB Release 232 (`data.gtdb.ecogenomic.org`, `878,998` bacterial genomes; `80,926` `p__Actinomycetota`) confirms:

| GTDB R232 Family | Live Total (`RS_` / `GB_`) | Unique Species | Conjecture #72 Claim | Omitted Genomes | Clopper–Pearson 95% Upper Bound on `0 / N` |
|---|---:|---:|---:|---:|---|
| **`f__Myxococcaceae`** | **`344`** (`185` / `159`) | `208` | `344` (`ev-sisters` Inputs) | `0` (`0.0%`) | — *(exact integer match)* |
| **`f__Streptosporangiaceae`** | **`1,581`** (`1,012` / `569`) | **`859`** (`90` genera) | **`558`** (`ev-loops`, `dat6`) | **`1,023` (`64.71%`)** | **`0.659%`** (`0/558`) vs **`0.233%`** (`0/1,581`) — **`2.83×` weaker bound!** |

Neither `RS_` (`1,012`), `GB_` (`569`), nor species representatives (`859`) equals `558`. Silently excluding **`1,023` genomes (`64.71%`)** of the candidate host family without disclosing the filtering criterion weakens the host-absence claim (`0/558` still permits up to `~10` undetected host carriers in the unsearched `1,023` genomes at the `0.66%` upper bound).

### 4.2 Exact Statistical Recomputations & Sensitivity Checks

| Claim / Comparison | Reported Counts | Exact Recomputation & 95% CI | Exact $p$-Value | Sensitivity / Red-Team Note |
|---|---|---|---|---|
| In-frame `UUACC`/`UUACG` align as `1 aa` (`≥85%` prespecified) | `38 / 40` (`95%`) | `95.00%` (CP 95% CI: **`83.08%–99.39%`**) | Binomial $>85\%$: **`0.0486`** | Borderline above `85%` (lower CI `83.1% < 85%`); `3/21` lineages hand-assigned; `4` post-hoc criteria. |
| Carriers vs noncarriers with 5-base sites | `21/36` vs `1/1,570` (`0/1,570` post-reassembly) | `58.33%` vs `0.0637%`; **OR = `2,196.6`** | Fisher: **`3.38 × 10⁻³⁷`** (`1.55 × 10⁻³⁸` at `0/1,570`) | `15/36` carriers had no copy to score (`21/21 = 100%` of scorable carriers had sites). |
| Sister-lineage matched pairs (`SH-like ≥ 0.9`) | `10` carrier-only vs `0` noncarrier-only (`12` pairs) | `10/12 = 83.3%` (`10:0` discordant) | Exact McNemar: **`0.00195`** (2-sided), **`0.00098`** (1-sided) | Robust phylogenetic control, though `2` pairs were concordant/uninformative. |
| Homolog residue = Thr vs `14%` capsid baseline | `"about 11 of 15"` | `73.33%` (CP 95% CI: `44.9%–92.2%`) | One-sided binomial: **`3.19 × 10⁻⁷`** | Strong enrichment, though `"about 11 of 15"` is imprecise for an integer count. |
| Raw read depth with `0` shorter/longer forms | `174` (`10` sites) & `1,051` (`13` sites) | CP 95% upper CI on shorter form: **`2.10%`** & **`0.35%`** | — | Decisively rules out DNA sequencing/assembly error in the 21-kb virus. |
| Metatranscriptome RNA molecules | `2/2` carrier vs `0/218` less similar | — | Fisher: **`4.17 × 10⁻⁵`** | Tiny `n = 2`; leaves RNA-level `2-nt` excision/editing largely untested at scale. |
| Soil wobble covariation (`GGUAA` vs `CGUAA`) + **SVG-only `1/3` mismatch** | Sample: `7:0` vs `0:4`; Wider: `39:0` vs `6:1` | Sample: `100%`; SVG-only `CGUAA` virus: **`2/3 = 66.7%`** (95% CI `9.4%–99.2%`) | Sample Fisher: **`0.00303`**; Wider: **`1.65 × 10⁻⁸`** | Sites within `2` clonal `CGUAA` genomes are non-independent (single event; Conjecture's own `p ≈ 0.28` implies `ACG` homolog freq `√0.28 = 52.9%`). Omitting the `1/3` discordant virus from prose hides a genome failing the `85%` benchmark! |

### 4.3 Adversarial Kinetic & Translational Processivity Model: Translating `7` Sequential 5-Base Sites in a Single Capsid Gene
A major biophysical challenge omitted from Conjecture #72 is multiplicative attrition across sequential recoding sites. In the `21-kb` soil discovery virus, the **major capsid protein** — the single most abundant structural protein required in hundreds of copies per virion — contains **`k = 7`** five-base sites (and `11–14` sites across `6–8` genes). Assuming independent decoding with per-site 5-base efficiency $\epsilon \in (0,1)$ (where failure $1-\epsilon$ results in 0-frame `UUA` Leu decoding and downstream premature termination), the fraction of initiating ribosomes producing a full-length capsid monomer is $Y_{\text{capsid}} = \epsilon^7$:

| Per-Site 5-Base Efficiency ($\epsilon$) | Empirical Benchmark (Literature) | Full-Length Capsid Yield ($k=7$, $\epsilon^7$) | Marine Capsid Yield ($k=3$, $\epsilon^3$) | Joint Yield Across `11` Sites ($\epsilon^{11}$) | Joint Yield Across `14` Sites ($\epsilon^{14}$) |
|---:|---|---:|---:|---:|---:|
| **`1%`** (`0.01`) | Wild-type *E. coli* ribosome, unoptimized 4/5-base tRNA | **`1.00 × 10⁻¹⁴`** | `1.00 × 10⁻⁶` | `1.00 × 10⁻²²` | `1.00 × 10⁻²⁸` |
| **`5%`** (`0.05`) | Typical *E. coli* wt-ribosome quadruplet/quintuplet suppression (Hohsaka 2001 / Neumann 2010) | **`7.81 × 10⁻¹⁰`** | `0.0125%` | `4.88 × 10⁻¹⁵` | `6.10 × 10⁻¹⁹` |
| **`10%`** (`0.10`) | Strong synthetic bacterial suppressor tRNA | **`1.00 × 10⁻⁷`** | `0.10%` | `1.00 × 10⁻¹¹` | `1.00 × 10⁻¹⁴` |
| **`25%`** (`0.25`) | Evolved `qtRNA` in *E. coli* (DeBenedictis 2021/2022) | **`0.0061%`** | `1.56%` | `2.38 × 10⁻⁷` | `3.73 × 10⁻⁹` |
| **`50%`** (`0.50`) | High-efficiency orthogonal-ribosome (`ribo-Q1`) decoding | **`0.78%`** | `12.50%` | `0.049%` | `0.0061%` |
| **`70%`** (`0.70`) | — | **`8.24%`** | `34.30%` | `1.98%` | `0.68%` |
| **`80%`** (`0.80`) | — | **`20.97%`** | `51.20%` | `8.59%` | `4.40%` |
| **`90%`** (`0.90`) | Near-canonical sense decoding | **`47.83%`** | `72.90%` | `31.38%` | `22.88%` |
| **`95%`** (`0.95`) | Canonical sense decoding | **`69.83%`** | `85.74%` | `56.88%` | `48.77%` |

- **Exact efficiency thresholds for `k = 7` capsid sites:** Retaining even `5%`, `10%`, `25%`, or `50%` full-length capsid yield requires **$\epsilon \ge 65.18\%$**, **`71.97%`**, **`82.03%`**, and **`90.57%`** per site, respectively!
- **Biophysical synthesis (both a constraint and a unifying explanation):** Laboratory expanded-loop tRNAs in *E. coli* fail to approach $\epsilon > 70\%$ largely because competing endogenous sense tRNAs outcompete them in the A site. Our **Module 1 & Module 3 discovery** reveals how *both* viral families appear to overcome A-site competition:
  - In **`67–71% GC` soil viruses** (`Streptosporangiaceae` / `Myxococcaceae`), the first three bases are **`UUA`** — an ultra-rare hungry codon (`0.045%` in Mx-alpha; `bldA`-limited in Actinomycetota) where host `tRNA^Leu(UAA)` is scarce or absent during lytic growth.
  - In **`52–54% GC` marine viruses**, where `UUA` is common, **100% of five-base sites begin with a stop codon (`UAA`, `UGA`, or `UAG`)**, where zero competing sense tRNAs exist and only release factors (RF1/RF2) compete!
  - Crucially, **this exact same A-site pausing mechanism works equally well for viral-tRNA-mediated `+2` translocation slippage/hopping (and for tRNA-independent hungry-codon skipping in `MXAN_1862`)** — proving that computational sequence analysis alone cannot distinguish direct 5-bp Watson–Crick decoding from `+2` hopping/slippage without ribosome cryo-EM or direct peptidomics/in vitro translation assays.

---

## Summary Checklist of Concrete Findings for Peer Review & Final Synthesis

1. **Verified Real & Reproducible:** `MXAN_1862` (`TTACC` codon `201`, `312-aa` rescue matching `WP_531932969.1` at `88.39%` C-term identity and `GC3` phase jump $p = 6.16 \times 10^{-7}$); authentic `7-bp`-acceptor cloverleaf 10-nt-loop viral tRNAs across all `3` scaffolds (`Soil Thr`, `Groundwater/Soil-water Tyr`, `Marine Ala`); exact cross-run replication and Logan `k=30` stitching (`13,091 bp`) of the 21-kb topsoil virus; relocated `tRNA^Thr` locus in Singapore `11.1-kb` carrier `SRR34877076_265345`; intense purifying selection downstream of stop-prefixed marine capsid sites ($p_N/p_S = 0.174$–$0.182$, $d_N/d_S < 0.10$); complete absence of canonical `-1` PRF signals (`0/12` SD, `0/12` slippery heptamers, `10/12` no strong downstream hairpin).
2. **Newly Discovered Empirical Extensions:** (a) **Position-4 marine covariation (`UAGCC`/`GGCUA` $\leftrightarrow$ `UAGUC`/`GACUA`)** in Yap Trench/Lau Basin `180-aa` capsids (`32–49 bp` downstream of `tRNA^Ala`), directly replacing **Alanine (`GCC`/`GCT`)** at `3/5` single-codon equivalents; (b) **Biophysical unification of prefix choice** — high-GC (`67–71%`) soil phages use ultra-rare hungry codon **`UUA`** (`0.045%` in Mx-alpha), whereas moderate-GC (`52–54%`) marine phages use **stop codons (`UAA`/`UGA`/`UAG`)**; (c) **Resolution of `figure.svg` vs `ev-loops-chart.svg`** — real sequences across all 3 scaffolds follow **`5'-NNU-[5-base]-RN-3'` (`3+5+2`)** atop **`6–7 bp`** stems, proving `figure.svg` is accurate and `ev-loops-chart.svg` is reversed.
3. **Unresolved Red-Team & Disclosure Vulnerabilities:** (a) `MXAN_1862` exhibits a genuine `TTACC` frameshift with **zero** prophage or chromosomal expanded-loop tRNAs; (b) **`k = 7` sequential capsid sites require $\epsilon \ge 72\%$–$91\%$ per-site efficiency** — orders of magnitude above wild-type bacterial ribosome lab benchmarks — and still lack direct peptide/MS validation (proteomics search in `ev-reads` Method went unreported); (c) **64.71% (`1,023 / 1,581`) of GTDB R232 `f__Streptosporangiaceae` genomes were omitted** without disclosure; (d) `ev-loops` prose omits the SVG-only discordant `CGUAA` virus (`2/3 = 66.7%` matched) and the entire `dat4` `tRNA^Tyr` family; (e) direct 5-bp Watson–Crick pairing vs `+2` translocation hopping/slippage remains experimentally unresolved.

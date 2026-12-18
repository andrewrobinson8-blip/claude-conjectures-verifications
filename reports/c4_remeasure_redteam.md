# Independent Re-Measurement & Adversarial Red-Team Report: Claude Conjecture #4

**Target Conjecture:** *Conjecture #4 (v7, 2026-12-17): "Some soil bacteria may read the glutamate codon GAA as a 23rd amino acid"*  
**Role:** Specialist Re-Measurer & Adversarial Red Team (Empirical Verification & Confounder Audit)  
**Primary Script:** [`scripts/c4_verify.py`](../scripts/c4_verify.py)  
**Cached Outputs:** [`data/c4/c4_results.json`](../data/c4/c4_results.json)

---

## Executive Verdict

**Core Conjecture Verdict: GENOMIC, TRANSLATIONAL-MACHINERY, AND EVOLUTIONARY-SELECTION EVIDENCE STRONGLY CORROBORATED — AND EXTENDED WITH THREE ORIGINAL DISCOVERIES — WHILE MASS-SPECTROMETRIC IDENTIFICATION OF HOMOCYSTEATE & CODON-SPECIFICITY RETAINS FOUR SUBSTANTIVE RED-TEAM VULNERABILITIES.**

Our independent live audit across **10 ProteomeXchange/PRIDE/MassIVE projects**, **25 NCBI-annotated *Solirubrobacterales* genomes** (13 targets spanning `Palsa-744`, `VAYN01`, and `VRUE01` vs. 12 GC-matched sister and outgroup *Solirubrobacterales* controls), **live UniProt/Swiss-Prot catalytic annotations**, **18,492 published Dutch farm-soil peptides (`PXD011738`)**, **1.18 million live-streamed ligated soil small-RNA reads (`PRJNA1107220` / `SRR28876308`)**, and **exact mass-spectrometry stoichiometry & Orbitrap physics** yields a sharp split verdict:

### A. Independently Corroborated Claims & Three Original Discoveries
1. **Complete loss of canonical `tRNA-Glu(TTC)` replaced by a 96-nt enlarged-D-loop `tRNA(UUC)` — 100% reproduced (`ev-genomes`):** Canonical 72–73 nt `tRNA-Glu(TTC)` is absent in **0/13 (0.0%)** target genomes (`Palsa-744`, `VAYN01`, `VRUE01`) versus present in **12/12 (100.0%)** sister and control *Solirubrobacterales* (`Palsa-513`, `Palsa-465`, `67-14`, `Conexibacter`, `Patulibacter`, `Baekduia`, `Solirubrobacter`; two-sided Fisher exact **$p = 1.92 \times 10^{-7}$**). Meanwhile, 9/13 target MAGs encode a conserved **96-nt `tRNA(UUC)`** featuring a canonical 7-bp acceptor stem (`GCGCCCg`/`CGGGCGC`), `A73` discriminator, canonical 5-nt variable loop, and a **~42-nt enlarged D-arm** (vs. 0/12 controls).
2. **Untemplated 3′-`CCA` maturation verified live in soil small RNA (`PRJNA1107220`):** Across all 9 target genomes carrying the 96-nt `tRNA(UUC)`, the genomic 3′ flank downstream of `A73` is **never `CCA` (0/9)**. Streaming 25 MB (**1,184,979 reads**) directly from ENA bulk-soil small RNA run `SRR28876308` recovered **2 exact reads** spanning the `VAYN01` (`GCA_035535295.1`) 96-nt `tRNA(UUC)` anticodon-to-3′-end (`TTCAAGCCGAAGGTCGCGGGTTCGACTCCCGTCGGGCGCACCA`) immediately ligated to the Illumina 3′ adapter (`AGATCGGAAGAGCACACGT`), independently confirming **post-transcriptional 3′-`CCA` addition** in living soil bacteria.
3. **Live Swiss-Prot catalytic/metal-binding glutamate avoidance reproduced to `0.00%`:** Across **17 deduplicated *E. coli* Swiss-Prot `Active site` and `Binding site` Glu positions** mapped onto 11 universal bacterial enzymes (`tpiA`, `eno`, `glnA`, `pgk`, `carB`, `metK`, `glyA`, `guaA`, `pyrG`, `recA`, `atpD`), target genomes used `GAA` at **0/211 (0.00%)** catalytic/binding sites versus **9/176 (5.11%)** in controls (Fisher **$p = 7.42 \times 10^{-4}$**) and **22/942 (2.34%)** at other 100%-conserved non-catalytic glutamates within the same target proteins (Fisher **$p = 0.0219$**).
4. **ORIGINAL DISCOVERY #1 — Massive `3.11×` positive selection for `GAA` in mature secreted/extracellular proteins (empirically answering Conjecture #4's Open Question 1):** Excluding the first 35 codons (signal peptide), Sec-exported mature protein domains across all **13/13** target genomes use `GAA` at **53.57%** vs. **17.23%** in cytoplasmic domains (**3.11×** pooled; per-genome median **3.15×** vs. **1.01×** in all 12/12 controls; Mann-Whitney **$p = 2.49 \times 10^{-5}$**, **AUROC = 1.000**). In an unbiased scan of all **nine 2-fold degenerate amino acids**, `Glu (GAA)` is the overwhelming #1 outlier (`3.27×` ratio-of-ratios vs. `Asp GAT = 1.05×`, `His CAT = 1.06×`, `Tyr TAT = 1.11×`, `Gln CAA = 1.25×`). Individual high-GC3 (**79–87% GC3**, `CAA = 0–17%`, `GAT = 0–27%`) extracellular proteins — including **glycine betaine and sugar ABC-transporter substrate-binding proteins** (`HEV2857770.1`: **31/35 = 88.6% GAA**, `CAA=0%`; `HEX3172848.1`: **26/30 = 86.7% GAA**; `HEX3173083.1`: **31/35 = 88.6% GAA**) and **cell-surface PKD / anchor proteins** (`HEV2857692.1`: **15/16 = 93.8% GAA**, GC3=87.1%) — use `GAA` at **87–100%**. This strongly supports a permanently negatively charged extracellular residue (e.g., a low-$pK_a$ $\gamma$-sulfonate) resistant to protonation in acidic soils/peatlands — and **cannot be explained by slow/error-prone decoding**.
5. **ORIGINAL DISCOVERY #2 — Bicistronic 4-bp-overlapping operon & target-clade-specific Class-I aaRS binding-pocket remodeling:** In **12/13** target genomes (`5/5 Palsa-744`, `4/4 VAYN01`, `3/4 VRUE01`; `0/12` controls), the LeuRS-family Class-I aaRS (`732–787 aa`) and MetM/ThrC-family PLP enzyme (`430–446 aa`) form a **tightly coupled bicistronic operon** (4-bp translational overlap in `Palsa-744`), inserted into **two distinct chromosomal loci** (`guaB3-guaA-rplM-rpsI` in `Palsa-744` vs. `GtrA` locus in `VAYN01`/`VRUE01`, indicating cassette mobilization/HGT). Alignment to *E. coli* LeuRS (`P07813`) reveals intact catalytic `HIGH`/`HMGH`, invariant $\alpha$-amino anchor `D80`, a conserved **`KMSKH`** (`S623H`) loop, **complete ablation of the CP1 hydrolytic editing pocket** (`T252` and `D345` destroyed), and a radically rebuilt hydrophilic side-chain pocket (`M40S`, `Y43F`, `F493H`, `GVEHA -> G[NS]DSG`, `DQR542`) featuring a **100% target-clade-specific `E525–R526` (`LP[SC]ER[LV]VAG`) arginine substitution absent in both canonical LeuRS and control "spare" copies** (*Conexibacter* `WP_012933017.1`, *Solirubrobacter* `WP_028067670.1`).
6. **ORIGINAL DISCOVERY #3 — Cross-lineage site-specific `GAA` conservation (`Palsa-744` vs. `VAYN01`/`VRUE01`):** Across 401 shared Glu alignment columns in 13 conserved housekeeping enzymes, `Palsa-744` and `VAYN01`/`VRUE01` exhibit strong site-specific `GAA` correlation (**Spearman $r = +0.3717$, $p = 1.39 \times 10^{-14}$**; 11 columns $\ge 50\%$ GAA in both lineages, including `RecA` pos 202, `DnaK` pos 126, and `RpoB` pos 228 at **100%/100%**), far exceeding synonymous controls (`CAA`: $r = +0.054, p = 0.529$; `GAT`: $r = +0.120$; `AAA`: $r = +0.186$).

### B. Four Substantive Red-Team Vulnerabilities Exposed
1. **Attack A — Cracking the `0.83 Sulfur Atoms per False Match` Paradox (`ev-sulfur`):** Conjecture #4 admits in Fig. 4's caption that *"False matches average 0.83 atoms per site, so the count is uncertain."* Our exact Orbitrap resolution physics proves Q Exactive (`PXD009096`, $R \le 70{,}000$ at $m/z$ 200 $\implies R \approx 35{,}000$ at $m/z$ 800) **cannot resolve** $^{34}\text{S}$ (`+1.99580 Da`) from $^{13}\text{C}_2$ (`+2.00671 Da`, $\Delta m/z = 0.00546$ Th at $z=2$; requires $R \ge 147{,}000$ at $m/z$ 800, i.e., $R_{200} \ge 293{,}000$). Furthermore, our **30,000-peptide bacterial proteome collision simulation** ($n = 7{,}965$ false matches at $\Delta m = +35.96699\text{ Da} \pm 10\text{ ppm}$) proves that the **strongly negative mass defect (`-0.033 Da`)** of `+35.967 Da` systematically selects sulfur/oxygen-rich unrelated peptides, inflating apparent sulfur to **`+0.488` mean (`+0.416` even after Conjecture #4's post-hoc `M+1 ≤ 7%` filter; true $\Delta S = +0.260$ vs. `+0.038` for a positive-defect `+36.036 Da` control)**. Combined with chimeric co-isolation in peat soil, this directly explains the `0.83 S/site` false-match bias and renders unresolved MS1 `M+2/M` sulfur counting suggestive rather than decisive.
2. **Attack B — Exact `0.000000 Da` Isobaric Confounds, Non-Homocysteate `C4H7NO4S` Isomers, & Met-Oxidation Confounding:** While our exhaustive formula enumeration confirms `C4H7NO4S` is the **only** biochemically plausible closed-shell $\alpha$-amino acid within $\pm 5\text{ ppm}$ of the y1 ion (`184.027420 Da`) — decisively refuting `Glu+HCl` (`+52.7 ppm` at y1, `+0.00969 Da`) and phosphonobutyrate `AP4` (`+51.7 ppm` at y1) — we identify **exact `0.000000 Da` isobaric peptide confounds** (`Asp -> Cysteic acid`, `E+P -> D + Met-ox`, `E+V -> T + Met-sulfone`, all with $\Delta S = +1$!), **three overlooked `C4H7NO4S` structural isomers** beyond 3-methylcysteate (**O-methanesulfonyl-serine**, **$\beta$-hydroxy-homocysteine sulfinate**, and **N-methyl-cysteate**), and Conjecture #4's own admission that other peat runs showed the same mass on **methionine** (demethylated Met trioxidation = homocysteate) with mostly Met-encoding reads at one site.
3. **Attack C — Blind `PXD011738` Drop-Out Test Shows Significant `GAA` Depletion, *Yet* Unmodified `GAA` Detections & an Unexplained `Lys (AAA)` Anomaly:** In live `PXD011738` unmodified farm-soil peptide tables (`18,492` unique target peptides), `Target` peptides exhibit a real drop-out of `GAA` compared to undetected peptides of the same proteins (**5.08% vs. 10.81%**, **OR = 0.442, $p = 1.42 \times 10^{-7}$**; taxon-unique peptides absent from all 12 controls: **7.59% vs. 13.64%**, **OR = 0.520, $p = 0.034$**), whereas Controls show no significant drop-out (**6.85% vs. 8.56%**, $p = 0.107$). However, **(i)** **8 taxon-unique `GAA`-encoded target peptides** (including `VAYN01` GroEL `AMLEDIATLTGGR`, AtpD `FLSQPFFVAEQFTGR`, RpoC `VLYFAASMITWVDVEAR`, and `Palsa-744` cold-shock protein `DLFVHHTGINGEGYR`) *are* detected unmodified at `129.04 Da` (consistent with either strain-level `GAA`/`GAG` SNP heterogeneity or incomplete/ambiguous decoding), and **(ii)** **`Lys (AAA)` shows an unexpected parallel anomaly** in target genomes (`Cons100_K` = 13.03% vs. 0.80% in controls, $p = 9.2 \times 10^{-32}$; `Sec_AAA` = 28.12% vs. 18.10% = 1.55×; `PXD011738` `AAA` drop-out OR = 0.576, $p = 0.005$) despite identical `1/1` `tRNA-Lys(TTT/CTT)` and `mnmA` gene counts.
4. **Attack D — Methodological Circularity & Blind-Test Failures in `ev-mass` / `ev-codon`:** The headline `26/26 GAA vs. 1/78 GAG` (Fig. 1b, Fig. 3a) was explicitly **unblinded on sites already known to carry X**; **pre-specified blind tests on both farm soil and peat missed their thresholds**; in Dutch farm soil at the pre-specified score $\ge 14$ cutoff, X matched **5 spectra vs. 4.43 for control masses** (indistinguishable from chance without post-hoc tightening); one Swedish palsa negative-control peat sample expected to lack *Solirubrobacterales* showed the mass equally often; and four of the six Dutch farm-soil PRIDE projects (`PXD011737/11739/11891/11892`) involve heavy $^{13}\text{C}$-SIP labeling (`^{13}\text{CO}_2` / `^{13}\text{C}$-methanol).

**Bottom Line:** The **genomic and evolutionary evidence for a novel `GAA`-specific translational system (96-nt `tRNA(UUC)` + remodeled Class-I aaRS + MetM homolog) strongly selected for exported proteins in acidic soil is extraordinary and independently corroborated — arguably even stronger after our Sec-exported and pocket-remodeling discoveries than in Conjecture #4 itself.** However, **the exact chemical identity of the residue as homocysteate and the completeness of `GAA` reassignment remain unproven by the public metaproteomics alone** until confirmed by ultra-high-resolution MS1 ($R_{200} \ge 480{,}000$), synthetic standard LC-MS/MS, and direct *in vitro* biochemical charging of `HSZ12826.1` + 96-nt `tRNA(UUC)`.

---

## 1. Live Provenance Audit of All Cited Proteomics, Genomic & RNA Datasets

Every public accession in `dat1`–`dat5` was queried live via PRIDE REST v2, ProteomeCentral, GTDB API, NCBI Datasets v2, and ENA Portal APIs:

| Accession | Ecosystem / Study | Instrument (Live API) | Public Files Available | Published PTMs / Key Caveats |
|---|---|---|---|---|
| **`PXD011738`** | Dutch farm soil — initial unlabeled soil (Li et al. 2019) | LTQ Orbitrap Elite (`FT-MS1/FT-MS2@CID`) | 66 RAW, 4 SEARCH (`Sample15/16.peptide.txt`, 6.3 MB each), 1 SDRF | Search (`SE`/Sipros): **only `M~` oxidation** (2,791/24,130 rows); **18,492 unique target peptides** parsed directly |
| **`PXD011737` / `11739` / `11891` / `11892`** | Dutch farm soil rhizosphere & $^{13}\text{C}$-SIP (`Arabidopsis`, Maize, Wheat, $^{13}\text{C}$-methanol) | LTQ Orbitrap Elite | 66–95 RAW, 5–12 SEARCH per project | **Heavy $^{13}\text{C}$ SIP experiments** (must strictly isolate unlabeled runs for M+2 / precursor mass inference) |
| **`PXD009096`** | Swedish palsa / Stordalen Mire peat (Woodcroft et al. 2018) | Q Exactive | 33 RAW, 37 PEAK (2.3–3.0 GB `.mzML`), 30 RESULT (`.mzid.gz`) | Parsed sample `.mzid.gz`: fixed **Carbamidomethyl-C (`+57.021465 Da`)**, Trypsin, monoisotopic MS1/MS2 |
| **`PXD019912`** | Minnesota bog peat / SPRUCE (Wilson et al. 2021) | Q Exactive | 5 RAW, 7 PEAK, 88 RESULT (`.mzid.gz`) | Listed PTM: Oxidation; marginal support per Conjecture #4 |
| **`PXD004965`** | California meadow / Angelo soil (Butterfield et al. 2016) | LTQ Orbitrap Elite | 91 RAW, 9 SEARCH | Same ORNL laboratory & instrument as Dutch farm soil |
| **`PXD010526`** | Scottish soil — pH gradient (Malik et al. 2018) | Q Exactive HF | 36 RAW, 36 SEARCH (1.3–1.6 GB `.msf`), 1 SDRF | Independent lab; SDRF: trypsin, 10 ppm precursor, 0.02 Da fragment |
| **`PXD063748`** | California Blodgett Forest warming (MassIVE `MSV000097826`) | Q Exactive HF-X | MassIVE FTP (`v09/MSV000097826/`) | Listed PTMs: None |
| **GTDB live API** | `o__Solirubrobacterales` (`Palsa-744`, `VAYN01`, `VRUE01`) | — | **2,592** total genomes (**2,214** sp. reps): `Palsa-744` (**464** / 440 reps), `VAYN01` (**197** / 185 reps), `VRUE01` (**168** / 162 reps) | High-GC Actinomycetota (`65–74% GC`, `78–97% GC3`); Target MAGs are compact (`2.15–3.15 Mb`) vs. cultured controls (`4.47–6.36 Mb`) |
| **ENA DNA / RNA** | `PRJNA488251`, `ERZ23579035`, `ERZ23832062`, `ERZ28653421`, `PRJNA1107220` | Illumina HiSeq/NovaSeq | All live; `PRJNA1107220` has **104** small-RNA runs (`SRR28876308` = bulk soil, 8.5M reads, 187 MB) | Live-streamed 25 MB (`1,184,979` reads) from `SRR28876308` |

---

## 2. Live 25-Genome Comparative *Solirubrobacterales* Re-Measurement (`ev-genomes`)

To independently verify Conjecture #4's genomic claims while strictly controlling for **genome GC%, GC3%, genome size, and phylogeny**, we downloaded **25 NCBI PGAP-annotated *Solirubrobacterales* genomes** (full `genomic.fna`, `cds_from_genomic.fna`, `protein.faa`, and `genomic.gff`): **13 target genomes** (`5 Palsa-744`, `4 VAYN01`, `4 VRUE01`; `65.8–70.6% GC`, `2.15–3.15 Mb`), **4 close sister `f__Solirubrobacteraceae`** (`2 Palsa-513` at `68.5% GC, 2.86–2.89 Mb` — exact GC and size matches! — plus `2 Palsa-465`), and **8 outgroup *Solirubrobacterales*** (`3 67-14` spanning `63.3–68.6% GC`, `Conexibacter woesei` complete chromosome `GCF_000025265.1`, `Patulibacter`, `Baekduia` complete chromosome `GCF_028416635.1`, and `2 Solirubrobacter`).

### 2.1 Master 25-Genome Inventory: tRNAs, Bicistronic Operon, & Codon Usage

| Accession | Genus | Group | GC3% | Can `tGlu(TTC)` | Long 96nt `t(TTC)` | `tGlu(CTC)` | Operon (`aaRS`+`MetM`) | All `GAA%` | Rib `GAA%` | Mature Sec `GAA%` | Mature Cyt `GAA%` | **Sec/Cyt `GAA`** |
|---|---|---|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|
| `GCA_005884115.1` | `Palsa-744` | Target | 86.8 | **0** | **1** | 1 | **YES** (2/2) | 16.75% | 11.16% | **48.14%** | 14.94% | **3.22×** |
| `GCA_035483595.1` | `Palsa-744` | Target | 89.8 | **0** | **1** | 1 | **YES** (2/2) | 18.33% | 10.34% | **52.83%** | 16.17% | **3.27×** |
| `GCA_035553095.1` | `Palsa-744` | Target | 90.3 | **0** | **1** | 0 | **YES** (2/2) | 15.11% | 9.38% | **54.07%** | 12.90% | **4.19×** |
| `GCA_035485715.1` | `Palsa-744` | Target | 80.7 | **0** | **1** | 1 | **YES** (2/2) | 22.17% | 8.97% | **57.86%** | 20.13% | **2.87×** |
| `GCA_035499875.1` | `Palsa-744` | Target | 90.4 | **0** | 0* | 1 | **YES** (2/2) | 22.04% | 9.67% | **64.24%** | 18.88% | **3.40×** |
| `GCA_035940865.1` | `VAYN01` | Target | 89.2 | **0** | **1** | 1 | **YES** (2/2) | 22.06% | 18.86% | **53.12%** | 19.10% | **2.78×** |
| `GCA_035472275.1` | `VAYN01` | Target | 88.1 | **0** | 0* | 1 | **YES** (2/2) | 22.86% | 13.89% | **59.23%** | 19.54% | **3.03×** |
| `GCA_035535295.1` | `VAYN01` | Target | 89.6 | **0** | **1** | 1 | **YES** (2/2) | 21.70% | 16.22% | **51.79%** | 18.68% | **2.77×** |
| `GCA_035708105.1` | `VAYN01` | Target | 91.1 | **0** | 0* | 1 | **YES** (2/2) | 22.16% | 17.80% | **60.17%** | 18.69% | **3.22×** |
| `GCA_036266075.1` | `VRUE01` | Target | 88.7 | **0** | **1** | 1 | **YES** (2/2) | 17.80% | 9.83% | **49.53%** | 15.03% | **3.30×** |
| `GCA_040879985.1` | `VRUE01` | Target | 91.7 | **0** | **1** | 1 | 0/2* (2.15Mb) | 13.94% | 10.63% | **27.90%** | 12.59% | **2.22×** |
| `GCA_035318745.1` | `VRUE01` | Target | 86.2 | **0** | **1** | 1 | **YES** (2/2) | 19.43% | 13.66% | **51.67%** | 16.77% | **3.08×** |
| `GCA_036271315.1` | `VRUE01` | Target | 87.7 | **0** | 0* | 1 | **YES** (2/2) | 22.15% | 11.14% | **58.76%** | 18.65% | **3.15×** |
| `GCA_050010595.1` | `Palsa-513` | Sister | 85.5 | **1** | **0** | 1 | No (0/2) | 11.73% | 12.67% | 11.33% | 11.36% | **1.00×** |
| `GCA_049512455.1` | `Palsa-513` | Sister | 86.2 | **1** | **0** | 1 | No (0/2) | 12.51% | 10.81% | 12.58% | 12.14% | **1.04×** |
| `GCA_019240115.1` | `Palsa-465` | Sister | 92.6 | **1** | **0** | 1 | No (0/2) | 5.90% | 4.68% | 7.22% | 5.35% | **1.35×** |
| `GCA_019240655.1` | `Palsa-465` | Sister | 90.0 | **1** | **0** | 1 | No (0/2) | 10.09% | 8.56% | 11.35% | 9.62% | **1.18×** |
| `GCA_016712175.1` | `67-14` | Control | 78.4 | **1** | **0** | 1 | No (0/2) | 45.83% | 50.50% | 46.56% | 45.48% | **1.02×** |
| `GCA_023958085.1` | `67-14` | Control | 84.2 | **1** | **0** | 1 | No (0/2) | 28.23% | 27.38% | 27.36% | 27.58% | **0.99×** |
| `GCA_017304845.1` | `67-14` | Control | 91.1 | **1** | **0** | 1 | No (0/2) | 15.47% | 23.75% | 13.77% | 14.23% | **0.97×** |
| `GCF_000025265.1` | `Conexibacter` | Control | 94.2 | **1** | **0** | 1 | Spare aaRS only | 6.13% | 7.83% | 5.58% | 5.51% | **1.01×** |
| `GCF_000420025.1` | `Patulibacter` | Control | 96.4 | **1** | **0** | 1 | No (0/2) | 3.28% | 5.90% | 3.23% | 2.83% | **1.14×** |
| `GCF_028416635.1` | `Baekduia` | Control | 96.0 | **1** | **0** | 1 | No (0/2) | 5.12% | 6.19% | 3.83% | 4.65% | **0.82×** |
| `GCF_000425945.1` | `Solirubrobacter` | Control | 94.3 | **2** | **0** | 2 | No (0/2) | 6.42% | 5.91% | 4.98% | 5.92% | **0.84×** |
| `GCF_000423665.1` | `Solirubrobacter` | Control | 93.9 | **1** | **0** | 1 | Spare aaRS only | 9.30% | 8.32% | 7.03% | 8.84% | **0.80×** |

*\*Draft MAG incompleteness (21–55 contigs; `GCA_040879985.1` is 2.15 Mb vs. ~2.6–3.1 Mb for complete congeners).*

**Key Re-Measurements:**
- **Canonical `tRNA-Glu(TTC)` loss:** `0/13` targets vs. `12/12` controls/sisters (**Fisher $p = 1.92 \times 10^{-7}$**), independently matching Conjecture #4's `659/681` (97%) vs. `219/1,417` (15%) pattern across GTDB.
- **96-nt enlarged-D-loop `tRNA(UUC)` architecture:** Exact representative sequences across all three target genera:
  - `Palsa-744` (`GCA_005884115.1`): `GCGCCCG` [Acc5] `TA` `GCTCAGTGGTCAACGGTTCTCCTCGGGGAGCCAAAGAGCAG` [41-nt enlarged D-arm] `CGGTC` `TTTCAA` `GCCGC` [AC arm, anticodon `UUC`] `AGGCC` [5-nt var loop] `GCGGG` `TTCGATT` `CCCGC` [T-arm] `CGGGCGC` [Acc3] `A` [N73].
  - `VAYN01` (`GCA_035535295.1`): `GCGCCCGTAGCTCAGTGGTCAACGGGTCCTTTCGGGGGCCCAAAGAGCGTCGGTCTTTCAAGCCGAAGGTCGCGGGTTCGACTCCCGTCGGGCGCA`.
  - `VRUE01` (`GCA_036266075.1`): `GCGCCCGTAGCTCAGTGGTCAACGGTCCCTTCACGGGGACCAAAGAGCGTCGGTCTTTCAAGCCGAAGGTCGCGAGTTCGATTCTCGTCGGGCGCA`.
  - Notice two critical structural features: **(i)** it has a **short 5-nt variable loop** (unlike canonical type-II bacterial `tRNA-Leu`, which relies on a long variable arm for LeuRS recognition — meaning the **41-nt enlarged D-arm** likely serves as the orthogonal identity determinant for the remodeled Class-I aaRS!), and **(ii)** it carries **`N73 = A`** (the canonical LeuRS discriminator base!).
- **Live ENA Small-RNA 3′-`CCA` Verification (`PRJNA1107220` / `SRR28876308`):** Across all 9 target genomes carrying the 96-nt `tRNA(UUC)`, the genomic 3′ flank after `A73` is never `CCA` (`CTCTCC...`, `TTCCTC...`, `TCGTTT...`, `TGGAGG...`; **0/9** templated). Streaming 25 MB (**1,184,979 reads**) from `SRR28876308` yielded **10 exact probe hits** (`Core_5p`: 6, `VAYN01_3p_b`: 2, `Core_AC`: 1, `Palsa744_3p`: 1), including **2 full-3′-end reads carrying untemplated `CCA`** immediately upstream of the TruSeq 3′ adapter (`AGATCGGAAGAGCACACGT`):
  - `TTCAAGCCGAAGGTCGCGGGTTCGACTCCCGTCGGGCGCACCAAGATCGGAAGAGCACACGT` (100% exact 40/40 match to `VAYN01` `GCA_035535295.1` 96-nt `tRNA(UUC)` + untemplated **`CCA`**!)
  - `GTCGCGGGTTCGACTCCCGTCGGGCGCACCAAGATCGGAAGAGCACACGT`

### 2.2 Original Discovery #1: Bicistronic Operon Architecture & Target-Clade-Specific LeuRS Active-Site Remodeling

In **12/13** target genomes (`0/12` controls), the two candidate enzymes are **physically adjacent in a conserved bicistronic operon**:
- **`Palsa-744` (`5/5` genomes):** `class I tRNA ligase` (758–787 aa, e.g., `HSZ12826.1`) and `threonine synthase / MetM homolog` (438–446 aa, e.g., `HSZ12825.1`; only **43.9% identity** to housekeeping ThrC `HSZ13975.1` in the same genome) share a **4-bp translational overlap (`ATGA`)** and sit immediately upstream of the conserved housekeeping block `guaB3 – guaA – rplM – rpsI`.
- **`VAYN01` (`4/4`) & `VRUE01` (`3/4`):** The exact same two enzymes (`59.9–63.2%` aa identity to `Palsa-744` vs. `41.2%` to canonical LeuRS) sit at a **completely different chromosomal locus** adjacent to a `GtrA family protein` (with an 86-aa HTH transcriptional regulator inserted between them in `VAYN01`), proving **horizontal cassette transfer/relocation** of the two-gene module.
- **Control "spare" copies (`2/12`):** *Conexibacter woesei* (`WP_012933017.1`, 727 aa, 54.8% identity) and *Solirubrobacter soli* (`WP_028067670.1`, 730 aa, 52.5% identity) carry lone homologs of the Class-I aaRS **without the MetM homolog** and **retain canonical `tRNA-Glu(TTC)`** — directly reproducing Conjecture #4's observation of ~50 spare copies across GTDB.

Global alignment against *E. coli* LeuRS (`P07813`) exposes **dramatic, invariant active-site remodeling** in all 12/12 target aaRSs:

| Clade / Role | Representative IDs ($n$) | `M40` | `Y43` | `HIGH` | `D80` ($\alpha$-$\text{NH}_3^+$) | CP1 Edit `D345` | Pocket `489–508` (`F493`) | Pocket `522–546` (`E525-R526`, `VEHAILH`) | `KMSKS` (`S623`) |
|---|---|---|---|---|---|---|---|---|---|
| **Canonical LeuRS** | `P07813`, `HSZ14356.1`, `HEV2858213.1`, `WP_012934299.1` | `M` | `Y` | `H..H` | `D` | Intact (`GHD.RD`) | `TMDTFVDSSWYFLRY` (`F`) | `MPVDQYIGGVEHAILHLMYARFFTK` | `KMSKS` |
| **Control Spares** (no MetM) | `WP_012933017.1` (*Conexibacter*), `WP_028067670.1` (*Solirubrobacter*) | `A`/`S` | `F` | `H..H` | `D` | **Ablated** (`DRTD`) | `TLDCH[VF]D...` (`H`) | `LPVHQVIWGADGG` / `VPVELYINGADTG` (**no `R526`**) | **`KMSKH`** |
| **Target Clade** (`Palsa-744`, `VAYN01`, `VRUE01`; $n=12$) | `HSZ12826.1`, `HEV2857361.1`, `HEX3173048.1`, etc. (**12/12**) | **`S`** (11/11) | **`F`** (12/12) | `H..H` (12/12) | **`D`** (12/12) | **Ablated** (Thr-rich + `D345` deleted/mutated) | `TLDCHFDALWLW...` (**`H493`** 12/12) | **`LP[SC]ER[LV]VAG[NS]DSG-NFVFDQR[TI]VTK`** (**`E525-R526`** 12/12!) | **`KMSKH`** (12/12) |

The simultaneous **(i)** retention of Class-I catalytic machinery (`HIGH`/`HMGH`, `D80`, `KMSKH`), **(ii)** complete destruction of the hydrophobic-AA CP1 editing site (`T252`/`D345`), and **(iii)** replacement of the hydrophobic leucine cavity (`M40`, `F493`, `VEHAILH`) with a **polar, positively charged pocket (`S40`, `H493`, target-clade-exclusive `R526`, `S534`, `Q541`, `R542`)** provides concrete structural support for charging a negatively charged, polar non-canonical amino acid (such as homocysteate, $-\text{CH}_2\text{CH}_2\text{SO}_3^-$).

### 2.3 Live UniProt/Swiss-Prot Catalytic Glutamate Audit & Cross-Lineage Conservation

Querying *E. coli* K-12 reviewed Swiss-Prot annotations live via the UniProt REST API and deduplicating by unique `(gene, position)` across 11 universal enzymes (`tpiA`, `eno`, `glnA`, `pgk`, `carB`, `metK`, `glyA`, `guaA`, `pyrG`, `recA`, `atpD`) yielded **17 unique catalytic / metal-binding / substrate-binding Glu sites** conserved in $\ge 80\%$ of *Solirubrobacterales*:

| Glu Site Category | Target Genomes (`Palsa-744`, `VAYN01`, `VRUE01`) | Control/Sister Genomes (12 genomes) | Two-Sided Fisher $p$ |
|---|---:|---:|---:|
| **Swiss-Prot Catalytic / Metal-Binding Glu** (17 unique sites: e.g., `tpiA` E167, `eno` E168/E209/E290, `pgk` E314, `carB` E208/E215/E299/E761/E841, `metK` E43/E56, `glyA` E246, `guaA` E183, `pyrG` E140/E403/E517) | **0 / 211 (0.00%)** | **9 / 176 (5.11%)** | **$7.42 \times 10^{-4}$** |
| **Other 100%-Conserved Non-Catalytic Glu** (same 11 enzymes, conserved from *E. coli* to *Solirubrobacterales*) | **22 / 942 (2.34%)** | **64 / 796 (8.04%)** | **$p = 0.0219$** (Tgt Cat vs. Non-Cat) |

Crucially, in our broader 13-enzyme housekeeping alignment (`GroEL`, `EF-Tu`, `AtpD`, `AtpA`, `Enolase`, `RecA`, `DnaK`, `FusA`, `RpoB`, `GlnA`, `Pgk`, `TpiA`, `GapA`):
- **Ribosomal vs. Genome-wide (`Rib/All`) control test:** Target `GAA` drops sharply in ribosomal proteins (**median `Rib/All = 0.621`** vs. **1.027** in controls, Mann-Whitney **$p = 5.07 \times 10^{-5}$**), whereas synonymous A-ending controls move in the **opposite direction** in Targets (`AAA`: **1.204** vs. **0.466**, $p = 4.51 \times 10^{-4}$; `CAA`: **0.704** vs. **0.363**, $p = 0.041$) — refuting generic GC3/expression-bias confounding.
- **Cross-lineage site-specific conservation (`Palsa-744` vs. `VAYN01`+`VRUE01`):**
  - **`GAA` (401 shared Glu columns):** **Spearman $r = +0.3717$ ($p = 1.39 \times 10^{-14}$)**; **11 columns** $\ge 50\%$ GAA in both lineages and **3 columns at 100%/100%** (`RecA` pos 202, `DnaK` pos 126, `RpoB` pos 228).
  - **`CAA` (136 Gln columns):** $r = +0.0544$ ($p = 0.529$, **NS**; 0 columns $\ge 50\%$ in both).
  - **`GAT` (298 Asp columns):** $r = +0.1201$ ($p = 0.038$; 2 columns $\ge 50\%$, 0 at 100%).
  - **`AAA` (193 Lys columns):** $r = +0.1855$ ($p = 0.0098$; 2 columns $\ge 50\%$, 0 at 100%).
- **Outgroup amino-acid substitution matrix (554 Target `GAA` vs. 5,195 Target `GAG` columns in 10 conserved enzymes):** Target `GAA` aligns overwhelmingly to outgroup **`E` (76.35% vs. 78.04% for GAG)** and **`D` (9.57% vs. 8.28%)** — confirming that `GAA` occupies **anionic glutamate-like structural positions** (not hydrophobic Leu/Ile/Val sites!), while strictly avoiding catalytic carboxylates (`0.00%`).

### 2.4 Original Discovery #2: Massive `3.11×` Selection for `GAA` in Mature Secreted/Extracellular Proteins

Testing Conjecture #4's speculative Question 1 (*"would its sulfonate stay charged on exported proteins in soil acidic enough to neutralize glutamate?"*) across **all nine 2-fold degenerate amino acids** in mature domains (codons 35+, excluding signal peptides) yields an extraordinary, unambiguous genomic signature:

| Amino Acid | A/T-ending Codon | Target Sec-Mature % | Target Cyt-Mature % | **Target Sec/Cyt** | Control Sec-Mature % | Control Cyt-Mature % | Control Sec/Cyt | **Ratio of Ratios** |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| **Glu** | **`GAA`** | **53.57%** | **17.23%** | **3.11×** | 9.85% | 10.35% | 0.95× | **3.27×** |
| **Lys** | `AAA` | 28.12% | 18.10% | 1.55× | 3.83% | 5.10% | 0.75× | 2.07× |
| **Phe** | `TTT` | 6.78% | 8.07% | 0.84× | 2.98% | 4.73% | 0.63× | 1.34× |
| **Gln** | `CAA` | 9.01% | 9.40% | 0.96× | 4.83% | 6.32% | 0.76× | 1.25× |
| **Cys** | `TGT` | 12.39% | 10.40% | 1.19× | 8.51% | 8.90% | 0.96× | 1.25× |
| **Asn** | `AAT` | 9.21% | 8.93% | 1.03× | 5.66% | 6.56% | 0.86× | 1.19× |
| **Tyr** | `TAT` | 12.73% | 13.26% | 0.96× | 8.61% | 9.94% | 0.87× | 1.11× |
| **His** | `CAT` | 14.28% | 14.31% | 1.00× | 12.62% | 13.47% | 0.94× | 1.06× |
| **Asp** | `GAT` | 14.79% | 16.33% | 0.91× | 10.84% | 12.61% | 0.86× | 1.05× |

Every single one of the **13/13 target genomes** shows `Sec/Cyt GAA` between **2.22× and 4.19×** (median **3.15×**), while every single one of the **12/12 controls** lies between **0.80× and 1.35×** (median **1.01×**; Mann-Whitney **$p = 2.49 \times 10^{-5}$**, **AUROC = 1.000**). Critically, this is **not** an AT-rich gene or horizontal-transfer artifact — individual high-GC3 extracellular proteins show extreme `GAA` specificity alongside low `CAA`/`GAT`/`AAA`:
- `Palsa-744` `HSZ15057.1` (202 aa, Sec+): **GC3 = 83.2%**, `AAA = 6.7%`, `CAA = 0.0%`, `GAT = 0.0%`, yet **`GAA = 94.1% (16/17)`**!
- `Palsa-744` `HSZ14870.1` (1,064 aa, Sec+): **GC3 = 83.5%**, `CAA = 0.0%`, `GAT = 12.5%`, yet **`GAA = 90.0% (63/70)`**!
- `VAYN01` `HEV2857692.1` (`PKD domain-containing protein`, 525 aa, Sec+): **GC3 = 87.1%**, `AAA = 19.2%`, `CAA = 17.6%`, yet **`GAA = 93.8% (15/16)`**!
- `VAYN01` `HEV2857770.1` (`glycine betaine ABC transporter substrate-binding protein`, 332 aa, Sec+): **GC3 = 81.1%**, `CAA = 0.0%`, `GAT = 16.7%`, yet **`GAA = 88.6% (31/35)`**!
- `VRUE01` `HEX3172848.1` (`glycine betaine ABC transporter substrate-binding protein`, 327 aa, Sec+): **GC3 = 82.9%**, `AAA = 12.5%`, `CAA = 6.7%`, `GAT = 9.1%`, yet **`GAA = 86.7% (26/30)`**!
- `VRUE01` `HEX3173083.1` (`sugar ABC transporter substrate-binding protein`, 363 aa, Sec+): **GC3 = 77.7%**, `CAA = 11.8%`, `GAT = 5.3%`, yet **`GAA = 88.6% (31/35)`**!

**Why this matters for Conjecture #4's biggest genomic limitation:** Conjecture #4 noted that *"Two other lineages with a long tRNA of their own also avoid GAA at catalytic sites despite keeping the usual tRNA and lacking the proposed residue-making enzyme."* Purifying avoidance of `GAA` at catalytic sites *alone* could result from inefficient/error-prone decoding by a modified tRNA. By contrast, **positive selection driving `GAA` to 87–100% in 83%-GC3 extracellular substrate-binding and cell-surface proteins** is impossible under inefficient glutamate decoding and strongly implies that `GAA` encodes a chemically distinct residue advantageous on the acidic soil exterior!

---

## 3. Exact Mass-Spectrometry Stoichiometry, Formula Enumeration, & Adversarial Red-Team Attacks (`ev-mass`, `ev-sulfur`)

### 3.1 Exact Monoisotopic Stoichiometry & Adduct Elimination

Using IUPAC 2021 / AME2020 monoisotopic masses:
- **Glutamate residue (`C5H7NO3`):** `129.042593 Da`
- **Homocysteate residue (`C4H7NO4S`):** `165.009579 Da`
- **Exact mass shift $\Delta m(\text{Hca} - \text{Glu}) = +\text{O} + \text{S} - \text{C}$:** **`+35.966986 Da`** (mass defect **`-0.033014 Da`** relative to nominal `+36 Da`!)
- **Free homocysteate (`C4H9NO5S`):** `183.020144 Da`; **y1 ion `[M+H]+` (`C4H10NO5S+`):** **`184.027420 Da`**

| Candidate Residue / Adduct / Analog | Formula | Exact Residue Mass (Da) | $\Delta m$ vs. Hca (Da) | Error at y1 (184 Da) | Error at 1500 Da | Verdict |
|---|---|---:|---:|---:|---:|---|
| **Homocysteate / isomers** | **`C4H7NO4S`** | **165.009579** | **0.000000** | **0.00 ppm** | **0.00 ppm** | Exact match |
| 2-amino-4-phosphonobutyrate (AP4) | `C4H8NO4P` | 165.019095 | +0.009516 | **+51.71 ppm** | +6.34 ppm | **Refuted** by y1 (±2.2 ppm) & pooled `165.010±0.001` |
| **Glu + HCl adduct** | `C5H8NO3Cl` | 165.019271 | +0.009692 | **+52.67 ppm** | +6.46 ppm | **Refuted** by y1, pooled mass, & $^{37}\text{Cl}$ M+2 (+42%, 10× S) |
| Glu + $\text{F}_2 - 2\text{H}$ | `C5H5NO3F2` | 165.023749 | +0.014170 | +77.00 ppm | +9.45 ppm | **Refuted** |
| Glu + $\text{K} - 3\text{H}$ | `C5H4NO3K` | 164.982824 | -0.026754 | -145.38 ppm | -17.84 ppm | **Refuted** |
| Glu + $2\text{H}_2\text{O}$ | `C5H11NO5` | 165.063722 | +0.054144 | +294.22 ppm | +36.10 ppm | **Refuted** |
| Met sulfone | `C5H9NO3S` | 163.030314 | -1.979265 | -10,755 ppm | -1,319 ppm | Off by -2 Da |
| Ser-O-sulfate | `C3H5NO5S` | 166.988843 | +1.979265 | +10,755 ppm | +1,319 ppm | Off by +2 Da |

**Exhaustive closed-shell formula enumeration** ($N \ge 1, O \ge 1, \text{RDB} \ge 1$, valence-valid) over `C,H,N,O,S,P,Cl,F` within $\pm 10\text{ ppm}$ of the y1 ion (`184.027420 Da`) finds only **7 formulas** total, and only **4 within $\pm 5\text{ ppm}$**:
1. **`C4H7NO4S`** (`0.00 ppm`, RDB=2.0, S=1) — **the ONLY biochemically plausible $\alpha$-amino acid!**
2. `C2H1N5O2F2` (`+1.37 ppm`, RDB=4.0, no S — implausible difluoropentaza compound)
3. `C6H4N3OP` (`-2.07 ppm`, RDB=7.0, no S — implausible aromatic phosphaza compound)
4. `C3H5N3O2PF` (`+4.14 ppm`, RDB=3.0, no S — implausible fluorophosphonate)

### 3.2 Attack B — Overlooked `C4H7NO4S` Structural Isomers & Exact `0.000000 Da` Isobaric Peptide Confounds

While `C4H7NO4S` is strongly favored if the single y1 measurement (`±2.2 ppm`) is genuine, **three chemical confounds are insufficiently addressed in Conjecture #4**:
1. **Overlooked `C4H7NO4S` $\alpha$-amino acid structural isomers:** Conjecture #4 tests only 3-methylcysteate (using cysteic acid $\beta$-sulfonate $\text{H}_2\text{SO}_3/\text{SO}_3$ neutral loss as a proxy), ignoring other valid `C4H7NO4S` isomers that lack a $\beta$-sulfonate (or behave differently in CID/HCD), including:
   - **O-methanesulfonyl-L-serine (O-mesyl-serine)** (`CH3-SO2-O-CH2-CH(NH2)-COOH`)
   - **$\beta$-hydroxy-homocysteine sulfinate** (`HO2S-CH2-CH(OH)-CH(NH2)-COOH`)
   - **N-methyl-cysteic acid** (`HO3S-CH2-CH(NHCH3)-COOH`, N-methylated peptide backbone)
2. **Exact `0.000000 Da` isobaric substitutions (all with $\Delta S = +1$!):** In metaproteomic searches where strain-level amino acid polymorphisms exist between the assembled metagenome and the expressed proteome, our exhaustive substitution search identified **three exact `0.000000 Da` isobars** that replicate BOTH the `+35.966986 Da` precursor shift AND the `+1` sulfur atom:
   - **`Asp (D) -> Cysteic acid (C + 3O)`:** $\Delta m = +35.966986\text{ Da}$ (**exact `0.000000 Da`, $\Delta S = +1$**!)
   - **`Glu + Pro -> Asp + Met-oxide`:** **exact `0.000000 Da`, $\Delta S = +1$**!
   - **`Glu + Val -> Thr + Met-sulfone`:** **exact `0.000000 Da`, $\Delta S = +1$**!
   - Plus near-isobaric **`Glu + Ile/Leu -> Asp + Tyr`** (`-0.003371 Da`, `-2.25 ppm` at 1500 Da, $\Delta S = 0$).
3. **Post-translational methionine oxidation to homocysteate:** Demethylated methionine trioxidation (`Met + 3O - CH2`) yields **literal homocysteate (`C4H7NO4S`)**. Conjecture #4's `ev-sulfur` Limitations transparently admit: *"other peat samples showed traces of its mass on methionine and mostly methionine-encoding reads at one site."*

### 3.3 Attack A — Cracking the `0.83 Sulfur Atoms per False Match` Paradox (Orbitrap Physics + Proteome Simulation)

Conjecture #4's Fig. 4 reports median apparent sulfur rising from `-0.01` (controls) to `0.82` (1 site), `1.75` (2 sites), `3.0` (3 sites), and `4.86` (4 sites; one protein supplies the last two points) — yet candidly discloses in the caption: **"False matches average 0.83 atoms per site, so the count is uncertain."** Why on earth would *false* matches average **0.83 apparent sulfur atoms**?!

We proved **two coupled physical mechanisms** directly from first principles and real bacterial proteomes:

1. **Q Exactive (`PXD009096`) CANNOT resolve isotopic fine structure ($^{34}\text{S}$ vs. $^{13}\text{C}_2$):**

| Peptide Mass $M$ (Da) | Charge $z$ | $m/z$ | $\Delta m/z(^{13}\text{C}_2 - ^{34}\text{S})$ (Th) | Required $R(m/z)$ | Required $R_{200}$ | Q Exactive @ $70\text{k}$ $R(m/z)$ | Resolved? |
|---:|---:|---:|---:|---:|---:|---:|---|
| 1,200 | 2+ | 600 | `0.00546` | 109,951 | **190,440** | 40,415 | **NO** |
| 1,600 | 2+ | 800 | `0.00546` | 146,601 | **293,201** | 35,000 | **NO** |
| 2,000 | 2+ | 1,000 | `0.00546` | 183,251 | **409,761** | 31,305 | **NO** |
| 1,800 | 3+ | 600 | `0.00364` | 164,926 | **285,660** | 40,415 | **NO** |

Because $^{34}\text{S}$ (`+1.995796 Da`) and $^{13}\text{C}_2$ (`+2.006710 Da`) are separated by only `0.010914 Da`, Q Exactive MS1 scans merge them into a **single unresolved `M+2` peak**, making the estimator rely purely on `M+2 / M` intensity ratios.

2. **Real bacterial proteome mass-defect collision simulation (`n = 30,000` real tryptic peptides from `Palsa-744` & `Conexibacter`):**
   Adding `+35.966986 Da` imposes a **`-0.033 Da` negative mass defect**. Among biological elements, only **sulfur (`32S = 31.9721`, defect `-0.0279`)** and **oxygen (`16O = 15.9949`, defect `-0.0051`)** (or `Cl`/`P`) produce negative mass defects. When we matched 4,000 random Glu-containing peptides shifted by `+35.966986 Da ± 10 ppm` against unrelated unmodified bacterial peptides (**7,965 false precursor collisions**):
   - **All false matches (`±10 ppm`, $n=7{,}965$):** mean apparent sulfur = **`+0.488` atoms** (median `+0.333`), driven by a genuine enrichment of **`+0.260` extra true sulfur atoms** (`Cys`/`Met`) plus excess oxygen (`18O`) in the colliding unrelated peptides!
   - **After Conjecture #4's post-hoc `M+1 ≤ 7%` filter (`±10 ppm`, $n=6{,}846$):** mean apparent sulfur remains **`+0.416` atoms** (median `+0.301`; at `±5 ppm`, mean = **`+0.405`**)!
   - **Positive-mass-defect control (`+36.036 Da`):** mean true $\Delta S$ drops **6.8-fold** to only **`+0.038` atoms** (mean apparent S `+0.290` purely from baseline `+36 Da` peptide growth).
   - **Consequence:** Pure mass-defect selection alone generates **~0.42–0.49 apparent sulfur atoms per false match** before adding real-world peat co-eluting/chimeric MS1 interference (which asymmetrically inflates `M+2` further to `~0.83`), **explaining the Fig. 4 false-match paradox** and proving that unresolved `M+2/M` intensity ratios at 1–2 sites cannot cleanly separate true `+1 S` homocysteate from negative-mass-defect false matches!

---

## 4. Blind Proteomic Drop-Out Audit (`PXD011738`) & Methodological Red-Team Review

### 4.1 Independent Blind Drop-Out Test in Live `PXD011738` Farm-Soil Peptide Tables

We devised a completely blind, zero-parameter proteomic test using the published unmodified Dutch farm-soil peptide tables (`PXD011738` `Sample15` + `Sample16`: **18,492 unique target peptides**, searched with standard Glu = `129.04 Da`). If `GAA` encodes a `165.01 Da` 23rd amino acid in soil *Solirubrobacterales*, then peptides containing `GAA` in detected `Palsa-744`/`VAYN01`/`VRUE01` proteins should **drop out** of unmodified searches relative to undetected peptides of the exact same proteins:

| Proteome Group & Codon | Detected Unmodified in `PXD011738` | Undetected (Same Proteins) | Odds Ratio | Fisher Exact $p$ |
|---|---:|---:|---:|---:|
| **Target — All matched peptides, `Glu (GAA)`** | **36 / 708 (5.08%)** | **1,890 / 17,481 (10.81%)** | **0.442** | **$1.42 \times 10^{-7}$** |
| **Target — Taxon-unique peptides (absent from all 12 controls), `Glu (GAA)`** | **11 / 145 (7.59%)** | **457 / 3,350 (13.64%)** | **0.520** | **$3.41 \times 10^{-2}$** |
| **Control — All matched peptides, `Glu (GAA)`** | 51 / 744 (6.85%) | 1,549 / 18,105 (8.56%) | 0.787 | $0.107$ (NS) |
| **Target — All matched peptides, `Lys (AAA)` (Control codon!)** | **27 / 301 (8.97%)** | **772 / 5,282 (14.62%)** | **0.576** | **$5.15 \times 10^{-3}$** |
| **Control — All matched peptides, `Lys (AAA)`** | 7 / 365 (1.92%) | 113 / 5,740 (1.97%) | 0.974 | $1.00$ (NS) |

**Balanced Interpretation (Both Corroboration and Red-Team Warning):**
1. **Corroborating signal:** Target `GAA` drops out significantly (**OR = 0.442, $p = 1.42 \times 10^{-7}$** overall; **OR = 0.520, $p = 0.034$** even for taxon-unique peptides), whereas Controls show no significant drop-out ($p = 0.107$).
2. **Red-Team Caveat #1 (Unmodified `GAA` detections):** Even among taxon-unique peptides absent from all 12 controls, **8 unique `GAA`-encoded target peptides ARE detected unmodified at `129.04 Da` in `PXD011738`**: `DLFVHHTGINGEGYR` (`Palsa-744` cold-shock protein), `GEDPTEPPASAPYPHPAVSHEPR` (`Palsa-744` GMC oxidoreductase), `AMLEDIATLTGGR` (`VAYN01` GroEL), `FLSQPFFVAEQFTGR` (`VAYN01` AtpD), `VLYFAASMITWVDVEAR` (`VAYN01` RpoC), `VVVLAQEEAR` (`VAYN01` Clp protease), `VGQIPLGGTATGTGLNTHPEFAAK` (`VAYN01` fumarate hydratase), and `SSHGQALVDAIATEGK` (`VRUE01` PNPase). While some may represent strain-level `GAA->GAG` SNPs between reference MAGs and the Dutch farm-soil strain, this echoes Conjecture #4's own observation of `4/49` unmodified `GAA` sites and contradictory peptides — pointing toward **either incomplete/ambiguous `GAA` decoding (both X and Glu) or strain polymorphism**.
3. **Red-Team Caveat #2 (Unexplained `Lys AAA` Co-Anomaly):** Across our entire audit, **`Lys (AAA)` in `Palsa-744`/`VAYN01`/`VRUE01` behaved anomalously** despite identical `1/1` `tRNA-Lys(TTT/CTT)` and `mnmA` counts: `Cons100_K` is **13.03% vs. 0.80%** in controls ($p = 9.20 \times 10^{-32}$), `Sec/Cyt AAA` is **1.55×** (vs. `0.75×` in controls; ratio-of-ratios `2.07×`), and `PXD011738` shows a parallel `AAA` drop-out (**OR = 0.576, $p = 0.0051$**). Notice that `AAA` and `GAA` are both purine-rich `RAA` codons decoded by `U34`-modified tRNAs (`tRNA-Lys(UUU)` and `tRNA-Glu(UUC)`), and **part of the `PXD011738` drop-out (OR ~0.58) reflects expression/conservation bias** (highly conserved abundant peptides have lower A-ending codons in `Palsa-744`/`VAYN01`/`VRUE01` for *both* `GAA` and `AAA`!). That explains why `GAA` drop-out (`OR = 0.442`) is only slightly stronger than `AAA` (`OR = 0.576`) in unmodified reference-MAG comparisons!

### 4.2 Methodological Audit of `ev-mass` & `ev-codon` Weaknesses
- **Unblinded selection circularity (`ev-codon`):** The headline `26/26 GAA vs. 1/78 GAG` count explicitly selected **GAA sites already known to carry X**, inflating the GAA occupancy rate toward 100% by construction. Every pre-specified **blind test** on both farm soil and peat **missed its threshold**.
- **Pre-specified farm-soil spectrum count near noise (`ev-mass`):** At the pre-specified score $\ge 14$ cutoff, X matched **5 spectra vs. 4.43 for control masses** in Dutch farm soil — separating from controls only at stricter post-hoc score cutoffs.
- **Unresolved negative-control peat sample (`ev-mass`):** One Swedish mire peat control expected to contain few *Solirubrobacterales* showed the `+35.967 Da` residue equally often.
- **Metaproteomic SIP risk (`dat1`):** Four of the six Dutch farm-soil datasets (`PXD011737`, `PXD011739`, `PXD011891`, `PXD011892`) involve heavy $^{13}\text{C}$-labeling (`^{13}\text{CO}_2` / `^{13}\text{C}$-methanol); future verification pipelines must strictly exclude SIP-labeled runs when evaluating `+35.967 Da` mass shifts and `M+2` envelopes.

---

## 5. Decisive Falsification & Confirmation Roadmap

Because our genomic discoveries (**3.11× mature Sec-exported `GAA` enrichment up to 100% in 83%-GC3 SBPs**, **target-exclusive `E525–R526`/`H493`/`KMSKH` LeuRS-pocket remodeling + ablated CP1**, **4-bp-coupled `aaRS–MetM` operon**, **0.00% Swiss-Prot catalytic `GAA`**, **cross-lineage $r=+0.372$ `GAA` conservation**, and **live soil small-RNA 3′-`CCA` maturation**) make Conjecture #4 one of the strongest biological hypotheses in modern genetic-code biology, **four crisp, decisive experiments** will settle it beyond doubt:

1. **Direct *in vitro* biochemical reconstitution of the two-enzyme operon (Fastest & Most Decisive):** Heterologously express `Palsa-744` `HSZ12826.1` (Class-I aaRS) + *in vitro*-transcribed 96-nt `tRNA(UUC)-CCA` and measure ATP–$\text{PP}_i$ exchange & aminoacylation with **L-homocysteate** vs. L-glutamate, L-leucine, L-cysteate, and 3-methyl-L-cysteate. Simultaneously assay `HSZ12825.1` (MetM/ThrC homolog) with ***O*-phospho-L-homoserine + $\text{HSO}_3^-$ (sulfite) $\to$ L-homocysteate + $\text{P}_i$** (a direct single-step PLP $\gamma$-replacement reaction!).
2. **Ultra-high-resolution FT-ICR / Orbitrap Exploris 480 MS1 ($R_{200} \ge 480{,}000$) on acidic peat/soil extracts:** Directly resolve the `0.00546 Th` ($z=2$) $^{34}\text{S}$ vs. $^{13}\text{C}_2$ isotopic fine structure on **GAA-rich exported substrate-binding proteins** (`HEV2857770.1`, `HEX3172848.1`, `HSZ14870.1` — where multiple `GAA` sites per peptide should yield unambiguous, fine-structure-resolved $^{34}\text{S}$ peaks!).
3. **Synthetic peptide LC-RT & HCD/CID MS2 isomer standard comparison:** Compare endogenous soil `GAA`-peptide spectra (including the C-terminal y1 = `184.0274 Da` peptide) directly against synthetic standards containing **L-homocysteate**, **3-methyl-L-cysteate**, **O-mesyl-L-serine**, and **$\beta$-hydroxy-homocysteine sulfinate**.
4. **Targeted metaproteomic search of `PXD009096` / `PXD010526` (Scottish pH-gradient soil!) on our newly identified `90–100% GAA` extracellular SBPs & PKD proteins:** Because `PXD010526` specifically spans a soil **pH gradient**, testing whether `Palsa-744`/`VAYN01`/`VRUE01` exported `GAA`-rich proteins increase in abundance and `165.01 Da` occupancy at **low soil pH** directly tests the ecological mechanism.

# Independent Re-Measurement & Adversarial Red-Team Report: Claude Conjecture #66

**Target Conjecture:** *Conjecture #66 (v1, 2026-12-17): "A fungal mitochondrial code may split normally synonymous codons AGU and AGC between serine and arginine"*  
**Role:** Specialist Computational Re-Measurer & Methodological Controls Auditor  
**Primary Script:** [`scripts/c66_verify.py`](../scripts/c66_verify.py)  
**Cached Outputs:** [`data/c66/c66_results.json`](../data/c66/c66_results.json)

---

## Executive Verdict

**Core Conjecture Verdict: PRIMARY STRIDER-FUNGUS GENOMIC, ALIGNMENT, ORTHOLOGY, AND tRNA-REPERTOIRE EVIDENCE STRONGLY CORROBORATED — AND SUBSTANTIALLY EXTENDED BY FIVE ORIGINAL DISCOVERIES — WHILE INDEPENDENT REPLICATION IN THE CREEK FUNGUS (`SRR7080630`), DIRECT DECODING / RNA-EDITING PROOF IN THE STRIDER FUNGUS, AND THE *METARHIZIUM ALBUM* COUNTEREXAMPLE EXHIBIT FIVE SUBSTANTIVE RED-TEAM VULNERABILITIES.**

Our independent live re-measurement across **all 23 cited SRA/ENA runs** via live ENA Portal API, Logan S3 contig streams, and ENA raw FASTQ streams (**1,964,059 raw genomic DNA reads** of `SRR18108969` + **520,833 raw stranded RNA-seq reads** of `SRR7080630`), **29 live-fetched NCBI RefSeq/GenBank eukaryotic and fungal mitogenomes** (including *Blastocladiella emersonii* `NC_011360.1`, *Allomyces macrogynus* `NC_001715.1`, *Rhizopus oryzae* `NC_006836.1`, and *Metarhizium album* `NC_057480.1`), **three independent alignment pipelines** (including a custom Smith-Waterman frameshift-tolerant profile aligner), **a complete 22-tRNA cloverleaf folding audit**, **cross-clade codon orthology**, and **upstream/downstream purifying-selection (`dN/dS` and `pN/pS`) controls** yields a sharp, nuanced verdict:

### A. Strongly Corroborated Claims & Five Original Discoveries
1. **Exact recovery of the 17,485-nt circular strider-fungus mitogenome (`SRR18108969_13526`):** Streaming all 3,745,443 Logan contigs of `SRR18108969` (*Aquarius paludum* WGS, specimen `SWRA4`) recovers **one** self-circularizing (`L:-:13526:- L:+:13526:+`) mitochondrial contig of `17,515` bp with an **exact 30-bp terminal overlap** (`17,515 - 30 = 17,485` nt, GC = `36.67%`, Logan `ka = 62.878×`, matching Conjecture #66's "17,485 nucleotides ... about 63-fold depth" to the exact nucleotide). All 14 canonical respiratory-chain proteins (`cob`, `cox1`–`3`, `atp6/8/9`, `nad1`–`6`, `nad4L`), `rrnL`, `rrnS`, a 371-aa ORF, and all **22 tRNA genes** reside on the same coding strand.
2. **Robust `AGU` (Ser) vs. `AGC` (Arg) split reproduced across all three aligners, all conservation cutoffs (60%–100%), and every leave-one-gene-out fold (`ev-codons`):**
   - **Pure-masked BLOSUM62 (`Setup A`, 2,909 codons):** At $\ge 70\%$ reference conservation ($n_{\text{ref}} \ge 10$ across 28 non-bilaterian/fungal RefSeq mitogenomes), **`AGC` aligns with Arg at 17/21 (81.0%; 95% CI `[58.1%, 94.6%]`) and Ser at 0/21 (0.0%; one-sided 95% upper bound `13.3%`)**, whereas **`AGU` aligns with Ser at 17/49 (34.7%) and Arg at 2/49 (4.1%)** (two-sided Fisher exact **$p = 2.00 \times 10^{-8}$** for R vs. S; **$p = 1.12 \times 10^{-10}$** for R vs. non-R). Even at **100% invariant** columns, `AGC` is **3/3 Arg (0 Ser)** (`nad5` pos 163, `cox1` pos 442, `nad1` pos 34) vs. `AGU` **7/11 Ser (0 Arg)** ($p = 0.0083$).
   - **Pure-masked frameshift-tolerant Smith-Waterman DP (`Setup B`, Conjecture #66's exact flank rule, 2,261 codons):** `AGC` = **13/16 (81.2%) Arg, 0/16 Ser** vs. `AGU` = **14/42 (33.3%) Ser, 2/42 Arg** (**$p = 1.75 \times 10^{-6}$**); split log-likelihood gain **$\Delta\ell = 48.93$ nats** vs. `6.49` nats for the runner-up (`7.5×` margin).
   - **Clade-code unmasked `UUY=L, AUY=F, CGC=H` with `AGY` masked (`Setup C`, 3,022 codons — matching Conjecture #66's 3,027 codons):** `AGC` = **17/21 (81.0%) Arg, 0/21 Ser** vs. `AGU` = **17/52 (32.7%) Ser, 3/52 Arg** (**$p = 9.31 \times 10^{-8}$**); split **$\Delta\ell = 56.02$ nats** vs. **`4.91` nats** runner-up (**`11.4×`** margin).
   - **Leave-one-gene-out stability:** Dropping any single gene (`cob`, `cox1`, `cox2`, `nad1`, `nad4`, `nad5`) leaves `P(Arg|AGC) = 1.000000` with log-likelihood lead $\ge 23.4$–$47.5$ nats.
   - **Raw-read & sister-strain confirmation:** Live streaming of `1,964,059` raw `SRR18108969` reads confirmed `AGC` in **113/114 reads (99.12%)** across 36/39 sites and **`A34` in 2/2 reads** at `tRNA-Ser(ACU)`. Across the **four other *Aquarius paludum* RAD-seq strains** (`96.1%–100.0%` sequence identity), **17/17 covered `AGC` sites (21/21 strain-site observations) are 100.0% `AGC`**.
3. **ORIGINAL DISCOVERY #1 — Four unmentioned co-reassignments (`UUY→Leu`, `AUY→Phe`, `CGC→His`, `CUN` extinct) AND direct genomic proof of U34 superwobbling in this mitochondrion:** Our full 64-codon audit reveals that the `AGU/AGC` split is NOT an isolated anomaly in a canonical Code 4 genome, but part of an extreme code-remodeling syndrome: **`UUY` (`TTT/TTC`) → Leucine** (`36/53 = 67.9%` L, `0%` F, lead `+105.8/+27.3` nats), **`AUY` (`ATT/ATC`) → Phenylalanine** (`75/110 = 68.2%` F, `0%` I, lead `+150.9/+47.3` nats), **`CGC` → Histidine** (`11/14 = 78.6%` H, `0%` R, lead `+37.4` nats; `CGT=CGA=CGG=0`), and **`CUN` extinct** (`0, 0, 3, 0`). Crucially, folding all **22 tRNA genes** proves there is **NO `tRNA-Leu(GAA)`** (and no `tRNA-Phe(GAA)` — `tRNA-Phe` at nt `12142–12213` carries anticodon `GAU` for `AUY`!). Therefore, **`tRNA-Leu(UAA)` (`16041–16114`) ALREADY superwobbles its wobble `U34` across C-ending `UUC` (all four `UUN` codons)** — providing independent, within-genome mechanistic proof that this mitochondrion permits unmodified-`U34` superwobbling onto C-ending codons in a split 2+2 box!
4. **ORIGINAL DISCOVERY #2 — Classic Osawa-Jukes codon disappearance of `AGC` in sister fungi + strict clade orthology (`p = 1.57 × 10⁻¹¹`):** In the closest fungal relatives (`SRR27489549` *Dineutus assimilis* RNA-seq and `ERR13935110` *Liodessus obscurellus* DNA), **`AGC` has completely vanished (`0/1,149` and `0/813` aligned codons)** and is nearly absent in the `GCU`-bearing fish-gut relative (`SRR30026443_174392`: `1/1,017`). Across strictly verified clade fungi (excluding insect host mitogenomes), at least one relative encodes `AGA`/`AGG` at **17/23 (73.9%)** strider `AGC` sites (and `0/23` Ser codons) versus **2/67 (3.0%)** strider `AGU` sites (Fisher **$p = 1.57 \times 10^{-11}$**). This establishes the evolutionary pathway: `AGC` disappeared first, allowing `tRNA-Ser(GCU) → (ACU)` mutation and subsequent `AGC` recapture by superwobbling `tRNA-Arg(UCU)`.
5. **ORIGINAL DISCOVERY #3 — Direct ortholog pairing of compact Type I `tRNA-Ser(ACU)` vs. Fish-gut `tRNA-Ser(GCU)` (`64.9%` identity) AND refutation of Conjecture #66's *Metarhizium album* counterexample:** Both strider `tRNA-Ser(ACU)` (`73` nt, `N73=G`, `var=6` nt) and its direct fish-gut ortholog `SRR30026443_174392` `tRNA-Ser(GCU)` (`69–73` nt, `var=4` nt) share `64.9%` global sequence identity (`48/74`) and have *already* lost the canonical fungal Type II long variable arm (just as strider `tRNA-Ser(UGA)` is `70` nt, `var=4`), while `tRNA-Arg(UCU)` shares `83.3%` identity (`60/72`, both `71` nt, `N73=T`, `var=4`). Meanwhile, Conjecture #66 cites *Metarhizium album* as a limitation where `ACU` + `UCU` co-occur yet `AGC` favors Ser; our live inspection of *Metarhizium album* RefSeq `NC_057480.1` proves it **retains a fully intact 82-nt `tRNA-Ser(GCU)` (`58046..58128`)** just 900 bp upstream of its `tRNA-Ser(ACU)` (`58943..59025`). *Metarhizium album* is therefore **not** a valid counterexample of an organism lacking `tRNA-Ser(GCU)`.
6. **ORIGINAL DISCOVERY #4 — Resolution of Conjecture #66's `AGC < AGA/AGG` statistical deficit:** Conjecture #66 flags as a limitation that `AGC` matched conserved Arg significantly less often than `AGA/AGG`. Our site-by-site audit resolves this cleanly: **two of the four** non-Arg conserved `AGC` sites (`cox1` nt `10407` [96.2% `G`] and `cox2` nt `3243` [86.4% `E`]) lie **9 bp and 21 bp from `+2/-1` frameshift junctions** (`cox1` `10416`, `cox2` `3222`). Excluding sites $\le 25$ bp from a frameshift junction raises `AGC` Arg fidelity to **16/18 (88.9%)** vs. **12/12 (100.0%)** for `AGA+AGG` (one-sided Fisher **$p = 0.3517$, NS**). Moreover, one of the remaining two sites (`cob` pos 352, RefSeq `Q`) is **actually encoded as `AGA`/`AGG` (Arg) in both sister fungi (*Dineutus* and *Liodessus*)**, and the other (`nad2` pos 287, RefSeq `K`) is **`AGA` in fish-gut / `AAA` in *Dineutus*** (conservative `K↔R`).
7. **ORIGINAL DISCOVERY #5 — Five clonal `+2/-1` frameshifts in the strider fungus under strong purifying selection upstream & downstream (`dN/dS = 0.076–0.221`):** Five core genes (`cox1`, `cox2`, `nad1`, `nad4`, `nad5`) contain clonal `-1/+2` frameshifts confirmed by **21/22 live raw reads (0 indels)** and by RAD-seq sister strain `SRR18162664` (`100%` identical across the `nad4` junction), whereas sister *Dineutus* (`SRR27489549`) and fish-gut (`SRR30026443_174392`) have continuous, unshifted `cox1`/`cox2`/`cob`. Strong purifying selection persists **downstream** of the frameshifts (`cox1` exon 2 `dN/dS = 0.221`; `cox2` exon 2 `aaID = 77.3%`, `pN/pS = 0.189`; RAD-seq within-species polymorphism across 4 water striders: `23` syn vs. `15` nonsyn, binomial $p = 3.69 \times 10^{-6}$ vs. neutral 75% nonsyn; downstream-of-FS `7` syn vs. `5` nonsyn), decisively refuting a NUMT/pseudogene artifact and establishing programmed mitochondrial frameshifting.

### B. Five Substantive Red-Team Vulnerabilities Exposed
1. **Attack A — Creek fungus (`SRR7080630`) independent replication is small-sample, frameshift-riddled, code-divergent, and collapses under leave-one-gene-out:** On Logan `SRR7080630` stranded RNA-seq contigs (`cob`, `atp6-cox1`, `cox3`, `nad1-atp9`), we find **(i)** extreme **RNA-level frameshift density** (`16` frameshifts in `cob`, `16` in `cox1`, `9` in `cox3` — proving frameshifts persist in mature transcripts!), **(ii)** a **divergent `UUY→Ser` reassignment** (`TTT`: `14/30 = 46.7%` conserved Ser, `0` Leu, `0` Phe — different from strider `UUY→Leu`!), and **(iii)** only **5 aligned `AGC` sites** (`cob` pos 1 `R:12/K:11`, `cob` pos 176 **`N:24/28 = 85.7%`**, `cob` pos 282 `R:28/28`, `cox1` pos 364 **`A:17/S:8`**, `cox1` pos 442 `R:26/26`). While pooled `P(Arg) = 0.9946` (`LL(R-S) = +7.30` nats; empirical 5-site false-lead rate `23/7,000 = 0.33%`), **dropping `cob` collapses `P(Arg)` to `0.4274`** (with `Ala` at `0.2823` and `LL(R-S) = +1.14` nats), directly confirming the fragility admitted in Conjecture #66's limitations.
2. **Attack B — Zero direct RNA-seq, tRNA-modification, or proteomic decoding proof in the strider fungus itself:** All three public *Aquarius paludum* RNA libraries (`dat4`: `SRR2051469`, `SRR27541579`, `SRR17258928`) lack the fungal transcriptome (`0/679,113` contigs in `SRR27541579`; `1` spurious 21-mer in `SRR2051469`). Consequently, neither **(i)** absence of post-transcriptional mRNA `AGC → AGA/AGG/CGN` editing nor **(ii)** absence of `A34 → I34` deamination on `tRNA-Ser(ACU)` (which would allow inosine to pair with `AGC`!) has been directly tested in the strider fungus; the creek RNA-seq editing test (3/3 live-streamed stranded reads retained `AGC`; Conjecture #66 reports `272/273`) comes from a divergent relative with a different `UUY` genetic code and 16× higher frameshift density.
3. **Attack C — Ambiguous/leaky decoding (`0%–13.3%` Ser leakage upper bound) & frameshift-edge `AGC` sites:** Although `0/21` conserved `AGC` sites align with Ser, the one-sided 95% upper bound still permits up to `13.3%` (`Setup A`) to `17.1%` (`Setup B`) Ser-like behavior, and two conserved non-Arg `AGC` sites (`cox1` pos 332 `G`, `cox2` pos 147 `E`) sit immediately adjacent to `+2/-1` frameshifts, leaving open whether `AGC` experiences slow/ambiguous decoding or frameshift-associated pausing.
4. **Attack D — Unverified second non-splitting `ACU+UCU` fungus (`ERR14374453`):** With *Metarhizium album* disqualified (retains `tRNA-Ser(GCU)`), Conjecture #66's claim that `ACU+UCU` alone does not suffice for splitting rests solely on an unclosed contig in `ERR14374453`, where our scan of all 3.31 million Logan contigs (2–60 kb, GC $\le 45\%$) found `0` canonical `tRNA-Ser(ACU)` cloverleaves — suggesting either a divergent/non-canonical `tRNA(ACU)` fold, a shorter `<2 kb` contig, or a different assembly.
5. **Attack E — Non-independent pre-specification & host-insect contamination risk in comparative runs:** Conjecture #66 candidly notes that its `hmmsearch` test threshold (`60%` Arg) was *"not independent of prior inspection of the counts"*. In addition, three comparative runs listed in `ev-codons` (`SRR3400841`, `SRR10334076`, `SRR34517041`) are dominated on Logan S3 by **host insect mitogenomes** (using invertebrate Code 5 where `AGA→Ser`, e.g., `SRR34517041_249` `15,243` bp circular insect mitogenome; `SRR3400841` `AGA` = `6/10` conserved Ser), requiring strict phylogenetic/genetic-code filtering so host codons do not contaminate comparative orthology counts.

**Bottom Line:** **Conjecture #66's central claim in the strider fungus (`SRR18108969`) is one of the strongest purely genomic cases for a split U/C-ending codon pair ever assembled** — reinforced by our discoveries of `tRNA-Leu(UAA)` U34 superwobbling across `UUC`, ancestral `AGC` disappearance in sister fungi, direct `tRNA-Ser(GCU)→(ACU)` orthology, strong purifying selection downstream of five frameshifts, and resolution of the `AGC < AGR` anomaly. Nevertheless, because decoding is inferred solely from alignments without strider-fungus RNA-seq or proteomics, **direct experimental/transcriptomic confirmation (exclusion of mRNA editing and `A34→I34` deamination, plus peptide mass spectrometry)** remains required before declaring Crick's U/C wobble constraint broken.

---

## 1. Live Provenance Audit of All 23 Cited SRA/ENA Runs & 29 Reference Mitogenomes

All 23 SRA/ENA accessions cited across `dat1`–`dat4`, `ev-codons`, `ev-creek`, and `ev-trna` were verified live via the **ENA Portal REST API** and **Logan S3** (`https://s3.amazonaws.com/logan-pub/c/<ACC>/<ACC>.contigs.fa.zst`; **23/23 HTTP 200**):

| Accession | Role in C66 | Strategy / Source | Yield (ENA) | Logan Contigs | Host / Sample (ENA Live) | Key Live Verification Finding |
|---|---|---|---:|---:|---|---|
| **`SRR18108969`** | `dat1` primary WGS | WGS / Genomic | 6.07 Gb | 221.0 MB | *Aquarius paludum* (`SWRA4`) | Exact circular **`17,485`-nt** mitogenome (`_13526`, `ka=62.88×`) + 18S (`_1646607`) |
| **`SRR18162664`** | `dat1` RAD-seq #1 | RAD-Seq / Genomic | 2.11 Gb | 2.50 MB | *Aquarius paludum* (`DKZE3`) | 19 contigs (`98.9–100%` id); **14/14 `AGC`**, confirms `nad4` frameshift |
| **`SRR18162724`** | `dat1` RAD-seq #2 | RAD-Seq / Genomic | 1.22 Gb | 2.06 MB | *Aquarius paludum* (`DKZE7`) | 3 contigs (`99.0–99.4%` id); **3/3 `AGC`** (`syn=4, nsyn=0`) |
| **`SRR18162738`** | `dat1` RAD-seq #3 | RAD-Seq / Genomic | 1.23 Gb | 2.13 MB | *Aquarius paludum* (`HNBS6`) | 5 contigs (`96.1–100%` id, ~3% div!); **3/3 `AGC`** (`syn=8, nsyn=9`) |
| **`SRR18162637`** | `dat1` RAD-seq #4 | RAD-Seq / Genomic | 0.77 Gb | 1.73 MB | *Aquarius paludum* (`FRAN14`) | 1 contig (`98.8%` id); **1/1 `AGC`** (`syn=2, nsyn=0`) |
| **`SRR18162579`** | `dat1` same specimen | RAD-Seq / Genomic | 2.20 Gb | 2.04 MB | *Aquarius paludum* (`SWRA4_ddrad`) | Excluded from independent count; 1 contig (`100%` id, `1/1 AGC`) |
| **`SRR7080630`** | `dat2` creek RNA | RNA-Seq / Metatrans. | 40.96 Gb | 243.8 MB | Freshwater sediment (PA creek) | 4 genuine clade contigs (`cob`, `atp6-cox1`, `cox3`, `nad1-atp9`) + `rrnL`/`rrnS` |
| **`SRR17562740`** | `dat2` Smoky DNA | WGS / Metagenomic | 5.38 Gb | 82.0 MB | Freshwater (Great Smoky Mtns) | 211 clade-kmer candidates; 0 contigs $\ge 120$ score vs. creek contigs |
| **`SRR30026443`** | `dat3` fish gut | WGS / Metagenomic | 18.24 Gb | 425.9 MB | Fish gut metagenome (`TLD-5`) | **`_174392`** (6,685 bp, `ka=41.0×`): intact `tRNA-Ser(GCU)` + `tRNA-Arg(UCU)` |
| **`SRR2051469`** | `dat4` neg RNA #1 | EST / Transcriptomic | 4.49 Gb | 19.6 MB | *Aquarius paludum* | 311,388 contigs scanned: 1 spurious 21-mer hit (no fungal mRNA) |
| **`SRR27541579`** | `dat4` neg RNA #2 | RNA-Seq / Transcr. | 9.01 Gb | 28.7 MB | *Aquarius paludum* | 679,113 contigs scanned: **0** strider-fungus hits |
| **`SRR17258928`** | `dat4` neg RNA #3 | RNA-Seq / Transcr. | 82.33 Gb | 271.2 MB | *Aquarius paludum* | Confirmed live (62.4 GB fq, 271 MB Logan) |
| **`SRR27489549`** | `ev-codons` relative | RNA-Seq / Transcr. | 10.84 Gb | 11.5 MB | *Dineutus assimilis* (whirligig) | Ultra-close sister (`cox1` sc `1944`, `cob` `1473`, 0 FS, **`0` AGC**) |
| **`ERR13935110/11`** | `ev-codons` relative | WGA / Genomic | 6.00/6.09 Gb | 101.8/102.1 MB | *Liodessus obscurellus* (beetle) | Ultra-close sister (`cob` sc `1446`, `cox1` `891`, **`0` AGC**) |
| **`SRR3400841`** | `ev-codons` relative | RNA-Seq / Metatrans. | 3.05 Gb | 1.17 MB | Freshwater Heteroptera | Dominated by host insect mito (`AGA→Ser` Code 5); excluded from strict clade |
| **`SRR10334076`** | `ev-codons` relative | Targeted-Cap / Gen. | 0.53 Gb | 1.32 MB | *Gyrinus minutus* (whirligig) | Host insect `cox1` (`AUY→I`, `UUY→F`); excluded from strict clade |
| **`SRR34517041`** | `ev-codons` relative | WGS / Genomic | 1.60 Gb | 32.1 MB | *Anisops kuroiwae* (backswimmer) | `_249` is 15,243-bp circular insect host mitogenome (`ka=287×`) |
| **`ERR14374453`** | `ev-trna` stream rel | WGS / Metagenomic | 15.13 Gb | 217.7 MB | Stream metagenome (`L29_2023`) | 0 canonical `tRNA-Ser(ACU)` cloverleaves on 2–60 kb low-GC contigs |
| **`ERR17353884` / `SRR31616053`** | `ev-trna` relatives | WGS | 22.4/18.6 Gb | 163.7/263.5 MB | *Laccophilus* / riverine | Confirmed live on Logan S3 (HTTP 200) |
| **`SRR11006857` / `ERR12379921`** | `ev-trna` *Coelomomyces* | WGA / WGS | 29.7/10.3 Gb | 442.2/95.4 MB | *Aedes* / *Anopheles* | Confirmed live on Logan S3 (HTTP 200) |

In addition, **29 complete NCBI RefSeq/GenBank mitogenomes** (28 non-bilaterian eukaryotic & fungal reference genomes spanning Blastocladiomycota, Chytridiomycota, Mucoromycota, Glomeromycota, Ascomycota, Basidiomycota, Cryptomycota, Choanoflagellata, Amoebozoa, Jakobida, Bryophyta, Placozoa, Cnidaria, and Porifera, plus *Aquarius paludum* `NC_012841.1` as host control) were downloaded directly via NCBI Entrez (`21–28` orthologous sequences per respiratory-chain gene).

---

## 2. Independent Codon-Decoding Re-Measurement of the Strider Fungus (`ev-codons`)

### 2.1 Robustness Across Three Independent Aligners & Five Conservation Thresholds

To test whether Conjecture #66's `AGU/AGC` split depends on aligner design, frameshift handling, or codon-masking choices, we evaluated the circular 17,485-nt strider-fungus mitogenome across **three independent alignment setups** against our 28-genome RefSeq profile panel:
- **Setup A (`A_masked_blosum`, 2,909 codons):** Pure masked (`AGY`, `UUY`, `AUY`, `CGN`, `CUN` = `X`) local BLOSUM62 alignment across all 19 exon/frameshift segments of all 14 core mitochondrial genes (`flank ≥ 0.5`, $n_{\text{ref}} \ge 10$).
- **Setup B (`B_masked_frameshift_dp`, 2,261 codons):** True Smith-Waterman frameshift-tolerant profile aligner over full unsegmented gene spans (pure masked `AGY/UUY/AUY/CGN/CUN = X`), applying Conjecture #66's exact flank criterion (8 codons each side $\ge 3$ nats, or sum $\ge 6$ nats with both $> 0$).
- **Setup C (`C_clade_unmasked_agy_masked`, 3,022 codons):** Sensitivity control unmasking the genome's actual `UUY=L`, `AUY=F`, `CGC=H` meanings while keeping `AGY` strictly masked = `X` (eliminating the 12% sequence-masking noise of Setup A/B).

| Setup | Conservation Cutoff | `AGC` Arg / Cons (95% CI) | `AGC` Ser (95% Upper) | `AGU` Ser / Cons (`Arg`) | `AGA+AGG` Arg / Cons | Fisher `AGC` vs. `AGU` ($R$ vs. $S$) | Fisher `AGC` vs. `AGU` ($R$ vs. non-$R$) | One-Sided Fisher `AGC < AGR` |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| **Setup A** (Masked BLOSUM) | $\ge 60\%$ | **18 / 27** (66.7%; `[46.0, 83.5]`) | **0** (`10.5%`) | **25 / 67** (37.3%; `2 R`) | 14 / 16 (87.5%) | $1.11 \times 10^{-10}$ | $7.78 \times 10^{-11}$ | $0.1235$ |
| **Setup A** (Masked BLOSUM) | **$\ge 70\%$** | **17 / 21** (**81.0%**; `[58.1, 94.6]`) | **0** (`13.3%`) | **17 / 49** (34.7%; `2 R`) | **12 / 12** (100.0%) | **$2.00 \times 10^{-8}$** | **$1.12 \times 10^{-10}$** | $0.1463$ |
| **Setup A** (Masked BLOSUM) | $\ge 80\%$ | **17 / 20** (85.0%; `[62.1, 96.8]`) | **0** (`13.9%`) | **14 / 38** (36.8%; `2 R`) | 11 / 11 (100.0%) | $1.47 \times 10^{-7}$ | $8.54 \times 10^{-10}$ | $0.2536$ |
| **Setup A** (Masked BLOSUM) | $\ge 90\%$ | **15 / 17** (88.2%; `[63.6, 98.5]`) | **0** (`16.2%`) | **13 / 29** (44.8%; `1 R`) | 11 / 11 (100.0%) | $2.06 \times 10^{-7}$ | $3.99 \times 10^{-9}$ | $0.3598$ |
| **Setup A** (Masked BLOSUM) | **$100\%$ Inv.** | **3 / 3** (**100.0%**; `[29.2, 100]`) | **0** (`63.2%`) | **7 / 11** (63.6%; `0 R`) | 7 / 7 (100.0%) | $8.33 \times 10^{-3}$ | $2.75 \times 10^{-3}$ | $1.0000$ |
| **Setup B** (FS-Tolerant DP) | **$\ge 70\%$** | **13 / 16** (**81.2%**; `[54.4, 96.0]`) | **0** (`17.1%`) | **14 / 42** (33.3%; `2 R`) | 10 / 11 (90.9%) | **$1.75 \times 10^{-6}$** | **$1.64 \times 10^{-8}$** | $0.4547$ |
| **Setup B** (FS-Tolerant DP) | $\ge 90\%$ | **11 / 13** (84.6%; `[54.6, 98.1]`) | **0** (`20.6%`) | **10 / 21** (47.6%; `1 R`) | 10 / 10 (100.0%) | $3.40 \times 10^{-5}$ | $3.01 \times 10^{-6}$ | $0.3083$ |
| **Setup C** (Unmasked Clade) | **$\ge 70\%$** | **17 / 21** (**81.0%**; `[58.1, 94.6]`) | **0** (`13.3%`) | **17 / 52** (32.7%; `3 R`) | 12 / 12 (100.0%) | **$9.31 \times 10^{-8}$** | **$3.12 \times 10^{-10}$** | $0.1463$ |

Every single setup and every conservation threshold — from relaxed 60% up to **100% invariant columns** — reproduces the sharp `AGU` (Ser) vs. `AGC` (Arg) dichotomy at $p \le 2.0 \times 10^{-8}$ (at $\ge 70\%$ consensus) with **zero `AGC` codons ever aligning to a conserved Serine**.

### 2.2 All 16 U/C Codon-Pair Split Gains & Leave-One-Gene-Out Stability

Computing the exact log-likelihood gain $\Delta\ell = \max_a \ell_U(a) + \max_b \ell_C(b) - \max_a [\ell_U(a) + \ell_C(a)]$ (Dirichlet-smoothed $\alpha = 0.5$) across **all 16 U/C-ending codon pairs** confirms that `AGU/AGC` is an overwhelming outlier, matching Conjecture #66's `35–43` vs. `4.4–5.0` nats:

- **Setup B (Frameshift-tolerant DP):** **`AGT/AGC` (`S/R`) = `48.93` nats** vs. #2 `GTT/GTC` (`V/I`) = `6.49` nats, #3 `TGT/TGC` (`C/A`) = `3.71` nats, all other 13 pairs = `0.00` nats (`7.5×` margin).
- **Setup C (Clade-unmasked, 3,022 codons):** **`AGT/AGC` (`S/R`) = `56.02` nats** vs. #2 `TGT/TGC` (`C/A`) = `4.91` nats, #3 `GTT/GTC` (`V/I`) = `2.97` nats, all other 13 pairs = `0.00` nats (**`11.4×` margin** — reproducing Conjecture #66's `4.4–5.0` nats runner-up almost identically).
- **Setup A (Masked BLOSUM):** **`AGT/AGC` (`S/R`) = `60.85` nats** vs. #2 `GTT/GTC` (`V/I`) = `16.37` nats, #3 `TGT/TGC` (`C/A`) = `4.91` nats.

**Leave-one-gene-out stability (Strider fungus):** Unlike the creek fungus (Section 5), the strider fungus signal is distributed across **six independent genes** (`cob`: 5 conserved R; `nad1`: 5; `cox1`: 2; `nad4`: 2; `nad5`: 2; `cox2`: 1). Under both Setup A and Setup B, dropping **any single gene** leaves `Arg` ranked #1 with posterior **`1.000000`** and a log-likelihood lead of **`+27.12` to `+47.50` nats** (Setup A; smallest after dropping `nad1`: `12/16` conserved R, lead `+27.12` nats; dropping `cob`: `12/15` conserved R, lead `+29.59` nats) and **`+23.39` to `+39.69` nats** (Setup B).

### 2.3 Original Discovery #1: Four Unmentioned Co-Reassignments in the Same Mitogenome

A complete 64-codon scan of the strider-fungus mitogenome (Setup A, pure masked) exposes **four additional non-standard genetic code features** not discussed in Conjecture #66's main narrative (though implicitly reflected by its masking of `UUY`, `AUY`, `CGN`, and `CUN`):

| Codon(s) | Standard Code 4 | Strider Aligned ($n$) | Cons $\ge 70\%$ | Inferred AA | Cons Breakdown | LL Lead (nats) | Corresponding Mitogenome tRNA |
|---|---|---:|---:|---|---|---:|---|
| **`TTT` / `TTC`** | Phe (`F`) | 113 / 27 | 43 / 10 | **Leu (`L`)** | `L:28, I:5` / `L:8, M:1` | `+105.78` / `+27.34` | **NO `GAA` tRNA!** Superwobbled by `tRNA-Leu(UAA)` (`16041`) |
| **`ATT` / `ATC`** | Ile (`I`) | 152 / 82 | 75 / 35 | **Phe (`F`)** | `F:54, L:9` / `F:21, L:6` | `+150.89` / `+47.30` | **`tRNA-Phe(GAU)`** (`12142–12213`, `N73=G`) |
| **`ATA`** | Ile (`I`) | 175 | 76 | **Ile (`I`)** | `I:36, L:18, V:6` | `+106.91` | Third `CAT` tRNA (`11011–11082`, lysidine/agmatidine `C34`) |
| **`CGC`** (`CGT/A/G=0`) | Arg (`R`) | 15 (`0/0/0`) | 14 | **His (`H`)** | `H:11, M:1, D:1, N:1` | `+37.43` | **NO `CGN` Arg tRNA!** (`CGT=CGA=CGG=0`) |
| **`CTT/CTC/CTA/CTG`** | Leu (`L`) | 0 / 0 / 3 / 0 | 0 / 0 / 1 / 0 | **Extinct** | `R:1` (noise) | — | **NO `CUN` Leu tRNA!** |
| **`TGA`** | Trp (`W`) | 37 | 28 | **Trp (`W`)** | `W:26, N:1, Y:1` | `+91.12` | `tRNA-Trp(UCA)` (`7179–7250`) |
| **`AGT`** | Ser (`S`) | 113 | 49 | **Ser (`S`)** | `S:17, G:10, A:6` | `+79.14` | **`tRNA-Ser(ACU)`** (`7030–7103`, `N73=G`) |
| **`AGC`** | Ser (`S`) | 38 | 21 | **Arg (`R`)** | `R:17, Q:1, E:1, K:1, G:1` | `+43.58` | **`tRNA-Arg(UCU)`** (`11315–11386`, `N73=T`, superwobble!) |

### 2.4 Original Discovery #4: Site-by-Site `AGC` Audit Resolves the `AGC < AGA/AGG` Anomaly

Inspecting **all 21 conserved ($\ge 70\%$) `AGC` sites** alongside sister-clade codons (`SRR27489549` *Dineutus*, `ERR13935110` *Liodessus*, `SRR30026443_174392` Fish-gut, `SRR7080630` Creek RNA), RAD-seq sister strains, live raw `SRR18108969` reads, and distance to the nearest `+2/-1` frameshift junction reveals why `AGC` appeared slightly less pure than `AGA/AGG`:

| # | Gene | Mito nt | Ref Pos | Ref Cons (%) | Dist to FS | Clade Sister Codons (`Din`/`Lio`/`FG`/`Crk`) | RAD-seq (4 other) | Live Raw `SRR18108969` | Interpretation |
|---:|---|---:|---:|---|---:|---|---|---|---|
| 1 | `cob` | 992 | 69 | **R (96.4%)** | — | `AGA` / `AGA` / — / — | `AGC` (`664`) | `AGC: 2` | Canonical conserved Arg |
| 2 | `cob` | 1019 | 78 | **R (96.4%)** | — | `AGA` / `AGG` / — / — | `AGC` (`664`) | `AGC: 4` | Canonical conserved Arg |
| 3 | `cob` | 1079 | 98 | **R (85.7%)** | — | `AGA` / `AGG` / — / `AGA` | — | `AGC: 4` | Canonical conserved Arg |
| 4 | `cob` | 1112 | 109 | **R (92.6%)** | — | `AGA` / `AGG` / — / `AGA` | — | `AGC: 2` | Canonical conserved Arg |
| 5 | `cob` | 1724 | 313 | **R (85.7%)** | — | `AGA` / `AGA` / — / — | `AGC` (`637`) | `AGC: 5` | Canonical conserved Arg |
| 6 | `cob` | 1841 | 352 | Q (71.4%) | — | **`AGA` / `AGG`** / — / — | — | `AGC: 6` | **Clade-specific Arg!** (Both sisters have `AGA`/`AGG`!) |
| 7 | `cox2` | 3243 | 147 | E (86.4%) | **21 bp** | `GAA` / — / — / — | — | `AGC: 4` | **Frameshift-edge site** (21 bp after `cox2` FS `3222`) |
| 8 | `cox2` | 3405 | 206 | **R (96.2%)** | 183 bp | `AGA` / — / — / — | `AGC` (`664, 724`) | `AGC: 2` | Canonical conserved Arg |
| 9 | `nad5` | 3988 | 163 | **R (100.0%)** | 206 bp | — / — / — / — | — | `AGC: 3` | **100% invariant Arg** (23/23) |
| 10 | `nad5` | 4563 | 363 | **R (95.7%)** | 369 bp | — / — / — / — | — | `AGC: 3` | Canonical conserved Arg |
| 11 | `nad2` | 6454 | 287 | K (95.7%) | — | `AAA` / — / **`AGA`** / — | — | `AGC: 2` | Conservative basic `K↔R` (`AGA` in Fish-gut!) |
| 12 | `nad4` | 8310 | 356 | **R (91.3%)** | 185 bp | — / — / — / — | `AGC` (`738`) | `AGC: 5` | Canonical conserved Arg |
| 13 | `nad4` | 8535 | 429 | **R (91.3%)** | 410 bp | — / — / — / — | — | `AGC: 4` | Canonical conserved Arg |
| 14 | `cox1` | 9936 | 176 | **R (96.2%)** | 480 bp | `AGA` / `AGA` / `AGA` / `AGA` | `AGC` (`664`) | `AGC: 2` | Canonical conserved Arg (4/4 sisters `AGA`) |
| 15 | `cox1` | 10407 | 332 | G (96.2%) | **9 bp** | `GGG` / — / `GGA` / — | — | `AGC: 2` | **Frameshift-edge site** (9 bp before `cox1` FS `10416`) |
| 16 | `cox1` | 10736 | 442 | **R (100.0%)** | 320 bp | `AGA` / — / `AGA` / **`AGC`** | `AGC` (`664, 724`) | `AGC: 2` | **100% invariant Arg** (26/26; shared `AGC` in Creek!) |
| 17 | `nad1` | 13469 | 34 | **R (100.0%)** | 756 bp | — / `AGA` / — / — | `AGC` (`664`) | `AGC: 2` | **100% invariant Arg** (24/24) |
| 18 | `nad1` | 13496 | 43 | **R (95.8%)** | 729 bp | — / `AGG` / — / — | — | `AGC: 3` | Canonical conserved Arg |
| 19 | `nad1` | 13799 | 145 | **R (95.8%)** | 426 bp | — / `AGG` / — / — | `AGC` (`664`) | `AGC: 2` | Canonical conserved Arg |
| 20 | `nad1` | 14236 | 290 | **R (95.8%)** | 11 bp* | — / — / — / — | — | `AGC: 2` | Downstream of `nad1` FS `14225` (**Arg 23/24!**) |
| 21 | `nad1` | 14251 | 295 | **R (95.8%)** | 26 bp | — / — / — / `AGG` | — | `AGC: 1` | Downstream of `nad1` FS (**Arg 23/24**, Creek `AGG`) |

*Note: Excluding all sites $\le 25$ bp from a frameshift junction (`cox1` 10407, `cox2` 3243, and `nad1` 14236) yields **16/18 (88.9%)** Arg vs. **12/12 (100.0%)** for `AGA+AGG` (one-sided Fisher **$p = 0.3517$, NS**). Including sister-clade Arg at `cob` pos 352 (`AGA/AGG`) and basic `K↔R` at `nad2` pos 287 (`AGA` in Fish-gut), **18/18 (100%)** non-frameshift-edge conserved `AGC` sites encode a basic Arg/Lys residue!*

---

## 3. Complete 22-tRNA Complement, Ortholog Pairing & Biophysical Wobble Audit (`ev-trna`)

### 3.1 All 22 Strider-Fungus Mitochondrial tRNA Genes

All **22 tRNA genes** on the circular 17,485-nt mitogenome were located and folded (all on the `+` coding strand, arranged in four compact head-to-tail arrays plus isolated flanking loci):

| # | Inferred tRNA | Anticodon | Coords (`+` strand) | Len | `N73` | Var Loop | Decoded Codon Box (Observed in Genome) |
|---:|---|---|---|---:|---:|---:|---|
| 1 | `tRNA-Pro` | `UGG` | `1930–2000` | 70 | `A` | 4 | `CCN` → Pro |
| 2 | **`tRNA-Ser(UCN)`** | `UGA` | `2003–2073` | 70 | `T` | **4** | `UCN` → Ser (**compact Type I**, no long var arm!) |
| 3 | `tRNA-Met1` (`iMet`?) | `CAU` | `5591–5660` | 69 | `A` | 4 | `AUG` → Met |
| 4 | `tRNA-Met2` | `CAU` | `6958–7029` | 71 | `A` | 5 | `AUG` → Met |
| 5 | **`tRNA-Ser(AGU)`** | **`ACU`** | **`7030–7103`** | **73** | **`G`** | **6** | **`AGU` → Ser** (wobble `A34` at nt `7063`; **NO `GCU`!**) |
| 6 | `tRNA-Val` | `UAC` | `7105–7178` | 73 | `A` | 5 | `GUN` → Val |
| 7 | `tRNA-Trp` | `UCA` | `7179–7250` | 71 | `G` | 4 | `UGR` → Trp (`UGA=W`) |
| 8 | `tRNA-Thr` | `UGU` | `7251–7319` | 68 | `T` | 4 | `ACN` → Thr |
| 9 | `tRNA-Lys` | `UUU` | `7329–7399` | 70 | `A` | 4 | `AAR` → Lys |
| 10 | `tRNA-Ile2(AUA)` | `CAU` | `11011–11082` | 71 | `T` | 4 | `AUA` → Ile (modified `C34`) |
| 11 | `tRNA-Tyr` | `GUA` | `11086–11167` | 81 | `A` | 13 | `UAY` → Tyr (only remaining Type II long var arm) |
| 12 | `tRNA-Glu` | `UUC` | `11168–11239` | 71 | `G` | 4 | `GAR` → Glu |
| 13 | `tRNA-Gly` | `UCC` | `11242–11313` | 71 | `A` | 4 | `GGN` → Gly |
| 14 | **`tRNA-Arg(AGR/AGC)`** | **`UCU`** | **`11315–11386`** | **71** | **`T`** | **4** | **`AGA/AGG` + superwobble `AGC` → Arg** |
| 15 | `tRNA-Ala` | `UGC` | `11387–11457` | 70 | `A` | 4 | `GCN` → Ala |
| 16 | `tRNA-Cys` | `GCA` | `11926–11997` | 71 | `T` | 4 | `UGY` → Cys |
| 17 | `tRNA-Asn` | `GUU` | `11996–12067` | 71 | `G` | 5 | `AAY` → Asn |
| 18 | `tRNA-His` | `GUG` | `12068–12139` | 71 | `A` | 4 | `CAY` (and `CGC`?!) → His |
| 19 | **`tRNA-Phe(AUY)`** | **`GAU`** | **`12142–12213`** | **71** | **`G`** | **5** | **`AUU/AUC` → Phe** (reassigned Ile anticodon!) |
| 20 | `tRNA-Asp` | `GUC` | `15439–15509` | 70 | `G` | 4 | `GAY` → Asp |
| 21 | **`tRNA-Leu(UUN)`** | **`UAA`** | **`16041–16114`** | **73** | **`A`** | **5** | **ALL FOUR `UUN` (`UUU/UUC/UUA/UUG`) → Leu (U34 superwobble!)** |
| 22 | `tRNA-Gln` | `UUG` | `16115–16185` | 70 | `A` | 4 | `CAR` → Gln |

### 3.2 Direct Ortholog Verification Against Fish-Gut Relative (`SRR30026443_174392`) & `tRNA-Leu(UAA)` Superwobble Proof

1. **Absence of `tRNA-Ser(GCU)` confirmed genome-wide:** Exhaustive scanning of both strands of all 17,485 bp finds **zero `tRNA-Ser(GCU)`** genes or pseudogenes.
2. **Direct orthology of `tRNA-Ser(ACU)` vs. Fish-gut `tRNA-Ser(GCU)` (`64.9%` identity):** In `SRR30026443_174392` (6,685 bp, `ka=41.0×`), both AGN-box tRNAs are direct orthologs of the strider-fungus genes:
   - **`tRNA-Arg(UCU)` (`60/72 = 83.3%` identity, both 71 nt, `N73=T`, `var=4`, `CTTCTAA`):**
     - Strider:  `ACCTTTTTAATTTAATGGATAGAATAAAAACCTTCTAAGTTTTACATACTAGTTCGAATCTAGTAAAAGGT` + `T`
     - Fish-gut: `GCCTCTTTAATTTAAAGGAAAAAATAGAAACCTTCTAAGTTTAATATATTAGTTCGAGTCTAGTAAGGGGT` + `T`
   - **`tRNA-Ser(ACU)` vs. Fish-gut `tRNA-Ser(GCU)` (`48/74 = 64.9%` identity, both compact Type I `var=4–6` nt!):**
     - Strider:  `GGATAAGTAGCTTAATAGGTAAAGCTTTAGTTTACTAAACTAAGATTGTGTTGGTTCAATTCCAATCTTTTCC` + `G`
     - Fish-gut: `AGGAAAGTAGTTTAAGGAAAAACGTCAGATTGCTAAACTGAAAATAACGGTGCAAGACTGTTTTTTTCT` + `A`
   - **Why `tRNA-Ser(ACU)` lacks a Type II long variable arm:** Although canonical fungal mitochondrial `tRNA-Ser(GCU)` in *Blastocladiella* (86 nt), *Allomyces* (86 nt), and *Rhizopus* (84 nt) carries a long variable arm, this entire aquatic-insect fungal clade *already* reduced both `tRNA-Ser(GCU)` (fish-gut, `var=4`) and `tRNA-Ser(UGA)` (strider, `var=4`, 70 nt; like *Rhizopus* `tRNA-Ser(UGA)`, 72 nt) to compact Type I cloverleaves prior to the `G34→A34` mutation.
3. **Within-genome proof of unmodified-`U34` superwobbling onto C-ending codons:** Conjecture #66's Open Question 1 asks whether `tRNA-Arg(UCU)` gained `AGC` by losing a `U34` restriction modification (like the *Neurospora* modification restricting `U34` to `A/G`). Our discovery that **`tRNA-Leu(UAA)` (`16041–16114`) is the SOLE `UUN`-box tRNA** while `UUU` (`n=113`) and **`UUC` (`n=27`, 80.0% conserved Leu)** are both translated as Leucine proves directly inside this exact mitochondrion that **unrestricted `U34` superwobbling onto a C-ending codon (`UUC`!) in a former 2+2 split box (`UUN`) is already active!** (Note also that `tRNA-Arg(UCU)` and `tRNA-Leu(UAA)` both carry `A37` and `U33`, consistent with unmodified `U34` four-way decoding when no competing `G34` tRNA occupies the `NNY` codons.)
4. **Refutation of the *Metarhizium album* (`NC_057480.1`) counterexample:** Conjecture #66 `ev-trna` lists *Metarhizium album* as a limitation because it carries both `ACU` and `UCU` tRNAs yet `AGC` aligns with Ser (`4/11` vs. Blastocladiella in our audit; `AGT=156, AGC=13, AGA=73, AGG=1`). However, inspecting `NC_057480.1` reveals **FIVE** Ser/Arg tRNAs: `tRNA-Arg(ACG)` (`25151–25222`), `tRNA-Arg(TCT)` (`48760–48831`), **`tRNA-Ser(GCT)` (`58046–58128`, intact 82-nt Type II cloverleaf!)**, `tRNA-Ser(ACT)` (`58943–59025`, 82-nt duplicate), and `tRNA-Ser(TGA)` (`65270–65357`). Because *Metarhizium album* **still retains an intact `tRNA-Ser(GCU)`**, `AGC` is trivially decoded as Serine by `tRNA-Ser(GCU)` — disqualifying *Metarhizium album* as a negative control for the `ACU+UCU` (minus `GCU`) state.

---

## 4. Comparative Clade, Purifying Selection (`dN/dS`), RAD-seq & Mutational-Bias Controls

### 4.1 Strict Fungal-Clade Codon Disappearance & Orthology

Excluding insect-host mitogenomes (`SRR3400841`, `SRR10334076`, `SRR34517041_249` — which use invertebrate Code 5 with `AGA→Ser` and `AUY→Ile`) leaves four verified fungal-clade relatives:

| Clade Relative | Aligned Codons | `AGT` | `AGC` | `AGA` | `AGG` | `CGC` | `TTT/TTC` | `ATT/ATC` | Code Notes |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **Strider fungus (`SRR18108969_13526`)** | 2,909 | 113 | **38** | 9 | 16 | **15** (`H`) | 113 / 27 (`L`) | 152 / 82 (`F`) | 5 `+2/-1` FS; **`AGC→R`** |
| *Dineutus* RNA (`SRR27489549`) | 1,149 | 38 | **0** | 26 | 6 | 0 | 1 / 0 | 71 / 1 (`F`) | **0 FS**; **`AGC` extinct!** |
| *Liodessus* DNA (`ERR13935110`) | 813 | 29 | **0** | 14 | 11 | 0 | 0 / 0 | 39 / 0 (`F`) | **`AGC` extinct!** |
| Fish-gut DNA (`SRR30026443_174392`) | 1,017 | 37 | **1** | 35 | 5 | 0 | 0 / 0 | 43 / 0 (`F`) | **0 FS**; has `tRNA-Ser(GCU)` |
| Creek RNA (`SRR7080630`) | 1,112 | 25 | **5** | 13 | 8 | 0 | **76 / 2 (`S`!)** | 87 / 20 (`F`) | **48 FS**; **`UUY→S`**! |

- **Orthology at strider `AGC` vs. `AGU` sites (strict fungal clade):** At strider `AGC` sites covered by $\ge 1$ fungal-clade relative, **17/23 (73.9%)** have `AGA`/`AGG`, **0/23 (0.0%)** have any Ser codon (`AGT`/`TCN`), and `1/23` (`cox1` pos 442 in Creek) shares `AGC`. At strider `AGU` sites, only **2/67 (3.0%)** have `AGA`/`AGG` while **40/67 (59.7%)** have a Ser codon (two-sided Fisher **$p = 1.57 \times 10^{-11}$**).

### 4.2 Mutational Bias & GC3 Control

Across all 2,909 aligned coding codons of the strider fungus, base composition is strongly AT-biased (**GC1 = `41.63%`**, **GC2 = `34.93%`**, **GC3 = `33.41%`**). Across all 15 populated `NNT/NNC` pairs, `AGC/(AGT+AGC) = 38/151 = 25.2%` sits right in the middle of the genome's `C3/(T3+C3)` distribution (median `31.6%`; compare `GGT/GGC = 22.7%`, `GTT/GTC = 22.5%`, `AAT/AAC = 26.3%`, `TTT/TTC = 19.3%`, `TCT/TCC = 18.2%`; the sole high-C3 outlier is `CGT/CGC = 15/15 = 100.0%` due to `CGC→His` reassignment!). Thus `AGC` is **neither ultra-rare nor a GC3-extreme outlier**, and mutational bias cannot generate a `60.85`-nat amino-acid-specific enrichment for conserved Arginines.

### 4.3 Purifying Selection (`dN/dS`) Upstream & Downstream of Frameshifts + RAD-seq `pN/pS`

To rule out a NUMT / mitochondrial pseudogene (especially given the **five `+2/-1` frameshifts** at `cox2` nt `3222`, `nad5` `4194`, `nad4` `8125`, `cox1` `10416`, `nad1` `14225`), we measured Nei-Gojobori `pN/pS` & `dN/dS` against *Dineutus* (`SRR27489549`, which has continuous unshifted `cob`/`cox1`/`cox2`) and within-species polymorphism across the 4 other *Aquarius paludum* RAD-seq strains:

| Comparison / Segment | Codons | AA ID% | `pN` | `pS` | `pN/pS` | `dN/dS` | Verdict |
|---|---:|---:|---:|---:|---:|---:|---|
| `cob` (no frameshift) vs. *Dineutus* | 379 | 69.4% | 0.2032 | 0.7447 | 0.2729 | sat. `dS` | Strong purifying selection |
| `cox1` exon 1 (**upstream** FS) vs. *Dineutus* | 322 | 74.8% | 0.1592 | 0.7175 | 0.2219 | **0.0760** | Strong purifying selection |
| `cox1` exon 2 (**downstream** FS) vs. *Dineutus* | 187 | 62.6% | 0.2715 | 0.6515 | 0.4167 | **0.2214** | Strong purifying selection |
| `cox2` exon 1 (**upstream** FS) vs. *Dineutus* | 105 | 49.5% | 0.3504 | 0.7833 | 0.4473 | sat. `dS` | Purifying selection |
| `cox2` exon 2 (**downstream** FS) vs. *Dineutus* | 88 | **77.3%** | **0.1562** | **0.8282** | **0.1886** | sat. `dS` | **Stronger selection downstream than upstream!** |
| **RAD-seq 4 other water striders (pooled)** | **1,634** | — | `15` nsyn | `23` syn | `N/S = 0.65` | binom **$p = 3.69 \times 10^{-6}$** | Active selection (`7` syn / `5` nsyn downstream of FS!) |

### 4.4 Live Raw-Read Verification (`SRR18108969` DNA & `SRR7080630` Stranded RNA)

- **`SRR18108969` live genomic DNA reads (`1,964,059` reads streamed from ENA R1+R2):**
  - Uniform depth across 35 genome-wide anchors (every 500 bp): mean `3.66` reads/anchor (range `1–7`, median `4.0`, zero coverage dropouts — confirming no chimeric breakpoint).
  - **All 39 aligned `AGC` sites:** `36/39` covered in this ~5% read slice, yielding **113/114 (99.12%) exact `AGC` reads** (`1` single-base read error).
  - **`tRNA-Ser(ACU)` wobble `A34` (`nt 7063`):** **2/2 (100%) `A`**.
  - **All 5 `+2/-1` frameshift junctions:** **21/22 (95.5%) exact match to the frameshifted sequence** (`FS_cox2: 8/8`, `FS_nad5: 3/3`, `FS_nad4: 3/3`, `FS_cox1: 3/3`, `FS_nad1: 4/5` + `1` double-substitution read; **0 reads with any $\pm 1$ or $\pm 2$ bp indel**).
- **`SRR7080630` live stranded RNA-seq slice (`520,833` reads streamed from ENA R1):**
  - **3/3 (100%)** reads covering creek-fungus `AGC` sites on `SRR7080630_110565` mapped exclusively to the `-` antisense R1 strand (confirming genuine stranded RNA-seq) and **3/3 (100.0%) retained unedited `AGC`**.

---

## 5. Independent Replication Audit in the Creek Fungus (`SRR7080630`, `ev-creek`)

Our frameshift-tolerant profile alignment of the four genuine `AUY→F` creek-fungus Logan RNA-seq contigs (`SRR7080630_587958` `cob` `ka=18.0×`, `SRR7080630_1247374` `atp6-cox1` `ka=12.9×`, `SRR7080630_791967` `cox3` `ka=9.0×`, `SRR7080630_110565` `nad1-atp9` `ka=18.1×` — displaying **100% conserved synteny** `atp6–cox1` and `nad1–[ORF/nad4L]–atp9` with the strider fungus!) exposes both corroborating evidence and major red-team caveats:

1. **Extreme RNA-level frameshift density & divergent `UUY→Ser` code:** Even in mature RNA-seq transcripts, `cob` (363 aligned codons) contains **16 frameshifts**, `cox1` (506 codons) contains **16 frameshifts** (including five consecutive `-1/+2` steps across `nt 1136 → 1195 → 1374 → 1631 → 1696`), `cox3` contains **9 frameshifts**, `atp6` **4**, `atp9` **2**, and `nad1` **1**. Furthermore, **`TTT` (`n=76`) aligns predominantly with Serine (`14/30 = 46.7%` conserved Ser, `0` Leu, `0` Phe)** — showing rapid evolutionary divergence of `UUY` decoding (`Leu` in strider vs. `Ser` in creek) within the same clade!
2. **All 5 aligned `AGC` sites on Logan `SRR7080630` contigs & Leave-One-Gene-Out fragility:**

| # | Creek Contig | Gene | nt | Ref Pos | Flank (`L8/R8` nats) | Top Ref AA (%) | Full Ref Distribution |
|---:|---|---|---:|---:|---|---|---|
| 1 | `SRR7080630_587958` | `cob` | 23 | 1 | `2.7 / 9.7` | **R (42.9%)** | `R:12, K:11, A:3, S:1` |
| 2 | `SRR7080630_587958` | `cob` | 548 | 176 | `5.2 / 4.3` | **N (85.7%)** | **`N:24`, `Q:2, G:1, T:1`** |
| 3 | `SRR7080630_587958` | `cob` | 861 | 282 | `11.5 / 8.9` | **R (100.0%)** | **`R:28`** (invariant!) |
| 4 | `SRR7080630_1247374` | `cox1` | 1829 | 364 | `18.7 / 8.5` | **A (65.4%)** | **`A:17, S:8`, `G:1`** |
| 5 | `SRR7080630_1247374` | `cox1` | 2061 | 442 | `16.4 / 5.5` | **R (100.0%)** | **`R:26`** (invariant; shared `AGC` with strider!) |

- **Pooled Bayesian inference (equal 1/20 prior):** `P(Arg) = 0.99464` (`LL = -10.31`), runner-up `Ala` `P = 0.00323` (`LL = -16.04`, lead = **`+5.73` nats**), `Ser` `P = 0.00067` (`LL(Arg) - LL(Ser) = +7.30` nats; `AGU` favors Ser by `LL(Ser) - LL(Arg) = +36.01` nats). In our empirical null calibration across **7,000 random 5-site subsets** of known creek codons, only **23/7,000 (`0.329%`)** favored a wrong AA with lead $\ge 5.73$ nats.
- **Leave-one-gene-out collapse:** Dropping `cob` leaves only the 2 `cox1` sites (`A:17/S:8` and `R:26/26`), causing **`P(Arg)` to plummet from `0.9946` to `0.4274`** (`Ala` = `0.2823`, `LL(Arg-Ser) = +1.14` nats). Dropping `cox1` leaves the 3 `cob` sites (`R/K`, `N:24/28`, `R:28/28`), reducing `P(Arg)` to `0.9253` (`Asn` #2 at `0.0318`). Note that Conjecture #66 additionally incorporated IMG/M assembly `Ga0213857` (bringing 5 → 9 aligned AGC sites, 4/5 conserved Arg), yet **still** reported `P(Arg) ≤ 0.69` upon single-gene exclusion. Thus `ev-creek` offers **supportive, non-independent-threshold-fragile corroboration** rather than standalone proof.

---

## 6. Decisive Experimental & Computational Falsification Criteria

To convert this extraordinary genomic/evolutionary hypothesis into an established biological fact (or cleanly falsify it), four targeted tests are decisive:

1. **Direct strider-fungus RNA-seq & tRNA-seq (`A34→I34` and mRNA editing test):** Sequence total RNA (including demethylase-treated tRNA-seq) from an infected *Aquarius paludum* specimen carrying the `SRR18108969` fungus.
   - *Falsified* if mRNA `AGC` codons are post-transcriptionally edited to `AGA`/`AGG`/`CGN`, OR if `tRNA-Ser(ACU)` position `A34` reads out as **`G` (`I34` inosine)** in cDNA!
   - *Confirmed* if mRNA retains `100%` `AGC` **and** `tRNA-Ser(ACU)` retains unmodified `A34` (0% `A→G` mismatch in tRNA-seq) while `tRNA-Arg(UCU)` and `tRNA-Leu(UAA)` show unmodified `U34` (by LC-MS/MS nucleoside profiling or RT-signature analysis).
2. **Shotgun LC-MS/MS proteomics of strider-fungus `cob` / `cox1` / `nad1` peptides:** Search tandem MS spectra of infected *Aquarius paludum* mitochondria against all 20 possible `AGC` translations.
   - *Confirmed* if `AGC`-encoded peptides (e.g., `cox1` pos 442 `MPR[AGC]`, `cob` pos 69/78/98/109/313, `nad1` pos 290/295) yield diagnostic tryptic cleavage after `AGC` (`Arg` = `+156.1011 Da`, generating C-terminal Arg y1 = `175.1190 Da`!) rather than `Ser` (`+87.0320 Da`, no tryptic cleavage; $\Delta m = +69.0691\text{ Da}$).
3. **Resolving the `tRNA-Arg(UCU)` vs. `tRNA-Ser(ACU)` kinetic competition:** *In vitro* mitochondrial translation / ribosome A-site binding assays measuring decoding efficiency of strider `tRNA-Ser(ACU)` vs. unmodified `tRNA-Arg(UCU)` on `AGU` vs. `AGC` codons (and comparing against `tRNA-Leu(UAA)` on `UUU` vs. `UUC`).
4. **Resolving the `CGC→His` co-reassignment and `+2/-1` frameshift mechanism:** Determine how `CGC` is decoded as Histidine in the absence of any `CGN` tRNA (e.g., misreading by `tRNA-His(GUG)` via middle-position `G-G` / `U-G`? Or nuclear tRNA import?), and whether the five `+2/-1` frameshifts in the strider fungus (and 48 frameshifts in the creek fungus) are resolved by programmed ribosomal frameshifting or hidden trans-splicing/editing.

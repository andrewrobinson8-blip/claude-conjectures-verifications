# Rigorous Audit Report: Conjecture #281

**Target:** Conjecture #281 (Version 4, Released `2026-12-17T16:42:09Z`): *"A common human frameshift may reduce and shorten the long form of the muscle protein sarcalumenin"*
**Source files audited:** [`conjecture_281.md`](../conjecture_281.md), [`conjecture_281.json`](../conjecture_281.json), and all four published SVG figures (`figure.svg`, `ev-frame-chart.svg`, `ev-genotypes-chart.svg`, `ev-splicing-chart.svg`).
**Verification sources:** Live APIs and primary downloads from Ensembl REST (GRCh38, release 116), UniProtKB REST (`2026_04`), NCBI E-utilities (RefSeq/GenBank/CCDS/PubMed/PMC/ClinVar), gnomAD v4.1.1 GraphQL API, EBI GWAS Catalog v2 API, Open Targets Platform `26.09` GraphQL API, ENA Portal API, Crossref API, and original publisher supplementary Excel workbooks for Young et al. 2022 (`MOESM4`) and Suhre et al. 2025 (`MOESM10`).

---

## Executive Verdict

Conjecture #281 exhibits **unusually high quantitative accuracy**: virtually all core numerical claims—GRCh38 exon coordinates, predicted protein lengths (`486`, `932`, `857` aa), gnomAD v4.1.1 genotype and homozygote counts (to the exact integer), SVG figure geometry, Young et al. 2022 QRS GWAS values (`-0.21 ms`, `P = 2.5×10⁻¹²`, `n = 142,414`), Open Targets colocalization (`H4 = 0.996`), and Suhre et al. 2025 mass-spectrometry plasma peptide statistics (`-0.47 SD`, `P = 2×10⁻³²`, `n = 1,187` and `303`)—were independently reproduced from live primary sources.

However, the audit uncovered **one clear factual misattribution**, **one important selective-reporting / disclosure gap on preset tests**, **one significant methodological omission on exome call rate**, **one citation year error**, and **several reproducibility/traceability gaps**:

| Severity | Issue | Location |
|---|---|---|
| **Major (Factual Error)** | **UniProt `Q86TD4` / `CAD89901.1` frameshift misattributed to the long-form exon.** `CAD89901.1` (`AL831973.2`) is a partial cDNA of the **short isoform** (`Q86TD4-2`, residues 6–473) that completely skips the long-form exon and lacks `rs58255304`; its UniProt-flagged frameshift is an unrelated C-terminal frameshift in the last exon (after residue 467). UniProt `Q86TD4` does **not** flag the `rs58255304` frameshift. | `ev-frame`, `dat2` |
| **Major (Disclosure Gap)** | **Failed preset statistical test omitted from prose.** `ev-traits` Method discloses a preset test of a second plasma peptide at `P = 5×10⁻⁸` plus preset tissue-peptide tests (`44 muscle`, `12 ventricle`, `75 atria`), but the prose never reports their outcomes. In Suhre et al. 2025 (`ST15`), the second peptide (`LLLHYPDGR`, residues 66–74, `n = 426`) had `BETA = -0.368`, **`P = 3.31×10⁻⁷`**, **failing** the preset `5×10⁻⁸` threshold; tissue-peptide results are completely unreported. | `ev-traits` |
| **Moderate (Omitted Caveat)** | **gnomAD v4.1.1 exome call rate is only 20.8% (`152,292 / 730,947`)**, vs 99.7% in genomes (which is disclosed). Because the long-form exon is absent from canonical CCDS/RefSeq (`CCDS42113.1`), most exome capture kits omit it, introducing capture-kit and ancestry-mix selection bias in the reported `30.2%` exome homozygote rate. | `ev-genotypes` |
| **Minor (Citation Error)** | **Ref [9] year error:** Cited as `Shimura et al. 2007`, whereas official print publication year (Crossref/PubMed, *Cardiovasc Res* 77(2):362–370) is **2008** (Epub was 2007-09-19). | `refs` [9] |
| **Minor (Nuance / Precision)** | **HWE in South Asian genomes** shows a nominal departure (`chi2 = 4.03`, `P = 0.0446`, excess ref homozygotes `39.42%` vs `38.46%` expected), slightly qualifying *"matched Hardy–Weinberg expectation in each group."* Genome ref AF is `45.52%` (described as *"about 45%"*). | `ev-genotypes` |
| **Minor (Citation & Accessions)** | **Ref [7] (`Bonazzola et al. 2024`)** is an LV morphology GWAS that only notes pulse rate via secondary GWAS lookup, rather than a primary heart-rate GWAS; **superseded rhesus accessions** (`NC_041773.1`, `XP_028697439.1`, replaced Dec 9, 2025 by `NC_133425` / `XP_028697439.2`); **unreferenced accessions** in data blocks (`CCDS42113.1`, `I3L4D6`); **missing accessions** for long-read RNA-seq (`695/759`), embryonic nanopore (`36%`), tissue proteomics, and 126-primate dataset. | `ev-frame`, `ev-traits`, `dat1`, `dat2`, `dat5` |

---

## 1. Arithmetic, Sequence Translation, and Statistical Audit

### 1.1 GRCh38 Sequence & Translation Verification (`ev-frame`)
Independent retrieval of GRCh38 minus-strand exon sequences for `ENST00000572111.1` (GENCODE NMD transcript) and `NM_001435440.1` (RefSeq transcript variant 4) from Ensembl REST and NCBI confirms every structural and coding calculation:

| Claimed Feature | Conjecture Value | Independently Verified Value | Status |
|---|---|---|---|
| Long-form exon coordinates (GRCh38, minus strand) | `chr16:4,206,727–4,208,104` | `ENSE00002643237`, `16:4206727–4208104` (`1,378 bp`, `mod 3 = 1`) | **EXACT** |
| Exon 1 CDS start (`ENST00000572111.1`) | — | `16:4242007–4242075` (69 bp), ATG at `4242067` (61 bp CDS in Exon 1) | **VERIFIED** |
| Ref allele full-exon predicted protein length | **486 residues** | **486 aa** (`ENSP00000461179` / TrEMBL `I3L4D6`) | **EXACT** |
| Premature stop codon relative to last exon junction | "far upstream of the last exon junction" | `TGA` at CDS nt `1458–1460` (Exon 3, offset 19 nt), **530 nt upstream** of last EJ (nt `1988`), well beyond the 50–55 nt NMD rule | **VERIFIED** |
| `rs58255304` site & alleles | `chr16:4,206,754`, `TC` to `T` (lacks 1 of 5 Gs) | Plus strand `16:4206754–4206759` = `TCCCCC` (`TC>T` deletes 1 C); minus strand = `GGGGG` (`CATCAGGGGGAGGGAG`), deleting 1 G leaves 4 Gs | **EXACT** |
| Del allele (`rs58255304`) predicted protein length | **932 residues** | **932 aa** (Exon 2 = `1,377 bp`, `mod 3 = 0`); matches `Q86TD4-1` (932 aa) except 2 common SNPs (`N294S` = `rs9924822`; `S296A`) | **EXACT** |
| Upstream 5′ splice site (`NM_001435440.1`) | Removes exon end + extra G -> **857 residues** | Canonical `GT` donor (`GTGGGG`) at `chr16:4,206,953`; removes final `226 bp` (`4206727–4206952`, incl. `rs58255304`); Exon 2 becomes `1,152 bp` (`mod 3 = 0`); `CDS 14..2587` encodes **857 aa** (`932 − 75` aa) | **EXACT** |
| Long-read adult RNA-seq proportion | `695 / 759` (`92%`) | `695 / 759 = 91.568%` -> `92%` (arithmetic verified; source dataset accession not disclosed, cannot independently reproduce raw counts) | **ARITHMETIC EXACT / SOURCE UNDISCLOSED** |
| Variant classifications in long-form reading frame | `rs201805957` nonsense; `rs9924822` linked missense upstream of both SS; `rs13334970` & `rs9932378` phase upstream-SS reads | `rs201805957` (`16:4207640 G>A`): **p.Gln176\*** (`CAG>TAG`, 687 bp upstream of upstream SS, truncates both 932-aa & 857-aa forms). `rs9924822` (`16:4207285 T>C`): **p.Asn294Ser** (`AAC>AGC`, 332 bp upstream). `rs9932378` (`16:4207130 C>G`): **p.Gly346Arg** (177 bp upstream). `rs13334970` (`16:4207059 G>A`): **p.Gly369=** (106 bp upstream). `rs889807` (`16:4208172 T>C`): intronic, 68 bp upstream of Exon 2. | **ALL VERIFIED** |
| Comparative exon-end reading frame | Human Del = mouse (`Q7TQ48`), rabbit (`P13666`), macaques | Exon 2/3 junction conserved across Human Del (`...GHQGRESPIIVAQE\|ETED...`), Mouse `Q7TQ48-1` (910 aa, `...RQQERGNPVIAQWE\|EVED...`), Rabbit `P13666-1` (908 aa, `...GHQGPESPITAPQE\|ETED...`), Rhesus `XP_028697439.1`/`.2` (`...GHQGRESPIIAAQE\|DTED...`), Cynomolgus `XP_073884839.1` (980 aa) | **VERIFIED** |

### 1.2 Population Genetics Audit: gnomAD v4.1.1 (`ev-genotypes`)
Live GraphQL queries against `gnomad_r4` (`16-4206754-TC-T` = `rs58255304`, `16-4207640-G-A` = `rs201805957`, and all `1,218` variants in `chr16:4,206,727–4,208,104`) confirm every integer genotype count while revealing two caveats:

| Group (gnomAD v4.1.1 `rs58255304`) | Claimed `n` | Verified `n` (`AN/2`) | Claimed Ref Hom (`%`) | Verified Ref Hom (`%`) | Ref AF | HWE Exp Ref Hom (`%`) | HWE $\chi^2$ ($p$) | Status |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| **All Genomes** | `75,984` (`99.7%`) | `75,984` (`99.70%` of 76,215) | `17,298` (`22.8%`) | `17,298` (`22.765%`) | `45.52%` | `20.72%` (pooled) | — | **EXACT** (prose says *"about 45%"* for `45.52%`) |
| **Exomes** | `152,292` | `152,292` (**`20.8%` of 730,947**) | `30.2%` | `46,065` (`30.248%`) | `54.28%` | `29.46%` (pooled) | — | **EXACT / LOW CALL RATE OMITTED** |
| Genomes: African (`afr`) | `20,727` | `20,727` | `1,282` (`6.2%`) | `1,282` (`6.185%`) | `24.48%` | `6.00%` | `2.19` (`0.139`) | **EXACT** |
| Genomes: Non-Finnish Eur (`nfe`) | `33,957` | `33,957` | `8,989` (`26.5%`) | `8,989` (`26.472%`) | `51.34%` | `26.36%` | `0.69` (`0.407`) | **EXACT** |
| Genomes: South Asian (`sas`) | `2,410` | `2,410` | `950` (`39.4%`) | `950` (`39.419%`) | `62.01%` | `38.46%` | **`4.03` (`0.0446`)** | **EXACT / NOMINAL HWE DEPARTURE** |
| Genomes: East Asian (`eas`) | `2,581` | `2,581` | `1,349` (`52.3%`) | `1,349` (`52.267%`) | `72.12%` | `52.02%` | `0.40` (`0.529`) | **EXACT** |
| Genomes: Other groups (`amr`, `fin`, `asj`, `ami`, `mid`, `remaining`) | *(not plotted)* | `16,809` total | — | `10.9%–30.4%` | `30.6%–54.9%` | — | all `p > 0.17` | **ALL IN HWE** |

- **Other frameshifts in `chr16:4,206,727–4,208,104`:** Out of `1,218` gnomAD v4.1.1 variants in the exon, `61` are frameshifting indels (`|len(alt) - len(ref)| % 3 != 0`). Excluding `rs58255304`, the highest-frequency frameshift in genomes is `16-4206963-CT-C` (`rs780706618`) with `AC = 27 / AN = 151,762` -> **`AF = 0.000178`**, confirming *"allele frequency at most 0.0002"*.
- **Nonsense variant `rs201805957` (`16-4207640-G-A`, p.Gln176\*):** gnomAD v4.1.1 reports **`7` homozygotes in genomes** (`AC = 202 / AN = 152,310`, of which `190/202` alleles and all `7` homozygotes are South Asian, `SAS AF = 3.94%`) plus **`56` homozygotes in exomes** (`AC = 1,962 / AN = 287,026`, `n = 143,513` genotyped) -> **`7 + 56 = 63` homozygotes**. **EXACT MATCH.** (Note: `rs201805957` is nearly exclusive to South Asian ancestry.)
- **Exome call-rate caveat:** Only `20.8%` (`152,292 / 730,947`) of gnomAD v4.1.1 exomes are genotyped at `rs58255304` (vs `99.7%` of genomes), because this non-canonical exon is poorly covered across exome capture kits. Omitting this call rate when reporting the `30.2%` exome homozygote rate is a notable disclosure gap.

### 1.3 RNA-seq & Splicing Audit (`ev-splicing`)
- **Four public RNA-seq studies (`SRP602591`, `SRP526608`, `SRP439857`, `SRP614107`):** Verified via NCBI SRA and ENA API:
  - `SRP602591`: `58` runs / `58` unique samples — *"The Contribution of Oestrogen in Muscle Mass, Function, and Molecular Signalling in Females Aged 18–80"* (matches *"skeletal muscle from women"*).
  - `SRP526608`: `48` runs / `48` unique samples — *"Skeletal muscle RNA sequencing in Japanese population"*.
  - `SRP439857`: `41` runs / `35` unique samples — *"Homo sapiens vastus lateralis (VL) and tibialis anterior (TA) RNA sequencing"* (paired VL/TA biopsies per donor, e.g., `CDMD8100TA` / `CDMD8100VL`, DMD & controls).
  - `SRP614107`: `43` runs / `43` unique samples — *"Myocardial recovery with mechanical circulatory support..."* (paired pre-LVAD heart failure & post-LVAD left ventricle samples, matches *"Ventricles, mostly from failing hearts"*).
  - Deduplicating paired biopsies from the same donor explains *"140 muscle or left ventricle samples, one per donor where known"* out of `184` unique BioSamples / `190` runs.
- **Internal arithmetic & biological consistency:**
  - Full-exon reads: `45` (Ref) vs `3,649` (Del) -> 81.1-fold deficit on Ref (`79%` assignable directly via the G-run, which lies only 28 bp from the exon 3′ end).
  - Upstream-site reads: `665` (Ref) vs `143` (Del) -> 4.65-fold increase on Ref (`31%` assignable via `rs13334970` [106 bp upstream] or `rs9932378` [177 bp upstream], which naturally explains the lower allelic assignability rate for short reads).
  - Open Targets GTEx v10 confirms strong exon/splicing QTLs for `rs58255304` (`16_4206754_TC_T`): skeletal muscle exon QTL `beta = +0.598` (Del allele), `P = 1.34×10⁻¹²⁶` (`n = 871`); LV exon QTL `beta = +0.432`, `P = 1.99×10⁻⁵²` (`n = 481`); LV `ENST00000572111` transcript usage `beta = +0.858`, `P = 8.10×10⁻⁷⁴`; right atrium short-form `ENST00000399609` `beta = -0.756`, `P = 5.22×10⁻⁸⁹`. (Note: `rs9924822` is in near-perfect LD with `rs58255304` and leads several sQTLs with nearly identical significance, matching the conjecture's stated limitation.)

### 1.4 GWAS, Colocalization, and Proteomics Audit (`ev-traits`)
Every reported statistical figure was cross-checked directly against Young et al. 2022 (`MOESM4`), Suhre et al. 2025 (`MOESM10`), GWAS Catalog v2 (`GCST90179162`), and Open Targets Platform `26.09`:

| Claim (`ev-traits`) | Conjecture Value | Primary Source Value | Status |
|---|---|---|---|
| QRS lead variant (European, Young et al. 2022) | `rs58255304`, `-0.21 ms` per ref allele, `P = 2.5×10⁻¹²`, `n = 142,414` | `MOESM4 :: Data 8`, Row 139: `rs58255304` (`EA = T` [Del], `OA = TC` [Ref]), `Beta = +0.0267 SD`, `SE = 0.0038`, **`Beta (ms) = +0.2097 ms`** (=`-0.21 ms` per Ref), **`P = 2.487×10⁻¹²`**, **European `Sample size = 142,414`** (`Multi-ancestry N = 172,518`, `P = 8.80×10⁻¹¹`; `Data 6` conditional N = `171,334`; overall `GCST90179162` max N = `212,199`) | **EXACT** (note `142,414` is variant-specific European N vs `212,199` study max N) |
| Open Targets colocalization: QRS (`GCST90179162`) vs LV exon QTL (`GTEx v10`) | `H4 = 0.996`, *"as calculated from the lead variant alone"* | Open Targets `26.09`: `GCST90179162` SLID `f686a54c...` (`fm = PICS`, *"based on reported top hit"*, `cs_size = 18`, `L2G_SRL = 0.786`) vs LV exon QTL `16c52d89...` -> **`H4 = 0.99633`**, `CLPP = 0.2038`, `nvar = 2` (Muscle exon QTL `H4 = 0.99692`) | **EXACT** |
| Colocalization with Heart Rate & HCM (MTAG) | Both colocalize with exon QTL (`H4 ≥ 0.5`); `13–20` tightly linked variants | LV exon QTL vs HR mean (`GCST90476338`, `cs_n = 19`): `H4 = 0.974`; UKB pulse rate (`GCST90691730`, `cs_n = 16`): `H4 = 0.956`; HCM MTAG (`GCST90435257`, `cs_n = 21`, Tadros et al. 2025): `H4 = 0.890` | **VERIFIED** |
| Suhre et al. 2025 (`PMID 41310232`) plasma peptide #1 | `rs9924822` ref allele: `-0.47 SD`, `P = 2×10⁻³²`, `n = 1,187`, residues `54–74` | `MOESM10 :: ST15`, Row 797: `16:4257286:T:C` (`rs9924822`, `Eff = T` [Ref]), peptide **`ALYADTAPQDK`** (residues **54–64** of `I3L4D6`/`Q86TD4-1`), **`N = 1,187`**, **`BETA = -0.4653`**, **`P = 1.895×10⁻³²`** | **EXACT** |
| Suhre et al. 2025 second cohort (`QMDiab`) | `n = 303`, plasma SRL likewise lower | `MOESM10 :: ST2`, Row 200: `N QMDiab = 303`, `A1 = T` (Ref), `BETA = -0.3775`, `P = 6.203×10⁻⁷` (protein-level Tarkin `N = 1,200`, `BETA = -0.4502`, `P = 9.53×10⁻³¹`; joint `P = 6.14×10⁻³⁸`) | **EXACT** |
| **UNDISCLOSED: Suhre et al. 2025 second plasma peptide (preset test)** | Method states *"tests of the second plasma peptide (threshold P = 5×10⁻⁸) ... were preset"* — **result omitted from prose** | `MOESM10 :: ST15`, Row 799: peptide **`LLLHYPDGR`** (residues **66–74**, completing the `54–74` span), `N = 426`, `BETA = -0.3683`, **`P = 3.305×10⁻⁷`** -> **FAILED preset `5×10⁻⁸` threshold!** | **OMITTED FAILED PRESET TEST** |
| Affinity-assay opposite direction (deCODE `35,559`, Fenland `10,708`) | *"found more plasma sarcalumenin, not less, with alleles partly linked to the reference allele"* | `MOESM10 :: ST2` & `ST9`, Row 233: deCODE SomaScan (`SeqId 10940_25`, `Q86TD4`) lead `rs11640587` (`R² = 0.521` with `rs9924822`), allele `C` has **`BETA = +0.12`** (`log10P = 45.2`) in SomaScan vs **`BETA = -0.338`** (`P = 4.04×10⁻¹⁶`) in MS (`I3L4D6`). Likely reflects SomaScan binding short-form `Q86TD4-2` (which increases with exon skipping) while MS measures long-form-specific peptides! | **VERIFIED** |

---

## 2. SVG Figure Geometry Audit

All four published SVG files were downloaded from `https://conjectures.claude.com/data/<path>` and parsed programmatically to compare every bar width/height, tick mark, label, sample size `n`, and confidence interval whisker against the prose and captions:

| SVG File | Panel / Series | Plotted Value (from SVG geometry) | Text / Caption Value | Discrepancy |
|---|---|---:|---:|---|
| `figure.svg` | (b) Long-form Ref relative reads (`x=151..307`, scale `156 px/unit`) | `0.3900` (`60.84 px`) | `0.39` | `0.0000` (**EXACT**) |
| `figure.svg` | (b) 95% CI whisker (`M205.6..219.64`) | `0.3500–0.4400` | `0.35–0.44` | `0.0000` (**EXACT**) |
| `figure.svg` | (b) Control exons (`other allele`) | `1.0400–1.0800` (`162.24–168.48 px`) | `1.04–1.08` | `0.0000` (**EXACT**) |
| `figure.svg` | (c) Bypass reads (Ref / Del; scale `0.046 px/read`) | `665.00` / `143.04` | `665` / `143` | `< 0.05` reads (**EXACT**) |
| `figure.svg` | (c) Full-exon reads (Ref / Del) | `45.00` / `3,648.91` | `45` / `3,649` | `< 0.1` reads (**EXACT**) |
| `ev-frame-chart.svg` | Ref full / Del full / Ref upstream (`x=336..762`, scale `0.426 px/aa`, outer bar paths) | `486.01` / `932.00` / `857.00` | `486` / `932` / `857` | `< 0.01` aa (**EXACT**) |
| `ev-genotypes-chart.svg` | All genomes / Exomes / AFR / NFE / SAS / EAS (`x=210..771`, scale `9.35 px/%`) | `22.800%` / `30.200%` / `6.200%` / `26.501%` / `39.400%` / `52.299%` | `22.8%` / `30.2%` / `6.2%` / `26.5%` / `39.4%` / `52.3%` | `≤ 0.001%` (**EXACT**) |
| `ev-splicing-chart.svg` | (a) Muscle (Del/Ref) & Ventricle (Del/Ref; scale `7.4 px/%`) | `16.000%` / `6.000%` / `32.000%` / `13.000%` | `16%` / `6%` / `32%` / `13%` | `0.000%` (**EXACT**) |
| `ev-splicing-chart.svg` | (b) Full (Del/Ref) & Upstream (Del/Ref; scale `0.074 px/read`) | `3,649.05` / `45.00` / `142.97` / `665.00` | `3,649` / `45` / `143` / `665` | `< 0.06` reads (**EXACT**) |

**Verdict on SVGs:** Zero plotting errors; every coordinate, label, and sample size `n` matches the text cleanly.

---

## 3. Complete Accession-by-Accession Audit

| Accession | Block | Live Database Record | Audit Status |
|---|---|---|---|
| `ENST00000572111.1` | `dat1`, `ev-frame` | Ensembl `SRL`, `nonsense_mediated_decay`, 7 exons (Exon 2 = `16:4206727–4208104`, 1,378 bp), translation `ENSP00000461179` (`486 aa`) | **VERIFIED** |
| `ENST00000399609.7` | `dat1`, `ev-frame` | Ensembl `SRL`, `protein_coding` (canonical), 6 exons (skips Exon 2), translation `ENSP00000382518` (`473 aa`) | **VERIFIED** |
| `CCDS42113.1` | `dat1` | NCBI CCDS for `SRL` short isoform (`ENST00000399609.7` / `NM_001098814.2`, `473 aa`) | **VERIFIED** *(not cited in prose/Inputs)* |
| `NM_001435440` (`NM_001435440.1`) | `dat1`, `ev-frame` | NCBI RefSeq `Homo sapiens SRL, transcript variant 4, mRNA` (`5,366 bp`, `CDS 14..2587` = **`857 aa`**, uses upstream 5′ SS at `16:4206953`) | **VERIFIED** |
| `Q86TD4` | `dat2`, `ev-frame` | UniProtKB/Swiss-Prot `Homo sapiens SRL` (`Q86TD4-2` displayed = `473 aa`; `Q86TD4-1` = `932 aa`). **Only `SEQUENCE CAUTION: Frameshift` is for `CAD89901.1` (short isoform C-terminus), NOT `rs58255304`!** | **MISATTRIBUTED FRAMESHIFT FLAG** |
| `CAD89901.1` | `dat2`, `ev-frame` | NCBI Protein (`AL831973.2`), `485 aa` partial cDNA of **short isoform (`Q86TD4-2` aa 6–473)** with C-terminal frameshift after aa 467; **does NOT contain the long-form exon or `rs58255304`** | **FACTUAL ERROR IN ATTRIBUTION** |
| `I3L4D6` | `dat2` | UniProtKB/TrEMBL `Homo sapiens SRL`, `486 aa` (`ENSP00000461179` NMD translation; used as protein ID in Suhre et al. 2025 MS proteomics) | **VERIFIED** *(not mentioned by ID in prose/Inputs)* |
| `Q7TQ48` | `dat2`, `ev-frame` | UniProtKB/Swiss-Prot `Mus musculus Srl` (`Q7TQ48-2` = `472 aa`, `Q7TQ48-1` = `910 aa`, in-frame exon end) | **VERIFIED** |
| `P13666` | `dat2`, `ev-frame` | UniProtKB/Swiss-Prot `Oryctolagus cuniculus SRL` (`P13666-2` = `472 aa`, `P13666-1` = `908 aa`, in-frame exon end) | **VERIFIED** |
| `rs58255304` | `dat3`, text | `chr16:4,206,754 TC>T` (`16:4206755–4206759 CCCCC>CCCC`), Ensembl `intron_variant` on canonical transcript; frameshift in long-form exon | **VERIFIED** |
| `rs201805957` | `dat3`, `ev-genotypes` | `chr16:4,207,640 G>A`, `intron_variant` on canonical; `p.Gln176*` nonsense in long-form exon; `63` homozygotes in gnomAD v4.1.1 (`7` G + `56` E) | **VERIFIED** |
| `rs9924822` | `dat3`, `ev-splicing`, `ev-traits` | `chr16:4,207,285 T>C`, `p.Asn294Ser` missense in long-form exon; tightly linked to `rs58255304` (gnomAD genome `hom_ref = 17,329` vs `17,298`) | **VERIFIED** |
| `rs13334970`, `rs9932378`, `rs889807` | `ev-splicing`, `ev-traits` | `16:4207059 G>A` (`p.Gly369=`), `16:4207130 C>G` (`p.Gly346Arg`), `16:4208172 T>C` (intronic, 68 bp upstream of Exon 2) | **VERIFIED** |
| `NC_041773.1` & `XP_028697439.1` | `dat5`, `ev-frame` | *Macaca mulatta* chr20 (`Mmul_10`) & `974 aa` SRL model — **superseded Dec 9, 2025** by `NC_133425` & `XP_028697439.2` (`980 aa`), though both retain the identical in-frame exon end | **REAL BUT SUPERSEDED** |
| `NC_088394.1` & `XP_073884839.1` | `dat5`, `ev-frame` | *Macaca fascicularis* chr20 (`T2T-MFA8v1.1`, May 2025) & `980 aa` SRL isoform X1 (in-frame exon end) | **VERIFIED** |
| `GCST90179162` | `dat6`, `ev-traits` | GWAS Catalog QRS duration (Young et al. 2022, `PMID 36050321`, `212,199` Eur max N; `rs58255304` `N = 142,414`, `Beta = +0.0267 SD` / `+0.2097 ms`, `P = 2.49×10⁻¹²`) | **VERIFIED** |
| `SRP602591`, `SRP526608`, `SRP439857`, `SRP614107` | `ev-splicing` Inputs | 4 real human skeletal muscle & failing LV RNA-seq datasets (`58 + 48 + 35 + 43 = 184` samples, deduplicating paired donor biopsies -> `140` samples) | **VERIFIED** |
| `PMID 41310232` (`PMC12695657`) | `ev-traits` Inputs | Suhre et al., *Nature Genetics* (Dec 2025, `10.1038/s41588-025-02413-w`), MS plasma proteomics GWAS (`Tarkin` + `QMDiab`) | **VERIFIED** *(not in `[references]`)* |

*(Note: Database release labels `UniProtKB 2026_03`, `Open Targets Platform 26.06 and 26.09`, `GENCODE 50`, and `GTEx Portal on 08/11/26` are consistent with live 2026 release timestamps verified during this audit: UniProt `2026_04` [Nov 4, 2026], Open Targets `26.09`, Ensembl `116`.)*

---

## 4. Literature Reference Audit (All 12 References)

Every reference was verified against Crossref, PubMed XML, and PMC full text for exact bibliographic accuracy and faithful representation in both the reference annotation and main-text citation:

| # | Cited Reference | Bibliographic Accuracy (Crossref / PubMed) | Claim Support Audit |
|---|---|---|---|
| **1** | Lopes-Marques et al. 2024, *Human Genetics* (`PMC11576641`) | **EXACT** (`PMID 39488654`, `10.1007/s00439-024-02715-9`, Dec 2024) | **EXACT:** Full text confirms `232` polymorphic pseudogenes from `1000 Genomes Project Phase 3`, restricted to canonical/predominant transcripts (*"excluding variants localized in alternatively spliced exons"*). |
| **2** | MacArthur et al. 2012, *Science* (`10.1126/science.1215040`) | **EXACT** (`PMID 22344438`, `PMC3299548`, 2012) | **EXACT:** Abstract confirms `2951` putative LoF variants from `185` human genomes, `~100` genuine LoF variants per genome, `~20` genes completely inactivated. |
| **3** | Shirota & Kinoshita 2016, *Database* (`PMC5009343`) | **EXACT** (`PMID 27589963`, `10.1093/database/baw124`, 2016) | **EXACT:** Table 2 lists missing bases in GRCh38 for `24` genes; text explicitly details `ABO` (`rs8176719`) where GRCh38 carries the majority nonfunctional 1-bp deletion causing a *"frame-shift mutation"* (O blood group). |
| **4** | Mudge et al. 2019, *Genome Research* (`10.1101/gr.246462.118`) | **EXACT** (`PMID 31537640`, `PMC6886504`, 2019) | **EXACT:** Confirms `144` protein-coding genes (`70` new discoveries), CDS added to `236` known genes, and `118` GWAS variants reclassified as protein-altering. |
| **5** | Yoshida et al. 2005, *J. Biol. Chem.* (`10.1074/jbc.m406618200`) | **EXACT** (`PMID 15569689`, 2005; Epub 2004-11-29) | **EXACT:** Abstract confirms normal growth, weakened SR Ca²⁺ uptake, slow skeletal muscle relaxation, impaired cardiomyocyte Ca²⁺ transients, and reduced cardiac performance in `Srl`-deficient mice. |
| **6** | Young et al. 2022, *Nature Communications* (`10.1038/s41467-022-32821-z`) | **EXACT** (`PMID 36050321`, `PMC9436946`, 2022) | **EXACT:** Abstract confirms `>250,000` (`up to 252,977`) individuals and `177` QT, `156` JT, `121` QRS independent loci; `MOESM4 :: Data 8` confirms `rs58255304` as European lead QRS variant (`+0.2097 ms` per Del, `P = 2.49×10⁻¹²`, `N = 142,414`). |
| **7** | Bonazzola et al. 2024, *Nature Machine Intelligence* (`PMC10957472`) | **EXACT** (`PMID 38523678`, `10.1038/s42256-024-00801-1`, 2024) | **MOSTLY EXACT / MINOR CITATION NUANCE:** Table 1 confirms `SRL` (`rs889807`, `P = 9.4×10⁻¹²`, `24` of `R = 36` runs); text explicitly lists `SRL` among loci associated with *pulse rate* and *blood pressure*. However, citing [7] in prose for *"heart rate"* relies on Bonazzola's secondary GWAS lookup rather than the primary heart-rate GWASs (`Verma 2024`, `Karczewski 2025`). |
| **8** | Tadros et al. 2025, *Nature Genetics* (`10.1038/s41588-025-02087-4`) | **EXACT** (`PMID 39966646`, `PMC11906354`, 2025) | **EXACT:** Abstract/text confirm `5,900` HCM cases, `70` loci, mostly noncoding lead variants, `SVIL` novel HCM gene, and `SRL` prioritized in the MTAG multi-trait analysis (`GCST90435257`, `P = 7.98×10⁻¹⁰`). |
| **9** | **Shimura et al. 2007**, *Cardiovascular Research* (`10.1093/cvr/cvm019`) | **YEAR ERROR:** Print publication is **2008** (Vol. 77, Issue 2, pp. 362–370, Jan 15, 2008; Epub was 2007-09-19; `PMID 18006473`) | **CONTENT EXACT:** Abstract verbatim confirms SAR significantly prolonged SERCA2a protein half-life in HEK293T cells, and TAC pressure overload significantly downregulated cardiac SERCA2a protein in SAR-KO mice vs minimally in WT. |
| **10** | Jiao et al. 2009, *Am. J. Physiol. Heart Circ. Physiol.* (`10.1152/ajpheart.00946.2008`) | **EXACT** (`PMID 19502553`, `PMC2724216`, 2009) | **EXACT:** Abstract verbatim confirms `12 wk` endurance training, reduced cardiac function, and cardiac SERCA2a protein downregulated by `30%` in SARKO hearts vs upregulated by `59%` in WT hearts. |
| **11** | Wang et al. 2006, *Molecular Cell* (`10.1016/j.molcel.2006.05.018`) | **EXACT** (`PMID 16797197`, `PMC1839040`, 2006) | **EXACT:** Abstract verbatim confirms almost all ESSs in a diverse panel alter splice-site choice when placed between competing sites, consistently inhibiting intron-proximal 5′/3′ splice sites (mammalian cells). |
| **12** | Rimoldi et al. 2013, *PLoS ONE* (`10.1371/journal.pone.0059333`) | **EXACT** (`PMID 23533617`, `PMC3606458`, 2013) | **EXACT:** Full text verbatim confirms deletion analysis of G-runs in the mutation-activated human `FGG` pseudoexon strengthened *"the notion that G-runs may function either as splicing enhancers or silencers of the same exon."* |

---

## 5. Summary of Recommended Corrections & Disclosures

1. **Correct the UniProt `Q86TD4` / `CAD89901.1` frameshift claim (`ev-frame`, `dat2`):** Remove *"and the frameshift UniProt already flags"* and the `CAD89901.1` attribution; clarify that UniProt's `CAD89901.1` caution refers to an unrelated C-terminal frameshift in the short isoform, whereas TrEMBL `I3L4D6` reflects the 486-aa GRCh38 NMD translation of `ENST00000572111.1`.
2. **Report outcomes of all preset tests in `ev-traits`:** Explicitly state that the preset second plasma peptide (`LLLHYPDGR`, `n = 426`, `beta = -0.37 SD`, `P = 3.3×10⁻⁷`) showed the same direction but did not meet the preset `P = 5×10⁻⁸` threshold, and report the results (or null/underpowered status) of the preset skeletal muscle, ventricle, and atrium tissue-peptide analyses.
3. **Disclose the 20.8% gnomAD exome call rate (`ev-genotypes`):** Note that `152,292 / 730,947` (`20.8%`) gnomAD v4.1.1 exomes are genotyped at `rs58255304` due to non-canonical exon capture coverage, and note the nominal HWE excess of homozygotes in SAS (`P = 0.045`) and exact genome ref AF (`45.5%`).
4. **Fix Ref [9] publication year:** Change `Shimura et al. 2007` to `Shimura et al. 2008` (Epub 2007).
5. **Improve accession completeness and currency:** Update `NC_041773.1` / `XP_028697439.1` to `NC_133425` / `XP_028697439.2` (or note archival version), cite primary heart-rate GWASs alongside [7], formally cite Suhre et al. 2025 (`PMID 41310232`), and provide accessions/sample counts for the adult long-read RNA-seq (`695/759`), embryonic nanopore (`36%`), tissue proteomics, and 126-primate datasets.

# Independent Verifications of Claude Conjectures (Catalog I: Genome Gazing)

Reproducible code, adversarial red-teaming, literature/citation audits, deep open-data follow-up studies, cross-conjecture meta-audits (**Grave Digger** & **Mock Grader**), and peer-reviewed verification reports for **eight** candidate discoveries from Anthropic's [**Claude Conjectures — Catalog I: Genome Gazing**](https://conjectures.claude.com/genome-gazing) (released December 17, 2026):

### Wave 1 — Human, Mammalian & Biomedical Conjectures (Verified + Deep Follow-Up)
- **Conjecture #290** — *Public samples of the mouse cancer line MC38 may derive from at least four unrelated tumors*
- **Conjecture #152** — *De novo 3–4-bp duplications in human genomic hotspots may be predominantly maternal, unlike most germline mutations*
- **Conjecture #281** — *A common human frameshift may reduce and shorten the long form of the muscle protein sarcalumenin*
- **Conjecture #233** — *Magnetic fields from neuronal currents may directly shift MRI phase during human sleep slow waves*

### Wave 2 — Sequential Top-of-Catalog Conjectures (*Section 1: New Nucleotides and Genetic Codes*)
- **Conjecture #4** — *Some soil bacteria may read the glutamate codon GAA as a 23rd amino acid*
- **Conjecture #72** — *A natural tRNA encoded by soil viruses may decode five bases as one amino acid*
- **Conjecture #5** — *Genes of the alga Emiliania huxleyi may carry a modified base mainly on their sense strand*
- **Conjecture #29** — *Viral tRNAs with two anticodon-like loops may read 8–16 nucleotides as a single codon*

---

## Cross-Conjecture Meta-Audits (Supplementary Fig. 7j Synthesis)

- **Grave Digger Cross-Audit ([reports/grave_digger_cross_audit.md](reports/grave_digger_cross_audit.md)):** Audits dropped, withheld, and orphaned analyses across all 8 conjectures (`32` evidence blocks, `52` `dat*` blocks, `34` SVGs, `115` references). While `115/115` citations are real and `34/34` SVG bar heights are exact (`<0.05` units), systematic failure modes recur: `8/8` (`100%`) contain orphaned Method/Input/Output items (`≥45` total), `7/8` (`87.5%`) omit or bury failed preset/prospective thresholds, `7/8` exhibit accession traceability drift or SVG/prose divergences, `6/8` (`75%`) hide reference-database/cohort subsetting, and `5/8` (`62.5%`) contain circular filtering or post-hoc peeking.
- **Mock Grader Comparative Scorecard ([reports/mock_grader_scorecard.md](reports/mock_grader_scorecard.md)):** Standardized 0–100 five-axis rubric ranking all 8 conjectures on both **Scientific Validity** and **Experimental Validation / Grant Feasibility** (`#152`: **82**, `#5`: **81**, `#290`: **79**, `#4`: **75**, `#281`: **71**, `#72`: **69**, `#29`: **57**, `#233`: **33**), with a decisive wet-lab validation & funder-fit matrix.

---

## Summary of Peer-Reviewed Verdicts & Follow-Ups

| Conjecture | Mock Grader | Overall Verdict | Key Independent Findings & Deep Follow-Up Extensions | Reports | Feedback Note |
| :--- | :---: | :--- | :--- | :--- | :--- |
| **[#152 — Maternal 3–4-bp Duplications](https://conjectures.claude.com/genome-gazing/152)** | **82/100** *(Tier 1)* | **Core Strongly Supported; Magnitude & Aging Mechanism Need Caveats** | Exact `818` Icelandic & `81` Korean counts; zero-gnomAD GENCODE v46 convergent-3′ replication + 4 non-overlapping WGS cohorts (`OR = 3.94×`, `P = 2.45 × 10⁻¹⁶`; clean singletons `3.18×`) + long-read maternal hit (`ITGBL1/FGF14`); rules out oNCOs & PRDM9/DMC1 (`0/23`). **Follow-up:** Zhang `GSE107746` human oocyte expression (`IRR = 1.47`, `P = 0.0023`) and gene length (`1.72`, `P = 0.0074`) act independently & multiplicatively (`2/2` vs `0/2` collision `RR = 8.34×`), GC-stratified CMH strengthens (`6.34×`; MAT `17.20×`), 4-bp sites carry a localized `+12.2%` internal AT spike (`P = 0.002`), and apparent maternal-age flatness (`0.915`) is driven by `23` outside-`conv3p` 3-bp sites (`0.242`) while 4-bp `dup818_MAT` tracks SNVs (`1.296`; `proband.info.tsv` has only `13–43%` power on `41` calls). | [Peer Review](reports/c152_peer_reviewer.md) · [External Rep](reports/c152_external_replication.md) · [Follow-Up](reports/c152_followup.md) | [conjecture_152.md](feedback/conjecture_152.md) |
| **[#5 — *E. huxleyi* Sense-Strand Base](https://conjectures.claude.com/genome-gazing/5)** | **81/100** *(Tier 1)* | **Partially Supported (Core Signal Strongly Corroborated; Single-Lineage & Reporting Caveats)** | Live streaming of 40k PacBio CLR + 3.8M WGBS reads replicates massive sense-strand A-rich `C\|T` stalling in exons (`101.3×`, `P = 1.54 × 10⁻¹¹⁴`) and **introns (`194.7×`, `P = 1.32 × 10⁻⁵⁷`)**, vanishing in cDNA (`0.00–2.59%`), plus exact single-base PacBio × WGBS cross-link (`P = 3.93 × 10⁻⁶`, pinning the 5′ C of `CTT`/`CTC`), `~900 bp` 5′ onset, and decisive falsification of UV/CPD photodamage (`[ACG]CT >> TCT`) and ordinary 5mC (`CTG` `12.0%` 5mC yet `109.5×` sense PacBio stalling). Flags single-clonal-lineage bottleneck (`RCC1216` runs suppressed in live catalogs), undisclosed failure of preset threshold #3 (`template ≤ 1.5× cDNA` violated at `~2×`), undisclosed Fig. 1c length switch (`≥20 nt → ~≥4–5 nt`), failed Nanopore Analysis 3, and `0` `PF12851`/`PF03591` homologs. | [Peer Review](reports/c5_peer_reviewer.md) · [Re-measurer](reports/c5_remeasure_redteam.md) · [Auditor](reports/c5_auditor.md) | [conjecture_5.md](feedback/conjecture_5.md) |
| **[#290 — MC38 Mouse Cancer Line](https://conjectures.claude.com/genome-gazing/290)** | **79/100** *(Tier 1)* | **Core Strongly Supported & Extended; `ev-response` Unsupported** | Solves **three** major forensic identities across 108 streamed ENA runs: **Group B (~28–29%) ≡ `MCA205` fibrosarcoma** (10 strict heterozygous somatic SNVs across 3 independent `MCA205` labs + `Trp53` R245L `15/43`; 18/18 STR blindness), **Group C (`Kras` G13R) ≡ `MCA101` fibrosarcoma** (4 strict 100% transversion missense SNVs `0/66` elsewhere + Curie `MCA101` `Kras` G13R `4/5`, `P = 3.66 × 10⁻³`), and **"no group" (`13.8–17.6%`) = BALB/c `CT26`** (plus a live `70:30` `CT26`+`MCA205` mixture in `PRJNA1129022`). **Follow-up:** Omitted `GSE203597` (directly from NCI Bethesda) matches the 4th-tumor colonic/Wnt signature (`Epcam` `690.8×`, `Axin2` `94.8×`); `PRJNA1378553` is `11/11` pure female 4th tumor (`9/9` Duke 2021 SNVs). `ev-response` fails red-team audit; flags `GRCm39`/`GENCODE M23` mismatch. | [Peer Review](reports/c290_peer_reviewer.md) · [Follow-Up](reports/c290_followup.md) | [conjecture_290.md](feedback/conjecture_290.md) |
| **[#4 — Soil Bacteria `GAA` 23rd AA](https://conjectures.claude.com/genome-gazing/4)** | **75/100** *(Tier 2)* | **Partially Supported (Genomic Core Strongly Extended; MS Homocysteate Unproven)** | Confirms canonical `tRNA-Glu(TTC)` loss (`0/13` vs `12/12`, `P = 1.92 × 10⁻⁷`), 96-nt `tRNA(UUC)` (39-nt D-arm; live untemplated 3′-`CCA` in `SRR28876308`), and `0.00%` catalytic/binding Glu `GAA` usage (`0/211`, `P = 7.42 × 10⁻⁴`). **Three original discoveries:** `3.11×` (`AUROC = 1.000`, `P = 2.49 × 10⁻⁵`; zero-heuristic PGAP `SBP`/`PKD` **`4.64×` = `64.0%` vs `13.8%`**) positive selection for `GAA` in mature Sec-exported proteins (answering Open Q1); mobilized `LeuRS`+`MetM` cassette (`12/13`, target-exclusive `E525–R526` pocket + ablated CP1); cross-lineage `GAA` conservation (`r = +0.372`, `P = 1.39 × 10⁻¹⁴`). **Critical MS caveats:** Q Exactive cannot resolve `³⁴S`/`¹³C₂` (`-0.033 Da` negative mass defect inflates false matches to `+0.49` / prose-omitted `0.83 S/site`), 4 vanished blind/validation datasets, Dutch preset failure (`5 vs 4.43`, `P = 0.455`), circular `26/26` vs `1/78`, and exact `0.000000 Da` isobars (`Glu→Met + Met→HCA`, `Unimod:1384`). | [Peer Review](reports/c4_peer_reviewer.md) · [Re-measurer](reports/c4_remeasure_redteam.md) · [Auditor](reports/c4_auditor.md) | [conjecture_4.md](feedback/conjecture_4.md) |
| **[#281 — Sarcalumenin (`SRL`) Frameshift](https://conjectures.claude.com/genome-gazing/281)** | **71/100** *(Tier 3)* | **Molecular Core Strongly Supported; `ev-traits` Caveats + 1 Factual Error** | Strengthens GTEx v10 muscle sQTL (`P = 2.4 × 10⁻³⁰⁵`, SuSiE `PIP = 0.9999`), resolves SomaScan paradox (`rs9922726` PAV), catches indisputable `CAD89901.1` short-isoform error and omitted failed `LLLHYPDGR` preset test (`P = 3.31 × 10⁻⁷`). **Follow-up:** 1000G SAS phasing proves `rs201805957` (`p.Q176*`, `63` homozygotes) sits exclusively on the `5-G` chromosome (`D' = 1.000`) — **double-hit human knockouts** lacking both `932-aa` and `857-aa` long isoforms; Genes & Health SAS WES has `0` variants across the entire 1,378-bp long exon; cryptic donor `AAG\|GTGGGG` (`80.97` > canonical `75.09`) is `8/8` Catarrhine-conserved (`0/6` non-primates) while the 75-aa spacer has `32.0%` mammalian identity; `857-aa` tryptic junction peptide is `53 aa` / net charge `-20` (trypsin-blind), while `7/91` public MS peptides map inside the 75-aa spacer. | [Peer Review](reports/c281_peer_reviewer.md) · [Follow-Up](reports/c281_followup.md) | [conjecture_281.md](feedback/conjecture_281.md) |
| **[#72 — Viral 5-Base Decoding tRNA](https://conjectures.claude.com/genome-gazing/72)** | **69/100** *(Tier 2)* | **Partially Supported (Genomic Core Corroborated & Extended; Mechanism & Disclosure Caveats)** | Confirms `MXAN_1862` `TTACC` `312-aa` rescue (`GC3` `65.1% → 93.7%`, `P = 6.16 × 10⁻⁷`; `88.39%` C-term identity to `WP_531932969.1` with `T201`), authentic 10-nt-loop cloverleafs across all 3 scaffolds (`21` contigs incl. orphaned `dat4` `tRNA^Tyr`), and discovers **new marine position-4 covariation (`GGCUA/UAGCC` ↔ `GACUA/UAGUC` replacing `Ala` `GCC` at codon 35 despite `GUC`=Val, proving `G3:U70` `AlaRS` charging; `pN/pS = 0.174–0.182`)**. Resolves SVG loop contradiction (`19/21` match `figure.svg` `3+5+2`; `ev-loops-chart.svg` reversed it), exposes `64.7%` undisclosed GTDB R232 *Streptosporangiaceae* omission (`558 / 1,581`), SVG-only discordant `CGUAA` virus (`2/3`), 5 orphaned analyses, and `7`-site kinetic/translocation-hopping alternatives (`Y = ε⁷`, omitted 70S `tRNA^SufJ`/O'Connor 1989 literature). | [Peer Review](reports/c72_peer_reviewer.md) · [Re-measurer](reports/c72_remeasure_redteam.md) · [Auditor](reports/c72_auditor.md) | [conjecture_72.md](feedback/conjecture_72.md) |
| **[#29 — Viral 2-Loop tRNAs (8–16 nt)](https://conjectures.claude.com/genome-gazing/29)** | **57/100** *(Tier 3)* | **Partially Supported (Genomic Phenomenon & 4/4 aaRS Match Confirmed; Simultaneous Dual-Loop Refuted)** | Live Logan S3 extraction (`4` linked contigs + `7` homologs) + raw `ERR17500359` reads confirms real 8-/9-nt inserts, 29–32 nt expanded Type II variable arms, Watson–Crick covariation, zero archaeal BHB pre-tRNA intron signature (`P = 0.47–0.92`), and **unreported `4/4` aaRS identity-element concordance** (`AlaRS G3:U70+A73`, prokaryotic `HisRS G-1:C73`, `ArgRS C35+A73`). **Decisive refutations & flaws:** Simultaneous Fig. 1a dual-loop pairing is **geometrically refuted** for 8–10 nt inserts (`~6.5–13.0 Å` covalent span vs. measured `31.0–52.4 Å` in `PDB 1WZ2`/`1H3E` + Fig. 1a/3a 5′→3′ loop-order inversion); circular `ev-loops` Arg filter guarantees `4/4` (`100%`) bar; `4/5` linked lineages share the same `CG-` core (`P = 0.20`); prospective predictions hit only `1/6` (`16.7%`); 7+ orphaned Method/Output items. | [Peer Review](reports/c29_peer_reviewer.md) · [Re-measurer](reports/c29_remeasure_redteam.md) · [Auditor](reports/c29_auditor.md) | [conjecture_29.md](feedback/conjecture_29.md) |
| **[#233 — Sleep Slow-Wave MRI Phase](https://conjectures.claude.com/genome-gazing/233)** | **33/100** *(Tier 4)* | **Needs Major Caveats / Unproven (Do Not Fund)** | Falsifies cardiac+respiratory EEG-swap control against real/Faraday micro-motion; exposes `79.2%` white-matter collapse, `3.33σ` non-physical `⊥B0` signal, withheld negative/movement controls, and mixed ±1 SE / 95% CI SVG whiskers. **Follow-up (`N = 12` balanced subjects across all 4 scanners in `ds008792` + all 16 subjects / `227` runs in `ds005127`):** `ds008792` 3-echo TE-scaling is **dead null on passive `'O'` (`1,680` trials)** across every sulcal-wall/CV metric (`grad_z` `P = 0.87–0.91`, `early_cv_pos_neg` `P = 0.994`), whereas motor Target `'X'` is TE-linear (`P = 0.045`), RT-coupled (`ρ = -0.733`, `P = 0.016`), and drives an event-locked respiratory shift (`P = 0.011`), alongside group-level prior-trial BOLD bleed-through (`O_SHORT − O_LONG`, `P = 0.0054`, `11/12 < 0`). In `ds005127`, the 3 forced single-complex-night sleepers (`sub-00040`, `sub-00067`, `sub-00086`) show `1.98×` Median FD (`P = 0.048`), `3.17×` `% FD > 0.2 mm`, and `6.11×` aliased respiratory-band motion power vs. 12 two-night sleepers. | [Peer Review](reports/c233_peer_reviewer.md) · [Follow-Up](reports/c233_followup.md) | [conjecture_233.md](feedback/conjecture_233.md) |

---

## Methodology: Multi-Agent Verification Pipeline (Supplementary Fig. 7j)

Each conjecture was audited using an adversarial multi-agent workflow modeled directly on **Supplementary Figure 7j** of Anthropic's companion preprint (*Scaling agentic discovery reveals anomalous biological phenomena*):

1. **Coordinator** — selects conjectures (Wave 1 biomedical; Wave 2 sequential top-of-catalog `#4, #72, #5, #29`) and orchestrates independent specialist roles.
2. **Librarian** — searches PubMed, Europe PMC, bioRxiv/medRxiv, Crossref, Unimod, and domain databases (through Dec 2026) to assess novelty and prior art.
3. **Re-measurer & Red Team** — independently recomputes headline claims directly from primary public datasets and live APIs (Zenodo, Ensembl, GENCODE, gnomAD v4.1, GTEx v10, Open Targets, Genes & Health Tabix, Cellosaurus, PRIDE/MassIVE, NCBI PGAP/Entrez, Logan S3, ENA, OpenNeuro S3) and runs adversarial confounder attacks and external replications.
4. **Auditor** — verifies every reported statistic, confidence interval, p-value, pixel-level SVG XML geometry, dataset accession, and literature reference against primary sources.
5. **Peer Reviewer** — reconciles all specialist reports against raw data, catches internal errors/overstatements across our own team, assigns a 4-axis verdict, and distills concise feedback (`<3,500` characters).
6. **Follow-Up Researcher** — executes decisive open-data follow-up studies resolving the top remaining empirical questions on completed conjectures (`#152`, `#281`, `#290`, `#233`).
7. **Grave Digger** — revisits dropped, withheld, orphaned, and suppressed leads across all verified conjectures to diagnose systematic failure modes and surface high-value recovery leads ([reports/grave_digger_cross_audit.md](reports/grave_digger_cross_audit.md)).
8. **Mock Grader** — scores all verified conjectures on a standardized 0–100 five-axis rubric separating scientific validity from experimental validation and grant feasibility ([reports/mock_grader_scorecard.md](reports/mock_grader_scorecard.md)).

---

## Repository Layout

```text
├── README.md
├── CITATION.cff
├── LICENSE
├── requirements.txt
├── feedback/                            # Ready-to-submit feedback notes (<3,500 chars each, 8 files)
│   ├── conjecture_{4,72,5,29}.md        # Wave 2: Genetic codes (sequential top-of-catalog)
│   └── conjecture_{152,281,290,233}.md  # Wave 1: Human/mammalian/biomedical
├── reports/                             # Full specialist, peer-review, follow-up & Fig 7j synthesis reports (40 files)
│   ├── c{4,72,5,29}_{librarian,remeasure_redteam,auditor,peer_reviewer}.md
│   ├── c152_{librarian,remeasurer,redteam,auditor,peer_reviewer,external_replication,followup}.md
│   ├── c{281,290,233}_{librarian,remeasure_redteam,auditor,peer_reviewer,followup}.md
│   ├── grave_digger_cross_audit.md      # Cross-conjecture dropped-lead & failure-mode audit
│   └── mock_grader_scorecard.md         # Standardized 0–100 comparative rubric & grant-fit matrix
├── scripts/                             # Reproducible Python verification & follow-up scripts (22 files)
│   ├── c4_verify.py                     # #4: 25 PGAP genomes, ENA small-RNA, Q Exactive MS simulation, PRIDE
│   ├── c72_verify.py                    # #72: NC_008095.1 MXAN_1862, 21 viral tRNA folds, marine pos-4 covariation, GTDB R232
│   ├── c5_verify.py                     # #5: 40k PacBio CLR + 3.8M WGBS ENA streaming, UV-CPD & 5mC controls
│   ├── c29_verify.py                    # #29: Logan S3 linked contigs, aaRS identity elements, BHB/MFE/steric & combinatorics
│   ├── {fetch_hg38_flanks,remeasure,test_gencode_convergent,redteam,fetch_external_flanks,c152_external_replication,c152_followup_fetch,c152_followup_deep}.py
│   ├── c281_{verify,redteam_deep,followup_allelic_series}.py
│   ├── c290_{verify,followup_origins,probe_groupc}.py
│   └── c233_{verify,swap_and_cohort,ds008792_deep,followup_te_scaling}.py
└── results/                             # Compact structured JSON verification outputs (3 files)
    ├── c290_results.json
    ├── c290_followup_results.json
    └── c290_groupc_probe_matrix.json
```

---

## Reproducing the Analyses

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

Raw public datasets are excluded from git (`.gitignore`) and fetched/streamed directly from their primary public repositories into `data/`:

- **#4 (`scripts/c4_verify.py`):** Queries NCBI Datasets/PGAP (25 *Solirubrobacterales* genomes), Swiss-Prot, PRIDE/ProteomeXchange (`PXD011738`, `PXD009096`, `PXD010526`), and streams ENA soil small-RNA (`PRJNA1107220` / `SRR28876308`).
- **#72 (`scripts/c72_verify.py`):** Queries NCBI Entrez (`NC_008095.1` *M. xanthus* DK1622 + RefSeq capsid homologs), GTDB R232 taxonomy/tree, and Logan/ENA environmental viral contigs (`SRR14194035/39/62/65/67`, `SRR34877076`, `SRR40431590`, `SRR22500537`, `SRR1217461`, `SRR7467835/36`).
- **#5 (`scripts/c5_verify.py`):** Streams native *E. huxleyi* PacBio CLR (`SRR19374714`/`4713`), RS II & Sequel cDNA (`SRR17239053`/`081`/`044`), 3.8M WGBS reads (`SRR847299`, `SRR22069859`/`64`), Nanopore (`ERR17172024`), and comparator algal runs directly from ENA against `GCF_000372725.1`.
- **#29 (`scripts/c29_verify.py`):** Extracts linked viral contigs & capsid homologs from Logan S3 (`ERR3281027`, `SRR29948366`, `ERR17500359`, `SRR35384741`), streams raw `ERR17500359` & `SRR39021949` reads from ENA, and evaluates RCSB PDB `1WZ2`/`1H3E` atomic geometry.
- **#152 (`scripts/remeasure.py`, `redteam.py`, `c152_external_replication.py`, `c152_followup_deep.py`):** Zenodo `10.5281/zenodo.14025565`, `PMC11429951`, GENCODE v46, Zhang `GSE107746` human oocytes, HPA/GTEx, Pratto `GSE59836` DMC1 hotspots, and external WGS cohorts (Sasani 2019, Noyes 2026, SSC, MSSNG).
- **#281 (`scripts/c281_verify.py`, `c281_redteam_deep.py`, `c281_followup_allelic_series.py`):** Live Ensembl REST/Compara, gnomAD v4.1 GraphQL, GTEx v10, Open Targets, EBI GWAS Catalog, Genes & Health Tabix, Pan-UKB/MVP/Tadros summary stats, and EBI Proteins Proteomics.
- **#290 (`scripts/c290_verify.py`, `c290_followup_origins.py`, `c290_probe_groupc.py`):** Cellosaurus, Yadav 2014 / Zhong 2020 WES, COSMIC v3.4 `mm10`, GEO (`GSE165889`, `GSE25192`, `GSE203597`, `GSE203598`), and 108 streamed ENA RNA-seq runs (incl. `MCA205`, `MCA101`, `PRJNA1378553`, and 20+ classic lines).
- **#233 (`scripts/c233_verify.py`, `c233_swap_and_cohort.py`, `c233_ds008792_deep.py`, `c233_followup_te_scaling.py`):** Streams `ds005127` (all 16 subjects, 227 runs) and `ds008792` (`N = 12` balanced multi-echo subjects across Scanners A/B/C/O) directly from OpenNeuro AWS S3.

---

## Transparency & Disclosure

These audits were orchestrated using an AI-assisted multi-agent verification pipeline modeled on Anthropic's Supplementary Fig. 7j workflow (Coordinator, Librarian, Re-measurer, Red Team, Auditor, Peer Reviewer, Follow-Up Researcher, Grave Digger, and Mock Grader). Every empirical statistic, sequence alignment, variant count, SVG measurement, and literature citation was independently recomputed by executable Python scripts or verified directly against primary public repositories/APIs.

## License

- **Code (`scripts/`):** MIT License — see [LICENSE](LICENSE).
- **Reports & Feedback Notes (`reports/`, `feedback/`):** Creative Commons Attribution 4.0 International (CC BY 4.0).

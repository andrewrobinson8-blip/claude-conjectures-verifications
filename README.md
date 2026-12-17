# Independent Verifications of Claude Conjectures (Catalog I: Genome Gazing)

Reproducible code, adversarial red-teaming, literature/citation audits, and peer-reviewed verification reports for four candidate discoveries from Anthropic's [**Claude Conjectures — Catalog I: Genome Gazing**](https://conjectures.claude.com/genome-gazing) (released December 17, 2026):

- **Conjecture #290** — *Public samples of the mouse cancer line MC38 may derive from at least four unrelated tumors*
- **Conjecture #152** — *De novo 3–4-bp duplications in human genomic hotspots may be predominantly maternal, unlike most germline mutations*
- **Conjecture #281** — *A common human frameshift may reduce and shorten the long form of the muscle protein sarcalumenin*
- **Conjecture #233** — *Magnetic fields from neuronal currents may directly shift MRI phase during human sleep slow waves*

---

## Summary of Peer-Reviewed Verdicts

| Conjecture | Overall Verdict | Key Independent Findings | Peer Review | Feedback Note |
| :--- | :--- | :--- | :--- | :--- |
| **[#290 — MC38 Mouse Cancer Line](https://conjectures.claude.com/genome-gazing/290)** | **Core Strongly Supported & Extended; `ev-response` Unsupported** | Live-streaming 36 ENA RNA-seq runs reveals **Group B (~1/3 of public MC38 studies) IS `MCA205` 3-methylcholanthrene fibrosarcoma** (10 strict heterozygous non-ADAR somatic SNVs shared with Gustave Roussy & Chinese `MCA205`, `0/19` elsewhere; 18/18 shared mouse STR loci), directly answering Open Question #1. Also identifies mislabeled BALB/c `CT26` (`17.6%`) in the "no group" bin, flags a `GRCm39`/`GENCODE M23` build mismatch, and shows `ev-response` (anti-PD-1 equivalence) fails red-team audit. | [c290_peer_reviewer.md](reports/c290_peer_reviewer.md) | [conjecture_290.md](feedback/conjecture_290.md) |
| **[#152 — Maternal 3–4-bp Duplications](https://conjectures.claude.com/genome-gazing/152)** | **Core Strongly Supported; Magnitude & Aging Mechanism Need Caveats** | Reproduces exact `818` Icelandic and `81` Korean counts from GRCh38 flanks, validates convergent-3′ enrichment & maternal flip **without gnomAD**, and replicates across **4 non-overlapping open-access WGS cohorts** (`Sasani 2019`, `Noyes 2026` long-read, `SSC`, `MSSNG`; `OR = 3.94×`, `P = 2.45 × 10⁻¹⁶`; ultra-clean singletons `3.18×`, `P = 5.4 × 10⁻⁷`), including a long-read validated maternal hit (`ITGBL1/FGF14`). Rules out Palsson oNCOs and kb-scale PRDM9/DMC1 hotspots (`0/23`), while exposing a flat genome-wide maternal age slope (`RR/10 yr = 0.915`), sharp AT-richness (`P = 1.7 × 10⁻⁴`), and omitted non-gnomAD `M:F:U` counts. | [c152_peer_reviewer.md](reports/c152_peer_reviewer.md) · [c152_external_replication.md](reports/c152_external_replication.md) | [conjecture_152.md](feedback/conjecture_152.md) |
| **[#281 — Sarcalumenin (`SRL`) Frameshift](https://conjectures.claude.com/genome-gazing/281)** | **Molecular Core Strongly Supported; `ev-traits` Needs Major Caveats + 1 Factual Error** | Strengthens GTEx v10 splicing fine-mapping (`rs58255304` #1 muscle sQTL, `P = 2.4 × 10⁻³⁰⁵`, SuSiE `PIP = 0.9999`, zero neighboring-gene cis-QTLs) and resolves the SomaScan paradox (`rs9922726 p.S296A` PAV aptamer artifact). Catches an indisputable factual error: **`CAD89901.1` is a short-isoform (`Q86TD4-2`) cDNA** skipping the long-form exon entirely (UniProt does *not* flag `rs58255304`). Exposes an omitted failed preset test (`LLLHYPDGR`, `P = 3.31 × 10⁻⁷`), upstream HR/HCM fine-mapping separation, and 63 healthy un-bypassable `rs201805957` (`p.Q176*`) human knockouts. | [c281_peer_reviewer.md](reports/c281_peer_reviewer.md) | [conjecture_281.md](feedback/conjecture_281.md) |
| **[#233 — Sleep Slow-Wave MRI Phase](https://conjectures.claude.com/genome-gazing/233)** | **Needs Major Caveats (High Artifact Risk; Unproven as Direct ncMRI)** | Directly falsifies the cardiac+respiratory EEG-swap control on real `ds005127` (`sub-00086`) traces (showing real head motion `+0.98 → +0.07` and irregular $10\ \mu\text{m}$ Faraday micro-motion `+0.88 → -0.19` collapse like C233's `0.59 → 0.01`). Uncovers forced inclusion of Night-1 apnea/movement withdrawals (`sub-00040`, `sub-00067`), withheld negative controls, missing 3-echo TE-scaling + VOB button-press/ISI confounds in `ds008792`, non-physical unsensed-field signal (`P = 0.00086`), and mixed ±1 SE / 95% CI error bars on shared figure axes. | [c233_peer_reviewer.md](reports/c233_peer_reviewer.md) | [conjecture_233.md](feedback/conjecture_233.md) |

---

## Methodology: Multi-Agent Verification Pipeline

Each conjecture was audited using an adversarial multi-agent workflow modeled on **Supplementary Figure 7j** of Anthropic's companion preprint (*Scaling agentic discovery reveals anomalous biological phenomena*):

1. **Coordinator** — selects conjectures with publicly verifiable data and coordinates independent specialist roles.
2. **Librarian** — searches PubMed, Europe PMC, bioRxiv/medRxiv, and domain databases (through Dec 2026) to assess novelty and prior art.
3. **Re-measurer** — independently recomputes headline claims directly from primary public datasets and live APIs (Zenodo, Ensembl, GENCODE, gnomAD v4.1, GTEx v10, Open Targets, Cellosaurus, ENA, OpenNeuro S3) and runs external out-of-sample replications.
4. **Red Team** — adversarially attacks each claim for confounders, circularity, batch/calling artifacts, and alternative mechanisms.
5. **Auditor** — verifies every reported statistic, confidence interval, p-value, SVG figure geometry, dataset accession, and literature reference against primary sources.
6. **Peer Reviewer** — reconciles all specialist reports against raw data, catches internal errors/overstatements across our own agents, assigns a 4-axis verdict, and distills concise feedback (<3,500 characters).

---

## Repository Layout

```text
├── README.md
├── CITATION.cff
├── LICENSE
├── requirements.txt
├── feedback/                        # Ready-to-submit feedback notes (<3,500 chars each)
│   ├── conjecture_152.md
│   ├── conjecture_281.md
│   ├── conjecture_290.md
│   └── conjecture_233.md
├── reports/                         # Full specialist & peer-review reports (18 files)
│   ├── c152_{peer_reviewer,external_replication,librarian,remeasurer,redteam,auditor}.md
│   ├── c281_{peer_reviewer,librarian,remeasure_redteam,auditor}.md
│   ├── c290_{peer_reviewer,librarian,remeasure_redteam,auditor}.md
│   └── c233_{peer_reviewer,librarian,remeasure_redteam,auditor}.md
├── scripts/                         # Reproducible Python verification scripts (12 files)
│   ├── fetch_hg38_flanks.py         # #152: Ensembl GRCh38 flank fetcher
│   ├── remeasure.py                 # #152: Icelandic + Korean dup34 recomputation
│   ├── test_gencode_convergent.py   # #152: Zero-gnomAD GENCODE v46 convergent 3′ test
│   ├── redteam.py                   # #152: oNCO, maternal age, phasing, context & STR audits
│   ├── fetch_external_flanks.py     # #152: Liftover & GRCh38 flanks for 5 external cohorts
│   ├── c152_external_replication.py # #152: 5-cohort CMH meta-analysis + PRDM9/DMC1 control
│   ├── c281_verify.py               # #281: Live GRCh38/gnomAD/GTEx/Open Targets verification
│   ├── c281_redteam_deep.py         # #281: Deep fine-mapping, LD, PheWAS & PAV artifact audit
│   ├── c290_verify.py               # #290: Cellosaurus, WES, COSMIC v3.4 & 36 streamed ENA runs
│   ├── c233_verify.py               # #233: Larmor physics & OpenNeuro ds005127 phase/EEG audit
│   ├── c233_swap_and_cohort.py      # #233: Empirical EEG-swap falsification & 16-subject audit
│   └── c233_ds008792_deep.py        # #233: Multi-echo 3-TE waking VOB (ds008792) audit
└── results/
    └── c290_results.json            # Structured genotyping/signature outputs for #290 (249 KB)
```

---

## Reproducing the Analyses

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

Raw public datasets are intentionally excluded from git (see `.gitignore`) and are fetched directly from their public repositories:

- **#152 (`scripts/remeasure.py`, `scripts/redteam.py`, `scripts/c152_external_replication.py`):**
  - Icelandic DNMs & parental ages: Palsson et al. (2025), Zenodo [`10.5281/zenodo.14025565`](https://doi.org/10.5281/zenodo.14025565) → extract to `data/palsson2024/`.
  - Korean DNMs: Kim et al. (2024), `PMC11429951` Additional file 3 (`13073_2024_1385_MOESM3_ESM.xlsx`) → `data/korean_moesm3.xlsx`.
  - GENCODE v46 annotations (`gencode_basic_v46.txt.gz`, `gencode_attrs_v46.txt.gz` from UCSC), external cohorts (Sasani 2019 `quinlan-lab/ceph-dnm-manuscript`, Noyes 2026 `10.1038/s41467-026-70342-1`, Porubsky 2025 `10.1038/s41586-025-08922-2`, `denovo-db` SSC/MSSNG), and Pratto et al. (2014) DMC1 hotspots (`GSE59836`).
- **#281 (`scripts/c281_verify.py`, `scripts/c281_redteam_deep.py`):** Queries live public APIs (Ensembl REST, gnomAD v4 GraphQL, GTEx Portal v2, Open Targets Platform, EBI GWAS Catalog, UniProt, NCBI) with local caching under `data/c281_cache/`.
- **#290 (`scripts/c290_verify.py`):** Queries Cellosaurus REST API, published WES supplementary tables (Yadav 2014; Zhong 2020), COSMIC v3.4 `mm10` signatures, GEO (`GSE165889`, `GSE25192`), and streams partial FASTQ reads directly from ENA into `data/c290/`.
- **#233 (`scripts/c233_verify.py`, `scripts/c233_swap_and_cohort.py`, `scripts/c233_ds008792_deep.py`):** Streams/downloads `ds005127` (including its bundled `code/jadz_io` reader) and `ds008792` from public OpenNeuro AWS S3 (`s3://openneuro.org/ds005127` and `s3://openneuro.org/ds008792`) into `data/c233/`.

---

## Transparency & Disclosure

These audits were orchestrated by an independent contributor using AI-assisted multi-agent verification scripts (modeled on Anthropic's Supplementary Fig. 7j workflow). Every empirical statistic, sequence translation, variant count, and literature citation in the peer-reviewed summaries was independently recomputed by executable Python scripts or verified against primary public records/APIs.

## License

- **Code (`scripts/`):** MIT License — see [LICENSE](LICENSE).
- **Reports & Feedback Notes (`reports/`, `feedback/`):** Creative Commons Attribution 4.0 International (CC BY 4.0).

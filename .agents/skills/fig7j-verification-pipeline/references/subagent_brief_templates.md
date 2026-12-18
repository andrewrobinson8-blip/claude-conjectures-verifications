# Subagent Brief Templates (Fig. 7j Pipeline)

Use strictly dry, academic computational-biology wording in all role definitions and briefs to prevent false-positive safety filter triggers.

## 1. Librarian Brief Template
- **Inputs:** Source claim document (`data/<id>/source.md`) and extracted citation list.
- **Mandate:**
  1. Search PubMed, Europe PMC, bioRxiv/medRxiv, Crossref, and domain registries (NCBI Translation Tables, Unimod, GTDB, Cellosaurus, GWAS Catalog, etc.) for direct prior art and competing explanations.
  2. Classify novelty on a strict scale: `Already Published` / `Incremental Extension` / `Genuinely Novel` / `Landmark Novelty + Unflagged Secondary Novelty`.
  3. Identify key omitted primary, mechanistic, or competing literature, and check whether cited preprints have since been peer-reviewed or contested.
- **Deliverable:** `reports/<id>_librarian.md` with exact PMIDs/DOIs/PMCIDs verified live.

## 2. Re-measurer & Methodological Controls Brief Template
- **Inputs:** Source claim document (`data/<id>/source.md`) and local venv path.
- **Mandate:**
  1. Independently download/stream raw primary data from public archives (ENA, NCBI, Logan S3, PRIDE, Ensembl, GTEx, OpenNeuro, PDB) — never trust summary claims without recomputing from primary sequences/reads/spectra/tables.
  2. Recompute headline statistics, p-values, and effect sizes; test sensitivity across multiple aligners, cutoffs, and leave-one-unit-out jackknifes.
  3. Execute targeted methodological controls: unselected same-sample/same-chemistry controls, paralog/contamination filters, polymorphism/editing checks, thermodynamic/geometric/kinetic feasibility bounds, and out-of-sample replication.
  4. Save all computed metrics into `data/<id>/<id>_results.json` via a self-contained reproducible script `scripts/<id>_verify.py`.
- **Deliverable:** `scripts/<id>_verify.py`, `data/<id>/<id>_results.json`, and `reports/<id>_remeasure_redteam.md`.

## 3. Quantitative Auditor Brief Template
- **Inputs:** Source claim document (`data/<id>/source.md`), raw JSON/metadata, and extracted SVGs (`data/<id>/svgs/*.svg`).
- **Mandate:**
  1. **100% Citation Audit:** Resolve every reference via Crossref/PubMed/Europe PMC; verify author count, year, journal, title, and whether the cited paper actually supports the claimed sentence.
  2. **100% Accession Audit:** Resolve every SRA/ENA/NCBI/PRIDE/GEO/PDB/JGI accession live; check for login gates (HTTP 403/500), duplicate specimens/runs, and mismatches between `Inputs`, `Methods`, `Outputs`, and prose.
  3. **Input↔Method↔Output Completeness:** List every declared input, negative control, pre-specified threshold, or blinded test whose result was omitted, buried, or failed.
  4. **Arithmetic & SVG XML Audit:** Recompute every ratio, Fisher/chi-squared/binomial p-value, and CI in Python; parse raw SVG XML coordinates to verify plotted bar heights/points/error bars/axis scales match prose (`< 0.1 px` tolerance).
- **Deliverable:** `reports/<id>_auditor.md`.

## 4. Senior Peer Reviewer Brief Template
- **Inputs:** Source claim document + all 3 specialist reports + `data/<id>/<id>_results.json`.
- **Mandate:**
  1. **Internal Team QC (Mandatory):** Run Python checks directly against `data/<id>/<id>_results.json` and primary files to catch any discrepancies between Librarian, Re-measurer, and Auditor (check API pagination limits, reading frames, denominator definitions, threshold consistency, and rounding).
  2. **4-Axis Verdict:** Score Novelty, Empirical Validity, Statistical & Reporting Rigor, and Biological & Experimental Feasibility.
  3. **Validation Plan:** Specify concrete Phase 1 experimental/computational falsification tests with realistic controls and organisms.
  4. **Concise Feedback Note:** Draft a standalone `< 3,500`-char constructive summary inside a fenced `text` block (Section 4) and write an exact byte-identical copy to `feedback/<id>.md`. Verify length and byte equality in Python before finishing.
- **Deliverable:** `reports/<id>_peer_reviewer.md` and `feedback/<id>.md`.

## 5. Grave Digger & Mock Grader Brief Templates
- **Grave Digger:** Read all `N` Peer Reviewer reports (spot-checking Auditor/Re-measurer reports), compute exact `X/N` failure-mode prevalence tables in Python, verify zero stale claims, catalog rescued leads and cross-claim biological bridges, and output an actionable protocol checklist (`reports/grave_digger_cross_audit.md`).
- **Mock Grader:** Score all `N` targets blind on the 0–100 five-axis rubric (`A1 Novelty /20`, `A2 Empirical Robustness /25`, `A3 Statistical & Reporting Rigor /20`, `A4 Biological Plausibility /15`, `A5 Experimental & Grant Feasibility /20`), verify all arithmetic sums and competition ranks/ties in Python, separate Scientific Validity Rank (`/80`) from Grant Feasibility Rank (`/20`), and map each target to concrete Phase 1 assays and funding mechanisms (`reports/mock_grader_scorecard.md`).

---
name: ai-science-failure-audit
description: >-
  Audit AI-generated scientific claims, preprints, and computational biology
  reports for empirically recurrent failure modes (orphaned inputs/outputs,
  buried preset failures, accession/duplicate-run drift, SVG-to-prose discrepancies,
  paralog/pore/polymorphism confounding, circular filtering, and unverified sources).
  Use when vetting AI-assisted research outputs or running a Grave Digger cross-audit.
---

# AI-Generated Science Failure-Mode Audit (Grave Digger Protocol)

Empirical baseline from our 16-claim primary-data verification (`63` evidence blocks, `109` data blocks, `61` SVGs, `216` references): AI research teams rarely hallucinate references (`0/216` fabricated) or fake bar heights (`61/61` non-fabricated), **but fail systematically on selective disclosure, failed preset thresholds, provenance drift, unmodeled biological confounds, and circular filters**.

## The 8 Mandatory Audit Gates

Run every gate explicitly and record PASS / FAIL / PARTIAL with exact counts.

### Gate 1 — Input ↔ Method ↔ Output Completeness (Observed failure rate: `16/16 = 100%`)
- Tabulate every dataset, tissue/outgroup control, and analysis declared in `Inputs` and `Methods` against `Outputs` and main prose.
- Flag every **zero-result negative control**, **non-target proteome/transcriptome**, or **orphaned output** that vanished from the narrative.

### Gate 2 — Pre-Specified Threshold & Blinded-Test Reconciliation (`15/16 = 93.8%`)
- Extract every stated pre-specified cutoff (e.g., `>=90%`, `<=1.5x`, `>=5 hits`, blinded-alignment cutoffs) and compute whether the primary data actually passed it.
- Flag any threshold that was silently relaxed, omitted from prose, or changed between figure panels (e.g., length cutoffs changing mid-figure).

### Gate 3 — Live Accession, Deduplication & Source Provenance (`15/16 = 93.8%`)
- Resolve every accession live against ENA/NCBI/PRIDE/GEO/PDB/JGI.
- **Check for hidden duplicates (`25%` prevalence):** Stream the first `1,000–5,000` raw reads and compare read-prefix hashes / cycle-1 artifacts across supposedly independent SRA runs (different SRA metadata can hide `99.6%` identical FASTQs or duplicate WGA libraries from one specimen).
- **Check for login-gated archives (`25%`):** Flag HTTP 403/500 JGI OIDs that block public reproduction.
- **Check for unreviewed / AI-authored repositories:** Verify every GitHub/blog/preprint citation is actually peer-reviewed or clearly labeled as unrefereed.

### Gate 4 — SVG XML Geometry & Uncertainty Interval Audit (`15/16 = 93.8%`)
- Parse raw SVG XML (`<rect>`, `<line>`, `<path>`, `<circle>`, `<text>`) using [scripts/audit_svg_xml.py](./scripts/audit_svg_xml.py) rather than eyeballing images.
- Verify plotted values match prose arithmetic, axis baselines/caps aren't misleading, structural diagrams match sequence orientation (`5′→3′` loop order, anticodon stem-loop coordinates), and error bars (`±1 SE` vs `95% CI`) are neither omitted (`87.5%`) nor silently mixed across panels.

### Gate 5 — Confounder & Control Integrity (`15/16 = 93.8%`)
- Check whether controls are **unselected and matched** on GC content, sequencing pore/chemistry (`R9` vs `R10`, RS II vs Sequel), MS resolution, tissue, and sample origin.
- Check for **global 6-frame Standard-Code paralogs** (can inflate raw non-canonical PSMs by `>65%`), **allelic polymorphism** (stream raw RNA/DNA reads at every candidate recoded site), **cross-organism contamination**, and **kinetic/geometric impossibility** (cumulative yield $Y = \epsilon^N$, 3D `PDB` atomic spans).

### Gate 6 — Circular Filtering & Post-Hoc Peeking (`9/16 = 56.2%`)
- Trace whether the inclusion filter used to select candidate genes/sites mathematically guarantees the headline bar chart (e.g., filtering by amino-acid conservation before plotting `100%` conservation).
- Verify whether "independent validation" datasets were actually inspected during discovery or share overlapping cohorts/specimens.

### Gate 7 — Citation & Prior-Art Completeness (`11/16 = 68.8%` metadata errors; `16/16 = 100%` omitted art)
- Resolve every reference via Crossref/PubMed; verify author lists, years, journal status (update stale preprints to published papers or flag contested findings), and exact claim support.
- Search for directly relevant domain literature omitted from the draft.

### Gate 8 — Grave Digger Rescue & Cross-Claim Synthesis
- Never stop at listing flaws: inspect every dropped lead, unflagged secondary anomaly, and cross-project overlap. Some of the strongest discoveries hide inside unexamined sister lineages, adjacent gene cassettes, or dropped comparative datasets.

For the full 16-claim empirical taxonomy and concrete examples, read [references/failure_taxonomy_16.md](./references/failure_taxonomy_16.md).

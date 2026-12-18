---
name: research-grant-triage
description: >-
  Rank and triage verified scientific discoveries or research leads on a
  standardized 0–100 five-axis rubric (Mock Grader) that explicitly separates
  Scientific Validity (/80) from Experimental Validation & Grant Feasibility (/20),
  producing an actionable Phase 1 validation and funder-fit portfolio. Use when
  prioritizing research leads for grant applications, fellowships, or wet-lab follow-ups.
---

# Research & Grant Feasibility Triage (Mock Grader Protocol)

Use this rubric after verifying candidate discoveries to separate **intellectually exciting but hard-to-bench leads** from **immediately fundable, experimentally decisive projects**.

## Calibrated 0–100 Five-Axis Rubric

Score every candidate blind against the same anchors, and **always display two ranks side-by-side**: **Scientific Validity Rank (`/80`)** and **Experimental/Grant Feasibility Rank (`/20`)**.

| Axis | Max | What It Measures |
| :--- | :---: | :--- |
| **A1 — Genuine Scientific Novelty** | `20` | Zero prior art vs. incremental extension; bonus for unflagged secondary discoveries or textbook-level paradigm shifts. |
| **A2 — Independent Empirical & Computational Robustness** | `25` | Strength of primary-data re-measurement, multi-aligner/jackknife stability, negative controls, and out-of-sample replication. |
| **A3 — Statistical, Citation, Accession & Reporting Rigor** | `20` | Exactness of arithmetic, CIs, SVG geometry, live accession traceability, preset-threshold honesty, and absence of circular filters. |
| **A4 — Biological & Mechanistic Plausibility** | `15` | Thermodynamic, structural (`PDB`), kinetic ($Y = \epsilon^N$), biochemical, and evolutionary coherence. |
| **Scientific Validity Subtotal (`A1+A2+A3+A4`)** | **`80`** | Pure epistemic strength independent of how hard the organism is to culture. |
| **A5 — Experimental Validation Tractability & Grant Competitiveness** | **`20`** | Availability of off-the-shelf strains/vials/model relatives, gene-synthesis testability, Phase 1 cost (`<$150k`) & timeline (`3–9 mo`), binary falsification readout, and funder fit. |
| **Total Score (`Sci-Val + A5`)** | **`100`** | Composite priority score. |

## Tier Definitions

- **Tier 1 — Flagship (`77–100`):** Strong corroborated core, high novelty, clear path to decisive publication or major grant.
- **Tier 2 — High-Potential / Needs Targeted Controls (`68–76`):** Genuine biological signal with specific unresolved confounds or mechanistic gaps that a targeted Phase 1 assay can settle.
- **Tier 3 — Conditional / Major Caveats or Micro-Project (`50–71` with structural/scope blockers):** Partial genomic signal weakened by geometric/active-site refutation, narrow impact, or severe reporting flaws.
- **Tier 4 — Refuted / Artifactual (`< 50`):** Fails primary-data or confounder controls — **Do Not Fund**.

## 5 Experimental Entry-Point Archetypes (Highest → Lowest Grant Velocity)

1. **Off-the-Shelf Vials / Commercial Cell Lines (`A5 = 19–20`):** Immediate Phase 1 sequencing/LC-MS (`$20k–$75k`, `2–6 mo`). Examples: cryopreserved tumor stocks (`#290`), commercial axenic algal cultures (`#5`).
2. **Cultured Model Relative / Biosafety-Accessible Strain (`A5 = 17–18`):** Leverage a newly discovered ortholog in a standard lab organism (`Hyalella azteca` for `#20`) or an accessible cultured bacterium (`Burkholderia stagnalis` for `#63`) instead of chasing uncultured wild samples (`$40k–$150k`, `3–9 mo`).
3. **Gene-Synthesis Heterologous Biochemistry (`A5 = 15–17`):** Zero field sampling—synthesize the candidate `tRNA` + `aaRS` + enzyme cassette for *E. coli* / PURExpress + high-resolution LC-MS/MS (`#4`, `#72`; `$40k–$250k`, `6–12 mo`).
4. **Targeted Field Re-Sampling + Native Multi-Omics (`A5 = 12–15`):** High scientific upside (`#66`, `#30`, `#67`) when wild hosts are geographically accessible, but carries field/enrichment risk—pair with synthetic/in vitro Aim 1 to de-risk grant review.
5. **Pure Computational / Open-Data Completion (`A5 = 11–15`):** Best suited for R03/bioinformatics fellowships or biobank consortia when direct wet-lab perturbation is infeasible (`#152`, `#281`).

## Mandatory Programmatic Verification

Before finalizing any scorecard, verify all arithmetic sums (`A1+A2+A3+A4 == SciVal`, `SciVal+A5 == Total`), competition ranks/ties (`Ov. Rk`, `Sci-Val Rk`, `Feas. Rk`), and tier rules using [scripts/verify_scorecard.py](./scripts/verify_scorecard.py):

```bash
python3 scripts/verify_scorecard.py path/to/mock_grader_scorecard.md
```

For calibrated 16-conjecture anchor examples and funder-fit templates (NIH R03/R21/R01, NSF MCB/DEB, HFSP, Moore/Simons, DOE BER), see [references/rubric_and_funder_fit.md](./references/rubric_and_funder_fit.md).

---
name: fig7j-verification-pipeline
description: >-
  Run an independent multi-agent scientific verification pipeline modeled on
  Supplementary Figure 7j (Coordinator, Librarian, Re-measurer & Methodological
  Controls, Quantitative Auditor, Senior Peer Reviewer with Python QC, Follow-Up
  Researcher, Grave Digger, and Mock Grader). Use when auditing a paper, preprint,
  AI-generated hypothesis, or computational biology claim that requires live
  primary-data re-measurement, citation/SVG verification, and structured verdicts.
---

# Fig. 7j Multi-Agent Scientific Verification Pipeline

Use this workflow to independently verify scientific claims or batches of candidate discoveries from primary public data, catching both errors in the source claim and errors inside our own verification team.

## Core Principles

1. **Zero fabrication:** Every statistic, sequence, accession, p-value, and citation must come from executable Python scripts or live public API/database queries.
2. **Parallel specialist independence:** Run **Librarian**, **Re-measurer & Controls**, and **Auditor** concurrently on the same target so none anchors on another's narrative.
3. **Mandatory Peer-Reviewer Python QC:** The Peer Reviewer must independently re-verify disputed or headline numbers across the 3 specialist reports against raw `results.json` and primary files. Across 16 verifications, this step repeatedly caught internal slips (API pagination truncation, frame offsets, stale prose numbers vs. JSON, denominator mismatches, and threshold mixing).
4. **Dry academic framing (prevents content-safety false positives):** In subagent definitions and prompts—especially for microbiology, virology, or wastewater/clinical genomics—use strictly dry academic wording (`"methodological controls evaluation"`, `"falsification testing"`, `"experimental validation feasibility"`, `"comparative rubric scoring"`). Avoid combative metaphors (`"kill-shot"`, `"attack"`, `"red team"`, `"weapon"`).
5. **Reproducible artifact contract:** Every verified target produces executable code, structured JSON outputs, specialist reports, a reconciled Peer Review, and an optional length-capped concise feedback note verified programmatically.

## Standard Per-Claim Workflow

### Phase 1 — Ingest & Stage Target
- Save raw source text/JSON and all vector figures (`*.svg`) locally under `data/<target>/` (gitignored).
- Extract every claimed dataset accession, reference, pre-specified threshold, figure panel, and Input/Method/Output list before launching specialists.

### Phase 2 — Parallel Specialist Fan-Out (Launch Together)
Launch three independent subagents using the templates in [references/subagent_brief_templates.md](./references/subagent_brief_templates.md):

| Role | Primary Deliverable | Mandate |
| :--- | :--- | :--- |
| **Librarian** | `reports/<id>_librarian.md` | Live PubMed, Europe PMC, bioRxiv/medRxiv, Crossref, and domain-DB novelty check; locate omitted competing/mechanistic prior art and stale preprints. |
| **Re-measurer & Controls** | `scripts/<id>_verify.py`, `data/<id>/<id>_results.json`, `reports/<id>_remeasure_redteam.md` | Recompute headline results directly from raw public files/APIs; run negative controls, sensitivity sweeps (aligners/thresholds/leave-one-out), confounder checks, and external replications. |
| **Auditor** | `reports/<id>_auditor.md` | 100% citation resolution, 100% live accession resolution, arithmetic/CI recomputation, Input↔Method↔Output completeness table, and pixel-level SVG XML geometry audit. |

### Phase 3 — Senior Peer Reviewer & Internal QC
Only after all three Phase 2 reports and `<id>_results.json` land, launch the **Peer Reviewer** to produce:
- `reports/<id>_peer_reviewer.md` containing:
  1. **Executive Verdict & 4-Axis Scorecard** (Novelty, Empirical Validity, Statistical & Reporting Rigor, Biological & Experimental Feasibility).
  2. **Cross-Agent Synthesis & Python QC Reconciliation** (explicitly resolving every numerical/accession/interpretive disagreement across Librarian, Re-measurer, and Auditor).
  3. **Prioritized Experimental & Computational Validation Plan**.
  4. **Concise Ready-to-Paste Feedback Note** (optional, inside a fenced `text` block strictly `< 3,500` chars).
- `feedback/<id>.md` (byte-identical to Section 4's fenced `text` block).

### Phase 4 — Optional Deep Open-Data Follow-Up
For high-impact targets whose decisive open questions can be resolved purely with public datasets (e.g., orthogonal cohorts, haplotype phasing, multi-echo fMRI, 100+ RNA-seq runs), launch a **Follow-Up Researcher** (`scripts/<id>_followup*.py`, `reports/<id>_followup.md`).

### Phase 5 — Cross-Claim Meta-Audits (When `n >= 4` Targets Complete)
Run two synthesis roles in parallel:
- **Grave Digger** (`reports/grave_digger_cross_audit.md`) — quantify exact `X/N` failure-mode prevalence across all audited targets and surface cross-target biological bridges (see the `ai-science-failure-audit` skill).
- **Mock Grader** (`reports/mock_grader_scorecard.md`) — blind 0–100 five-axis ranking separating Scientific Validity from Experimental/Grant Feasibility (see the `research-grant-triage` skill).

## Validation Step (Mandatory Before Release)

Run the bundled validator to confirm every feedback note is strictly `< 3,500` characters, synced with its peer review, and free of broken links:

```bash
python3 scripts/check_feedback_sync.py --root . --max-chars 3500
```

See [scripts/check_feedback_sync.py](./scripts/check_feedback_sync.py) and [references/subagent_brief_templates.md](./references/subagent_brief_templates.md).

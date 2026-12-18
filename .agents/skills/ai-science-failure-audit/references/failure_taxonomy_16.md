# Empirical Failure-Mode Taxonomy (Calibrated on `n = 16` Audits)

Baseline corpus: 16 full 4-agent audits of Anthropic's *Claude Conjectures — Catalog I: Genome Gazing* (`63` evidence blocks, `109` data blocks, `61` SVGs, `216` numbered references).

## Baseline Strengths vs. Systemic Failure Rates

| Metric / Failure Mode | Rate (`n = 16`) | Concrete Audit Pattern to Watch For |
| :--- | :---: | :--- |
| Fabricated references | **`0 / 216` (`0.0%`)** | Citations exist, so do not waste time expecting fake DOIs—instead audit *claim fidelity*, stale preprints, and unreviewed repos. |
| Fabricated SVG bar heights | **`0 / 61` (`0.0%`)** | Plotted bars match numbers, so instead audit *rounding*, *loop/strand orientation*, *mixed SE/CI whiskers*, and *omitted bars*. |
| Core genomic/empirical signal corroborated | **`15 / 16` (`93.8%`)** | Most leads reflect a real data pattern; the decisive question is usually **biological mechanism vs. artifact/confound**. |
| Orphaned Inputs/Outputs or omitted zero-result controls | **`16 / 16` (`100.0%`)** | `≥115` distinct orphaned items (e.g., 6 declared non-testis proteomes unreported in `#20`; all 4 blocks omitting zero-results in `#28`). |
| Omitted critical primary / competing literature | **`16 / 16` (`100.0%`)** | Key prior mechanistic work (`O'Connor`, `Blanchet`, `Yao 2026`, `Poubanne 2026`, `Liu 2023`, `Gios 2025`) missing from prose. |
| Buried or failed pre-specified thresholds / blinded tests | **`15 / 16` (`93.8%`)** | E.g., `66.7%` failing `>=90%` preset (`#67`), `0` hits vs `>=5` preset (`#27`), `4/5` preset criteria unreported (`#66`), unreported blinded alignment (`#67`), `template <= 1.5x cDNA` violated at `~2x` (`#5`). |
| Accession/metadata drift, subsetting, duplicates, or login gates | **`15 / 16` (`93.8%`)** | `4/16` duplicate runs/specimens (`SRR12108688`/`SRR41633903` `99.6%` identical FASTQ in `#30`; `ERR13935110/11` duplicate beetle WGA in `#66`); `4/16` login-gated JGI OIDs; `1/16` unreviewed Claude AI GitHub repo cited as Ref [6] (`#30`). |
| SVG-to-prose, rounding, or structural-encoding discrepancies | **`15 / 16` (`93.8%`)** | `5'→3'` anticodon loop reversal (`#29`, `#72`), omitted `AGC→Ser` bar (`#66`), silent length-threshold switch (`#5`), mixed ±1 SE / 95% CI whiskers (`#233`), omitted CIs (`14/16 = 87.5%`). |
| Paralog, contamination, pore-chemistry, assay, or polymorphism confounding | **`15 / 16` (`93.8%`)** | `68.3%` pre-filter paralog PSM trap + `45.5%` polymorphic `CAA` allele driving the #1 peptide (`#20`); pore-confounded `0/5` viral reads (`#28`); `³⁴S`/`¹³C₂` Q Exactive resolution wall (`#4`); motor/respiratory MRI confounding (`#233`). |
| Citation metadata / stale-preprint / mislink errors | **`11 / 16` (`68.8%`)** | Preprint cited after 2023/2024 journal publication (`#20`, `#30`), wrong author count (`#66`), unrefereed preprints presented as settled facts. |
| Circular filtering / non-independent pre-specification / peeking | **`9 / 16` (`56.2%`)** | Inclusion rule mathematically guaranteeing `100%` (`4/4` in `#29`, `26/26` in `#4`), inspecting `14/18` sites before setting `hmmsearch` criteria (`#66`). |

## High-Yield Grave Digger Rescue Targets
Always check these four places where valuable discoveries are routinely missed by automated pipelines:
1. **Sister lineages & "negative" controls:** Check whether a sister taxon already pre-vacated codons or carries early frameshifts (`#30` `SRR24919644`, `#66` *Dineutus*/*Liodessus*, `#67` `SRR31616053`), or whether a claimed negative control still retains the canonical gene (`#66` *M. album* `NC_057480.1`).
2. **Introns & unannotated retrocopies in model relatives:** BLAST/align candidate genes against well-annotated model relatives (`#20` uncovered a >100-Myr nuclear *Hyalella azteca* `ATAD1`-retrocopy `LOC125178997` nested inside `kuzbanian`, turning an uncultured wild-river claim into a lab-model project).
3. **Adjacent genomic neighborhoods & co-reassignments:** Inspect all 64 codons and neighboring genes (`#4` mobilized `LeuRS+MetM` cassette & Sec-exported `GAA` enrichment; `#63` *Solirubrobacteraceae* `OZ490738` `LeuRS` bridging directly to `#4`; `#66` 4 unmentioned co-reassignments proving `U34` superwobbling; `#67` 158 unreported `+1` skips & `CUN→Pro`).
4. **Forensic identity of "unclassified" samples:** Check ungrouped or outlier samples against public cell-line/species references (`#290` resolved `MC38` Group B = `MCA205`, Group C = `MCA101`, and "no group" = `CT26` + live `70:30` mixture).

---
name: open-omics-streaming
description: >-
  Re-measure genomics, transcriptomics, proteomics (MS/MS), structural biology,
  human genetics, and neuroimaging claims directly from live public repositories
  (ENA, Logan S3, NCBI, PRIDE, Ensembl, gnomAD, GTEx, RCSB PDB, OpenNeuro S3)
  without bulk downloads, applying battle-tested pagination, streaming, and
  biological confounder controls. Use when writing Python verification scripts
  against primary public scientific datasets.
---

# Live Public Omics & Neuroimaging Re-Measurement

Use these patterns to verify claims directly against raw public data in minutes rather than downloading multi-terabyte archives—while avoiding the API traps and biological false positives encountered across 43 verification scripts.

## Streaming & API Engineering Rules

1. **Stream, never bulk-download:** Stream gzipped FASTQs directly from ENA (`https://ftp.sra.ebi.ac.uk/...`) via `requests.get(..., stream=True)` + `zlib.decompressobj(16 + zlib.MAX_WBITS)` or `gzip.GzipFile(fileobj=resp.raw)` and stop once target read counts/coverage are reached.
2. **Throttle parallel ENA streams:** Cap concurrent ENA/FTP downloads at `max_workers=3`, wrap chunk reads in `try/except`, and cache compact extracted slices under `data/<id>/` (gitignored). Six+ parallel streams reliably trigger `ReadTimeoutError`.
3. **Never trust page-0 API responses (PRIDE, ENA, NCBI, Ensembl):** PRIDE `/files` defaults to `pageSize=100` (truncating projects with 227+ RAW files). Always paginate `page=0, 1, 2, ...` until an empty page returns.
4. **Cap pure-Python DP alignment on long reads:** For ONT/PacBio reads, use k-mer / minimizer pre-filtering or stratified sampling (`e.g., 50 reads/run`, `max_span=2500`) before running pure-Python Needleman-Wunsch/Smith-Waterman.
5. **Deduplicate SRA runs at the raw-read level:** Hash the first `2,000` read prefixes and inspect cycle-1 base composition across runs; distinct BioSample/SRA metadata can still hide `99.6%` identical raw FASTQs or duplicate WGA libraries from one specimen.

## High-Impact Domain Controls (Run Before Accepting Any Claim)

### Proteomics & Mass Spectrometry (`PRIDE`, `MassIVE`, `MGF`)
- **Global 6-frame Standard-Code paralog filter:** Before trusting any non-canonical / stop-readthrough / modified-AA peptide, search the candidate sequence against all 6 reading frames of the entire transcriptome/genome. Skipping this yielded `66–68%` paralog false positives (`100%` of somatic tissue hits) in real testis MGF data.
- **Exact `0.000000 Da` isobar checklist:** Explicitly test `Gln` vs `Gly+Ala`/`Ala+Gly`, `N-methyl-Asn`, `Carbamidomethyl-Ala`; test `Lys` (`+0.036385 Da` precursor & flanking `b`/`y` ions); test `Glu→Met + Met→HCA` (`Unimod:1384`); and check spontaneous `Q→E` deamidation (`+0.98402 Da`).
- **Resolution wall (`³⁴S` vs `¹³C₂`):** Distinguishing `³⁴S` (`-0.0109 Da` from `¹³C₂`) requires Orbitrap `R₂₀₀ ≥ 480,000`; standard Q Exactive (`70k–140k`) cannot resolve the fine structure and inflates false sulfur calls.
- **Trypsin-blindness check:** When a splice/frameshift isoform appears absent in MS, compute the tryptic junction peptide length and net charge (e.g., `53 aa`, net charge `-20` is invisible to standard tryptic LC-MS/MS).

### Sequencing, Modified Bases & Genetic Codes (`ENA`, `Logan S3`, `NCBI`, `PDB`)
- **Unselected same-sample, same-chemistry controls:** Never compare a target contig on one ONT pore/kit (`R9.4`) or PacBio chemistry against controls from a different pore (`R10.4`) or run. Always pull unselected GC-matched contigs from the *same* BAM/FASTQ/run.
- **Context & spillover profiling:** Stratify error/stalling rates across all `16` `NAN` contexts, check adjacent-base spillover (`G_adj_A`), test photoproduct/5mC confounders (`[ACG]CT` vs `TCT`; `CTG`), and verify RNA/cDNA drops to baseline (`~0%`).
- **Allelic polymorphism vs. recoding:** Stream raw genomic/RNA reads covering every candidate recoded/stop codon to rule out polymorphic sense alleles (`CAA`/`CAG` alleles masquerading as `TAA`/`TAG` readthrough).
- **Multi-aligner & jackknife stability:** Confirm codon-reassignment inference across `>=3` aligners, multiple conservation cutoffs (`60%–100%`), and leave-one-gene-out jackknifes.
- **Biophysical & structural sanity checks:**
  - *Cumulative kinetic wall:* For multi-site frameshifting, hopping, or quadruplet decoding, compute whole-protein yield $Y = \epsilon^N$ across the max sites per essential gene (`COX1`, `cob`).
  - *3D atomic geometry:* Measure real atomic distances (`Å`) in RCSB `PDB` tRNA/ribosome crystal structures (`e.g., 1WZ2`, `1H3E`) against covalent RNA linker spans before accepting dual-loop or multi-codon models.
  - *Sister-lineage & negative-control verification:* Check closely related unannotated mitogenomes/genomes for pre-adaptation, and verify claimed negative-control genomes actually lack the canonical tRNA/enzyme.

### Human Genetics & Neuroimaging (`gnomAD`, `GTEx`, `1000G`, `OpenNeuro S3`)
- **Haplotype phasing & WES capture blind spots:** Phase rare LoF alleles against common splice/frameshift alleles (`D'`, 1000G) to spot double-hit human knockouts, and check whether WES kits actually capture non-MANE long exons.
- **Multi-echo fMRI TE-scaling & motion/respiratory controls:** Separate passive stimuli from motor targets (`RT`-coupled respiratory shifts), test prior-trial BOLD bleed-through, check single-night vs. multi-night motion (`FD`, aliased respiratory power), and verify whether "swap" controls actually test real Faraday/head micro-motion.

For exact public endpoint URLs, Logan S3 commands, and copy-paste Python snippets, read [references/api_and_control_recipes.md](./references/api_and_control_recipes.md).

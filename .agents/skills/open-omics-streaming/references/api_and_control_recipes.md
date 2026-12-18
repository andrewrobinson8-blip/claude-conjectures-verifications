# Public Archive Endpoints & Control Recipes

## 1. Live Public Archive Endpoints

| Archive | Live Endpoint / Pattern | Key Pitfall & Fix |
| :--- | :--- | :--- |
| **ENA File Report** | `https://www.ebi.ac.uk/ena/portal/api/filereport?accession=<RUN_OR_PROJ>&result=read_run&fields=run_accession,sample_accession,scientific_name,library_strategy,instrument_model,fastq_ftp,submitted_ftp&format=json` | Use `https://` prefix on `fastq_ftp` paths; throttle parallel streams to `max_workers=3` with per-chunk retries. |
| **Logan S3 Contigs** | `https://logan-pub.s3.amazonaws.com/c/<ACC>/<ACC>.contigs.fa.zst` (or unitigs `/u/`) | Stream with `zstandard.ZstdDecompressor().stream_reader(resp.raw)` so you extract target contigs without saving multi-GB FASTAs. |
| **PRIDE Proteomics** | `https://www.ebi.ac.uk/pride/ws/archive/v2/projects/<PXD>/files?page=<P>&pageSize=100` | **Mandatory pagination:** Loop `page=0,1,2...` until `len(batch) < 100`; stopping at page 0 misses files in large projects. |
| **NCBI Entrez / Datasets** | `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/{esearch,efetch,esummary}.fcgi` and `https://api.ncbi.nlm.nih.gov/datasets/v2/...` | Rate-limit to `<=3 req/s` without API key; always check `assembly` + `genomic_fna` + `gff` when checking Gnomon stop-codon corrections (`LOW QUALITY PROTEIN`). |
| **Ensembl REST / Compara** | `https://rest.ensembl.org/variation/human/<rsID>?content-type=application/json` | Respect `Retry-After` headers; verify GRCh38 vs GRCm39 coordinate & GENCODE version parity (`GENCODE M23` vs `GRCm39` mismatches happen). |
| **gnomAD v4.1 GraphQL** | `https://gnomad.broadinstitute.org/api` | Query both `exome` and `genome` counts; zero exome variants across a long exon often indicates a MANE WES capture blind spot, not constraint. |
| **GTEx v10 Portal API** | `https://gtexportal.org/api/v2/association/singleTissueEqtl` (and `sQTL`) | Record exact GENCODE version and tissue sample size `n`. |
| **RCSB PDB Geometry** | `https://files.rcsb.org/download/<PDB_ID>.cif` | Parse exact 3D atomic coordinates (`C1'`, `P`, `N1`/`N9`) with `Bio.PDB.MMCIFParser` to test steric/covalent span claims. |
| **OpenNeuro AWS S3** | `https://s3.amazonaws.com/openneuro.org/<dsID>/...` (unsigned S3) | Stream individual `.nii.gz` / `_events.tsv` / `_physio.tsv.gz` files directly; never assume subject cohorts are balanced across scanners or nights without checking `participants.tsv` and run counts. |
| **Crossref / Europe PMC** | `https://api.crossref.org/works/<DOI>` and `https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=...&format=json` | Always check whether a cited `bioRxiv`/`medRxiv` preprint has since been published in a peer-reviewed journal or received a formal critique/correction. |

## 2. Minimal Streaming FASTQ Snippet (No Full Download)

```python
import gzip, requests

def stream_fastq_reads(url: str, max_reads: int = 50_000, timeout: int = 60):
    with requests.get(url, stream=True, timeout=timeout) as r:
        r.raise_for_status()
        with gzip.GzipFile(fileobj=r.raw) as gz:
            for i in range(max_reads):
                header = gz.readline()
                if not header:
                    break
                seq = gz.readline().decode("ascii", "ignore").strip()
                gz.readline()  # '+'
                qual = gz.readline().decode("ascii", "ignore").strip()
                yield header.decode("ascii", "ignore").strip(), seq, qual
```

## 3. Minimal Cross-Run Duplicate-FASTQ Fingerprinter

```python
import hashlib

def fastq_prefix_fingerprint(url: str, n_reads: int = 2000, prefix_len: int = 50) -> set[str]:
    hashes = set()
    for _, seq, _ in stream_fastq_reads(url, max_reads=n_reads):
        if len(seq) >= prefix_len:
            hashes.add(hashlib.md5(seq[:prefix_len].encode()).hexdigest()[:12])
    return hashes

# Jaccard > 0.20 (or > 0.90) between supposedly independent runs indicates duplicate/re-uploaded data.
```

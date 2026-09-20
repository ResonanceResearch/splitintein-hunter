# SplitIntein Hunter

A local comparative-genomics workbench for **candidate natural split inteins**, initially focused on bacteriophages. React/TypeScript, FastAPI, SQLAlchemy, Biopython, MMseqs2 and HMMER. Every candidate retains the residue alignments, positive and negative evidence, method parameters, raw output and review history behind its score.

**Status: working end-to-end research preview, not a completed or calibrated production discovery system.** The core workflow is implemented and tested. Several advanced methods in the original specification remain explicitly unavailable; see the [feature/status matrix](docs/STATUS.md). No performance or sensitivity claim is made for 5,000–10,000 genomes yet.

## What is a split intein?

An intein is a protein segment removed during protein splicing. Natural split inteins are encoded as separate fragments. Their precursor proteins can have an `N-extein—IntN` and `IntC—C-extein` organization. A pair of genes that reconstructs an uninterrupted homolog is an interesting hypothesis, **not proof of trans-splicing**. Annotation artifacts, interrupted genes and unrelated neighboring proteins are alternatives.

The workbench keeps the original annotated CDSs separate from sequence-derived ORFs. Weak homology, adjacency, a long insertion or an endonuclease annotation never suffice alone for a likely split-intein classification.

## Start with Docker

```sh
cp .env.example .env       # optional NCBI_API_KEY and server token
 docker compose up --build -d
```

Open [localhost:8000](http://localhost:8000). Compose starts an API/static-frontend service and a **separate persistent worker**, sharing a named volume. It installs the small cited starter FASTA and single-sequence HMM controls, not a comprehensive intein database. First build compiles MMseqs2 and can take several minutes. Linux x86-64 and ARM64 builds are intended; see validation notes for platforms actually tested.

The default port binds to **127.0.0.1**. For a server, use a TLS/authenticating reverse proxy, set `SIH_TOKEN`, and enter the token in Settings. This is a single-workspace application, not a multi-tenant permissions system. Do not scale the worker: one worker owns the shared data directory.

```sh
docker compose logs -f worker
docker compose down       # keeps the data volume
```

## Local development / startup

Requires Python 3.12+, Node 22, and ideally `mmseqs`, `hmmsearch`, `hmmbuild`, `mafft` on PATH. Tested versions are recorded in [DEPENDENCIES.md](docs/DEPENDENCIES.md).

```sh
python3.12 -m venv .venv
. .venv/bin/activate
pip install -r requirements.lock
pip install --no-deps -e .
npm ci --prefix frontend
npm run build --prefix frontend
sih reference references/starter-controls.json
sih reference references/starter-profiles.json
sih serve                 # terminal 1, http://127.0.0.1:8000
sih worker                # terminal 2; required for jobs to execute
```

For frontend development run `npm run dev --prefix frontend` alongside the API. Vite proxies `/api` to port 8000. `/docs` on the backend provides interactive OpenAPI documentation. `SIH_DATA_DIR` selects a different data directory. `SIH_DATABASE_URL` can select PostgreSQL after installing `.[postgres]`; PostgreSQL deployment has not been integration-tested.

## First investigation

1. Create a project. Import [examples/phages.txt](examples/phages.txt), or your own table. Preview validates every row; invalid rows are retained in the audit trail, not fetched.
2. Set your NCBI email in Settings. Set `NCBI_API_KEY` in the server environment if available. Keys are never persisted in the database, logs or exports.
3. Choose **Fetch next 10 / 20 / 50**. Retrieval batches EFetch requests, caches raw GBFF, checksums responses, records accession versions, and uses the alternate identifier when the preferred one is unavailable.
4. Click a genome to inspect its CDSs, coordinates, protein sequences and extracted coding DNA. Manual `.gb`, `.gbk`, `.gbff` uploads bypass NCBI.
5. Run **Analyze next**, **Analyze selected** or **All remaining**. Comparators and SIH protein families use the fetched project dataset, not just the UI batch.
6. Inspect **Runs**. Missing dependencies/databases are explicit. A completed job does not imply every optional analysis ran.
7. Open a candidate. Inspect its SVG locus, evidence contributions, alignment-derived terminal fragments, homologous neighborhoods and saved alignments. A score is an **uncalibrated evidence score, never a probability**.
8. Save a review, reviewer name, notes and optional manual-interpretation JSON. Predictions remain unchanged. Download a report or dataset export.

Pause is cooperative: a running external tool/stage is allowed to finish. Resume and worker restart recover queued items. Interrupted analysis snapshots remain historical; a new attempt recomputes interpretations and reuses content-addressed MMseqs searches where inputs match. Browser closure does not stop the worker.

## Input format

```text
20ES\tKJ410132\tNC_023597
40BC\tKJ433975
```

Use actual tabs, commas or whitespace. A header is optional. Columns are supplied phage name, GenBank nucleotide accession, optional RefSeq accession. Name/organism inconsistencies generate warnings; submitted names are not silently replaced. Host/taxonomy are retained when present; not every submitted genome is assumed to be a mycobacteriophage.

RefSeq is preferred by default, with automatic fallback. Requests honor 3 requests/s without a key and 10/s with one, with conservative spacing, retries and backoff. One worker controls retrieval rate; other software sharing the IP/key must share NCBI's total allowance. Cached records are immutable local snapshots: SIH does not poll unversioned accessions for updates automatically. To investigate an updated record, use a new project and explicit version, or manually upload it. Retired/replaced identifiers are never assigned by response position.

NCBI data usage is subject to the [NCBI disclaimer and copyright notice](https://www.ncbi.nlm.nih.gov/home/about/policies/). GenBank annotations are external observations, not ground truth.

## Sensitivity and evidence

The dial runs from **0 = sensitive** to **100 = specific**. It sets search breadth for **new analyses**. “Apply display filter” only changes the visible score threshold. It does not mutate evidence, rescoring or rerun expensive searches. To regenerate candidates at a different setting, select genomes and analyze again.

Thresholds live in [config/sensitivity.yaml](config/sensitivity.yaml); weights and group caps in [config/scoring.yaml](config/scoring.yaml). Run snapshots retain the configurations. Complete-intein hits are not silently relabelled as IntN/IntC. Homology and HMM evidence share a cap; putative empty-allele evidence shares the reconstruction cap. Starter HMMs are built from the same three sequences as the starter FASTA and are therefore correlated controls.

## CLI

The CLI and API share the ingestion, retrieval, queue, analysis and report code.

```sh
sih import examples/phages.txt
sih fetch --batch-size 20
sih worker --once
sih analyze --all
sih analyze --accession KJ410132 --sensitivity 25
sih worker --once
sih candidates --min-score 40
sih export candidates.tsv
sih report SIH-000001 --output candidate.html
```

Use `--project-id` to choose a project. `--accession` explicitly reanalyzes that fetched genome. Only one worker should run at a time. A Python API is also available for selecting arbitrary genome IDs.

## Exports and backup

Candidate CSV/TSV/JSON, all evidence JSON/CSV/TSV, inferred IntN/IntC/reconstructed-intein FASTA, putative empty/contiguous allele FASTA, candidate FASTA and GenBank regions, and deterministic HTML reports are available. **PDF uses the HTML report's Print / save as PDF button**; a server-side PDF renderer is not implemented. Spreadsheet-leading formula characters are escaped in CSV/TSV.

Settings provides an SQLite online-backup snapshot plus raw files, reference records and run outputs. For a fully consistent filesystem snapshot, pause and let running work finish before backing up. Restore into the same data-directory path (raw provenance paths are currently absolute); for relocation, update paths deliberately and verify checksums. For PostgreSQL use `pg_dump` plus the data directory. Large backups currently build the archive in memory.

## Validation and limitations

`pytest` tests parsing, minus-strand extraction, six-frame short ORFs, EFetch batching/fallback/cache/rate limits, interrupted jobs, scoring, actual MMseqs2/HMMER execution and synthetic decoys. [VALIDATION.md](docs/VALIDATION.md) distinguishes synthetic recovery, reference-sequence checks and real-genome smoke tests.

The software does **not** establish trans-splicing experimentally, resolve all sequencing errors, classify RNA introns or programmed recoding, establish phylogenetic independence, or guarantee recovery of highly divergent/tiny fragments. Very distant pairs can be considered by the generation thresholds, but de novo ORF rescue is still locally seeded. Circular-origin windows and exhaustive genome-wide ORF scanning are not implemented. Coordinates around compound CDSs retain GenBank location strings, but locus graphics show bounding intervals.

The supplied reference collection is deliberately small. Expand it with curated, cited sequences and class-specific HMMs before serious discovery. Never install `examples/synthetic/synthetic-reference.json` in a real analysis data directory. See [STATUS.md](docs/STATUS.md) for all unimplemented advanced modules and scientific limitations.

## Documentation

[Architecture](docs/ARCHITECTURE.md) · [Algorithms](docs/ALGORITHMS.md) · [Evidence model](docs/EVIDENCE_MODEL.md) · [Data model](docs/DATA_MODEL.md) · [Reference databases](docs/REFERENCE_DATABASES.md) · [Validation](docs/VALIDATION.md) · [Development](docs/DEVELOPMENT.md) · [Dependencies](docs/DEPENDENCIES.md)

The expanded investigation interface includes comparative DNA evidence, separate IntN/IntC family networks, alignment-mapped site states, boundary/evidence review, family architectures, interactive similarity searches and downloadable PDF reports. See [optional local methods](docs/OPTIONAL_METHODS.md), [natural recovery control](benchmarks/natural/README.md), and the current [implementation status](docs/STATUS.md) for execution requirements and unresolved limits.

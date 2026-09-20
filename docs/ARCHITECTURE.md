# Architecture

## Process boundaries

The browser is a Vite-built React/TypeScript client. FastAPI provides validated HTTP endpoints and serves the production bundle. Scientific work executes in a separate `sih worker` process, not an HTTP background task. SQLite WAL is the default persistence layer; SQLAlchemy's schema also compiles for PostgreSQL. PostgreSQL and distributed workers are not validated deployments.

```mermaid
flowchart LR
  UI[React investigation workspace] --> API[FastAPI / OpenAPI]
  CLI[sih CLI] --> Services[Shared Python services]
  API --> Services
  Services --> DB[(SQLAlchemy / SQLite WAL)]
  Worker[Persistent single worker] --> DB
  Worker --> Retrieval[Batch EFetch / Biopython]
  Worker --> Pipeline[16-stage scientific pipeline]
  Pipeline --> Tools[MMseqs2 / HMMER / MAFFT]
  Retrieval --> Raw[(Immutable raw GBFF)]
  Tools --> RawTools[(Raw tool outputs and search cache)]
```

## Persistence and restart

Jobs and individual genome items persist in SQL. A filesystem lock prevents duplicate workers on the same data directory. On startup, interrupted jobs return to QUEUED; completed fetch items are retained. Analyses execute as immutable run snapshots. Historical candidates, raw hits and manual reviews remain stored. New candidates become `latest` only after successful evidence integration; older candidates for selected genomes then become historical atomically.

Pause is checked between fetch batches and analysis stages. External executables are not abruptly killed on a normal pause. Restarted analysis attempts use a new run and may recompute intermediate interpretations; MMseqs search results are content-addressed by FASTA content, parameters and executable version. This is not a distributed lease queue. Multiple hosts must not share a deployment without an additional distributed lock/lease implementation.

## Dataset scope

Genome job selection affects which loci generate candidates and supplemental ORFs. The comparison pool includes all fetched annotated proteins in that project. Whole-protein SIH families are recomputed for the run. Reference databases are installation-wide, immutable by version, with an active-version flag. Tests that install invented references must use a separate `SIH_DATA_DIR`.

## Security and operation

External commands use argv arrays, never a shell. Reference files receive content-hash names; uploaded filenames are not used as filesystem paths. Secrets come from environment variables. API JSON never returns the NCBI key. Cross-origin writes are refused. `SIH_TOKEN` gates API access when configured; the browser token is held in session storage. This is not a multi-user identity/audit system: reviewer names are self-reported.

A default local deployment is bound to loopback. Docker runs as an unprivileged user. Server deployments require an appropriately configured reverse proxy, resource quotas and backup policy. All scientific modules are local/server Python and executables; none run as Cloudflare Workers.

## Future extensions

Optional adapters should emit normalized Hit/EvidenceItem records plus immutable raw outputs. Required additions include a dataset-scoped database-selection table, validated InteinFinder/PHANOTATE adapters, nucleotide-alignment assessments, fragment family clustering, a calibrated benchmark service and bounded high-cost structure/embedding jobs. Do not overload a generic score to conceal absent analyses.

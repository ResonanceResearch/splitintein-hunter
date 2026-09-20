# Local build and validation — 2026-09-19

This records observed checks, not production certification.

## macOS ARM64

- Python 3.12.14, Biopython 1.88; installed locked dependencies and editable application.
- `ruff check backend`: passed.
- `pytest -q` with real MMseqs2 18 and HMMER 3.3.2 on PATH: **31 passed**; one upstream Starlette/AnyIO deprecation warning. No scientific integration tests skipped.
- After dashboard changes: all seven API tests passed. Metadata tests also cover empty tables and exact accession-version matching. Additional assertions verify derived alignment identity, original-hit lineage and the absence of copied significance scores; all five pipeline tests passed.
- `npm run build --prefix frontend`: TypeScript and production Vite build passed. Vite 6.4.3; approximately 243 kB JavaScript / 74 kB gzip.
- Frontend npm audit after dependency update: zero reported vulnerabilities. This is a point-in-time dependency audit, not a security assessment.
- Browser inspection: real project dashboard, genome/candidate navigation, synthetic locus, reconstruction and saved pairwise alignments. Clicking Run MAFFT alignment returned real aligned FASTA and a success notice. Responsive narrow layout inspected.
- Ten real NCBI genomes retrieved; 1,168 annotated proteins. Revised balanced discovery run completed with zero reported candidate pairs. Prior broad exploratory results remain historical and are not displayed as current discoveries.
- Synthetic controls used a separate `/tmp` data directory and synthetic-only reference installation. They were never mixed into the real discovery reference set.
- Local API and separate persistent worker started successfully after schema migration `0002_hit_lineage`.

## Container

The Docker build uses explicit portable MMseqs2 architecture flags rather than native CPU detection. HMMER 3.4 is built from source because Debian bookworm's HMMER binary package is unavailable for ARM64. Its archive is retrieved from the HTTPS MacPorts mirror and SHA-256 checked against the release checksum also maintained in the Homebrew formula.

The Linux ARM64 image built successfully. HMMER reports 3.4 and MAFFT reports 7.505. All **31 tests passed inside the container**, including real MMseqs2 reconstruction/decoy tests and actual HMMER searches. Warnings were the upstream Starlette/AnyIO deprecation and pytest's inability to write a cache under the intentionally non-writable application directory; no test failures or skips occurred.

`SIH_PORT=8002 docker compose -p sih-validation up -d` created an isolated named volume, applied migrations, installed both starter databases, and started a healthy API and the separate worker. The real local workspace on port 8000 was not used for container testing. The persistent Compose worker subsequently completed all 11 synthetic genomes (11/11 items, no failed stages), producing eight expected candidate/decoy cases: three likely, two possible, one weak fractured gene, one sequencing-error warning and one gene-decay warning. These labels apply to invented fixtures only.

The container-served UI successfully saved a synthetic review and displayed it in append-only history. Live API checks returned all seven dataset export kinds (candidate/evidence/IntN/IntC/reconstructed/empty/contiguous), plus nonempty HTML, JSON, FASTA and GenBank candidate reports.

The archive build initially printed `GITDIR-NOTFOUND` for MMseqs2. The build now explicitly passes its pinned source release through CMake's `VERSION_OVERRIDE` so persisted tool provenance identifies `18-8cc5c`. The exact final image was rebuilt and confirmed to print `18-8cc5c`; all 31 tests passed again in 13.21 seconds, with only the upstream deprecation warning when pytest cache was directed to `/tmp`. The Compose API and worker were recreated successfully from that final image.

## Limits

Hosted CI, Linux x86 runtime, PostgreSQL, several-thousand-genome performance and a held-out natural split-locus benchmark have not been validated. See [STATUS.md](STATUS.md) for the complete implementation/omission matrix. Synthetic success does not establish natural sensitivity, specificity or splicing activity.

The isolated synthetic demo is served on `http://127.0.0.1:8002` by the `sih-validation` Compose project. Its data are in the separate `sih-validation_sih-data` named volume. Stop it without deleting data using `SIH_PORT=8002 docker compose -p sih-validation down`. The native real-data preview on port 8000 uses the repository's ignored `data/` directory.

## Completion work follow-up

- Added frozen migrations `0003_comparative_evidence` and `0004_optional_evidence_results`; existing local databases upgraded successfully.
- Actual comparative nucleotide alignments and in-silico single-indel assessment, per-fragment terminal searches, mapped recurrence, additional allele discovery, family architectures, IntN/IntC clustering/network, append-only boundary/evidence review, separate review scores and similarity-search API.
- PDF reports use pinned ReportLab 4.5.1. The three-page natural recovery report was rendered and every page visually inspected; its uncertainty, coordinates, methods and stage coverage remain explicit.
- Natural Npu recovery on 6,876 original annotated proteins passed. See `benchmarks/natural/README.md`; this is not an independent accuracy benchmark.
- Browser checks exercised optional Settings controls, the mapped site/network view and the recovered natural candidate. API checks verified new exploration endpoints, PDF output and filtered exports.
- Original full integration suite passed with real tools (40 tests). Additional regression assertions cover filtered-export parity, PDF signatures/audit, optional-resource failures and origin-spanning feature display; final results are recorded below when complete.
- Updated backups stream from a temporary disk archive instead of holding the archive in memory.

Final native checks: **41 tests passed**, no skipped integrations, with MMseqs2 18 and HMMER available; `ruff check`, `pip check`, TypeScript/Vite production build and `alembic check` passed. One upstream Starlette/AnyIO deprecation warning remains. The final UI bundle is approximately 260 kB / 79 kB gzip. Long-distance candidate context uses explicitly separate local windows; compound origin-spanning CDSs use actual location segments instead of a misleading chromosome-wide bounding glyph.

Final Linux ARM64 container: **41 tests passed**, no skipped integrations (41.12 s). Upstream deprecation and read-only pytest-cache warnings were non-failing. The existing `sih-validation` deployment was upgraded in place and its API health check passed; persistent data was retained. The app includes recovery from transient candidate-fetch failures on subsequent successful polling.

The existing ten-phage project was reanalyzed with the expanded pipeline (job 4, balanced sensitivity); it completed successfully with zero candidate pairs. Core stages completed, HEG profiles were explicitly DATABASE NOT INSTALLED and optional methods were NOT RUN. Natural and synthetic controls remain isolated from that project. Final image manifest: `sha256:cf1c6cb7bc265e24e648e1131fb10d9154c5e05059fc86fc50a03a2ab0fee33c`.

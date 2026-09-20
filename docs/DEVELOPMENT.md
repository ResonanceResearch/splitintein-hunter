# Development

## Layout

- `backend/sih`: typed ORM, settings, ingestion, retrieval, jobs, reference manager, analysis, reports, API and CLI.
- `backend/tests`: isolated SQLite unit/API/tool integration tests. HMMER/MMseqs tests skip visibly if tools are unavailable.
- `frontend/src`: React/TypeScript scientific workspace and SVG locus/reconstruction components.
- `config`: human-readable generation/scoring configuration, snapshotted into runs.
- `migrations`: frozen initial Alembic schema.
- `references`: cited starter controls and primary source JSON/checksums.
- `scripts`: deterministic synthetic/control builders.
- `examples`: input-format sample and clearly separated synthetic fixtures.

## Checks

```sh
ruff check backend scripts migrations
ruff format --check backend scripts migrations
pytest -q
npm ci --prefix frontend
npm run build --prefix frontend
docker compose config --quiet
```

CI installs real MMseqs2/HMMER/MAFFT before tests. Integration assertions cover positive and decoy behavior, not just parser snapshots. New biological methods need provenance and negative controls before affecting classification.

To change schemas, create a new Alembic migration rather than changing the old migration. Test both fresh startup and upgrade. Coordinate conventions must remain explicit at tool boundaries. New derived boundaries should reference original hits, not mutate them. Preserve old runs/reviews and reference files.

## Adding a tool

1. Verify primary upstream documentation, maintained version, license and platform support.
2. Add a version/help probe and an argv-array command runner with a timeout.
3. Persist exact parameters, raw stdout/stderr and identifiers. Avoid environment secrets in command arguments or logs.
4. Parse output into queryable records; normalize coordinates with tests.
5. Report DEPENDENCY UNAVAILABLE / DATABASE NOT INSTALLED / NOT RUN explicitly.
6. Add positive, difficult and biologically plausible negative controls.
7. Decide whether the evidence is independent of existing channels before assigning weights.

Do not quietly substitute sequence identity for a calibrated similarity probability, or substitute a schematic drawing for an actual alignment.

## Operational limitations

The application is single-worker; SQLite is not a distributed scheduler. Worker lock scope is one shared data directory. Whole-project proteins and hit collections are currently loaded in Python. Incremental family updates, streaming large result sets, parallel per-genome work and a distributed lease backend are future performance work. Raw outputs and all versions can accumulate substantially; there is no automatic deletion policy.

The browser table uses server pagination. Some dataset exports/backup still materialize complete results and should be streamed for large deployments. Self-reported reviewers are not authenticated user identities. Manual interpretation JSON is archival, not a validated boundary-editing language.

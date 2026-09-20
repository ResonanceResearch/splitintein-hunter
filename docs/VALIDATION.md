# Validation

## Automated tests

Run `PATH=/path/to/mmseqs/bin:$PATH pytest -q` after installation. Tests that require absent bioinformatics executables are explicitly skipped, not replaced by fabricated outputs. The development host ran real MMseqs2 18 and HMMER 3.3.2 tests.

Coverage includes variable-column/tab/comma/whitespace input; BOM/header handling; invalid-row audit; idempotent imports; minus-strand DNA/translation; compound locations; short ORFs and coordinate mapping; complementary alignments; overlapping boundary refinement; complete-protein and reversed-order decoys; group score caps and negative evidence; no fake split classification from reconstruction alone; batch EFetch partial failures/fallback/checksum cache; rate-limit retry and secret redaction; replaced-accession fail-closed matching; persistent job recovery and duplicate-job exclusion; API pagination/settings/auth-origin validation; actual MMseqs/HMMER output ingestion; and formula-safe CSV.

## Synthetic algorithmic controls

`scripts/synthetic.py` creates reproducible invented sequences and GenBank records. These are **software fixtures, not experimentally validated inteins**. Expected end-to-end behavior with the matching synthetic-only reference:

| Fixture | Expected result |
|---|---|
| Intact host | Not a split candidate |
| Contiguous insertion | Occupied comparator for split candidates; not a natural split |
| Split | Complementary pair recovered, breakpoint at host residue 120 |
| Split + intervening HEG | Pair recovered; HEG annotation-only context retained |
| Missing complementary ORF | Sequence-derived C-side ORF recovered with explicit predicted source |
| One-base coding-phase discrepancy | Possible sequencing error warning, not a proven corrected indel |
| Premature-stop architecture | Gene-decay/stop warning |
| Unrelated adjacent complete proteins | Not a split candidate |
| Opposite-strand decoy | Retained with explicit orientation penalty; not “likely” |
| Divergent terminal fragments | Retained as fractured gene with weak intein evidence |
| Minus-strand pair | Recovered with correct transcript order and extracted coding DNA |

The missing-annotation case has a short IntC region fused to a C-extein; a separate unit test tests a seven-residue whole ORF. This is not validation of arbitrary natural tiny IntC-only genes. The synthetic frameshift/stop cases test screening rules, not sequencing-error correction.

Use a separate data directory for synthetic end-to-end exploration:

```sh
export SIH_DATA_DIR=/tmp/sih-synthetic-validation
sih import examples/synthetic/algorithmic-controls.gbff
sih reference examples/synthetic/synthetic-reference.json
sih analyze --all --sensitivity 25
sih worker --once
sih serve --port 8001
```

**Never install the synthetic reference into a real discovery installation.** Reference activation is currently installation-wide. Synthetic controls cannot calibrate natural sensitivity, specificity, posterior probability or confidence scores.

## Cited real sequence controls

The starter reference builder verifies Npu DnaE IntN/IntC against UniProt/PDB mapped sequence segments, and the contiguous Bethlehem class III control against published extein flanks/length/catalytic positions. See [REFERENCE_DATABASES.md](REFERENCE_DATABASES.md). These verify provenance and detector input, not natural locus recovery. The starter HMM profiles are derived from these same sequences; this is not independent validation.

## Real development smoke test

All ten accessions in `examples/phages.txt` were retrieved in a real EFetch batch during development, with automatic source selection and versioned records. Biopython extracted 1,168 annotated proteins. MMseqs2, starter-reference search and HMMER executed on the real proteins. Any resulting loci are unreviewed computational hypotheses, **not newly confirmed natural split inteins**.

An early broad short-CDS ORF seed rule overproduced predicted ORFs on the high-GC genomes. The implementation was revised to seed local discovery with partial cross-genome host matches. Historical local runs may retain their older predicted ORFs and candidate snapshots for audit. Do not compare raw counts across differing generation configurations as if they were biological differences.

## Untested / incomplete validation

No validated natural split-locus genome benchmark has yet been run end-to-end; no 5,000–10,000 genome scalability measurement, quantitative recall/specificity calibration, PostgreSQL integration suite or Linux x86/ARM cross-platform matrix is claimed. Docker build/runtime outcome is recorded in `docs/BUILD_VALIDATION.md`. CI is supplied but a hosted GitHub Actions run has not been triggered from this local repository.

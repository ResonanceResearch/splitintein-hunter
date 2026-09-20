# Data model

The initial Alembic migration is frozen: it explicitly creates tables/columns/indexes and does not import a changing ORM schema. SQLite foreign keys and WAL are enabled. IDs are project-local only where an explicit project column scopes them; candidate IDs are installation-global.

| Entity/table | Purpose |
|---|---|
| Project | Named dataset and cooperative pause state |
| InputRecord | Every submitted row, raw text, validity and warnings |
| Genome | Supplied/used/versioned IDs, organism/host/taxonomy, retrieval and analysis states, raw checksum/path |
| GenomeSequence | Original nucleotide sequence |
| Protein | Annotated CDS or predicted ORF; source, sequence, coding DNA, coordinates, compound location, warnings |
| ProteinFamily / FamilyMember | Run-specific whole-protein SIH memberships |
| DatabaseVersion / ReferenceEntry | Versioned FASTA/HMM reference and per-entry fragment/domain type and citation |
| AnalysisRun / Stage | Immutable config snapshot, fingerprint, selected job and each stage status |
| Job / JobItem | Durable operation and per-genome completion/error state |
| Hit | Queryable homology/HMM/domain/host coordinates, significance, alignments and database provenance |
| Candidate | Pair, comparator, underlying hit IDs, breakpoint, coverage, score/classification and historical visibility |
| CandidateFragment | Queryable inferred IntN/IntC/N-extein/C-extein intervals and sequences |
| Allele | Putative empty or supported contiguous comparator and junction/context |
| EvidenceItem | Individual positive/negative observation and scored interpretation |
| UserReview | Append-only label, self-reported reviewer/time, note and optional manual interpretation |
| ExternalMetadata | Source-labelled host/cluster/subcluster/official Pham import; official Pham tied to a protein |
| Setting | Non-secret validated application settings |

Annotated CDS and PredictedORF are distinguished by `Protein.source`, rather than duplicating sequence columns in unrelated tables. HomologyHit, HMMHit and DomainHit are represented by typed method/kind/database columns of Hit. These are queryable fields, not opaque result JSON.

JSON is reserved for complete run/tool parameter snapshots and unconstrained manual interpretations. Derived pair/allele evidence is stored in explicit columns; raw tool text remains available. A separate formal nucleotide-artifact entity, normalized locus comparison graph, independent insertion-site entity, fragment-family co-occurrence table and export audit table remain future schema work. The current site endpoint groups exact reference/breakpoint coordinates from Candidate.

All biological sequence and coordinate data are immutable under manual review. Reanalysis produces a new run; old candidates and reviews remain queryable by candidate ID even when hidden from the default latest-result table. No automatic transfer of a review to a newly generated candidate is attempted.

Additional frozen migrations normalize nucleotide comparisons, fragment families/memberships, canonical site assignments, family-architecture observations, review boundaries, evidence validity decisions, export audit records and optional-method results. Optional-method records retain independent status, metric, target, parameters, database/version, software version and raw paths. Manual review interpretation never mutates the computational Candidate or Hit rows.

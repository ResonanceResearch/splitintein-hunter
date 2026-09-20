# Implementation status

SplitIntein Hunter is an operational local research application. The expanded implementation is **not certified as the complete production-scale system in the original specification**. Scores remain uncalibrated and no computational result establishes protein splicing.

| Area | Implemented | Remaining limits |
|---|---|---|
| Import/retrieval | Delimiter detection, variable accession columns, preview, row audit, batched NCBI retrieval, retries, immutable checksummed records, manual GenBank | No automated retired-accession replacement or remote-version refresh |
| Jobs | Persistent fetch/analyze queue, selected/batch/all, pause/resume, separate worker, run snapshots | Single worker; stage-boundary pause and restarted interrupted analysis |
| Annotation independence | Six-frame local ORFs seeded by partial host matches and known intein/profile hits, short ORFs, source labels; alternative coding-start pairs grouped | Linear windows only; PHANOTATE and circular-origin rescue absent |
| Homology/profiles | Actual MMseqs2/HMMER on proteins, supplemental ORFs and independently inferred terminal fragments; explicit IntN/IntC labels | Starter collection is small; three single-sequence controls are not a diverse curated database |
| Gene fracture | Nonadjacent complementary matches to one host comparator, joint breakpoint refinement, immutable parent-hit lineage | Heuristic pair selection; boundaries need review |
| Families/alleles | SIH host families, insertion/truncation observations, multi-homologue empty/contiguous alleles requiring observed junction flanks | No standalone contiguous-only discovery or cross-run orthology guarantees |
| HEG context | Imported domain profiles and separately labelled annotation-only observations | No bundled curated HEG profiles |
| DNA alternatives | Real oriented genomic nucleotide alignment, strongly flanked 1–2 nt gaps, in-silico correction, internal-stop assessment, raw alignments | Bounded to 25 million alignment cells; skipped comparisons are unassessed. Does not resolve introns, programmed frameshifts or bypass |
| Neighborhood/recurrence | Anchor-oriented, shared-scale views; family flank overlap; canonical alignment-mapped insertion sites; exact duplicate genome sequences collapsed | Distinct sequences are not proof of phylogenetic independence |
| Fragment innovation | Separate IntN/IntC clustering, co-occurrence network, empty/contiguous/split state catalog | State coexistence is not ancestral-direction inference |
| Optional methods | Checksum-verified local adapters for InteinFinder, HH-suite, ESM embeddings and Foldseek; per-candidate normalized results/failures; settings controls | Parsers/resource checks tested; full optional executables/models/databases are not installed or end-to-end validated here. No automatic structure prediction |
| Review | Append-only reviewer/labels/notes, graphical boundary controls, alternate-comparator proposal, evidence exclusion, separate recomputed review score | Changes do not fabricate new homology significance or overwrite predictions |
| Investigation | Genomes/candidates/families/sites, source-labelled metadata upload, sequence search, actual MMseqs similarity, MAFFT host/intein views, DNA alignment, advanced results, distributions and filters | No editable MSA or live PhagesDB connection |
| Reports/export | HTML/JSON/PDF, CSV/TSV/FASTA/GenBank, active-filter exports, export audit, disk-streamed database/data backup | Backup is a SQLite snapshot followed by file archiving, not a transactional filesystem snapshot; incremental invalidation graph pending |
| Validation | 11 synthetic genome controls, real-tool integration, ten-phage retrieval pilot, original natural Npu genomic recovery control | No held-out sensitivity/precision calibration or 5,000–10,000-genome end-to-end benchmark |

Before interpreting discoveries, expand curated references, validate on held-out natural loci and matched hard negatives, assess phylogenetic independence, manually examine boundaries and original DNA, and obtain experimental evidence for splicing claims. Deployment at the requested scale requires a measured resource and throughput benchmark.

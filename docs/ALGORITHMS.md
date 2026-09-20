# Algorithms and scientific interpretation

This describes implemented behavior, including its limits. It is not a claim of validated biological sensitivity.

## Coordinates and annotation

Storage uses **0-based, half-open** nucleotide and amino-acid coordinates. HMMER/MMseqs output is converted on ingestion. UI/report labels convert to 1-based inclusive ranges. Biopython extracts CDS DNA using the feature's strand and compound location. Supplied translations are preserved. Missing translations use `codon_start` and the annotated translation table (default 11). Pseudogene, internal-stop and translation-exception warnings are retained. Unknown strands are recorded as 0.

Original CDSs and supplemental ORFs share a queryable protein entity but have distinct source labels. Predictions never rewrite annotated features. A compound location has a stored GenBank location string; the current SVG displays its bounding span, not exon segments.

## Candidate-independent homology and local ORF seeds

Annotated proteins are first searched across the project's annotated comparison pool using MMseqs2, retaining alignment strings and query/target intervals. A partial match covering 15–85% of a target seeds a local nucleotide search. In sensitive modes (dial <=25), annotated proteins below 60 aa also seed windows. Windows extend 1,500 nt on either side and are merged. These fixed seed heuristics are conservative engineering defaults and should be benchmarked.

Local ORF discovery scans both strands in all three frames. Starts ATG/GTG/TTG are translated as initiating methionine. Every start-to-next-stop ORF meeting the minimum amino-acid length is considered. A terminating stop is required, so window-edge fragments are missed. Existing identical coordinates are reused; same-frame ORFs contained entirely in an annotated CDS are suppressed. High-GC sequence can yield many unexpressed ORFs. An ORF prediction is not evidence of expression.

Origin-spanning circular windows, PHANOTATE, nonstandard start codons, independent coding-potential models, orphan-HMM-driven reciprocal search and exhaustive whole-genome ORF rescue are not implemented. These are explicit sources of false negatives.

## Families and host comparisons

`mmseqs easy-linclust` uses identity 0.3 and bidirectional coverage 0.8 to produce run-specific SIH families. Representative sequence hashes name families; representatives may change between runs. This is not an official Pham assignment and is not a robust evolutionary orthology inference. Candidate fragment clustering is not yet implemented.

`mmseqs easy-search` searches the protein query set against annotated project proteins using sensitivity 7.5, configurable E-value and memory, and up to 300 retained targets/query. Large homologous families can exceed that limit. Results from other genomes are retained with observed identity and gapped alignment strings. A bounded diagnostic Biopython BLOSUM62 local aligner is available for at most 250 proteins if MMseqs is absent; its scores are not E-values and it cannot form SIH families. It is not a scalable fallback.

## Known intein and profile evidence

MMseqs reference searches and `hmmsearch --domtblout` run over full annotated/predicted proteins. Local alignment finds partial domains without requiring all canonical motifs. Explicit per-entry labels distinguish IntN, IntC, complete intein and HEG families. Complete-intein hits are never automatically called IntN/IntC. Separate terminal-only database searches and multiple mechanistic profile collections require future work; users can currently import distinct profiles with their provenance.

For complementary evidence, a labelled IntN hit must overlap the inferred unmatched C-terminal region of protein A, and a labelled IntC hit the unmatched N-terminal region of B. Overlap does not establish exact splice chemistry or prove fragment compatibility. Both homology and profile contributions share one evidence-group cap. The starter HMMs are single-sequence derivatives of the starter FASTA and must not be treated as independent validation.

## Fractured-host reconstruction

Pairs are nominated when two distinct, non-overlapping genomic ORFs align to complementary segments of the **same** annotated protein in another genome. The first target alignment starts within the target's first 15%; the second reaches its last 15%. Each supplies at least 20 aligned target residues; neither alone covers 90% of the target. Their union must pass the dial's coverage threshold, and the reference gap/overlap must pass its coherence threshold. Genomic separation is bounded by the dial; opposite strands are permitted with negative evidence. Same-frame alternative translations that substantially overlap are not counted as two genes.

Known intein-positive target proteins are excluded from the uninterrupted comparator pool. Without this restriction, a complete occupied allele can absorb candidate intein fragments and give a misleading breakpoint. Candidate selection retains the best comparator by coverage and identity for each pair; it is not a phylogenetic best-ortholog calculation.

When target alignment intervals overlap by at most 60 residues, a separately stored joint-boundary interpretation chooses the reference partition maximizing identity-weighted column support (match +3, other -2). Original tool hits remain untouched. This refines a competing alignment boundary; it does not determine the exact splice junction experimentally. Query and target coordinate changes are calculated from the retained gapped columns.

The inferred IntN interval is A after its extein alignment; inferred IntC is B before its extein alignment. Zero-length intervals are retained and never exported as nonempty fragments. These intervals are hypotheses even if colored in the reconstruction viewer.

## Empty and occupied alleles

A comparator whose two target intervals join within five residues becomes a **putative empty allele**, with eight residues of context on either side. This is correlated with reconstruction, so its score shares that group's cap. It is not proof that no divergent intein or other insertion exists.

For a contiguous allele, a comparator-to-other-protein alignment must contain an internal target insertion of at least 20 residues at the inferred breakpoint (tolerance three residues), overlapping a complete-intein reference/profile hit. Both alignment and intein evidence are required. The three-state relation is thus a testable comparison, not inferred evolutionary direction. Global family-based site reconciliation and ancestral-state inference remain unimplemented.

## Context, recurrence and alternatives

HNH/LAGLIDADG/GIY-YIG or other explicitly labelled HEG profiles can support intervening ORFs. Product-text matches are scored separately as annotation-only context. No endonuclease is required for a candidate.

Two shared flanking SIH families provide limited synteny support. Locus diagrams retain native coordinates, not a multiple-genome coordinate alignment. Recurrence groups identical comparator IDs and exact breakpoints within the run; it does not infer independence among near-identical genomes or reconcile different comparator coordinate systems.

The nucleotide artifact screen checks near-contiguous ORFs (<=9 nt), short unmatched tails and coding-phase offset, plus CDS internal stops/pseudogene qualifiers. A phase discrepancy is only a **possible** sequencing/annotation problem. There is no comparative nucleotide alignment, base-quality evidence, single-base correction experiment, or robust distinction among frameshift, RNA intron, bypass and gene decay. Reports explicitly list these unresolved alternatives. “No warning” does not mean “no sequencing error detected by a validated test.”

## Reproducibility and limits

All search hits, original/derived alignments and evidence records are retained. Run parameters include scoring and threshold configuration. External argv/version/stdout/stderr are preserved. Cached MMseqs results require matching input content, executable version and parameters and a verified output checksum.

Scalability is based on MMseqs indexing, not an all-vs-all Python/BLAST loop. Nevertheless, Python orchestration currently materializes protein/hit collections, pair generation can become expensive in large repeat families, and comparative/HEG queries need further indexing/batching. A 5,000-genome benchmark is required before making the requested capacity claim.

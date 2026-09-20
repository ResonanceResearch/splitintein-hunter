# Evidence model

The score is an uncalibrated ranking heuristic on 0–100. It is not a probability, confidence interval, posterior odds or experimental activity estimate.

Every EvidenceItem stores its code, biological group, supporting/contradictory polarity, raw value, capped contribution, explanation, method/software/version, database/version, parameters, query/target, timestamp and raw path. Tool Hit rows additionally bind exact database versions and coordinate intervals. Manual judgments are separate UserReview rows and do not silently change scores.

`config/scoring.yaml` defines all weights and group caps. Positive and negative group totals are separately capped. Values are clamped to [0,1] before multiplication by weights. Contributions are allocated in recorded evidence order, then summed and clamped to [0,100]. That order is stable within a run but is not a claim of causal attribution. Config edits apply to new runs; display filtering does not rescore historical runs.

| Group | Initial positive cap | Interpretation |
|---|---:|---|
| reconstruction | 32 | Pair reconstruction, terminal tails, putative empty comparator |
| intein_sequence | 30 | Homology and HMM evidence, including correlated references |
| comparative | 22 | Occupied alleles, recurrence, flanking family support |
| context | 8 | Strand, adjacency, intervening HEG |
| artifacts | 40 | Negative phase, stop, orientation or overlap warnings |

A missing dependency/database is an unresolved analysis, not a failed homology test. The `no_intein_evidence` negative contribution is used only when an intein reference channel completed; otherwise an unscored `intein_not_assessed` observation is recorded. Lack of a hit with the very small starter collection is weak evidence and should not be overinterpreted.

Classification gates require complementary IntN/IntC evidence for likely/possible split-intein labels. Likely also requires the configured score, at least three evidence groups, and no opposite-strand warning. Phase and stop warnings take precedence. A good reconstruction without complementary intein support remains `FRACTURED GENE, INTEIN EVIDENCE WEAK`. These labels are provisional, reversible computational interpretations.

The full requested category ontology can be represented in reviews, but only categories for implemented assessments are assigned computationally. The system does not claim to distinguish group I/II introns, programmed frameshifts and translational bypass.

Future calibration requires independently curated positives and hard negatives, train/test separation by homologous intein/extein families, and evaluation of candidate generation as well as ranking. Similar synthetic fixtures and the three starter sequences are not an adequate calibration set. Do not train an opaque classifier or advertise probabilities from these initial controls.

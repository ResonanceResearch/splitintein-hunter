# Optional local evidence adapters

All four methods are disabled by default. Enable installed methods in Settings, provide an absolute resource-manifest path, and start a new analysis. Runs snapshot those settings. The highest-scoring candidates are selected up to the configured budget (default 10, maximum 100). Failures are stored on each candidate; they never become negative biological evidence or abort core discovery. Raw method scores add no bonus to the uncalibrated evidence score.

Every manifest requires `name`, `version`, `source`, `license`, and `files` (relative path → lowercase SHA-256). Every resource actually used must be contained in the manifest directory and checksum-covered. Files are never automatically downloaded by these adapters.

Example manifest shape (replace the illustrative checksum with the actual digest):

```json
{"name":"Curated local HH database","version":"local-release-id","source":"source URL and citation","license":"applicable license","files":{"inteins_hhm.ffindex":"actual SHA-256","inteins_hhm.ffdata":"actual SHA-256"},"database_prefix":"inteins"}
```

Include all database sidecars, not just the two illustrative entries.

- **HH-suite:** install `hhsearch` and an appropriate HH database; supply `database_prefix`. Candidate sequences sharing both IntN and IntC family assignments are aligned with MAFFT when multiple distinct sequences exist, then supplied as the query alignment. Singleton queries remain explicit single-sequence queries. HH-suite homology probabilities are not splicing probabilities. [Official HH-suite documentation](https://github.com/soedinglab/hh-suite/wiki).
- **InteinFinder:** install `InteinFinder` and its MMseqs2/MAFFT/RPS-BLAST dependencies. Manifest keys `inteins` and `smp_dir` identify its reference FASTA and CDD profiles. The adapter supplies a generated TOML configuration and parses `results/2_intein_hit_checks.tsv`, retaining each reported pass/fail check. Input is an inferred extein/IntN/IntC/extein precursor, not an observed single ORF. The output contract was checked against upstream commit `c51163c48d8ed4e9d586ba0f48e39b2c7fab9cb2`. [Upstream documentation](https://github.com/mooreryan/InteinFinder).
- **ESM embeddings:** install compatible `torch` and `transformers`; provide `model_directory` containing checksum-covered local ESM configuration, tokenizer and safetensors weights. Remote model code and implicit downloads are disabled. Mean residue embeddings exclude padding and special tokens. IntN, IntC and reconstructed complete sequences are compared to explicitly labelled matching reference kinds. Oversize inputs fail explicitly rather than being truncated. Cosines are similarities, not calibrated probabilities. [Transformers ESM documentation](https://huggingface.co/docs/transformers/model_doc/esm).
- **Foldseek:** install `foldseek`; provide `database_prefix` and `queries`, keyed by candidate ID. Each query entry requires `path`, `sequence_sha256` and `method` (prediction or experimental provenance). The PDB chain must match the inferred reconstructed sequence exactly. Query- and target-normalized TM scores are retained. Automatic structure prediction is not bundled. [Official Foldseek documentation](https://github.com/steineggerlab/foldseek).

Verified InteinFinder source commit: `c51163c48d8ed4e9d586ba0f48e39b2c7fab9cb2`. Parser and manifest tests are present; none of these optional full toolchains has yet passed an end-to-end validation in this installation. They should be treated as experimental integrations until exercised with versioned real resources.

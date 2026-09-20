# Natural Npu DnaE recovery control

This fixture uses original NCBI GenBank records. It is a cyanobacterial positive recovery control, **not a phage discovery, held-out benchmark, specificity estimate or splicing experiment**. The installed reference set contains Npu fragments.

- `NC_010628.1.gbff`: original 8,234,322 nt Nostoc punctiforme PCC 73102 chromosome; 6,875 CDS translations.
- `NP_414726.1.gp`: source protein record identifying the uninterrupted E. coli K-12 DnaE comparator.
- `Ecoli-dnaE-region.gbff`: original NC_000913.3 interval 205126–208608, including its annotated CDS. Sequence coordinates in the extracted record are local to that interval. No reverse translation was used.
- `manifest.json`: file checksums, source accessions, publication and expected genes.
- `result.json`: observed latest-run classification, inferred fragments and stage coverage.

Run from the repository root with actual MMseqs2, HMMER and MAFFT on PATH:

```sh
SIH_DATA_DIR=/tmp/sih-natural-fresh python scripts/validate_natural.py
```

Use a fresh data directory. The script imports the records, installs natural starter references and runs balanced discovery with maximum separation 1,100,000 nt and minimum supplemental ORF length 40 aa. The larger separation is required because the published partners are 991,338 nt apart. Expected genes are `NPUN_RS24610` and `NPUN_RS28755`.

Observed: one candidate locus after alternative-start grouping, score 63/100, `POSSIBLE NATURAL SPLIT INTEIN`, 90.8% comparator coverage. Inferred IntN is 102 aa, matching the reference extent; inferred IntC is 37 aa versus the 36-aa reference. This one-residue disagreement remains visible and reviewable. The megabase genomic span exceeds the bounded nucleotide alignment budget, so comparative DNA is explicitly unassessed and its stage is PARTIAL. HEG profiles and optional methods are unavailable/disabled. Exact genes and their original annotations must be examined before interpreting boundaries.

Publication: [Iwai et al., FEBS Letters (2006)](https://doi.org/10.1016/j.febslet.2006.02.045). Record provenance: [NCBI NC_010628.1](https://www.ncbi.nlm.nih.gov/nuccore/NC_010628.1), [NCBI NP_414726.1](https://www.ncbi.nlm.nih.gov/protein/NP_414726.1).

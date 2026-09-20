# Reference databases

Reference collections install without source-code edits via `sih reference manifest.json` or the Reference Data page. Every FASTA identifier or HMM NAME must have an entry in the manifest. Unknown implicit fragment types are refused. New versions deactivate previous versions with the same name; old database rows and files remain for provenance. Collections are currently installation-wide, not individually selected per project.

```json
{
  "name": "Curated natural fragments",
  "version": "2026-09-19",
  "kind": "intein_fasta",
  "source": "https://example.org/published-dataset",
  "license": "record the actual license and attribution requirements",
  "text": ">reference_identifier\nACTUALPROTEINSEQUENCE\n",
  "entries": [{
    "name": "reference_identifier",
    "kind": "IntN",
    "citation": "DOI/accession, extraction coordinates and experimental context",
    "experimental": true
  }]
}
```

The example sequence is a format illustration, not biological data. Database kinds: `intein_fasta`, `intein_hmm`, `endonuclease_hmm`. Entry kinds: `IntN`, `IntC`, `complete`, `HNH`, `LAGLIDADG`, `GIY-YIG`, `other_HEG`. HMM text must be ASCII HMMER3. File checksum, path, count, import time, version, source and license are stored. Do not mix full extein precursors into a fragment reference without explicitly trimming and documenting the boundaries.

## Starter controls

`references/starter-controls.json` contains:

- **Npu DnaE IntN**: UniProt B2J066 residues 775–876 (102 aa). Natural fragment coordinates cross-checked against PDB 4QFQ entity 1/SIFTS; the deposited His tag is excluded.
- **Npu DnaE IntC**: UniProt B2J821 residues 1–36 (36 aa). Residues 2–36 match the deposited 4QFQ entity 2 native segment; extra expression residues are excluded. Npu is a cyanobacterium, **not a mycobacteriophage**.
- **Bethlehem DnaB class III contiguous intein**: Q5J5L3 residues 141–481 (341 aa). The boundary is reconstructed by matching both published native extein sequences (VSQDQ / TKNTF), published length, and H65/W67/C320/T339 positions. This is a **contiguous control, not a natural split intein**. Functional experiments in the cited paper also discuss an I224S construct; the packaged sequence is the deposited native protein segment, not silently that engineered construct.

Primary evidence: [Iwai et al. 2006](https://doi.org/10.1016/j.febslet.2006.02.045), [PDB 4QFQ](https://www.rcsb.org/structure/4QFQ), [Tori et al. / Bethlehem class III study](https://pubmed.ncbi.nlm.nih.gov/19940146/). The raw UniProt/RCSB JSON records and SHA-256 checksums are retained under `references/provenance/`. `scripts/build_reference_controls.py` checks the extraction assertions and reconstructs the manifest.

`references/starter-profiles.json` contains single-sequence profiles built from the same controls with HMMER `hmmbuild --amino --singlemx`. The builder version and derivation are recorded. These verify the profile-search path but are **not** a diverse, calibrated HMM database and are not independent of the corresponding sequence homology.

A gp41-1 structural record was examined during development but deliberately not included as a native fragment reference: its deposited fused construct contains expression residues and the primary paper describes an inactivating C1A mutation. PDB metadata alone is insufficient to label an engineered sequence as wild type.

UniProt copyrightable data use [CC BY 4.0](https://www.uniprot.org/help/license); cite UniProt and the underlying publications. PDB data retain their source terms. SIH source-code licensing does not replace data or external executable licensing.

## Expanding the collection

Curate natural split fragments, contiguous inteins across mechanistic classes, empty exteins and matched negative controls. Verify fragment boundaries independently and record accession versions. Import diverse profile alignments rather than pretending one conserved motif covers all classes. Review the exact classification of homing-endonuclease profiles: many related nuclease domains are not specific to inteins.

Reference updates create new analysis snapshots; existing candidate evidence remains tied to its original hits/database IDs. Discovery references and held-out validation sequences should be separated in a future benchmark deployment.

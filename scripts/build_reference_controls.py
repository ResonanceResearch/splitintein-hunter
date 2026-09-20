"""Assemble small, auditable controls from verified primary sequence records.

Inputs are downloaded by scripts/download_reference_sources.py. Never infer natural
split identity from a structure label alone: compare deposited entities with UniProt.
"""

import hashlib
import json
from pathlib import Path


def build(source_dir: Path, output: Path):
    n = json.loads((source_dir / "B2J066.json").read_text())
    c = json.loads((source_dir / "B2J821.json").read_text())
    bn = json.loads((source_dir / "4QFQ-entity1.json").read_text())
    bc = json.loads((source_dir / "4QFQ-entity2.json").read_text())
    beth = json.loads((source_dir / "bethlehem-search.json").read_text())
    bp = next(r for r in beth["results"] if r["primaryAccession"] == "Q5J5L3")
    ns, cs = n["sequence"]["value"][774:876], c["sequence"]["value"][:36]
    # SIFTS mapped native segments; deposited His-tag and expression residues are excluded.
    assert ns == bn["entity_poly"]["pdbx_seq_one_letter_code_can"][:102]
    assert cs[1:] == bc["entity_poly"]["pdbx_seq_one_letter_code_can"][2:]
    precursor = bp["sequence"]["value"]
    start = precursor.index("VSQDQ") + 5
    bs = precursor[start : start + 341]
    # Primary paper specifies 341 aa, VSQDQ / TKNTF native exteins, H65 W67 C320 T339.
    assert precursor[start + 341 : start + 346] == "TKNTF"
    assert (bs[0], bs[-1], bs[64], bs[66], bs[319], bs[338]) == ("P", "N", "H", "W", "C", "T")
    records = [
        ("Npu_DnaE_IntN", ns, "IntN"),
        ("Npu_DnaE_IntC", cs, "IntC"),
        ("Bethlehem_DnaB_classIII", bs, "complete"),
    ]
    entries = []
    for name, seq, kind in records:
        entries.append(
            dict(
                name=name,
                kind=kind,
                experimental=True,
                citation=(
                    "https://doi.org/10.1016/j.febslet.2006.02.045; natural Npu DnaE; "
                    "sequence verified with UniProt B2J066 775–876 / B2J821 1–36 and PDB 4QFQ SIFTS"
                    if name.startswith("Npu")
                    else "https://pubmed.ncbi.nlm.nih.gov/19940146/; contiguous class III control, NOT natural split; "
                    "Q5J5L3 residues 141–481 inferred by matching both published extein flanks, length and catalytic positions"
                ),
            )
        )
    manifest = dict(
        name="SIH verified starter controls",
        version="2026-09-19.2",
        kind="intein_fasta",
        source="https://www.uniprot.org/; https://www.rcsb.org/structure/4QFQ",
        license="UniProt CC BY 4.0; cite UniProt and primary publications; PDB data CC0",
        text="".join(f">{name}\n{seq}\n" for name, seq, _ in records),
        entries=entries,
    )
    output.write_text(json.dumps(manifest, indent=2))
    checksums = {
        p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(source_dir.glob("*.json"))
    }
    (source_dir / "checksums.json").write_text(json.dumps(checksums, indent=2))


if __name__ == "__main__":
    build(Path("references/provenance"), Path("references/starter-controls.json"))

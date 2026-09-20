"""Reproducible algorithmic fixtures. These invented sequences are NEVER biological references."""

import io
import json
import random
from pathlib import Path

from Bio import SeqIO
from Bio.Data import CodonTable
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

RNG = random.Random(44017)
AA = "ACDEFGHIKLNPQRSTVWY"  # avoid internal alternative starts in fixture proteins
HOST = "M" + "".join(RNG.choice(AA) for _ in range(239))
INTN = "C" + "".join(RNG.choice(AA) for _ in range(64))
INTC = "M" + "".join(RNG.choice(AA) for _ in range(24)) + "HN"
HEG = "M" + "".join(RNG.choice(AA) for _ in range(89))
UNRELATED = "M" + "".join(RNG.choice(AA) for _ in range(230))
CODONS = {aa: codon for codon, aa in CodonTable.unambiguous_dna_by_id[11].forward_table.items()}
CODONS.update({"M": "ATG", "L": "CTG", "V": "GTC"})


def encode(aa):
    return "".join(CODONS[a] for a in aa) + "TAA"


def genome(name, proteins):
    dna = "TAATAGTGA" * 12
    features = []
    for index, spec in enumerate(proteins):
        aa, product, strand, annotate = spec
        nt = encode(aa)
        start = len(dna)
        dna += nt if strand == 1 else str(Seq(nt).reverse_complement())
        end = len(dna)
        dna += "TAATAGTGA" * 12
        if annotate:
            features.append(
                SeqFeature(
                    FeatureLocation(start, end, strand=strand),
                    type="CDS",
                    qualifiers={
                        "locus_tag": [f"{name}_gp{index + 1}"],
                        "product": [product],
                        "translation": [aa],
                        "transl_table": ["11"],
                    },
                )
            )
    record = SeqRecord(
        Seq(dna), id=name + ".1", name=name, description="SYNTHETIC ALGORITHMIC TEST; NOT A NATURAL INTEIN"
    )
    record.annotations = {
        "molecule_type": "DNA",
        "topology": "linear",
        "organism": name,
        "comment": "Invented sequences for software testing, no experimental evidence",
    }
    record.features = features
    return record


def fixtures():
    a = (HOST[:120] + INTN, "hypothetical protein", 1, True)
    b = (INTC + HOST[120:], "hypothetical protein", 1, True)
    records = [
        genome("synthetic_intact", [(HOST, "intact synthetic host", 1, True)]),
        genome(
            "synthetic_contiguous",
            [(HOST[:120] + INTN + INTC + HOST[120:], "synthetic occupied allele", 1, True)],
        ),
        genome("synthetic_split", [a, b]),
        genome("synthetic_heg", [a, (HEG, "HNH homing endonuclease", 1, True), b]),
        genome("synthetic_missing", [a, (b[0], b[1], 1, False)]),
        genome(
            "synthetic_frameshift",
            [(HOST[:120], "fractured host", 1, True), ("M" + HOST[120:], "fractured host", 1, True)],
        ),
        genome(
            "synthetic_stop",
            [(HOST[:120], "premature stop", 1, True), ("M" + HOST[120:], "downstream fragment", 1, True)],
        ),
        genome(
            "synthetic_unrelated",
            [(HOST, "complete host", 1, True), (UNRELATED, "unrelated complete protein", 1, True)],
        ),
        genome("synthetic_opposite", [a, (b[0], b[1], -1, True)]),
        genome(
            "synthetic_divergent",
            [
                (HOST[:120] + INTN[::-1], "hypothetical protein", 1, True),
                ("M" + INTC[1:][::-1] + HOST[120:], "hypothetical protein", 1, True),
            ],
        ),
        genome("synthetic_minus", [(b[0], b[1], -1, True), (a[0], a[1], -1, True)]),
    ]

    # Coding interruption controls differ by one nucleotide; no artificial long intergenic spacer.
    for record, gap in ((records[5], "A"), (records[6], "")):
        first, second = record.features
        old = int(second.location.start)
        end = int(first.location.end)
        delta = old - end - len(gap)
        record.seq = record.seq[:end] + Seq(gap) + record.seq[old:]
        second.location = FeatureLocation(old - delta, int(second.location.end) - delta, strand=1)
    return records


def text():
    out = io.StringIO()
    SeqIO.write(fixtures(), out, "genbank")
    return out.getvalue()


def manifest():
    return dict(
        name="SYNTHETIC TEST ONLY",
        version="fixture-1",
        kind="intein_fasta",
        source="scripts/synthetic.py; invented algorithmic controls",
        license="CC0 synthetic sequences",
        text=f">synthetic_IntN\n{INTN}\n>synthetic_IntC\n{INTC}\n>synthetic_complete\n{INTN + INTC}\n",
        entries=[
            dict(
                name=f"synthetic_{kind}",
                kind=kind,
                citation="Synthetic fixture; NOT a validated natural intein",
                experimental=False,
            )
            for kind in ("IntN", "IntC", "complete")
        ],
    )


if __name__ == "__main__":
    target = Path("examples/synthetic")
    target.mkdir(parents=True, exist_ok=True)
    (target / "algorithmic-controls.gbff").write_text(text())
    (target / "synthetic-reference.json").write_text(json.dumps(manifest(), indent=2))
    (target / "README.md").write_text(
        "# Synthetic algorithmic controls\n\nInvented sequences, not a biological benchmark. Import into a separate TEST project only. Never install this reference for discovery on real genomes.\n"
    )

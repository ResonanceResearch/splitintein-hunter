import io

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from sih.ingest import import_genbank, import_input, parse_input
from sih.models import Genome, InputRecord, Protein
from sqlalchemy import select
from synthetic import fixtures, text


@pytest.mark.parametrize("delimiter", ["\t", ",", " "])
def test_variable_columns(delimiter):
    rows = parse_input(f"20ES{delimiter}KJ410132{delimiter}NC_023597\n40BC{delimiter}KJ433975")
    assert len(rows) == 2
    assert all(r.valid for r in rows)
    assert rows[1].refseq == ""


def test_validation_every_row_and_bom():
    rows = parse_input(
        "\ufeffname\tGenBank accession\tRefSeq accession\nA\tKJ410132\nB\twrong\nC\tKJ433975\textra\tfield"
    )
    assert len(rows) == 3
    assert [r.valid for r in rows] == [True, False, False]


def test_idempotent_import_and_invalid_audit(session):
    for _ in range(2):
        import_input(session, 1, "A\tKJ410132\nB\tinvalid")
    assert len(session.scalars(select(InputRecord)).all()) == 2
    assert len(session.scalars(select(Genome)).all()) == 1


def test_parse_minus_and_provenance(session):
    ids = import_genbank(session, 1, text())
    assert len(ids) == 11
    proteins = session.scalars(select(Protein).where(Protein.genome_id == ids[-1])).all()
    original = fixtures()[-1]
    assert all(p.strand == -1 for p in proteins)
    for p, feature in zip(proteins, original.features):
        assert p.nucleotide == str(feature.extract(original.seq))
        assert str(Seq(p.nucleotide).translate(table=11)).rstrip("*") == p.sequence
    assert session.get(Genome, ids[0]).checksum
    assert len(import_genbank(session, 1, text())) == 11
    assert len(session.scalars(select(Genome)).all()) == 11


def test_genbank_compound_location_preserved(session):
    from Bio.SeqFeature import CompoundLocation, FeatureLocation

    record = fixtures()[0]
    record.features[0].location = CompoundLocation(
        [FeatureLocation(108, 150, strand=1), FeatureLocation(156, 240, strand=1)]
    )
    out = io.StringIO()
    SeqIO.write(record, out, "genbank")
    import_genbank(session, 1, out.getvalue())
    p = session.scalar(select(Protein))
    assert "join" in p.location

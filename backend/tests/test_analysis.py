from types import SimpleNamespace

from Bio.Seq import Seq
from sih.analysis.orfs import discover_orfs
from sih.analysis.reconstruction import coherent_pair, local_match, refine_overlap
from sih.analysis.scoring import classify, score_evidence
from sih.config import thresholds
from synthetic import HOST, INTC, INTN, encode


def test_tiny_orf_both_strands():
    dna = "TAATAA" + encode("MCDAVHN") + "TAATAA"
    forward = discover_orfs(dna, minimum=7)
    reverse = discover_orfs(str(Seq(dna).reverse_complement()), minimum=7)
    assert any(o.sequence == "MCDAVHN" and o.strand == 1 for o in forward)
    assert any(o.sequence == "MCDAVHN" and o.strand == -1 for o in reverse)
    assert not any(o.sequence == "MCDAVHN" for o in discover_orfs(dna, minimum=8))


def test_orf_coordinates():
    dna = "TAA" + encode("MCDAVHN") + "TAG"
    for o in discover_orfs(dna, 5, offset=100):
        actual = Seq(dna[o.start - 100 : o.end - 100])
        if o.strand == -1:
            actual = actual.reverse_complement()
        assert str(actual) == o.nucleotide


def test_reconstruction_and_empty_junction():
    a = local_match(HOST[:120] + INTN, HOST)
    b = local_match(INTC + HOST[120:], HOST)
    a, b = refine_overlap(a, b)
    ok, coverage, gap = coherent_pair(a, b, thresholds(50))
    assert ok and coverage > 0.95 and abs(gap) < 5
    assert abs(a.query_end - 120) < 5
    assert abs(b.query_start - len(INTC)) < 5


def test_complete_proteins_not_split_pair():
    a = local_match(HOST, HOST)
    assert not coherent_pair(a, a, thresholds(0))[0]


def test_incompatible_order():
    a = local_match(HOST[:120] + INTN, HOST)
    b = local_match(INTC + HOST[120:], HOST)
    assert not coherent_pair(b, a, thresholds(0))[0]


def item(code, group, polarity="supporting"):
    return SimpleNamespace(code=code, group=group, value=1, polarity=polarity)


def test_correlated_cap_and_negative():
    evidence = [
        item("complementary_hmm", "intein_sequence"),
        item("complementary_homology", "intein_sequence"),
    ]
    score, values = score_evidence(evidence)
    assert score == 30 and sum(values) == 30
    score2, _ = score_evidence(evidence + [item("possible_frameshift", "artifacts", "contradictory")])
    assert score2 < score


def test_no_fake_split_classification():
    items = [item("reconstruction", "reconstruction"), item("empty_allele", "reconstruction")]
    assert classify(items, 90) == "FRACTURED GENE, INTEIN EVIDENCE WEAK"


def test_sensitivity_changes_thresholds_not_raw_score():
    assert thresholds(0)["min_orf_aa"] < thresholds(100)["min_orf_aa"]
    assert thresholds(0)["max_pair_distance"] > thresholds(100)["max_pair_distance"]
    assert thresholds(0)["max_evalue"] > thresholds(100)["max_evalue"]
    assert score_evidence([item("reconstruction", "reconstruction")])[0] == 22


def test_real_reference_extraction_is_reproducible(tmp_path):
    import json
    from pathlib import Path

    from build_reference_controls import build

    root = Path(__file__).resolve().parents[2]
    import shutil

    source = tmp_path / "provenance"
    shutil.copytree(root / "references" / "provenance", source)
    output = tmp_path / "controls.json"
    build(source, output)
    actual = json.loads(output.read_text())
    committed = json.loads((root / "references" / "starter-controls.json").read_text())
    assert actual["text"] == committed["text"]
    assert "2006.02.045" in actual["entries"][0]["citation"]
    assert actual["entries"][2]["kind"] == "complete"

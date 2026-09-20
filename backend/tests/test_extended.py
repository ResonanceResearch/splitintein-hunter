import random
from types import SimpleNamespace

import pytest
from sih.analysis.comparative import allele_at_site, insertions, map_boundary
from sih.analysis.nucleotide import compare_dna


def hit(q, t, qs=0, ts=0):
    return SimpleNamespace(
        query_alignment=q,
        target_alignment=t,
        query_start=qs,
        target_start=ts,
        query_end=qs + len(q.replace("-", "")),
        target_end=ts + len(t.replace("-", "")),
    )


def test_junction_mapping_rejects_gap_at_splice():
    assert map_boundary(hit("ABCDEFG", "ABCDEFG"), 3) == 3
    assert map_boundary(hit("ABC-DEFG", "ABCDDEFG"), 3) is None
    assert map_boundary(hit("ABCDEFG", "ABC-EFG"), 3) is None
    assert map_boundary(hit("ABCDEFG", "ABCDEFG", 10, 20), 13) == 23


def test_same_site_insertion_requires_both_flanks():
    h = hit("A" * 20 + "C" * 30 + "G" * 20, "A" * 20 + "-" * 30 + "G" * 20)
    assert insertions(h)[0].reference_position == 20
    state, ins = allele_at_site(h, 20)
    assert state == "insertion" and ins.query_start == 20 and ins.query_end == 50
    assert allele_at_site(h, 5) is None
    assert allele_at_site(hit("A" * 40, "A" * 40), 20) == ("empty", 20)


def coding_dna():
    rng = random.Random(341)
    codons = ["GCT", "GGC", "TTC", "CAG", "ATC", "GAA", "ACG", "CGT", "AAG", "TGT", "GAT", "CTG"]
    return "ATG" + "".join(rng.choice(codons) for _ in range(240)) + "TAA"


@pytest.mark.parametrize("size", [1, 2])
def test_single_indel_supported_by_both_flanks(size):
    target = coding_dna()
    query = target[:360] + target[360 + size :]
    r = compare_dna(query, target)
    assert r.conclusion == "SINGLE_INDEL_RESTORES_OPEN_READING_FRAME"
    assert r.short_indels == 1
    assert r.identity > 0.99 and r.coverage > 0.99
    assert r.query_alignment.replace("-", "") == query


def test_large_insertion_is_not_a_single_indel_error():
    target = coding_dna()
    query = target[:360] + "GCT" * 50 + "TAA" + target[360:]
    r = compare_dna(query, target)
    assert r.conclusion == "LARGE_INSERTION_OR_DELETION"
    assert r.internal_stops > 0


def test_unassessed_dna_does_not_become_negative_result():
    assert compare_dna("", coding_dna()).status == "NOT RUN"
    assert compare_dna("A" * 6000, "A" * 6000).status == "NOT RUN"


def test_nucleotide_stop_without_indel():
    target = coding_dna()
    r = compare_dna(target[:360] + "TAA" + target[363:], target)
    assert r.conclusion == "ALIGNED_INTERNAL_STOP"


def test_optional_parsers_fail_closed_and_preserve_scores(tmp_path):
    from sih.analysis.advanced import parse_hhr, parse_inteinfinder

    hhr = tmp_path / "sample.hhr"
    hhr.write_text(">reference_name\nProbab=97.4 E-value=2e-8 Score=45.7 Aligned_cols=89 Identities=28%\n")
    result = list(parse_hhr(hhr))
    assert result[0]["value"] == 97.4 and result[0]["evalue"] == 2e-8
    checks = tmp_path / "checks.tsv"
    checks.write_text("query\tintein_target\toverall_check\nq\tref\tPass (T2)\n")
    assert list(parse_inteinfinder(checks))[0]["overall_check"] == "Pass (T2)"
    checks.write_text("unexpected\theader\n")
    with pytest.raises(ValueError, match="schema"):
        list(parse_inteinfinder(checks))


def test_external_manifest_rejects_modified_data(tmp_path):
    import hashlib
    import json

    from sih.analysis.advanced import load_manifest

    resource = tmp_path / "reference.fa"
    resource.write_text(">reference\nMPEPTIDE\n")
    manifest = tmp_path / "manifest.json"
    manifest.write_text(
        json.dumps(
            dict(
                name="test",
                version="1",
                source="parser fixture",
                license="CC0",
                files={"reference.fa": hashlib.sha256(resource.read_bytes()).hexdigest()},
            )
        )
    )
    assert load_manifest(str(manifest), "test")["name"] == "test"
    resource.write_text("changed")
    with pytest.raises(ValueError, match="checksum"):
        load_manifest(str(manifest), "test")


def test_origin_spanning_feature_uses_segments_not_bounding_interval():
    from types import SimpleNamespace

    from sih.locations import intersects, segments

    p = SimpleNamespace(start=0, end=10000, location="join{[9900:10000](+), [0:120](+)}")
    assert segments(p) == [(9900, 10000), (0, 120)]
    assert not intersects(p, 4000, 5000)
    assert intersects(p, 50, 200)

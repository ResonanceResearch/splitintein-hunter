import io
import shutil

import pytest
from Bio import SeqIO
from sih.analysis.pipeline import Pipeline
from sih.config import load_config
from sih.ingest import import_genbank
from sih.jobs import enqueue, recover
from sih.models import AnalysisRun, Candidate, EvidenceItem, Genome, Hit, Job, JobItem, Protein, Stage
from sih.references import install_reference
from sqlalchemy import select
from synthetic import fixtures, manifest


def test_resume_durable_item_state(session):
    out = io.StringIO()
    SeqIO.write(fixtures()[:2], out, "genbank")
    import_genbank(session, 1, out.getvalue())
    j = enqueue(session, 1, "analyze", all_remaining=True)
    j.status = "RUNNING"
    items = list(session.scalars(select(JobItem)))
    items[0].status = "COMPLETED"
    items[1].status = "RUNNING"
    session.commit()
    recover(session)
    assert j.status == "QUEUED"
    assert [i.status for i in items] == ["COMPLETED", "QUEUED"]


def test_reject_duplicate_jobs(session):
    out = io.StringIO()
    SeqIO.write(fixtures()[:1], out, "genbank")
    import_genbank(session, 1, out.getvalue())
    enqueue(session, 1, "analyze")
    with pytest.raises(ValueError, match="eligible"):
        enqueue(session, 1, "analyze")


@pytest.mark.skipif(not shutil.which("mmseqs"), reason="MMseqs2 integration dependency unavailable")
def test_real_engine_recovers_controls_and_flags_decoys(session, tmp_path):
    out = io.StringIO()
    SeqIO.write(fixtures(), out, "genbank")
    ids = import_genbank(session, 1, out.getvalue())
    install_reference(session, **manifest())
    job = Job(project_id=1, kind="analyze", parameters={})
    session.add(job)
    session.flush()
    run = AnalysisRun(
        project_id=1,
        job_id=job.id,
        sensitivity=25,
        configuration={"scoring": load_config("scoring"), "threads": 1, "memory": "2G"},
        fingerprint="synthetic-test",
    )
    session.add(run)
    session.commit()
    pipeline = Pipeline(session, run, ids)
    pipeline.run_all()
    cs = list(session.scalars(select(Candidate)))
    by_name = {session.get(Genome, c.genome_id).name: c for c in cs}
    for name in ("synthetic_split", "synthetic_heg", "synthetic_missing", "synthetic_minus"):
        assert name in by_name
        assert by_name[name].classification in (
            "LIKELY NATURAL SPLIT INTEIN",
            "POSSIBLE NATURAL SPLIT INTEIN",
        )
        assert by_name[name].breakpoint == 120
    assert "synthetic_unrelated" not in by_name
    assert "synthetic_intact" not in by_name
    assert by_name["synthetic_frameshift"].classification == "POSSIBLE SEQUENCING ERROR"
    assert by_name["synthetic_stop"].classification == "PSEUDOGENE/GENE DECAY"
    assert by_name["synthetic_divergent"].classification == "FRACTURED GENE, INTEIN EVIDENCE WEAK"
    opposite = by_name["synthetic_opposite"]
    assert session.scalar(
        select(EvidenceItem.id).where(
            EvidenceItem.candidate_id == opposite.id, EvidenceItem.code == "opposite_strand"
        )
    )
    missing = by_name["synthetic_missing"]
    assert session.get(Protein, missing.protein_b_id).source == "COMPUTATIONALLY PREDICTED ORF"
    assert session.scalar(select(Hit.id).where(Hit.run_id == run.id, Hit.query_alignment != ""))
    assert (
        session.scalar(select(Stage.status).where(Stage.run_id == run.id, Stage.number == 6))
        == "DATABASE NOT INSTALLED"
    )
    assert run.status == "COMPLETED WITH WARNINGS"
    from sih.models import FragmentFamily, NucleotideComparison, ReviewBoundary, SiteAssignment
    from sih.review import propose_reference, save_interpretation

    assert session.scalar(select(FragmentFamily.id))
    assert session.scalar(select(NucleotideComparison.id))
    split = by_name["synthetic_split"]
    assert session.get(SiteAssignment, split.id).position == 120
    proposal = propose_reference(session, split.id, split.reference_id)
    assert proposal["coherent"]
    original_score = split.score
    evidence = list(session.scalars(select(EvidenceItem).where(EvidenceItem.candidate_id == split.id)))
    removed = next(e.id for e in evidence if e.code == "complementary_homology")
    review = save_interpretation(
        session,
        split.id,
        "POSSIBLE",
        "software review test",
        "tester",
        {"boundaries": proposal["fragments"], "invalid_evidence_ids": [removed]},
    )
    assert review.interpretation["review_score"] < original_score
    assert split.score == original_score
    assert session.scalar(select(ReviewBoundary.id).where(ReviewBoundary.review_id == review.id))
    with pytest.raises(ValueError, match="belong"):
        save_interpretation(session, split.id, "UNREVIEWED", "", "tester", {"invalid_evidence_ids": [999999]})
    derived = list(session.scalars(select(Hit).where(Hit.parent_hit_id.is_not(None))))
    assert derived
    for hit in derived:
        original = session.get(Hit, hit.parent_hit_id)
        assert original.parent_hit_id is None
        assert original.raw_path == hit.raw_path
        assert hit.evalue is None and hit.bits is None
        assert original.evalue is not None
        assert len(hit.query_alignment) == len(hit.target_alignment)
        assert hit.identity == pytest.approx(
            sum(a == b and a != "-" for a, b in zip(hit.query_alignment, hit.target_alignment))
            / len(hit.query_alignment)
        )

    # The same scientific fixture exercises report/export/API integration.
    from fastapi.testclient import TestClient
    from sih.analysis.advanced import optional_analyses
    from sih.api import app
    from sih.db import get_session
    from sih.models import AdvancedResult, ExportRecord

    app.dependency_overrides[get_session] = lambda: session
    try:
        client = TestClient(app)
        query = "min_score=0&evidence=complementary_homology"
        table = client.get(f"/api/projects/1/candidates?{query}").json()
        exported = client.get(f"/api/projects/1/export?format=json&{query}").json()
        assert {x["id"] for x in table["items"]} == {x["id"] for x in exported}
        assert client.get("/api/projects/1/export?format=json&evidence=absent_code").json() == []
        response = client.get(f"/api/candidates/{cs[0].id}/report?format=pdf")
        assert response.status_code == 200 and response.content.startswith(b"%PDF-")
        assert session.scalar(select(ExportRecord.id))
        assert client.get("/api/projects/1/fragment-network").json()["edges"]
        assert client.get("/api/projects/1/site-catalog").json()
    finally:
        app.dependency_overrides.clear()
    run.configuration = run.configuration | {
        "hhsearch_enabled": True,
        "hhsearch_manifest": str(tmp_path / "missing.json"),
        "advanced_max_candidates": 1,
    }
    status, _ = optional_analyses(pipeline)
    session.flush()
    assert status == "PARTIAL"
    assert session.scalar(select(AdvancedResult)).status == "DATABASE NOT INSTALLED"


def test_hmmer_domtbl_coordinate_parser(tmp_path):
    from sih.analysis.tools import parse_domtbl

    # target accession tlen query accession qlen E score bias # of cE iE score bias hmmfrom hmmto alifrom alito envfrom envto acc description
    path = tmp_path / "hits.domtbl"
    path.write_text(
        "# header\n42 - 180 IntN - 65 1e-20 60.0 0.0 1 1 1e-20 2e-19 58.0 0.0 2 64 110 172 108 174 0.95 test\n"
    )
    row = next(parse_domtbl(path))
    assert row["query_start"] == 109 and row["query_end"] == 172
    assert row["target_start"] == 1 and row["target_end"] == 64
    assert row["evalue"] == 2e-19


@pytest.mark.skipif(not shutil.which("hmmbuild") or not shutil.which("hmmsearch"), reason="HMMER unavailable")
def test_real_hmmer_reference_channel(session, tmp_path):
    from sih.analysis.tools import execute
    from synthetic import INTN

    aln = tmp_path / "IntN.fasta"
    aln.write_text(f">a\n{INTN}\n>b\n{INTN}\n")
    hmm = tmp_path / "IntN.hmm"
    # hmmbuild supported version probe is -h.
    from sih.analysis.tools import TOOLS

    TOOLS["hmmbuild"] = ["-h"]
    execute(["hmmbuild", "--amino", "-n", "synthetic_IntN", str(hmm), str(aln)], tmp_path / "build")
    install_reference(
        session,
        name="test HMM",
        version="1",
        kind="intein_hmm",
        source="synthetic",
        license="CC0",
        text=hmm.read_text(),
        entries=[dict(name="synthetic_IntN", kind="IntN", citation="synthetic test only")],
    )
    out = io.StringIO()
    SeqIO.write(fixtures()[:3], out, "genbank")
    ids = import_genbank(session, 1, out.getvalue())
    job = Job(project_id=1, kind="analyze", parameters={})
    session.add(job)
    session.flush()
    run = AnalysisRun(
        project_id=1,
        job_id=job.id,
        sensitivity=25,
        configuration={"scoring": load_config("scoring")},
        fingerprint="test",
    )
    session.add(run)
    session.flush()
    p = Pipeline(session, run, ids)
    p.extract()
    p.orfs()
    p.search_references("intein_hmm")
    hits = list(session.scalars(select(Hit).where(Hit.kind == "IntN")))
    assert hits and all(h.evalue < 0.01 for h in hits)
    assert all(h.raw_path and h.software_version and h.database_id for h in hits)

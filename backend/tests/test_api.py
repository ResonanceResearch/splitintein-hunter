import io

import pytest
from Bio import SeqIO
from fastapi.testclient import TestClient
from sih.api import app
from sih.db import get_session
from sih.models import Genome
from synthetic import fixtures


@pytest.fixture
def client(session):
    app.dependency_overrides[get_session] = lambda: session
    yield TestClient(app)
    app.dependency_overrides.clear()


def test_input_preview_import_pagination(client):
    content = "A\tKJ410132\tNC_023597\nB\tbad\nC\tKJ433975"
    result = client.post("/api/import/preview", files={"file": ("phages.txt", content)})
    assert result.status_code == 200
    assert result.json()["valid"] == 2 and result.json()["invalid"] == 1
    assert client.post("/api/projects/1/import", files={"file": ("phages.txt", content)}).status_code == 200
    result = client.get("/api/projects/1/genomes?limit=1").json()
    assert result["total"] == 2 and len(result["items"]) == 1
    assert client.get("/api/projects/1/genomes?offset=1&limit=1").json()["items"][0]["name"] == "C"


def test_manual_genbank_and_sequence_inspection(client, session):
    out = io.StringIO()
    SeqIO.write(fixtures()[:1], out, "genbank")
    response = client.post("/api/projects/1/import", files={"file": ("genome.gbff", out.getvalue())})
    gid = response.json()["genome_ids"][0]
    detail = client.get(f"/api/genomes/{gid}").json()
    assert detail["proteins"][0]["sequence"]
    assert detail["genome"]["checksum"]
    assert session.get(Genome, gid).fetch_status == "FETCHED"


def test_settings_no_secret(client, monkeypatch):
    monkeypatch.setenv("NCBI_API_KEY", "must-never-be-exported")
    result = client.get("/api/settings")
    assert result.json()["api_key_configured"]
    assert "must-never-be-exported" not in result.text
    assert client.put("/api/settings", json={"threads": 0}).status_code == 422


def test_cross_origin_write_blocked(client):
    assert (
        client.post(
            "/api/projects", json={"name": "evil"}, headers={"origin": "https://other.example"}
        ).status_code
        == 403
    )


def test_unknown_candidate_and_project(client):
    assert client.get("/api/candidates/12345").status_code == 404
    assert client.get("/api/projects/12345/dashboard").status_code == 404


def test_export_formula_injection():
    from sih.reports import tabular

    assert "'=1+2" in tabular([dict(name="=1+2", score=50)])


def test_metadata_empty_and_version_matching(session):
    from sih.metadata import import_metadata
    from sih.models import ExternalMetadata
    from sqlalchemy import select

    with pytest.raises(ValueError, match="empty"):
        import_metadata(session, 1, "", "curated source")
    from sih.ingest import import_input

    import_input(session, 1, "A\tKJ410132")
    session.scalar(select(Genome)).accession_version = "KJ410132.2"
    session.commit()
    result = import_metadata(
        session, 1, "accession,host\nKJ410132.1,wrong\nKJ410132.2,correct", "curated source"
    )
    assert result == {"imported": 1, "unmatched_lines": [2]}
    assert session.scalar(select(ExternalMetadata.value)) == "correct"

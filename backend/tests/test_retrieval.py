import io

import httpx
from Bio import SeqIO
from sih.ingest import import_input
from sih.models import Genome
from sih.retrieval import Retriever
from sqlalchemy import select
from synthetic import fixtures


def record_text(id):
    record = fixtures()[0]
    record.id = id + ".1"
    record.name = id
    record.annotations["accessions"] = [id]
    out = io.StringIO()
    SeqIO.write(record, out, "genbank")
    return out.getvalue()


def test_batch_partial_failure_fallback_and_cache(session):
    import_input(session, 1, "one\tKJ410132\tNC_023597\ntwo\tKJ433975\nbad\tAB123456")
    calls = []

    def handler(request):
        from urllib.parse import parse_qs

        data = parse_qs(request.content.decode())
        ids = data["id"][0].split(",")
        calls.append(ids)
        text = "".join(record_text(i) for i in ids if i in ("KJ410132", "KJ433975"))
        return httpx.Response(200, text=text, request=request)

    r = Retriever(
        "test@example.org", client=httpx.Client(transport=httpx.MockTransport(handler)), sleep=lambda _: None
    )
    genomes = list(session.scalars(select(Genome).order_by(Genome.id)))
    r.fetch(session, genomes)
    assert len(calls[0]) == 3
    assert [g.fetch_status for g in genomes] == ["FETCHED", "FETCHED", "FAILED"]
    assert genomes[0].used_accession == "KJ410132"
    count = len(calls)
    r.resolve(["KJ410132", "KJ433975"])
    assert len(calls) == count
    assert genomes[0].accession_version == "KJ410132.1"


def test_429_backoff_redacts_secret(session):
    calls = []

    def handler(request):
        calls.append(1)
        return httpx.Response(429, request=request)

    sleeps = []
    r = Retriever(
        "test@example.org",
        api_key="private-secret",
        client=httpx.Client(transport=httpx.MockTransport(handler)),
        sleep=sleeps.append,
    )
    found, errors = r.resolve(["KJ410132"])
    assert not found and len(calls) == 5
    assert "private-secret" not in str(errors)
    assert max(sleeps) >= 16


def test_replacement_never_assigned_by_order(session):
    r = Retriever(
        "",
        client=httpx.Client(
            transport=httpx.MockTransport(
                lambda req: httpx.Response(200, text=record_text("ZZ123456"), request=req)
            )
        ),
        sleep=lambda _: None,
    )
    found, errors = r.resolve(["KJ410132"])
    assert not found and "KJ410132" in errors

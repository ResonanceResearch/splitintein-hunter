import json
from pathlib import Path

import typer
from sqlalchemy import select

from .db import Session, init_db
from .ingest import import_genbank, import_input
from .jobs import enqueue, worker
from .models import Candidate, Genome, Project
from .reports import candidate_detail, report_html, serialize, tabular

app = typer.Typer(help="SplitIntein Hunter — traceable comparative-genomics discovery")


@app.callback()
def setup():
    init_db()


def project(session, id):
    p = session.get(Project, id)
    if not p:
        p = Project(id=id, name="SplitIntein project")
        session.add(p)
        session.commit()
    return p


@app.command("import")
def import_file(file: Path, project_id: int = 1):
    with Session() as s:
        project(s, project_id)
        if file.suffix.lower() in (".gb", ".gbk", ".gbff"):
            result = import_genbank(s, project_id, file.read_text())
        else:
            result = import_input(s, project_id, file.read_text())
        typer.echo(f"Imported {len(result)} records")


@app.command()
def fetch(project_id: int = 1, batch_size: int = 20, retry: bool = False):
    with Session() as s:
        job = enqueue(s, project_id, "fetch", limit=batch_size, retry=retry)
        typer.echo(f"Queued fetch job {job.id}; run sih worker")


@app.command()
def analyze(project_id: int = 1, all: bool = False, accession: str = "", sensitivity: int = 50):
    with Session() as s:
        ids = None
        if accession:
            ids = list(
                s.scalars(
                    select(Genome.id).where(
                        Genome.project_id == project_id,
                        (Genome.genbank == accession) | (Genome.refseq == accession),
                    )
                )
            )
            if not ids:
                raise typer.BadParameter("Accession not in project")
        job = enqueue(s, project_id, "analyze", ids=ids, all_remaining=all, sensitivity=sensitivity)
        typer.echo(f"Queued analysis job {job.id}; run sih worker")


@app.command("worker")
def work(once: bool = False):
    worker(once)


@app.command()
def candidates(project_id: int = 1, min_score: float = 0):
    with Session() as s:
        rows = s.scalars(
            select(Candidate)
            .where(
                Candidate.project_id == project_id, Candidate.latest.is_(True), Candidate.score >= min_score
            )
            .order_by(Candidate.score.desc())
        )
        typer.echo(json.dumps([serialize(c) for c in rows], indent=2))


@app.command()
def export(file: Path, project_id: int = 1, min_score: float = 0):
    from .api import candidate_query, candidate_rows

    with Session() as s:
        rows = candidate_rows(s, candidate_query(project_id, min_score=min_score))
        file.write_text(
            json.dumps(rows, indent=2)
            if file.suffix == ".json"
            else tabular(rows, "\t" if file.suffix == ".tsv" else ",")
        )
        typer.echo(str(file))


@app.command()
def report(candidate: str, output: Path = Path("report.html")):
    cid = int(candidate.removeprefix("SIH-"))
    with Session() as s:
        output.write_text(report_html(candidate_detail(s, cid)))
        typer.echo(str(output))


@app.command()
def reference(file: Path):
    """Install a reference manifest JSON with inline text and per-entry provenance."""
    from .references import install_reference

    with Session() as s:
        result = install_reference(s, **json.loads(file.read_text()))
        typer.echo(f"Installed reference database {result.id}: {result.name} {result.version}")


@app.command()
def serve(host: str = "127.0.0.1", port: int = 8000):
    import uvicorn

    uvicorn.run("sih.api:app", host=host, port=port)


if __name__ == "__main__":
    app()

import io
import json
import os
import shutil
import sqlite3
import tarfile
import tempfile
from contextlib import asynccontextmanager
from dataclasses import asdict
from pathlib import Path
from typing import Literal

from Bio import SeqIO
from fastapi import Depends, FastAPI, HTTPException, Query, Request, UploadFile
from fastapi.responses import FileResponse, HTMLResponse, JSONResponse, Response
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field
from sqlalchemy import func, or_, select
from sqlalchemy.orm import Session as DBSession
from starlette.background import BackgroundTask

from .analysis.tools import capabilities, execute, fasta
from .config import DATA, ROOT, thresholds
from .db import get_session, init_db
from .exploration import router as exploration_router
from .ingest import import_genbank, import_input, parse_input
from .jobs import enqueue, set_paused
from .models import (
    Allele,
    AnalysisRun,
    Candidate,
    CandidateFragment,
    DatabaseVersion,
    EvidenceItem,
    FamilyMember,
    Genome,
    Hit,
    InputRecord,
    Job,
    Project,
    Protein,
    ProteinFamily,
    Stage,
    UserReview,
)
from .references import install_reference
from .reports import candidate_detail, report_html, serialize, tabular
from .settings import Settings, api_key, get_settings, save_settings


@asynccontextmanager
async def lifespan(app):
    init_db()
    yield


app = FastAPI(
    title="SplitIntein Hunter",
    version="0.1.0",
    lifespan=lifespan,
    description="Traceable candidate discovery. Scores are uncalibrated evidence scores, not probabilities.",
)


@app.middleware("http")
async def local_security(request: Request, call_next):
    # Local-only by default. Reverse-proxy deployments should set SIH_TOKEN.
    token = os.environ.get("SIH_TOKEN")
    if (
        token
        and request.url.path.startswith("/api")
        and request.headers.get("authorization") != f"Bearer {token}"
    ):
        return JSONResponse({"detail": "Authorization required"}, status_code=401)
    origin = request.headers.get("origin")
    if request.method not in ("GET", "HEAD", "OPTIONS") and origin:
        from urllib.parse import urlparse

        if urlparse(origin).netloc != request.headers.get("host"):
            return JSONResponse({"detail": "Cross-origin mutation forbidden"}, status_code=403)
    response = await call_next(request)
    response.headers["X-Content-Type-Options"] = "nosniff"
    response.headers["X-Frame-Options"] = "DENY"
    return response


@app.exception_handler(ValueError)
async def invalid(_, exc):
    return JSONResponse({"detail": str(exc)}, status_code=422)


def required(session, cls, id):
    result = session.get(cls, id)
    if not result:
        raise HTTPException(404, f"{cls.__name__} not found")
    return result


class ProjectBody(BaseModel):
    name: str = Field(min_length=1, max_length=200)


class JobBody(BaseModel):
    kind: Literal["fetch", "analyze"]
    ids: list[int] | None = None
    limit: int = Field(default=20, ge=1, le=200)
    all_remaining: bool = False
    retry: bool = False
    sensitivity: int | None = Field(default=None, ge=0, le=100)


class ReviewBody(BaseModel):
    label: Literal["CONFIRMED", "PROBABLE", "POSSIBLE", "REJECTED", "UNREVIEWED"]
    note: str = Field(default="", max_length=20000)
    reviewer: str = Field(min_length=1, max_length=200)
    interpretation: dict = Field(default_factory=dict)


class ReferenceBody(BaseModel):
    name: str
    version: str
    kind: Literal["intein_fasta", "intein_hmm", "endonuclease_hmm"]
    source: str
    license: str
    text: str
    entries: list[dict]


@app.get("/api/health")
def health():
    return {"status": "ok", "version": "0.1.0"}


@app.get("/api/projects")
def projects(s: DBSession = Depends(get_session)):
    return [serialize(p) for p in s.scalars(select(Project).order_by(Project.id))]


@app.post("/api/projects", status_code=201)
def create_project(body: ProjectBody, s: DBSession = Depends(get_session)):
    p = Project(name=body.name)
    s.add(p)
    s.commit()
    return serialize(p)


@app.post("/api/import/preview")
async def preview(file: UploadFile):
    text = (await file.read(20_000_001)).decode("utf-8-sig")
    if len(text) > 20_000_000:
        raise ValueError("Accession upload exceeds 20 MB")
    rows = parse_input(text)
    return dict(
        rows=[asdict(r) for r in rows],
        valid=sum(r.valid for r in rows),
        invalid=sum(not r.valid for r in rows),
    )


@app.post("/api/projects/{project_id}/import")
async def ingest(project_id: int, file: UploadFile, s: DBSession = Depends(get_session)):
    required(s, Project, project_id)
    raw = await file.read(100_000_001)
    if len(raw) > 100_000_000:
        raise ValueError("Upload exceeds 100 MB")
    text = raw.decode("utf-8-sig")
    if (file.filename or "").lower().endswith((".gb", ".gbk", ".gbff")):
        return dict(genome_ids=import_genbank(s, project_id, text))
    rows = import_input(s, project_id, text)
    return dict(valid=sum(r.valid for r in rows), invalid=sum(not r.valid for r in rows))


@app.get("/api/projects/{project_id}/inputs")
def inputs(
    project_id: int,
    offset: int = 0,
    limit: int = Query(50, le=200, ge=1),
    s: DBSession = Depends(get_session),
):
    return [
        serialize(x)
        for x in s.scalars(
            select(InputRecord).where(InputRecord.project_id == project_id).offset(offset).limit(limit)
        )
    ]


@app.get("/api/projects/{project_id}/dashboard")
def dashboard(project_id: int, s: DBSession = Depends(get_session)):
    required(s, Project, project_id)

    def count(query):
        return s.scalar(query) or 0

    genomes = select(func.count(Genome.id)).where(Genome.project_id == project_id)
    cs = select(func.count(Candidate.id)).where(
        Candidate.project_id == project_id, Candidate.latest.is_(True)
    )
    return dict(
        total=count(genomes),
        fetched=count(genomes.where(Genome.fetch_status == "FETCHED")),
        analyzed=count(genomes.where(Genome.analysis_status == "ANALYZED")),
        failed=count(genomes.where(or_(Genome.fetch_status == "FAILED", Genome.analysis_status == "FAILED"))),
        proteins=count(
            select(func.count(Protein.id))
            .join(Genome)
            .where(Genome.project_id == project_id, Protein.source == "ANNOTATED CDS")
        ),
        families=count(
            select(func.count(ProteinFamily.id)).where(
                ProteinFamily.project_id == project_id,
                ProteinFamily.run_id
                == select(func.max(ProteinFamily.run_id))
                .where(ProteinFamily.project_id == project_id)
                .scalar_subquery(),
            )
        ),
        candidates=count(cs),
        classifications=[
            dict(label=label, count=n)
            for label, n in s.execute(
                select(Candidate.classification, func.count())
                .where(Candidate.project_id == project_id, Candidate.latest.is_(True))
                .group_by(Candidate.classification)
            )
        ],
        evidence=[
            dict(label=label, count=n)
            for label, n in s.execute(
                select(EvidenceItem.code, func.count())
                .join(Candidate)
                .where(Candidate.project_id == project_id, Candidate.latest.is_(True))
                .group_by(EvidenceItem.code)
            )
        ],
    )


@app.get("/api/projects/{project_id}/genomes")
def genomes(
    project_id: int,
    q: str = "",
    status: str = "",
    offset: int = Query(0, ge=0),
    limit: int = Query(50, ge=1, le=200),
    s: DBSession = Depends(get_session),
):
    query = select(Genome).where(Genome.project_id == project_id)
    if q:
        query = query.where(
            or_(Genome.name.ilike(f"%{q}%"), Genome.genbank.ilike(f"%{q}%"), Genome.refseq.ilike(f"%{q}%"))
        )
    if status:
        query = query.where(or_(Genome.fetch_status == status, Genome.analysis_status == status))
    total = s.scalar(select(func.count()).select_from(query.subquery()))
    return dict(
        total=total,
        items=[serialize(g) for g in s.scalars(query.order_by(Genome.id).offset(offset).limit(limit))],
    )


@app.get("/api/genomes/{genome_id}")
def genome_detail(genome_id: int, s: DBSession = Depends(get_session)):
    return dict(
        genome=serialize(required(s, Genome, genome_id)),
        proteins=[
            serialize(p)
            for p in s.scalars(select(Protein).where(Protein.genome_id == genome_id).order_by(Protein.start))
        ],
    )


@app.get("/api/proteins/{protein_id}")
def protein_detail(protein_id: int, s: DBSession = Depends(get_session)):
    return dict(
        protein=serialize(required(s, Protein, protein_id)),
        hits=[serialize(h) for h in s.scalars(select(Hit).where(Hit.protein_id == protein_id))],
    )


@app.post("/api/projects/{project_id}/jobs", status_code=202)
def queue_job(project_id: int, body: JobBody, s: DBSession = Depends(get_session)):
    required(s, Project, project_id)
    return serialize(enqueue(s, project_id, **body.model_dump()))


@app.post("/api/projects/{project_id}/pause")
def pause_project(project_id: int, paused: bool = True, s: DBSession = Depends(get_session)):
    required(s, Project, project_id)
    set_paused(s, project_id, paused)
    return dict(paused=paused, explanation="Pause takes effect at the next batch or analysis stage boundary")


@app.get("/api/projects/{project_id}/runs")
def runs(project_id: int, s: DBSession = Depends(get_session)):
    jobs = list(s.scalars(select(Job).where(Job.project_id == project_id).order_by(Job.id.desc()).limit(100)))
    analyses = list(
        s.scalars(
            select(AnalysisRun)
            .where(AnalysisRun.project_id == project_id)
            .order_by(AnalysisRun.id.desc())
            .limit(100)
        )
    )
    return dict(
        jobs=[serialize(j) for j in jobs],
        analyses=[
            serialize(r)
            | {
                "stages": [
                    serialize(st)
                    for st in s.scalars(select(Stage).where(Stage.run_id == r.id).order_by(Stage.number))
                ]
            }
            for r in analyses
        ],
    )


def candidate_query(project_id, q="", min_score=0, classification="", review=""):
    query = (
        select(Candidate)
        .join(Genome)
        .where(Candidate.project_id == project_id, Candidate.latest.is_(True), Candidate.score >= min_score)
    )
    if q:
        conditions = [
            Genome.name.ilike(f"%{q}%"),
            Genome.genbank.ilike(f"%{q}%"),
            Candidate.family.ilike(f"%{q}%"),
        ]
        number = q.removeprefix("SIH-")
        if number.isdigit():
            conditions.append(Candidate.id == int(number))
        proteins = select(Protein.id).where(
            or_(Protein.product.ilike(f"%{q}%"), Protein.locus_tag.ilike(f"%{q}%"))
        )
        conditions.extend([Candidate.protein_a_id.in_(proteins), Candidate.protein_b_id.in_(proteins)])
        query = query.where(or_(*conditions))
    if classification:
        query = query.where(Candidate.classification == classification)
    if review:
        latest_review = select(func.max(UserReview.id)).group_by(UserReview.candidate_id)
        matching = select(UserReview.candidate_id).where(
            UserReview.id.in_(latest_review), UserReview.label == review
        )
        query = (
            query.where(Candidate.id.in_(matching))
            if review != "UNREVIEWED"
            else query.where(
                or_(Candidate.id.in_(matching), Candidate.id.not_in(select(UserReview.candidate_id)))
            )
        )
    return query


def candidate_rows(s, query):
    rows = []
    for c in s.scalars(query):
        g = s.get(Genome, c.genome_id)
        a, b = s.get(Protein, c.protein_a_id), s.get(Protein, c.protein_b_id)
        review = s.scalar(
            select(UserReview).where(UserReview.candidate_id == c.id).order_by(UserReview.id.desc()).limit(1)
        )
        rows.append(
            serialize(c)
            | dict(
                phage=g.name,
                accession=g.accession_version or g.genbank,
                orf_a=a.locus_tag,
                orf_b=b.locus_tag,
                product=a.product,
                review=review.label if review else "UNREVIEWED",
            )
        )
    return rows


def filtered_candidates(
    project_id,
    q="",
    min_score=0,
    classification="",
    review="",
    evidence="",
    family="",
    host="",
    max_score=100,
    same_strand=None,
    has_empty=None,
    has_contiguous=None,
):
    query = candidate_query(project_id, q, min_score, classification, review).where(
        Candidate.score <= max_score
    )
    if evidence:
        query = query.where(
            Candidate.id.in_(select(EvidenceItem.candidate_id).where(EvidenceItem.code == evidence))
        )
    if family:
        query = query.where(Candidate.family == family)
    if host:
        query = query.where(Genome.host == ("" if host == "Unknown" else host))
    if same_strand is not None:
        query = query.where(Candidate.same_strand == same_strand)
    for flag, state in ((has_empty, "putative_empty"), (has_contiguous, "contiguous_supported")):
        if flag is not None:
            ids = select(Allele.candidate_id).where(Allele.state == state)
            query = query.where(Candidate.id.in_(ids) if flag else Candidate.id.not_in(ids))
    return query


@app.get("/api/projects/{project_id}/candidates")
def candidates(
    project_id: int,
    q: str = "",
    min_score: float = Query(0, ge=0, le=100),
    classification: str = "",
    review: str = "",
    sort: Literal["score", "id", "distance", "classification"] = "score",
    evidence: str = "",
    family: str = "",
    host: str = "",
    max_score: float = Query(100, ge=0, le=100),
    same_strand: bool | None = None,
    has_empty: bool | None = None,
    has_contiguous: bool | None = None,
    descending: bool = True,
    offset: int = Query(0, ge=0),
    limit: int = Query(50, ge=1, le=200),
    s: DBSession = Depends(get_session),
):
    query = filtered_candidates(
        project_id,
        q,
        min_score,
        classification,
        review,
        evidence,
        family,
        host,
        max_score,
        same_strand,
        has_empty,
        has_contiguous,
    )
    total = s.scalar(select(func.count()).select_from(query.subquery()))
    field = getattr(Candidate, sort)
    return dict(
        total=total,
        items=candidate_rows(
            s,
            query.order_by(field.desc() if descending else field.asc(), Candidate.id)
            .offset(offset)
            .limit(limit),
        ),
    )


@app.get("/api/candidates/{candidate_id}")
def detail(candidate_id: int, s: DBSession = Depends(get_session)):
    required(s, Candidate, candidate_id)
    return candidate_detail(s, candidate_id)


@app.get("/api/candidates/{candidate_id}/evidence")
def evidence(candidate_id: int, s: DBSession = Depends(get_session)):
    required(s, Candidate, candidate_id)
    return [
        serialize(e) for e in s.scalars(select(EvidenceItem).where(EvidenceItem.candidate_id == candidate_id))
    ]


@app.post("/api/candidates/{candidate_id}/reviews", status_code=201)
def review(candidate_id: int, body: ReviewBody, s: DBSession = Depends(get_session)):
    from .review import save_interpretation

    required(s, Candidate, candidate_id)
    return serialize(save_interpretation(s, candidate_id, **body.model_dump()))


@app.post("/api/candidates/{candidate_id}/alignments")
def align(candidate_id: int, scope: Literal["host", "intein"] = "host", s: DBSession = Depends(get_session)):
    import uuid

    d = candidate_detail(s, candidate_id)
    directory = DATA / "alignments" / str(candidate_id) / str(uuid.uuid4())
    directory.mkdir(parents=True, exist_ok=True)
    file = directory / "input.fasta"
    fragments = {f["kind"]: f["sequence"] for f in d["fragments"]}
    if scope == "host":
        sequences = [(f"protein_{p['id']}", p["sequence"]) for p in d["proteins"]]
        sequences.append(
            ("reconstructed_extein_hypothesis", fragments.get("N-extein", "") + fragments.get("C-extein", ""))
        )
        present = {p["id"] for p in d["proteins"]}
        for a in d["alleles"][:20]:
            if a["protein_id"] not in present:
                p = s.get(Protein, a["protein_id"])
                sequences.append((f"{a['state']}_{p.id}", p.sequence))
                present.add(p.id)
    else:
        sequences = [(k + "_inferred", fragments[k]) for k in ("IntN", "IntC") if fragments.get(k)]
        sequences.append(
            ("reconstructed_intein_UNCONFIRMED", fragments.get("IntN", "") + fragments.get("IntC", ""))
        )
        targets = {h["target"] for h in d["hits"] if h["kind"] in ("IntN", "IntC", "complete")}
        for database in s.scalars(select(DatabaseVersion).where(DatabaseVersion.kind == "intein_fasta")):
            for record in SeqIO.parse(database.path, "fasta"):
                if record.id in targets:
                    sequences.append((f"reference_{database.id}_{record.id}", str(record.seq)))
    fasta(file, [(name, seq) for name, seq in sequences if seq])
    try:
        output, version = execute(["mafft", "--auto", str(file)], directory)
    except RuntimeError as exc:
        raise HTTPException(409, str(exc)) from None
    return dict(alignment=output.read_text(), software_version=version, raw_path=str(output), scope=scope)


@app.get("/api/candidates/{candidate_id}/report")
def report(
    candidate_id: int,
    format: Literal["html", "json", "fasta", "gb", "pdf"] = "html",
    s: DBSession = Depends(get_session),
):
    d = candidate_detail(s, candidate_id)
    if format == "pdf":
        from .exploration import audit_export
        from .pdf_report import report_pdf

        content = report_pdf(d)
        audit_export(s, d["candidate"]["project_id"], "candidate_report", "pdf", content, 1, candidate_id)
        return Response(
            content,
            media_type="application/pdf",
            headers={"Content-Disposition": f'attachment; filename="SIH-{candidate_id}.pdf"'},
        )
    if format == "html":
        return HTMLResponse(report_html(d))
    if format == "json":
        return Response(
            json.dumps(d, indent=2),
            media_type="application/json",
            headers={"Content-Disposition": f'attachment; filename="SIH-{candidate_id}.json"'},
        )
    if format == "fasta":
        text = "".join(f">protein_{p['id']} {p['locus_tag']}\n{p['sequence']}\n" for p in d["proteins"])
        text += "".join(
            f">SIH-{candidate_id}_{f['kind']}_inferred\n{f['sequence']}\n"
            for f in d["fragments"]
            if f["sequence"]
        )
        return Response(
            text,
            media_type="text/plain",
            headers={"Content-Disposition": f'attachment; filename="SIH-{candidate_id}.fasta"'},
        )
    g = s.get(Genome, d["candidate"]["genome_id"])
    record = next(r for r in SeqIO.parse(g.raw_path, "genbank") if r.id == g.accession_version)
    start = max(0, min(p["start"] for p in d["proteins"][:2]) - 1000)
    end = min(len(record), max(p["end"] for p in d["proteins"][:2]) + 1000)
    region = record[start:end]
    region.annotations["molecule_type"] = "DNA"
    region.annotations["comment"] = (
        f"SIH-{candidate_id}; original {record.id}:{start + 1}..{end}; features retain original annotations"
    )
    out = io.StringIO()
    SeqIO.write(region, out, "genbank")
    return Response(
        out.getvalue(),
        media_type="text/plain",
        headers={"Content-Disposition": f'attachment; filename="SIH-{candidate_id}.gb"'},
    )


@app.get("/api/projects/{project_id}/families")
def families(
    project_id: int,
    q: str = "",
    offset: int = 0,
    limit: int = Query(50, ge=1, le=200),
    s: DBSession = Depends(get_session),
):
    run = s.scalar(select(func.max(ProteinFamily.run_id)).where(ProteinFamily.project_id == project_id))
    query = select(ProteinFamily).where(
        ProteinFamily.project_id == project_id,
        ProteinFamily.run_id == run,
        ProteinFamily.name.ilike(f"%{q}%"),
    )
    total = s.scalar(select(func.count()).select_from(query.subquery()))
    rows = []
    for f in s.scalars(query.order_by(ProteinFamily.id).offset(offset).limit(limit)):
        lengths = list(
            s.scalars(
                select(func.length(Protein.sequence)).join(FamilyMember).where(FamilyMember.family_id == f.id)
            )
        )
        rows.append(serialize(f) | dict(members=len(lengths), minimum=min(lengths), maximum=max(lengths)))
    return dict(total=total, items=rows)


@app.get("/api/families/{family_id}")
def family_detail(family_id: int, s: DBSession = Depends(get_session)):
    return dict(
        family=serialize(required(s, ProteinFamily, family_id)),
        members=[
            serialize(p)
            for p in s.scalars(select(Protein).join(FamilyMember).where(FamilyMember.family_id == family_id))
        ],
    )


@app.get("/api/projects/{project_id}/sites")
def sites(project_id: int, s: DBSession = Depends(get_session)):
    rows = s.execute(
        select(Candidate.family, Candidate.reference_id, Candidate.breakpoint, func.count(Candidate.id))
        .where(Candidate.project_id == project_id, Candidate.latest.is_(True))
        .group_by(Candidate.family, Candidate.reference_id, Candidate.breakpoint)
    ).all()
    return [dict(family=f, reference_id=r, position=b, candidates=n) for f, r, b, n in rows]


class SequenceBody(BaseModel):
    sequence: str = Field(min_length=3, max_length=10000, pattern=r"^[A-Za-z*\s]+$")


@app.post("/api/projects/{project_id}/sequence-search")
def sequence_search(project_id: int, body: SequenceBody, s: DBSession = Depends(get_session)):
    # Exact substring search is explicitly named; similarity search is a separate pipeline operation.
    seq = "".join(body.sequence.split()).upper()
    proteins = s.scalars(
        select(Protein)
        .join(Genome)
        .where(Genome.project_id == project_id, Protein.sequence.contains(seq))
        .limit(200)
    )
    return dict(
        method="Exact amino-acid substring search (not remote homology)",
        items=[serialize(p) for p in proteins],
    )


@app.get("/api/references")
def references(s: DBSession = Depends(get_session)):
    return [serialize(d) for d in s.scalars(select(DatabaseVersion).order_by(DatabaseVersion.id.desc()))]


@app.post("/api/references", status_code=201)
def reference_install(body: ReferenceBody, s: DBSession = Depends(get_session)):
    return serialize(install_reference(s, **body.model_dump()))


@app.get("/api/capabilities")
def tools_available():
    return capabilities()


@app.get("/api/settings")
def settings(s: DBSession = Depends(get_session)):
    return get_settings(s).model_dump() | dict(
        api_key_configured=bool(api_key()), cache_location=str(DATA / "raw")
    )


@app.put("/api/settings")
def update_settings(body: Settings, s: DBSession = Depends(get_session)):
    save_settings(s, body)
    return body.model_dump()


@app.get("/api/thresholds/{dial}")
def dial_thresholds(dial: int):
    return thresholds(dial)


@app.get("/api/projects/{project_id}/export")
def export(
    project_id: int,
    format: Literal["csv", "tsv", "json", "fasta"] = "csv",
    min_score: float = Query(0, ge=0, le=100),
    q: str = "",
    classification: str = "",
    review: str = "",
    evidence: str = "",
    family: str = "",
    host: str = "",
    max_score: float = Query(100, ge=0, le=100),
    same_strand: bool | None = None,
    has_empty: bool | None = None,
    has_contiguous: bool | None = None,
    kind: Literal[
        "candidates", "evidence", "IntN", "IntC", "reconstructed", "empty", "contiguous"
    ] = "candidates",
    s: DBSession = Depends(get_session),
):
    query = filtered_candidates(
        project_id,
        q,
        min_score,
        classification,
        review,
        evidence,
        family,
        host,
        max_score,
        same_strand,
        has_empty,
        has_contiguous,
    ).order_by(Candidate.score.desc())
    rows = candidate_rows(s, query)
    ids = [r["id"] for r in rows]
    if kind == "evidence":
        if format == "fasta":
            raise ValueError("Evidence objects cannot be exported as FASTA")
        rows = [
            serialize(e) for e in s.scalars(select(EvidenceItem).where(EvidenceItem.candidate_id.in_(ids)))
        ]
    elif kind in ("IntN", "IntC"):
        rows = [
            serialize(f)
            for f in s.scalars(
                select(CandidateFragment).where(
                    CandidateFragment.candidate_id.in_(ids), CandidateFragment.kind == kind
                )
            )
        ]
    elif kind in ("empty", "contiguous"):
        state = "putative_empty" if kind == "empty" else "contiguous_supported"
        rows = [
            serialize(p) | {"allele_state": state}
            for p in s.scalars(
                select(Protein).join(Allele).where(Allele.candidate_id.in_(ids), Allele.state == state)
            ).unique()
        ]
    elif kind == "reconstructed" or format == "fasta":
        rows = []
        for cid in ids:
            fs = list(s.scalars(select(CandidateFragment).where(CandidateFragment.candidate_id == cid)))
            seq = "".join(next((f.sequence for f in fs if f.kind == k), "") for k in ("IntN", "IntC"))
            if seq:
                rows.append(dict(candidate_id=cid, kind="reconstructed_intein_unconfirmed", sequence=seq))
    if format == "fasta":
        text = "".join(
            f">SIH_{r.get('candidate_id', r.get('id'))}_{r.get('kind', r.get('allele_state', 'sequence'))}\n{r['sequence']}\n"
            for r in rows
            if r.get("sequence")
        )
    else:
        text = (
            json.dumps(rows, indent=2)
            if format == "json"
            else tabular(rows, "\t" if format == "tsv" else ",")
        )
    from .exploration import audit_export

    audit_export(s, project_id, kind, format, text, len(rows))
    return Response(
        text,
        media_type="application/json" if format == "json" else "text/plain",
        headers={"Content-Disposition": f'attachment; filename="sih-{kind}.{format}"'},
    )


@app.get("/api/backup")
def backup():
    from .db import engine

    if engine.dialect.name != "sqlite":
        raise HTTPException(409, "Use pg_dump plus the data directory for PostgreSQL backups")
    tmp = Path(tempfile.mkdtemp(prefix="sih-backup-"))
    try:
        db = tmp / "sih.db"
        with sqlite3.connect(engine.url.database) as source, sqlite3.connect(db) as target:
            source.backup(target)
        output = tmp / "sih-backup.tar.gz"
        with tarfile.open(output, mode="w:gz") as archive:
            archive.add(db, arcname="sih.db")
            for name in (
                "raw",
                "accession-cache",
                "references",
                "runs",
                "alignments",
                "tool-cache",
                "interactive-searches",
            ):
                if (DATA / name).exists():
                    archive.add(DATA / name, arcname=name)
        return FileResponse(
            output,
            media_type="application/gzip",
            filename="sih-backup.tar.gz",
            background=BackgroundTask(shutil.rmtree, tmp),
        )
    except Exception:
        shutil.rmtree(tmp, ignore_errors=True)
        raise


class MetadataBody(BaseModel):
    text: str
    source: str


@app.post("/api/projects/{project_id}/metadata")
def metadata_import(project_id: int, body: MetadataBody, s: DBSession = Depends(get_session)):
    from .metadata import import_metadata

    required(s, Project, project_id)
    return import_metadata(s, project_id, body.text, body.source)


@app.get("/api/genomes/{genome_id}/metadata")
def metadata_view(genome_id: int, s: DBSession = Depends(get_session)):
    from .models import ExternalMetadata

    required(s, Genome, genome_id)
    return [
        serialize(m)
        for m in s.scalars(select(ExternalMetadata).where(ExternalMetadata.genome_id == genome_id))
    ]


app.include_router(exploration_router)

DIST = Path(os.environ.get("SIH_FRONTEND_DIR", ROOT / "frontend" / "dist"))
if DIST.exists():
    app.mount("/", StaticFiles(directory=DIST, html=True), name="frontend")

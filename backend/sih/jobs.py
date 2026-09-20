import json
import logging
import time

from sqlalchemy import select, update

from .analysis.pipeline import Paused, Pipeline
from .config import DATA, load_config, thresholds
from .db import Session
from .ingest import sha256
from .models import AnalysisRun, DatabaseVersion, Genome, Job, JobItem, Project, now
from .retrieval import Retriever
from .settings import api_key, get_settings

log = logging.getLogger("sih.worker")


def enqueue(
    session,
    project_id: int,
    kind: str,
    ids: list[int] | None = None,
    limit: int = 20,
    all_remaining: bool = False,
    retry: bool = False,
    sensitivity: int | None = None,
):
    if kind not in ("fetch", "analyze"):
        raise ValueError("Job kind must be fetch or analyze")
    settings = get_settings(session)
    query = select(Genome).where(Genome.project_id == project_id)
    if ids:
        query = query.where(Genome.id.in_(ids))
    elif kind == "fetch":
        query = query.where(Genome.fetch_status.in_(["NOT FETCHED", "FAILED"] if retry else ["NOT FETCHED"]))
    else:
        query = query.where(Genome.analysis_status.in_(["NOT RUN", "FAILED"] if retry else ["NOT RUN"]))
    if kind == "analyze":
        query = query.where(Genome.fetch_status == "FETCHED")
    busy = (
        select(JobItem.genome_id)
        .join(Job, Job.id == JobItem.job_id)
        .where(
            Job.project_id == project_id, Job.kind == kind, Job.status.in_(["QUEUED", "RUNNING", "PAUSED"])
        )
    )
    query = query.where(Genome.id.not_in(busy)).order_by(Genome.id)
    if not all_remaining and not ids:
        query = query.limit(limit)
    genomes = list(session.scalars(query))
    if not genomes:
        raise ValueError("No eligible genomes; fetch records first, select genomes, or retry failed work")
    parameters = settings.model_dump()
    if sensitivity is not None:
        parameters["sensitivity"] = sensitivity
    job = Job(project_id=project_id, kind=kind, parameters=parameters, total=len(genomes))
    session.add(job)
    session.flush()
    session.add_all(JobItem(job_id=job.id, genome_id=g.id) for g in genomes)
    session.commit()
    return job


def recover(session):
    # Single worker lock acquired before this recovery; never steals from a live worker.
    for job in session.scalars(select(Job).where(Job.status == "RUNNING")):
        job.status = "QUEUED"
        job.error = "Worker interrupted; durable items recovered"
        for item in session.scalars(
            select(JobItem).where(JobItem.job_id == job.id, JobItem.status == "RUNNING")
        ):
            item.status = "QUEUED"
        for run in session.scalars(
            select(AnalysisRun).where(AnalysisRun.job_id == job.id, AnalysisRun.status == "RUNNING")
        ):
            run.status = "INTERRUPTED"
    session.commit()


def paused(project_id):
    with Session() as session:
        return session.get(Project, project_id).paused


def execute_job(job_id):
    with Session() as session:
        job = session.get(Job, job_id)
        if paused(job.project_id):
            job.status = "PAUSED"
            session.commit()
            return
        job.status = "RUNNING"
        job.updated_at = now()
        session.commit()
        items = list(
            session.scalars(select(JobItem).where(JobItem.job_id == job.id, JobItem.status != "COMPLETED"))
        )
        try:
            if job.kind == "fetch":
                retriever = Retriever(job.parameters.get("ncbi_email", ""), api_key())
                batch_size = job.parameters.get("batch_size", 20)
                for offset in range(0, len(items), batch_size):
                    if paused(job.project_id):
                        raise Paused("Paused between retrieval batches")
                    batch = items[offset : offset + batch_size]
                    genomes = [session.get(Genome, i.genome_id) for i in batch]
                    for item, genome in zip(batch, genomes):
                        item.status = "RUNNING"
                        genome.fetch_status = "FETCHING"
                    session.commit()
                    retriever.fetch(session, genomes, job.parameters.get("prefer_refseq", True))
                    for item, genome in zip(batch, genomes):
                        item.status = "COMPLETED" if genome.fetch_status == "FETCHED" else "FAILED"
                        item.error = genome.error
                    job.progress = offset + len(batch)
                    job.updated_at = now()
                    session.commit()
            else:
                selected = [i.genome_id for i in items]
                for i in items:
                    i.status = "RUNNING"
                    session.get(Genome, i.genome_id).analysis_status = "ANALYZING"
                session.commit()
                cfg = dict(job.parameters)
                cfg["scoring"] = load_config("scoring")
                cfg["generation"] = thresholds(cfg["sensitivity"])
                cfg["threshold_overrides"] = {
                    k: cfg[k] for k in ("min_orf_aa", "max_pair_distance") if cfg.get(k) is not None
                }
                genomes = list(
                    session.scalars(
                        select(Genome).where(
                            Genome.project_id == job.project_id, Genome.fetch_status == "FETCHED"
                        )
                    )
                )
                databases = list(
                    session.scalars(select(DatabaseVersion).where(DatabaseVersion.active.is_(True)))
                )
                snapshot = dict(
                    parameters=cfg,
                    selected=selected,
                    genomes=[(g.id, g.checksum) for g in genomes],
                    databases=[(d.id, d.checksum) for d in databases],
                )
                fingerprint = sha256(json.dumps(snapshot, sort_keys=True))
                run = AnalysisRun(
                    project_id=job.project_id,
                    job_id=job.id,
                    sensitivity=cfg["sensitivity"],
                    configuration=cfg,
                    fingerprint=fingerprint,
                )
                session.add(run)
                session.commit()
                root = DATA / "runs" / str(run.id)
                root.mkdir(parents=True, exist_ok=True)
                (root / "parameters.json").write_text(json.dumps(snapshot, indent=2))
                Pipeline(session, run, selected, lambda: paused(job.project_id)).run_all()
                for item in items:
                    item.status = "COMPLETED"
                    session.get(Genome, item.genome_id).analysis_status = "ANALYZED"
                job.progress = len(items)
            failed = session.scalar(
                select(JobItem.genome_id).where(JobItem.job_id == job.id, JobItem.status == "FAILED")
            )
            job.status = "COMPLETED WITH ERRORS" if failed else "COMPLETED"
        except Paused as exc:
            session.rollback()
            job = session.get(Job, job_id)
            job.status = "PAUSED"
            job.error = str(exc)
            for run in session.scalars(
                select(AnalysisRun).where(AnalysisRun.job_id == job.id, AnalysisRun.status == "RUNNING")
            ):
                run.status = "INTERRUPTED"
        except Exception as exc:
            session.rollback()
            job = session.get(Job, job_id)
            job.status = "FAILED"
            job.error = str(exc)
            log.error(
                json.dumps(dict(event="job_failed", job_id=job_id, type=type(exc).__name__, error=str(exc)))
            )
            for item in session.scalars(
                select(JobItem).where(JobItem.job_id == job.id, JobItem.status != "COMPLETED")
            ):
                item.status = "FAILED"
                item.error = str(exc)
                genome = session.get(Genome, item.genome_id)
                if job.kind == "analyze":
                    genome.analysis_status = "FAILED"
                else:
                    genome.fetch_status = "FAILED"
            for run in session.scalars(
                select(AnalysisRun).where(AnalysisRun.job_id == job.id, AnalysisRun.status == "RUNNING")
            ):
                run.status = "FAILED"
        job.updated_at = now()
        session.commit()


def worker(once=False):
    import fcntl

    DATA.mkdir(parents=True, exist_ok=True)
    with (DATA / "worker.lock").open("w") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise RuntimeError(
                "A worker already owns this data directory; run one worker per deployment"
            ) from None
        with Session() as session:
            recover(session)
        while True:
            with Session() as session:
                job = session.scalar(
                    select(Job)
                    .join(Project)
                    .where(Job.status == "QUEUED", Project.paused.is_(False))
                    .order_by(Job.id)
                    .limit(1)
                )
                jid = job.id if job else None
            if jid:
                execute_job(jid)
            if once:
                return
            if not jid:
                time.sleep(1)


def set_paused(session, project_id: int, value: bool):
    project = session.get(Project, project_id)
    project.paused = value
    if not value:
        session.execute(
            update(Job).where(Job.project_id == project_id, Job.status == "PAUSED").values(status="QUEUED")
        )
    session.commit()

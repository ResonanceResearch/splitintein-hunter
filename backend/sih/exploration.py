"""Queryable dataset exploration and explicit, bounded interactive analyses."""

import hashlib
import uuid
from collections import defaultdict

from fastapi import APIRouter, Depends, HTTPException, Query
from pydantic import BaseModel, Field
from sqlalchemy import func, select
from sqlalchemy.orm import Session

from .analysis.tools import Unavailable, cached_mmseqs_search, fasta, parse_mmseqs
from .config import DATA
from .db import get_session
from .models import (
    Allele,
    Candidate,
    CandidateFragment,
    ExportRecord,
    FamilyObservation,
    FragmentFamily,
    FragmentMembership,
    Genome,
    Protein,
    SiteAssignment,
)
from .reports import serialize
from .review import propose_reference
from .settings import get_settings

router = APIRouter(prefix="/api")


class ReferenceChoice(BaseModel):
    reference_id: int


@router.post("/candidates/{candidate_id}/reference-proposal")
def reference_proposal(candidate_id: int, body: ReferenceChoice, s: Session = Depends(get_session)):
    return propose_reference(s, candidate_id, body.reference_id)


@router.get("/families/{family_id}/architectures")
def architectures(
    family_id: int,
    offset: int = Query(0, ge=0),
    limit: int = Query(100, ge=1, le=200),
    s: Session = Depends(get_session),
):
    q = select(FamilyObservation).where(FamilyObservation.family_id == family_id)
    return dict(
        total=s.scalar(select(func.count()).select_from(q.subquery())),
        items=[serialize(x) for x in s.scalars(q.order_by(FamilyObservation.id).offset(offset).limit(limit))],
    )


@router.get("/projects/{project_id}/fragment-network")
def fragment_network(project_id: int, s: Session = Depends(get_session)):
    rows = s.execute(
        select(Candidate, CandidateFragment, FragmentFamily)
        .join(CandidateFragment, CandidateFragment.candidate_id == Candidate.id)
        .join(FragmentMembership, FragmentMembership.fragment_id == CandidateFragment.id)
        .join(FragmentFamily, FragmentFamily.id == FragmentMembership.family_id)
        .where(Candidate.project_id == project_id, Candidate.latest.is_(True))
    ).all()
    by_candidate = defaultdict(dict)
    candidates = {}
    nodes = {}
    for c, f, family in rows:
        candidates[c.id] = c
        by_candidate[c.id][f.kind] = family.name
        nodes[family.name] = dict(name=family.name, kind=family.kind, method=family.method)
    edges = {}
    for cid, kinds in by_candidate.items():
        if not all(k in kinds for k in ("IntN", "IntC")):
            continue
        c = candidates[cid]
        key = (kinds["IntN"], kinds["IntC"])
        edge = edges.setdefault(
            key,
            dict(
                intn=key[0],
                intc=key[1],
                candidate_ids=[],
                genome_ids=set(),
                host_families=set(),
                sites=set(),
                minimum_distance=c.distance,
                maximum_distance=c.distance,
            ),
        )
        edge["candidate_ids"].append(cid)
        edge["genome_ids"].add(c.genome_id)
        edge["host_families"].add(c.family)
        site = s.get(SiteAssignment, cid)
        edge["sites"].add(
            f"{site.canonical_protein_id}:{site.position}" if site else f"{c.reference_id}:{c.breakpoint}"
        )
        edge["minimum_distance"] = min(edge["minimum_distance"], c.distance)
        edge["maximum_distance"] = max(edge["maximum_distance"], c.distance)
    return dict(
        nodes=list(nodes.values()),
        edges=[{k: sorted(v) if isinstance(v, set) else v for k, v in e.items()} for e in edges.values()],
    )


@router.get("/projects/{project_id}/site-catalog")
def site_catalog(project_id: int, s: Session = Depends(get_session)):
    groups = {}
    for c, site in s.execute(
        select(Candidate, SiteAssignment)
        .join(SiteAssignment)
        .where(Candidate.project_id == project_id, Candidate.latest.is_(True))
    ):
        key = (site.canonical_protein_id, site.position)
        entry = groups.setdefault(
            key,
            dict(
                family=c.family,
                reference_id=key[0],
                position=key[1],
                context=site.context,
                candidate_ids=[],
                empty_proteins=set(),
                contiguous_proteins=set(),
                split_genomes=set(),
                distinct_genome_sequences=0,
            ),
        )
        entry["candidate_ids"].append(c.id)
        entry["split_genomes"].add(c.genome_id)
        entry["distinct_genome_sequences"] = max(
            entry["distinct_genome_sequences"], site.independent_sequence_groups
        )
        for a in s.scalars(select(Allele).where(Allele.candidate_id == c.id)):
            entry["empty_proteins" if a.state == "putative_empty" else "contiguous_proteins"].add(
                a.protein_id
            )
    return [{k: sorted(v) if isinstance(v, set) else v for k, v in x.items()} for x in groups.values()]


class SimilarityQuery(BaseModel):
    sequence: str = Field(min_length=10, max_length=10000, pattern=r"^[A-Za-z*\s]+$")
    max_evalue: float = Field(default=1e-5, gt=0, le=10)


@router.post("/projects/{project_id}/similarity-search")
def similarity_search(project_id: int, body: SimilarityQuery, s: Session = Depends(get_session)):
    proteins = list(
        s.scalars(
            select(Protein)
            .join(Genome)
            .where(Genome.project_id == project_id, Protein.source == "ANNOTATED CDS")
        )
    )
    if not proteins:
        raise ValueError("No annotated proteins in this project")
    seq = "".join(body.sequence.split()).upper()
    directory = DATA / "interactive-searches" / str(uuid.uuid4())
    directory.mkdir(parents=True)
    query, target = directory / "query.fasta", directory / "target.fasta"
    fasta(query, [("query", seq)])
    fasta(target, [(p.id, p.sequence) for p in proteins])
    cfg = get_settings(s)
    try:
        path, version = cached_mmseqs_search(
            query, target, directory, body.max_evalue, cfg.threads, cfg.memory
        )
    except Unavailable as exc:
        raise HTTPException(409, str(exc)) from None
    by_id = {p.id: p for p in proteins}
    matches = [r | dict(protein=serialize(by_id[int(r["target"])])) for r in parse_mmseqs(path)]
    matches.sort(key=lambda r: r["evalue"])
    return dict(
        total=len(matches),
        items=matches[:200],
        software_version=version,
        raw_path=str(path),
        explanation="MMseqs2 local protein similarity; top 200 reported matches. Not an intein classification.",
    )


@router.get("/projects/{project_id}/distributions")
def distributions(project_id: int, s: Session = Depends(get_session)):
    cs = list(
        s.scalars(select(Candidate).where(Candidate.project_id == project_id, Candidate.latest.is_(True)))
    )
    by_score = defaultdict(int)
    by_family = defaultdict(int)
    by_host = defaultdict(int)
    for c in cs:
        by_score[min(90, int(c.score) // 10 * 10)] += 1
        by_family[c.family] += 1
        by_host[s.get(Genome, c.genome_id).host or "Unknown"] += 1
    return dict(
        score=[dict(minimum=k, maximum=min(100, k + 10), count=v) for k, v in sorted(by_score.items())],
        family=[dict(label=k, count=v) for k, v in sorted(by_family.items(), key=lambda x: -x[1])[:50]],
        host=[dict(label=k, count=v) for k, v in sorted(by_host.items(), key=lambda x: -x[1])[:50]],
    )


def audit_export(s, project_id, kind, format, data, count, candidate_id=None):
    raw = data if isinstance(data, bytes) else data.encode()
    s.add(
        ExportRecord(
            project_id=project_id,
            candidate_id=candidate_id,
            kind=kind,
            format=format,
            checksum=hashlib.sha256(raw).hexdigest(),
            count=count,
        )
    )
    s.commit()

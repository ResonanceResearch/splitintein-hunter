"""Append-only manual interpretation. Computational candidates/hits remain immutable."""

from types import SimpleNamespace

from sqlalchemy import select

from .analysis.reconstruction import coherent_pair, local_match, refine_overlap
from .analysis.scoring import classify, score_evidence
from .config import thresholds
from .models import (
    AnalysisRun,
    Candidate,
    EvidenceItem,
    EvidenceReview,
    Genome,
    Protein,
    ReviewBoundary,
    UserReview,
)


def propose_reference(session, candidate_id: int, reference_id: int):
    c = session.get(Candidate, candidate_id)
    ref = session.get(Protein, reference_id)
    if not c or not ref or session.get(Genome, ref.genome_id).project_id != c.project_id:
        raise ValueError("Candidate and comparator must belong to the same project")
    a, b = (session.get(Protein, pid) for pid in (c.protein_a_id, c.protein_b_id))
    if max(len(a.sequence), len(b.sequence)) * len(ref.sequence) > 25_000_000:
        raise ValueError("Interactive realignment exceeds 25 million cells; use an indexed analysis job")
    ha, hb = local_match(a.sequence, ref.sequence), local_match(b.sequence, ref.sequence)
    run = session.get(AnalysisRun, c.run_id)
    if not ha or not hb:
        return dict(coherent=False, explanation="No complementary local alignments", fragments=[])
    coherent, coverage, gap = coherent_pair(ha, hb, thresholds(run.sensitivity))
    ha, hb = refine_overlap(ha, hb)
    return dict(
        coherent=coherent,
        coverage=coverage,
        reference_gap=gap,
        reference_id=ref.id,
        breakpoint=ha.target_end,
        method="Biopython local BLOSUM62 alignment + joint breakpoint refinement",
        alignments=[vars(ha), vars(hb)],
        fragments=[
            dict(protein_id=a.id, kind="IntN", start=ha.query_end, end=len(a.sequence)),
            dict(protein_id=b.id, kind="IntC", start=0, end=hb.query_start),
        ],
    )


def save_interpretation(
    session, candidate_id: int, label: str, note: str, reviewer: str, interpretation: dict
):
    c = session.get(Candidate, candidate_id)
    if not c:
        raise ValueError("Candidate not found")
    boundaries = interpretation.get("boundaries", [])
    invalid = interpretation.get("invalid_evidence_ids", [])
    if not isinstance(boundaries, list) or not isinstance(invalid, list):
        raise ValueError("boundaries and invalid_evidence_ids must be arrays")
    allowed = {c.protein_a_id, c.protein_b_id}
    validated = []
    seen = set()
    for b in boundaries:
        if (
            not isinstance(b, dict)
            or b.get("protein_id") not in allowed
            or b.get("kind") not in ("IntN", "IntC")
        ):
            raise ValueError("Boundaries require a candidate protein_id and IntN/IntC kind")
        if b["kind"] in seen:
            raise ValueError("Supply at most one boundary per fragment kind")
        seen.add(b["kind"])
        if b["protein_id"] != (c.protein_a_id if b["kind"] == "IntN" else c.protein_b_id):
            raise ValueError("IntN and IntC must remain associated with the corresponding candidate half")
        p = session.get(Protein, b["protein_id"])
        start, end = b.get("start"), b.get("end")
        if type(start) is not int or type(end) is not int or not 0 <= start <= end <= len(p.sequence):
            raise ValueError("Boundary coordinates must be zero-based, half-open and inside the protein")
        validated.append(
            dict(protein_id=p.id, kind=b["kind"], start=start, end=end, sequence=p.sequence[start:end])
        )
    items = list(
        session.scalars(
            select(EvidenceItem).where(EvidenceItem.candidate_id == c.id).order_by(EvidenceItem.id)
        )
    )
    if any(type(i) is not int or i not in {e.id for e in items} for i in invalid):
        raise ValueError("Invalid evidence IDs must belong to this candidate")
    config = session.get(AnalysisRun, c.run_id).configuration["scoring"]
    kept = [
        SimpleNamespace(**{k: getattr(e, k) for k in ("code", "group", "value", "polarity")})
        for e in items
        if e.id not in invalid
    ]
    score, _ = score_evidence(kept, config)
    result = dict(
        interpretation,
        review_score=score,
        review_classification=classify(kept, score, config),
        scoring_note="Only excluded evidence changes this review score. Manual boundaries are not automatically assigned new homology significance.",
    )
    if result.get("reference_id"):
        result["reference_proposal"] = propose_reference(session, c.id, int(result["reference_id"]))
    review = UserReview(candidate_id=c.id, label=label, note=note, reviewer=reviewer, interpretation=result)
    session.add(review)
    session.flush()
    for b in validated:
        session.add(ReviewBoundary(review_id=review.id, **b))
    for e in items:
        session.add(
            EvidenceReview(
                review_id=review.id,
                evidence_id=e.id,
                valid=e.id not in invalid,
                reason=note if e.id in invalid else "Retained in manual interpretation",
            )
        )
    session.commit()
    return review

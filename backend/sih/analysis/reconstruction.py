"""Complementary local alignments to the same protein, independent of gene annotation names."""

from dataclasses import dataclass

from Bio import Align
from Bio.Align import substitution_matrices


@dataclass
class LocalMatch:
    query_start: int
    query_end: int
    target_start: int
    target_end: int
    target_length: int
    identity: float
    query_alignment: str
    target_alignment: str
    score: float


def local_match(query: str, target: str) -> LocalMatch | None:
    if not query or not target:
        return None
    aligner = Align.PairwiseAligner(mode="local")
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -11
    aligner.extend_gap_score = -1

    def safe(s):
        return "".join(c if c in "ARNDCQEGHILKMFPSTWYVBZX*" else "X" for c in s)

    alignments = aligner.align(safe(query), safe(target))
    try:
        a = next(iter(alignments))
    except StopIteration:
        return None
    qa, ta = a[0], a[1]
    identical = sum(x == y for x, y in zip(qa, ta) if x != "-" and y != "-")
    paired = sum(x != "-" and y != "-" for x, y in zip(qa, ta))
    if not paired:
        return None
    return LocalMatch(
        int(a.coordinates[0, 0]),
        int(a.coordinates[0, -1]),
        int(a.coordinates[1, 0]),
        int(a.coordinates[1, -1]),
        len(target),
        identical / paired,
        qa,
        ta,
        a.score,
    )


def coherent_pair(a, b, params: dict) -> tuple[bool, float, int]:
    length = a.target_length
    if not length or a.target_start >= b.target_start:
        return False, 0, 0
    gap = b.target_start - a.target_end
    union = (a.target_end - a.target_start) + (b.target_end - b.target_start) - max(0, -gap)
    coverage = union / length
    # Each fragment must contribute a meaningful distinct segment; complete-protein pairs are decoys.
    valid = (
        coverage >= params["min_reconstruction_coverage"]
        and abs(gap) <= params["max_reference_gap"]
        and a.target_start / length <= 0.15
        and b.target_end / length >= 0.85
        and (a.target_end - a.target_start) / length < 0.90
        and (b.target_end - b.target_start) / length < 0.90
        and min(a.target_end - a.target_start, b.target_end - b.target_start) >= 20
    )
    return valid, min(1, coverage), gap


def refine_overlap(a, b):
    """Resolve competing alignment columns at an overlapping breakpoint.

    Chooses the reference partition maximizing identity-weighted column support across both
    fragments. Does not invent residues or alter the original alignments. Returned intervals
    are a separate, reproducible boundary interpretation.
    """
    if b.target_start >= a.target_end or a.target_end - b.target_start > 60:
        return a, b
    from copy import copy

    def columns(hit):
        pos = hit.target_start
        out = []
        for q, t in zip(hit.query_alignment, hit.target_alignment):
            out.append((pos, q, t, 3 if q == t and q != "-" else -2))
            pos += t != "-"
        return out

    ac, bc = columns(a), columns(b)
    if not ac or not bc:
        return a, b
    candidates = range(b.target_start, a.target_end + 1)
    boundary = max(
        candidates, key=lambda j: sum(x[3] for x in ac if x[0] < j) + sum(x[3] for x in bc if x[0] >= j)
    )
    aa, bb = copy(a), copy(b)
    keep_a = [x for x in ac if x[0] < boundary]
    keep_b = [x for x in bc if x[0] >= boundary]
    if not keep_a or not keep_b:
        return a, b
    aa.query_alignment = "".join(x[1] for x in keep_a)
    aa.target_alignment = "".join(x[2] for x in keep_a)
    aa.query_end = a.query_start + len(aa.query_alignment.replace("-", ""))
    aa.target_end = boundary
    bb.query_alignment = "".join(x[1] for x in keep_b)
    bb.target_alignment = "".join(x[2] for x in keep_b)
    bb.query_start = b.query_end - len(bb.query_alignment.replace("-", ""))
    bb.target_start = boundary
    for hit in (aa, bb):
        paired = [(q, t) for q, t in zip(hit.query_alignment, hit.target_alignment) if q != "-" and t != "-"]
        hit.identity = sum(q == t for q, t in paired) / len(paired) if paired else 0
    return aa, bb

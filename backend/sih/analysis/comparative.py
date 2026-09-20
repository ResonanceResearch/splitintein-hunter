"""Alignment-coordinate operations shared by allele, family and site analyses.

Coordinates are zero-based, half-open. Junctions are boundaries between residues.
No position is transferred through an insertion or deletion at that boundary.
"""

from dataclasses import dataclass


@dataclass(frozen=True)
class Insertion:
    query_start: int
    query_end: int
    reference_position: int


def insertions(hit):
    q, t = hit.query_start, hit.target_start
    start = None
    out = []
    for a, b in zip(hit.query_alignment + "!", hit.target_alignment + "!"):
        if b == "-" and a != "-":
            if start is None:
                start = q
        elif start is not None:
            out.append(Insertion(start, q, t))
            start = None
        q += a != "-"
        t += b != "-"
    return out


def map_boundary(hit, query_position: int):
    """Transfer a boundary only when both immediately adjacent residues align."""
    q, t = hit.query_start, hit.target_start
    left = right = None
    for a, b in zip(hit.query_alignment, hit.target_alignment):
        if a != "-" and b != "-":
            if q == query_position - 1:
                left = t
            if q == query_position:
                right = t
        q += a != "-"
        t += b != "-"
    return right if left is not None and right == left + 1 else None


def allele_at_site(hit, reference_position: int, flank: int = 12):
    """Classify observed alignment at a site; returned position is in the query.

    Target is the uninterrupted host comparator. Require both flanks, not merely
    overlap with the general protein family. A long insertion alone is not an intein.
    """
    if hit.target_start > reference_position - flank or hit.target_end < reference_position + flank:
        return None
    ins = [i for i in insertions(hit) if abs(i.reference_position - reference_position) <= 3]
    if ins:
        return ("insertion", max(ins, key=lambda i: i.query_end - i.query_start))
    # Reverse the alignment to map the reference junction back to its homolog.
    from types import SimpleNamespace

    reverse = SimpleNamespace(
        query_start=hit.target_start,
        target_start=hit.query_start,
        query_alignment=hit.target_alignment,
        target_alignment=hit.query_alignment,
    )
    pos = map_boundary(reverse, reference_position)
    if pos is None:
        return None
    return ("empty", pos)

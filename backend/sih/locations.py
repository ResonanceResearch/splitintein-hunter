"""Display segments from preserved Biopython location strings."""

import re


def segments(protein):
    parts = [(int(a), int(b)) for a, b in re.findall(r"\[<?(\d+):>?(\d+)\]", protein.location)]
    return parts or [(protein.start, protein.end)]


def intersects(protein, start, end):
    return any(a < end and b > start for a, b in segments(protein))

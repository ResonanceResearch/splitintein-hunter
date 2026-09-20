"""Bounded comparative nucleotide alignments; indel warnings are not error correction.

A single short indel is flagged only with strong aligned flanks and no large
insertion. Stops in a long split-intein locus are not interpreted as pseudogenes.
"""

from dataclasses import asdict, dataclass, field

import Bio
from Bio.Align import PairwiseAligner
from Bio.Seq import Seq


@dataclass
class DNAResult:
    status: str = "COMPLETED"
    conclusion: str = "UNRESOLVED"
    identity: float | None = None
    coverage: float | None = None
    short_indels: int = 0
    internal_stops: int = 0
    query_alignment: str = ""
    target_alignment: str = ""
    explanation: str = ""
    events: list[dict] = field(default_factory=list)


PARAMETERS = dict(
    mode="global",
    match_score=2,
    mismatch_score=-3,
    open_gap_score=-8,
    extend_gap_score=-0.3,
    max_cells=25_000_000,
    minimum_identity=0.8,
    minimum_coverage=0.85,
    minimum_flank=30,
)


def compare_dna(query: str, target: str, table: int = 11) -> DNAResult:
    r = DNAResult()
    if not query or not target or len(query) * len(target) > PARAMETERS["max_cells"]:
        r.status = "NOT RUN"
        r.explanation = (
            "Empty sequence or bounded alignment cell limit exceeded; no negative evidence inferred."
        )
        return r
    aligner = PairwiseAligner(
        **{
            k: PARAMETERS[k]
            for k in ("mode", "match_score", "mismatch_score", "open_gap_score", "extend_gap_score")
        }
    )
    a = next(iter(aligner.align(query.upper(), target.upper())))
    qa, ta = str(a[0]), str(a[1])
    r.query_alignment, r.target_alignment = qa, ta
    pairs = [(q, t) for q, t in zip(qa, ta) if q != "-" and t != "-"]
    r.identity = sum(q == t and q in "ACGT" for q, t in pairs) / max(1, len(pairs))
    r.coverage = len(pairs) / len(target)
    qpos = tpos = 0
    i = 0
    while i < len(qa):
        if qa[i] != "-" and ta[i] != "-":
            qpos += 1
            tpos += 1
            i += 1
            continue
        start, qs, ts = i, qpos, tpos
        kind = "query_deletion" if qa[i] == "-" else "query_insertion"
        while i < len(qa) and (qa[i] == "-" if kind == "query_deletion" else ta[i] == "-"):
            qpos += qa[i] != "-"
            tpos += ta[i] != "-"
            i += 1
        flank = PARAMETERS["minimum_flank"]
        left = list(zip(qa[max(0, start - flank) : start], ta[max(0, start - flank) : start]))
        right = list(zip(qa[i : i + flank], ta[i : i + flank]))
        anchored = all(
            len(f) == flank and sum(x == y and x in "ACGT" for x, y in f) / flank >= 0.9
            for f in (left, right)
        )
        r.events.append(
            dict(
                kind=kind,
                query_start=qs,
                query_end=qpos,
                target_start=ts,
                target_end=tpos,
                length=i - start,
                strong_flanks=anchored,
                alignment_start=start,
                alignment_end=i,
            )
        )
    internal = [
        e
        for e in r.events
        if e["query_start"] > 0
        and e["target_start"] > 0
        and e["query_end"] < len(query)
        and e["target_end"] < len(target)
    ]
    r.short_indels = sum(e["length"] in (1, 2) and e["strong_flanks"] for e in internal)
    translated = str(Seq(query[: len(query) // 3 * 3]).translate(table=table))
    r.internal_stops = translated.rstrip("*").count("*")
    supported = r.identity >= PARAMETERS["minimum_identity"] and r.coverage >= PARAMETERS["minimum_coverage"]
    if supported and len(internal) == 1 and r.short_indels == 1:
        e = internal[0]
        # Simulate only the observed gap, never write a changed genome/CDS.
        corrected = (
            query[: e["query_start"]] + target[e["target_start"] : e["target_end"]] + query[e["query_end"] :]
        )
        aa = str(Seq(corrected[: len(corrected) // 3 * 3]).translate(table=table))
        if "*" not in aa.rstrip("*"):
            r.conclusion = "SINGLE_INDEL_RESTORES_OPEN_READING_FRAME"
            r.explanation = "One aligned 1–2 nt indel with ≥90% identity in both 30 nt flanks can be corrected in silico to remove internal stops. Sequencing error, biological frameshifting and annotation error remain alternatives; original DNA is unchanged."
        else:
            r.conclusion = "SHORT_INDEL_WITH_REMAINING_STOPS"
            r.explanation = "A short indel has strong flank support, but gap correction alone does not restore an uninterrupted reading frame."
    elif supported and not internal and r.internal_stops:
        r.conclusion = "ALIGNED_INTERNAL_STOP"
        r.explanation = "The aligned locus contains an internal stop without an internal indel; gene decay, annotation error and programmed readthrough/bypass require further evidence."
    elif any(e["length"] >= 30 for e in internal):
        r.conclusion = "LARGE_INSERTION_OR_DELETION"
        r.explanation = "A large alignment gap is inconsistent with a simple single-indel explanation. It does not distinguish an intein, intron, HEG or unrelated sequence."
    else:
        r.conclusion = "NO_SIMPLE_INDEL_IDENTIFIED" if supported else "INSUFFICIENT_NUCLEOTIDE_CONSERVATION"
        r.explanation = "No strongly anchored simple indel was identified under the recorded thresholds. This is not exclusion of sequencing error, introns, programmed frameshifting or bypass."
    return r


def provenance(result: DNAResult):
    return dict(result=asdict(result), parameters=PARAMETERS, software="Biopython", version=Bio.__version__)

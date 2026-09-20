import csv
import html
import io
import json

from sqlalchemy import select

from .locations import intersects, segments
from .models import (
    AdvancedResult,
    Allele,
    AnalysisRun,
    Candidate,
    CandidateFragment,
    DatabaseVersion,
    EvidenceItem,
    FragmentFamily,
    FragmentMembership,
    Genome,
    Hit,
    NucleotideComparison,
    Protein,
    ReviewBoundary,
    SiteAssignment,
    Stage,
    UserReview,
)


def serialize(obj):
    row = {column.name: getattr(obj, column.name) for column in obj.__table__.columns}
    if isinstance(obj, Protein):
        row["segments"] = [dict(start=a, end=b) for a, b in segments(obj)]
    return row


def candidate_detail(session, candidate_id: int):
    c = session.get(Candidate, candidate_id)
    if not c:
        raise ValueError("Candidate not found")
    genome = session.get(Genome, c.genome_id)
    proteins = [session.get(Protein, pid) for pid in (c.protein_a_id, c.protein_b_id, c.reference_id)]
    items = list(
        session.scalars(
            select(EvidenceItem).where(EvidenceItem.candidate_id == c.id).order_by(EvidenceItem.id)
        )
    )
    alleles = list(session.scalars(select(Allele).where(Allele.candidate_id == c.id)))
    lo, hi = min(p.start for p in proteins[:2]), max(p.end for p in proteins[:2])
    neighborhood = list(
        session.scalars(
            select(Protein)
            .where(
                Protein.genome_id == c.genome_id, Protein.end >= max(0, lo - 3000), Protein.start <= hi + 3000
            )
            .order_by(Protein.start)
        )
    )
    neighborhood = [p for p in neighborhood if intersects(p, max(0, lo - 3000), hi + 3000)]
    run = session.get(AnalysisRun, c.run_id)
    stages = list(session.scalars(select(Stage).where(Stage.run_id == c.run_id).order_by(Stage.number)))
    summary = (
        f"Candidate SIH-{c.id:06d} in {genome.name} is provisionally classified as {c.classification.lower()}. "
        f"Two proteins align to complementary regions of comparator protein {c.reference_id}, "
        f"covering {c.coverage:.1%} of its sequence. The uncalibrated evidence score is {c.score:g}/100. "
    )
    codes = {e.code for e in items}
    if codes & {"complementary_hmm", "complementary_homology"}:
        summary += "Complementary labelled IntN/IntC matches overlap the inferred terminal fragments. "
    else:
        summary += "Complementary intein identity is not established. "
    if any(a.state == "putative_empty" for a in alleles):
        summary += f"{len({a.protein_id for a in alleles if a.state == 'putative_empty'})} uninterrupted homolog(s) are putative empty alleles at this site. "
    if any(a.state == "contiguous_supported" for a in alleles):
        summary += f"{len({a.protein_id for a in alleles if a.state == 'contiguous_supported'})} same-site insertion allele(s) have complete-intein evidence. "
    if codes & {"possible_frameshift", "possible_stop"}:
        summary += "Coding-phase or premature-stop warnings require examination of the DNA. "
    summary += "Computational evidence does not demonstrate protein trans-splicing."
    comparative = []
    for pid in dict.fromkeys([c.reference_id] + [a.protein_id for a in alleles]):
        p = session.get(Protein, pid)
        g = session.get(Genome, p.genome_id)
        neighbors = list(
            session.scalars(
                select(Protein)
                .where(
                    Protein.genome_id == g.id,
                    Protein.end >= max(0, p.start - 3000),
                    Protein.start <= p.end + 3000,
                )
                .order_by(Protein.start)
            )
        )
        neighbors = [x for x in neighbors if intersects(x, max(0, p.start - 3000), p.end + 3000)]
        comparative.append(dict(genome=serialize(g), anchor=p.id, proteins=[serialize(x) for x in neighbors]))
    return dict(
        advanced=[
            serialize(r)
            for r in session.scalars(select(AdvancedResult).where(AdvancedResult.candidate_id == c.id))
        ],
        nucleotide=[
            serialize(n)
            for n in session.scalars(
                select(NucleotideComparison).where(NucleotideComparison.candidate_id == c.id)
            )
        ],
        insertion_site=serialize(session.get(SiteAssignment, c.id))
        if session.get(SiteAssignment, c.id)
        else None,
        fragment_families=[
            serialize(f)
            for f in session.scalars(
                select(FragmentFamily)
                .join(FragmentMembership)
                .join(CandidateFragment)
                .where(CandidateFragment.candidate_id == c.id)
            )
        ],
        manual_boundaries=[
            serialize(b)
            for b in session.scalars(
                select(ReviewBoundary).join(UserReview).where(UserReview.candidate_id == c.id)
            )
        ],
        candidate=serialize(c),
        genome=serialize(genome),
        proteins=[serialize(p) for p in proteins],
        evidence=[serialize(e) for e in items],
        alleles=[serialize(a) for a in alleles],
        fragments=[
            serialize(f)
            for f in session.scalars(select(CandidateFragment).where(CandidateFragment.candidate_id == c.id))
        ],
        hits=[
            serialize(h)
            for h in session.scalars(
                select(Hit).where(Hit.run_id == c.run_id, Hit.protein_id.in_([p.id for p in proteins]))
            )
        ],
        alignments=[serialize(session.get(Hit, h)) for h in (c.hit_a_id, c.hit_b_id)],
        neighborhood=[serialize(p) for p in neighborhood],
        comparators=comparative,
        run=serialize(run),
        stages=[serialize(s) for s in stages],
        reviews=[
            serialize(r)
            for r in session.scalars(
                select(UserReview).where(UserReview.candidate_id == c.id).order_by(UserReview.id.desc())
            )
        ],
        summary=summary,
        unresolved=[
            "Splicing activity and precise intein boundaries require validation.",
            "An aligned indel cannot by itself distinguish a sequencing error from programmed frameshifting. RNA intron, readthrough and bypass mechanisms require independent evidence.",
        ]
        + [s.name + ": " + s.status for s in stages if s.status != "COMPLETED"],
        databases=[serialize(d) for d in session.scalars(select(DatabaseVersion))],
    )


def report_html(detail: dict):
    e = html.escape
    rows = "".join(
        f"<tr><td>{e(i['polarity'])}</td><td>{e(i['code'])}</td><td>{i['contribution']:+g}</td><td>{e(i['explanation'])}</td></tr>"
        for i in detail["evidence"]
    )
    unresolved = "".join(f"<li>{e(q)}</li>" for q in detail["unresolved"])
    sequences = "\n".join(f">protein_{p['id']} {p['locus_tag']}\n{p['sequence']}" for p in detail["proteins"])
    alignments = "\n\n".join(
        f"Query {h['query_start'] + 1}–{h['query_end']} / target {h['target_start'] + 1}–{h['target_end']}\n{h['query_alignment']}\n{h['target_alignment']}"
        for h in detail["alignments"]
    )
    return f"""<!doctype html><html><head><meta charset='utf-8'><title>SIH evidence report</title>
    <style>body{{font:15px system-ui;max-width:1000px;margin:40px auto;color:#163a36}}table{{border-collapse:collapse;width:100%}}td,th{{border:1px solid #ccd8d4;padding:8px;text-align:left}}pre{{white-space:pre-wrap;overflow-wrap:anywhere}}@media print{{button{{display:none}}body{{margin:0}}}}</style></head><body>
    <button onclick='window.print()'>Print / save as PDF</button><h1>SIH-{detail["candidate"]["id"]:06d} · evidence report</h1>
    <p>{e(detail["summary"])}</p><h2>Supporting and contradictory evidence</h2><table><thead><tr><th>Direction</th><th>Evidence</th><th>Score</th><th>Interpretation</th></tr></thead><tbody>{rows}</tbody></table>
    <h2>Unresolved questions</h2><ul>{unresolved}</ul><h2>Best comparators</h2><pre>{e(json.dumps(detail["alleles"], indent=2))}</pre>
    <h2>Sequences</h2><pre>{e(sequences)}</pre><h2>Alignments</h2><pre>{e(alignments)}</pre>
    <h2>Comparative nucleotide evidence</h2><pre>{e(json.dumps(detail.get("nucleotide", []), indent=2))}</pre>
    <h2>Database versions</h2><pre>{e(json.dumps(detail["databases"], indent=2))}</pre>
    <h2>Analysis parameters</h2><pre>{e(json.dumps(detail["run"], indent=2))}</pre>
    <h2>Complete evidence provenance</h2><pre>{e(json.dumps(detail["evidence"], indent=2))}</pre></body></html>"""


def tabular(rows: list[dict], delimiter=","):
    output = io.StringIO()
    if not rows:
        return "id,score,classification\n"
    writer = csv.DictWriter(output, fieldnames=list(rows[0]), delimiter=delimiter)
    writer.writeheader()
    for row in rows:
        # Spreadsheet formula injection defense for imported annotation/name text.
        writer.writerow(
            {
                k: ("'" + v if isinstance(v, str) and v.startswith(("=", "+", "-", "@")) else v)
                for k, v in row.items()
            }
        )
    return output.getvalue()

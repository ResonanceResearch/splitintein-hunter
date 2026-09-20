"""Paginated scientific reports, preserving uncertainty and evidence provenance."""

import io
from xml.sax.saxutils import escape

from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.platypus import LongTable, Paragraph, SimpleDocTemplate, Spacer, TableStyle


def report_pdf(detail):
    output = io.BytesIO()
    styles = getSampleStyleSheet()
    styles.add(ParagraphStyle("SmallEvidence", fontSize=8, leading=11, spaceAfter=5, alignment=TA_LEFT))
    styles["Title"].textColor = colors.HexColor("#20604f")
    styles["Heading2"].textColor = colors.HexColor("#20604f")

    def p(text, style="BodyText"):
        return Paragraph(escape(str(text)).replace("\n", "<br/>"), styles[style])

    c, g = detail["candidate"], detail["genome"]
    story = [
        p("SplitIntein Hunter", "Title"),
        p(f"Candidate SIH-{c['id']:06d} | {g['name']}", "Heading1"),
        p(f"{g['accession_version']} | {c['classification']}"),
        Spacer(1, 12),
        p(
            f"Evidence score {c['score']:.1f}/100 (uncalibrated). A candidate is a computational hypothesis, not a demonstration of protein splicing."
        ),
        p(detail["summary"]),
        p("Reconstruction", "Heading2"),
    ]
    for protein in detail["proteins"]:
        story.append(
            p(
                f"{protein['locus_tag']}: {protein['product']}; genomic {protein['start'] + 1}-{protein['end']}; strand {protein['strand']}; {len(protein['sequence'])} aa. Source: {protein['source']}"
            )
        )
    for f in detail["fragments"]:
        story.append(
            p(
                f"{f['kind']}: protein {f['protein_id']}, residues {f['start'] + 1}-{f['end']}, {len(f['sequence'])} aa (inferred)."
            )
        )
    story.append(p("Evidence and alternative explanations", "Heading2"))
    rows = [
        [
            p("Observation", "SmallEvidence"),
            p("Contribution", "SmallEvidence"),
            p("Interpretation / provenance", "SmallEvidence"),
        ]
    ]
    for e in detail["evidence"]:
        rows.append(
            [
                p(e["code"].replace("_", " "), "SmallEvidence"),
                p(f"{e['contribution']:+.1f}", "SmallEvidence"),
                p(
                    f"{e['explanation']}\n{e['method']} | {e['software']} {e['software_version'].splitlines()[0][:180] if e['software_version'] else ''} | {e['database']} {e['database_version']}",
                    "SmallEvidence",
                ),
            ]
        )
    table = LongTable(rows, colWidths=[115, 65, 315], repeatRows=1, hAlign="LEFT")
    table.setStyle(
        TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e7f0eb")),
                ("VALIGN", (0, 0), (-1, -1), "TOP"),
                ("LINEBELOW", (0, 0), (-1, -1), 0.25, colors.HexColor("#c4d5cd")),
                ("TOPPADDING", (0, 0), (-1, -1), 6),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 6),
            ]
        )
    )
    story.append(table)
    for title, key in [("Nucleotide comparisons", "nucleotide"), ("Optional methods", "advanced")]:
        story.append(p(title, "Heading2"))
        for row in detail.get(key, []):
            story.append(
                p(f"{row.get('conclusion', row.get('module', ''))}: {row['status']}. {row['explanation']}")
            )
        if not detail.get(key):
            story.append(p("No assessment recorded. This is not negative biological evidence."))
    story.append(p("Unresolved questions", "Heading2"))
    story.extend(p(x) for x in detail["unresolved"])
    story.append(p("Manual review history", "Heading2"))
    for r in detail["reviews"]:
        story.append(p(f"{r['created_at']} | {r['reviewer']} | {r['label']}: {r['note']}"))
    if not detail["reviews"]:
        story.append(p("No manual reviews recorded."))
    story.append(p("Run provenance", "Heading2"))
    run = detail["run"]
    story.append(
        p(
            f"Run {run['id']}; {run['created_at']}; sensitivity {run['sensitivity']}; fingerprint {run['fingerprint']}",
            "SmallEvidence",
        )
    )
    story.extend(
        p(f"Stage {st['number']}: {st['name']} - {st['status']}. {st['explanation']}", "SmallEvidence")
        for st in detail["stages"]
    )
    story.append(
        p(
            "The accompanying JSON report retains raw-file paths, complete alignments, parameters and database identifiers. Report coordinates are 1-based inclusive; stored coordinates are 0-based half-open.",
            "SmallEvidence",
        )
    )

    def footer(canvas, doc):
        canvas.setFont("Helvetica", 8)
        canvas.setFillColor(colors.HexColor("#52675e"))
        canvas.drawString(50, 30, f"SplitIntein Hunter | SIH-{c['id']:06d} | research report")
        canvas.drawRightString(545, 30, f"Page {doc.page}")

    SimpleDocTemplate(
        output,
        pagesize=(595, 842),
        leftMargin=50,
        rightMargin=50,
        topMargin=45,
        bottomMargin=50,
        title=f"SIH-{c['id']} evidence report",
        author="SplitIntein Hunter",
    ).build(story, onFirstPage=footer, onLaterPages=footer)
    return output.getvalue()

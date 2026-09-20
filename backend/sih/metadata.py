"""User-supplied metadata enrichment; never conflates external Phams with SIH families."""

import csv
import io

from sqlalchemy import select

from .models import ExternalMetadata, Genome, Protein


def import_metadata(session, project_id: int, text: str, source: str):
    if not source.strip():
        raise ValueError("Metadata source/citation is required")
    text = text.lstrip("\ufeff")
    if not text.strip():
        raise ValueError("Metadata table is empty")
    delimiter = "\t" if "\t" in text.splitlines()[0] else ","
    reader = csv.DictReader(io.StringIO(text), delimiter=delimiter)
    if not reader.fieldnames or "accession" not in reader.fieldnames:
        raise ValueError(
            "Metadata requires an accession column; optional host, cluster, subcluster, locus_tag, official_pham"
        )
    imported = 0
    unmatched = []
    for number, row in enumerate(reader, 2):
        supplied = (row.get("accession") or "").strip()
        accession = supplied.split(".")[0]
        if not accession:
            unmatched.append(number)
            continue
        match = (
            Genome.accession_version == supplied
            if "." in supplied
            else (
                (Genome.genbank == accession)
                | (Genome.refseq == accession)
                | Genome.accession_version.startswith(accession + ".", autoescape=True)
            )
        )
        genomes = list(
            session.scalars(
                select(Genome).where(
                    Genome.project_id == project_id,
                    match,
                )
            )
        )
        if not genomes:
            unmatched.append(number)
            continue
        for genome in genomes:
            for field in ("host", "cluster", "subcluster", "official_pham"):
                value = (row.get(field) or "").strip()
                if not value:
                    continue
                protein_id = None
                if field == "official_pham":
                    protein_id = session.scalar(
                        select(Protein.id).where(
                            Protein.genome_id == genome.id, Protein.locus_tag == row.get("locus_tag", "")
                        )
                    )
                    if protein_id is None:
                        unmatched.append(number)
                        continue
                session.add(
                    ExternalMetadata(
                        genome_id=genome.id, protein_id=protein_id, field=field, value=value, source=source
                    )
                )
                imported += 1
    session.commit()
    return dict(imported=imported, unmatched_lines=sorted(set(unmatched)))

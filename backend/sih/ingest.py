import csv
import hashlib
import io
import re
from dataclasses import asdict, dataclass
from pathlib import Path

from Bio import SeqIO
from sqlalchemy import select
from sqlalchemy.orm import Session

from .config import DATA
from .models import Genome, GenomeSequence, InputRecord, Protein, now

ACCESSION = re.compile(r"^(?:[A-Z]{1,6}_?)\d{5,12}(?:\.\d+)?$")


@dataclass
class InputRow:
    line: int
    raw: str
    supplied_name: str
    genbank: str
    refseq: str
    valid: bool
    warnings: str


def parse_input(text: str) -> list[InputRow]:
    rows = []
    seen = set()
    for number, raw in enumerate(text.lstrip("\ufeff").splitlines(), 1):
        if not raw.strip() or raw.lstrip().startswith("#"):
            continue
        fields = (
            next(csv.reader([raw], delimiter="\t" if "\t" in raw else ","))
            if any(d in raw for d in ("\t", ","))
            else raw.split()
        )
        fields = [x.strip() for x in fields]
        if fields[0].lower() in ("phage", "phage name", "name") and any(
            "accession" in x.lower() or "genbank" in x.lower() for x in fields[1:]
        ):
            continue
        issues = []
        if len(fields) not in (2, 3):
            issues.append("Expected name, GenBank accession, optional RefSeq accession")
        name, gb, rs = (fields + ["", "", ""])[:3]
        if not name:
            issues.append("Missing phage name")
        if not ACCESSION.fullmatch(gb):
            issues.append("Invalid GenBank accession")
        if rs and not ACCESSION.fullmatch(rs):
            issues.append("Invalid RefSeq accession")
        valid = not issues
        if (gb, rs) in seen:
            issues.append("Duplicate accession pair; retained as submitted")
        seen.add((gb, rs))
        rows.append(InputRow(number, raw, name, gb, rs, valid, "; ".join(issues)))
    return rows


def import_input(session: Session, project_id: int, text: str) -> list[InputRow]:
    rows = parse_input(text)
    for row in rows:
        # Exact duplicate re-upload is idempotent.
        existing = session.scalar(
            select(InputRecord).where(InputRecord.project_id == project_id, InputRecord.raw == row.raw)
        )
        if existing:
            continue
        item = InputRecord(project_id=project_id, **asdict(row))
        session.add(item)
        session.flush()
        if row.valid:
            session.add(
                Genome(
                    project_id=project_id,
                    input_id=item.id,
                    name=row.supplied_name,
                    genbank=row.genbank,
                    refseq=row.refseq,
                    warnings=row.warnings,
                )
            )
    session.commit()
    return rows


def sha256(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


def parse_record(
    session: Session, genome: Genome, record, raw_path: Path, used: str, source: str = "NCBI EFetch"
) -> None:
    sequence = str(record.seq).upper()
    if not sequence:
        raise ValueError("Record has no nucleotide sequence")
    # A retrieved immutable version is never destructively reparsed underneath prior evidence.
    if session.scalar(select(Protein.id).where(Protein.genome_id == genome.id).limit(1)):
        if genome.accession_version == record.id:
            genome.fetch_status = "FETCHED"
            return
        raise ValueError("Record changed; import into a new project to preserve prior analysis provenance")
    warnings = [genome.warnings] if genome.warnings else []
    genome.organism = record.annotations.get("organism", record.description)
    normalized = re.sub(r"[^a-z0-9]", "", genome.organism.lower())
    if re.sub(r"[^a-z0-9]", "", genome.name.lower()) not in normalized:
        warnings.append("Supplied phage name does not match the record organism; supplied name retained")
    genome.used_accession = used
    genome.accession_version = record.id
    genome.length = len(sequence)
    genome.taxonomy = "; ".join(record.annotations.get("taxonomy", []))
    genome.topology = record.annotations.get("topology", "unknown")
    genome.molecule = record.annotations.get("molecule_type", "DNA")
    genome.annotation_source = source
    genome.raw_path = str(raw_path)
    genome.checksum = hashlib.sha256(raw_path.read_bytes()).hexdigest()
    genome.fetched_at = now()
    genome.fetch_status = "FETCHED"
    genome.error = ""
    session.merge(GenomeSequence(genome_id=genome.id, sequence=sequence))
    count = 0
    for feature in record.features:
        q = feature.qualifiers
        if feature.type == "source":
            genome.host = q.get("host", q.get("lab_host", [""]))[0]
        if feature.type != "CDS" or feature.location is None:
            continue
        count += 1
        table = int(q.get("transl_table", [11])[0])
        nt = str(feature.extract(record.seq))
        offset = int(q.get("codon_start", [1])[0]) - 1
        coding = nt[offset:]
        coding = coding[: len(coding) // 3 * 3]
        pw = []
        if "translation" in q:
            aa = q["translation"][0].replace(" ", "").rstrip("*")
        else:
            from Bio.Seq import Seq

            aa = str(Seq(coding).translate(table=table)).rstrip("*")
            pw.append("Translation computed from annotated CDS; no supplied translation")
        if "*" in aa:
            pw.append("Internal stop codon")
        if "pseudo" in q or "pseudogene" in q:
            pw.append("Annotated pseudogene")
        if "transl_except" in q:
            pw.append("Translation exception; supplied translation used if available")
        if not aa:
            warnings.append(f"CDS {count} has empty translation")
            continue
        session.add(
            Protein(
                genome_id=genome.id,
                locus_tag=q.get("locus_tag", q.get("gene", [f"CDS_{count}"]))[0],
                accession=q.get("protein_id", [""])[0],
                product=q.get("product", ["hypothetical protein"])[0],
                sequence=aa,
                nucleotide=nt,
                start=int(feature.location.start),
                end=int(feature.location.end),
                strand=feature.location.strand or 0,
                location=str(feature.location),
                translation_table=table,
                warnings="; ".join(pw),
                sequence_hash=sha256(aa),
            )
        )
    if not count:
        warnings.append("No annotated CDS features")
    genome.warnings = "; ".join(warnings)
    session.flush()


def import_genbank(session: Session, project_id: int, text: str) -> list[int]:
    records = list(SeqIO.parse(io.StringIO(text), "genbank"))
    if not records:
        raise ValueError("No valid GenBank records found")
    raw_dir = DATA / "raw"
    raw_dir.mkdir(parents=True, exist_ok=True)
    path = raw_dir / f"upload-{sha256(text)}.gbff"
    path.write_text(text)
    ids = []
    for record in records:
        existing = session.scalar(
            select(Genome).where(Genome.project_id == project_id, Genome.accession_version == record.id)
        )
        if existing:
            ids.append(existing.id)
            continue
        name = record.annotations.get("organism", record.name)
        item = InputRecord(
            project_id=project_id,
            line=0,
            raw=record.id,
            supplied_name=name,
            genbank=record.id,
            refseq="",
            valid=True,
            warnings="",
        )
        session.add(item)
        session.flush()
        genome = Genome(project_id=project_id, input_id=item.id, name=name, genbank=record.id)
        session.add(genome)
        session.flush()
        parse_record(session, genome, record, path, record.id, "manual GenBank upload")
        ids.append(genome.id)
    session.commit()
    return ids

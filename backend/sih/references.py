import io
import re

from Bio import SeqIO
from sqlalchemy import select

from .config import DATA
from .ingest import sha256
from .models import DatabaseVersion, ReferenceEntry


def install_reference(
    session, name: str, version: str, kind: str, source: str, license: str, text: str, entries: list[dict]
) -> DatabaseVersion:
    if kind not in {"intein_fasta", "intein_hmm", "endonuclease_hmm"}:
        raise ValueError("Unsupported database kind")
    if not all((name, version, source, license)):
        raise ValueError("Name, version, source and license/provenance are required")
    checksum = sha256(text)
    previous = session.scalar(
        select(DatabaseVersion).where(
            DatabaseVersion.checksum == checksum,
            DatabaseVersion.kind == kind,
            DatabaseVersion.name == name,
            DatabaseVersion.version == version,
        )
    )
    if previous:
        return previous
    sequence_map = {}
    if kind == "intein_fasta":
        sequence_map = {r.id: str(r.seq) for r in SeqIO.parse(io.StringIO(text), "fasta")}
        names = set(sequence_map)
        if not names or any(not re.fullmatch(r"[A-Z]+", s) for s in sequence_map.values()):
            raise ValueError("Reference must contain non-empty uppercase protein FASTA sequences")
    else:
        if not text.startswith("HMMER3/"):
            raise ValueError("Expected an ASCII HMMER3 profile database")
        names = set(re.findall(r"^NAME\s+(\S+)", text, re.MULTILINE))
    metadata = {e["name"]: e for e in entries}
    if not names or names != set(metadata):
        raise ValueError("Every FASTA/profile name must have exactly one metadata entry")
    if any(
        not e.get("citation")
        or e.get("kind") not in {"IntN", "IntC", "complete", "HNH", "LAGLIDADG", "GIY-YIG", "other_HEG"}
        for e in entries
    ):
        raise ValueError("Every entry requires a citation and an explicit fragment/domain kind")
    path = DATA / "references" / f"{checksum}.{'fasta' if kind == 'intein_fasta' else 'hmm'}"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    for old in session.scalars(select(DatabaseVersion).where(DatabaseVersion.name == name)):
        old.active = False
    database = DatabaseVersion(
        name=name,
        version=version,
        kind=kind,
        source=source,
        license=license,
        checksum=checksum,
        path=str(path),
        count=len(names),
    )
    session.add(database)
    session.flush()
    for n in names:
        e = metadata[n]
        session.add(
            ReferenceEntry(
                database_id=database.id,
                name=n,
                kind=e["kind"],
                citation=e["citation"],
                experimental=e.get("experimental", False),
                sequence=sequence_map.get(n, ""),
            )
        )
    session.commit()
    return database

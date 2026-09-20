"""Natural Npu recovery control; run with an isolated SIH_DATA_DIR.

Uses original NCBI records, not synthesized coding DNA. This is not a held-out
benchmark because the reference collection contains the Npu intein fragments.
"""

import hashlib
import json
from pathlib import Path

from sih.db import Session, init_db
from sih.ingest import import_genbank
from sih.jobs import enqueue, worker
from sih.models import Candidate, Project, Protein
from sih.references import install_reference
from sih.settings import Settings, save_settings
from sqlalchemy import select

root = Path(__file__).resolve().parents[1]
source = root / "benchmarks/natural"
manifest = json.loads((source / "manifest.json").read_text())
for name, expected in manifest["files"].items():
    if hashlib.sha256((source / name).read_bytes()).hexdigest() != expected:
        raise SystemExit(f"Benchmark input checksum mismatch: {name}")
init_db()
with Session() as s:
    if s.get(Project, 1):
        raise SystemExit("Use a fresh, isolated SIH_DATA_DIR for this benchmark")
    s.add(Project(id=1, name="Natural Npu DnaE recovery control"))
    s.commit()
    for name in ("NC_010628.1.gbff", "Ecoli-dnaE-region.gbff"):
        import_genbank(s, 1, (source / name).read_text())
    for name in ("starter-controls.json", "starter-profiles.json"):
        install_reference(s, **json.loads((root / "references" / name).read_text()))
    save_settings(s, Settings(max_pair_distance=1_100_000, min_orf_aa=40))
    enqueue(s, 1, "analyze", all_remaining=True, sensitivity=50)
worker(once=True)
with Session() as s:
    rows = []
    for c in s.scalars(select(Candidate)):
        a, b = s.get(Protein, c.protein_a_id), s.get(Protein, c.protein_b_id)
        rows.append(
            dict(
                candidate=c.id,
                genes=[a.locus_tag, b.locus_tag],
                score=c.score,
                classification=c.classification,
                breakpoint=c.breakpoint,
            )
        )
    print(json.dumps(rows, indent=2))
    expected = {"NPUN_RS24610", "NPUN_RS28755"}
    assert any(set(r["genes"]) == expected for r in rows), (
        "Published Npu pair not recovered; inspect raw run outputs"
    )

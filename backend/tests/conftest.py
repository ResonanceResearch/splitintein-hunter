import sys
from pathlib import Path

import pytest
from sih.models import Base, Project
from sqlalchemy import create_engine, event
from sqlalchemy.orm import sessionmaker

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))


@pytest.fixture
def session(tmp_path, monkeypatch):
    import sih.analysis.pipeline
    import sih.config
    import sih.ingest
    import sih.references
    import sih.retrieval

    for module in (sih.config, sih.ingest, sih.references, sih.retrieval, sih.analysis.pipeline):
        monkeypatch.setattr(module, "DATA", tmp_path)
    engine = create_engine(f"sqlite:///{tmp_path / 'test.db'}")

    @event.listens_for(engine, "connect")
    def foreign_keys(dbapi, _):
        dbapi.execute("PRAGMA foreign_keys=ON")

    Base.metadata.create_all(engine)
    with sessionmaker(engine, expire_on_commit=False)() as s:
        s.add(Project(name="test"))
        s.commit()
        yield s
    engine.dispose()

from sqlalchemy import create_engine, event
from sqlalchemy.orm import sessionmaker

from .config import DATA, DATABASE_URL

DATA.mkdir(parents=True, exist_ok=True)
engine = create_engine(
    DATABASE_URL,
    **(
        {"connect_args": {"check_same_thread": False, "timeout": 60}}
        if DATABASE_URL.startswith("sqlite")
        else {}
    ),
)
if DATABASE_URL.startswith("sqlite"):

    @event.listens_for(engine, "connect")
    def sqlite_setup(connection, _):
        connection.execute("PRAGMA foreign_keys=ON")
        connection.execute("PRAGMA journal_mode=WAL")
        connection.execute("PRAGMA busy_timeout=60000")


Session = sessionmaker(engine, expire_on_commit=False)


def init_db():
    # Alembic is the schema authority; application startup also works on a pristine database.
    from alembic import command
    from alembic.config import Config

    from .config import ROOT

    cfg = Config(str(ROOT / "alembic.ini"))
    cfg.set_main_option("script_location", str(ROOT / "migrations"))
    cfg.set_main_option("sqlalchemy.url", DATABASE_URL.replace("%", "%%"))
    command.upgrade(cfg, "head")


def get_session():
    with Session() as session:
        yield session

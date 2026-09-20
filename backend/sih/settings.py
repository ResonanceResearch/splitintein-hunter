import os

from pydantic import BaseModel, Field

from .models import Setting


class Settings(BaseModel):
    inteinfinder_enabled: bool = False
    inteinfinder_manifest: str = ""
    hhsearch_enabled: bool = False
    hhsearch_manifest: str = ""
    plm_enabled: bool = False
    plm_manifest: str = ""
    foldseek_enabled: bool = False
    foldseek_manifest: str = ""
    advanced_max_candidates: int = Field(default=10, ge=1, le=100)
    ncbi_email: str = ""
    prefer_refseq: bool = True
    batch_size: int = Field(default=20, ge=1, le=200)
    sensitivity: int = Field(default=50, ge=0, le=100)
    threads: int = Field(default=2, ge=1, le=128)
    memory: str = Field(default="2G", pattern=r"^[1-9][0-9]*[MG]$")
    max_pair_distance: int | None = Field(default=None, ge=0)
    min_orf_aa: int | None = Field(default=None, ge=3, le=300)


def get_settings(session) -> Settings:
    value = session.get(Setting, "general")
    return Settings.model_validate(value.value if value else {})


def save_settings(session, settings: Settings):
    session.merge(Setting(key="general", value=settings.model_dump()))
    session.commit()


def api_key() -> str:
    # Secrets are environment-only, excluded from database, logs, API responses and backups.
    return os.environ.get("NCBI_API_KEY", "")

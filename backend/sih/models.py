"""Queryable scientific entities. Coordinates are zero-based, half-open throughout storage."""

from datetime import datetime, timezone

from sqlalchemy import JSON, ForeignKey, String, Text, UniqueConstraint
from sqlalchemy.orm import DeclarativeBase, Mapped, mapped_column


def now() -> str:
    return datetime.now(timezone.utc).isoformat()


class Base(DeclarativeBase):
    pass


class Project(Base):
    __tablename__ = "projects"
    id: Mapped[int] = mapped_column(primary_key=True)
    name: Mapped[str] = mapped_column(String(200))
    created_at: Mapped[str] = mapped_column(default=now)
    paused: Mapped[bool] = mapped_column(default=False)


class InputRecord(Base):
    __tablename__ = "input_records"
    id: Mapped[int] = mapped_column(primary_key=True)
    project_id: Mapped[int] = mapped_column(ForeignKey("projects.id"), index=True)
    line: Mapped[int]
    raw: Mapped[str] = mapped_column(Text)
    supplied_name: Mapped[str]
    genbank: Mapped[str]
    refseq: Mapped[str] = mapped_column(default="")
    valid: Mapped[bool]
    warnings: Mapped[str] = mapped_column(Text, default="")


class Genome(Base):
    __tablename__ = "genomes"
    __table_args__ = (UniqueConstraint("project_id", "input_id"),)
    id: Mapped[int] = mapped_column(primary_key=True)
    project_id: Mapped[int] = mapped_column(ForeignKey("projects.id"), index=True)
    input_id: Mapped[int] = mapped_column(ForeignKey("input_records.id"))
    name: Mapped[str] = mapped_column(index=True)
    genbank: Mapped[str] = mapped_column(index=True)
    refseq: Mapped[str] = mapped_column(default="", index=True)
    used_accession: Mapped[str] = mapped_column(default="")
    accession_version: Mapped[str] = mapped_column(default="")
    organism: Mapped[str] = mapped_column(default="")
    host: Mapped[str] = mapped_column(default="")
    taxonomy: Mapped[str] = mapped_column(Text, default="")
    length: Mapped[int] = mapped_column(default=0)
    topology: Mapped[str] = mapped_column(default="unknown")
    molecule: Mapped[str] = mapped_column(default="DNA")
    annotation_source: Mapped[str] = mapped_column(default="")
    fetched_at: Mapped[str | None]
    fetch_status: Mapped[str] = mapped_column(default="NOT FETCHED", index=True)
    analysis_status: Mapped[str] = mapped_column(default="NOT RUN", index=True)
    warnings: Mapped[str] = mapped_column(Text, default="")
    error: Mapped[str] = mapped_column(Text, default="")
    checksum: Mapped[str] = mapped_column(default="")
    raw_path: Mapped[str] = mapped_column(default="")


class GenomeSequence(Base):
    __tablename__ = "genome_sequences"
    genome_id: Mapped[int] = mapped_column(ForeignKey("genomes.id"), primary_key=True)
    sequence: Mapped[str] = mapped_column(Text)


class Protein(Base):
    __tablename__ = "proteins"
    id: Mapped[int] = mapped_column(primary_key=True)
    genome_id: Mapped[int] = mapped_column(ForeignKey("genomes.id"), index=True)
    locus_tag: Mapped[str] = mapped_column(index=True)
    accession: Mapped[str] = mapped_column(default="")
    product: Mapped[str] = mapped_column(Text, default="hypothetical protein")
    sequence: Mapped[str] = mapped_column(Text)
    nucleotide: Mapped[str] = mapped_column(Text)
    start: Mapped[int]
    end: Mapped[int]
    strand: Mapped[int]
    # GenBank compound locations preserved in addition to bounding interval.
    location: Mapped[str] = mapped_column(default="")
    source: Mapped[str] = mapped_column(default="ANNOTATED CDS", index=True)
    translation_table: Mapped[int] = mapped_column(default=11)
    warnings: Mapped[str] = mapped_column(Text, default="")
    sequence_hash: Mapped[str] = mapped_column(index=True)


class ProteinFamily(Base):
    __tablename__ = "protein_families"
    id: Mapped[int] = mapped_column(primary_key=True)
    project_id: Mapped[int] = mapped_column(ForeignKey("projects.id"), index=True)
    run_id: Mapped[int] = mapped_column(ForeignKey("analysis_runs.id"))
    name: Mapped[str] = mapped_column(index=True)
    kind: Mapped[str] = mapped_column(default="whole_protein")
    representative_id: Mapped[int] = mapped_column(ForeignKey("proteins.id"))


class FamilyMember(Base):
    __tablename__ = "family_members"
    family_id: Mapped[int] = mapped_column(ForeignKey("protein_families.id"), primary_key=True)
    protein_id: Mapped[int] = mapped_column(ForeignKey("proteins.id"), primary_key=True)


class AnalysisRun(Base):
    __tablename__ = "analysis_runs"
    id: Mapped[int] = mapped_column(primary_key=True)
    project_id: Mapped[int] = mapped_column(ForeignKey("projects.id"), index=True)
    job_id: Mapped[int] = mapped_column(ForeignKey("jobs.id"))
    created_at: Mapped[str] = mapped_column(default=now)
    status: Mapped[str] = mapped_column(default="RUNNING")
    sensitivity: Mapped[int]
    configuration: Mapped[dict] = mapped_column(JSON)
    fingerprint: Mapped[str] = mapped_column(index=True)
    software_version: Mapped[str] = mapped_column(default="0.1.0")


class Stage(Base):
    __tablename__ = "stages"
    id: Mapped[int] = mapped_column(primary_key=True)
    run_id: Mapped[int] = mapped_column(ForeignKey("analysis_runs.id"), index=True)
    number: Mapped[int]
    name: Mapped[str]
    status: Mapped[str] = mapped_column(default="NOT RUN")
    explanation: Mapped[str] = mapped_column(Text, default="")
    raw_path: Mapped[str] = mapped_column(default="")
    started_at: Mapped[str | None]
    finished_at: Mapped[str | None]


class DatabaseVersion(Base):
    __tablename__ = "database_versions"
    id: Mapped[int] = mapped_column(primary_key=True)
    name: Mapped[str]
    version: Mapped[str]
    kind: Mapped[str]  # intein_fasta, intein_hmm, endonuclease_hmm
    source: Mapped[str] = mapped_column(Text)
    license: Mapped[str] = mapped_column(Text)
    checksum: Mapped[str] = mapped_column(index=True)
    path: Mapped[str]
    downloaded_at: Mapped[str] = mapped_column(default=now)
    count: Mapped[int]
    active: Mapped[bool] = mapped_column(default=True)


class ReferenceEntry(Base):
    __tablename__ = "reference_entries"
    id: Mapped[int] = mapped_column(primary_key=True)
    database_id: Mapped[int] = mapped_column(ForeignKey("database_versions.id"), index=True)
    name: Mapped[str] = mapped_column(index=True)
    kind: Mapped[str]  # IntN / IntC / complete / HNH etc
    sequence: Mapped[str] = mapped_column(Text, default="")
    citation: Mapped[str] = mapped_column(Text)
    experimental: Mapped[bool] = mapped_column(default=False)


class Hit(Base):
    __tablename__ = "hits"
    id: Mapped[int] = mapped_column(primary_key=True)
    parent_hit_id: Mapped[int | None] = mapped_column(ForeignKey("hits.id"))
    run_id: Mapped[int] = mapped_column(ForeignKey("analysis_runs.id"), index=True)
    protein_id: Mapped[int] = mapped_column(ForeignKey("proteins.id"), index=True)
    target_protein_id: Mapped[int | None] = mapped_column(ForeignKey("proteins.id"), index=True)
    database_id: Mapped[int | None] = mapped_column(ForeignKey("database_versions.id"))
    target: Mapped[str]
    method: Mapped[str]
    kind: Mapped[str]
    query_start: Mapped[int]
    query_end: Mapped[int]
    target_start: Mapped[int]
    target_end: Mapped[int]
    target_length: Mapped[int]
    identity: Mapped[float | None]
    evalue: Mapped[float | None]
    bits: Mapped[float | None]
    query_alignment: Mapped[str] = mapped_column(Text, default="")
    target_alignment: Mapped[str] = mapped_column(Text, default="")
    raw_path: Mapped[str]
    software_version: Mapped[str]


class Candidate(Base):
    __tablename__ = "candidates"
    __table_args__ = (UniqueConstraint("run_id", "protein_a_id", "protein_b_id", "reference_id"),)
    id: Mapped[int] = mapped_column(primary_key=True)
    project_id: Mapped[int] = mapped_column(ForeignKey("projects.id"), index=True)
    genome_id: Mapped[int] = mapped_column(ForeignKey("genomes.id"), index=True)
    run_id: Mapped[int] = mapped_column(ForeignKey("analysis_runs.id"), index=True)
    protein_a_id: Mapped[int] = mapped_column(ForeignKey("proteins.id"))
    protein_b_id: Mapped[int] = mapped_column(ForeignKey("proteins.id"))
    reference_id: Mapped[int] = mapped_column(ForeignKey("proteins.id"))
    hit_a_id: Mapped[int] = mapped_column(ForeignKey("hits.id"))
    hit_b_id: Mapped[int] = mapped_column(ForeignKey("hits.id"))
    score: Mapped[float] = mapped_column(default=0, index=True)
    classification: Mapped[str] = mapped_column(default="UNCERTAIN", index=True)
    distance: Mapped[int]
    same_strand: Mapped[bool]
    breakpoint: Mapped[int]
    coverage: Mapped[float]
    family: Mapped[str] = mapped_column(default="unassigned")
    reason: Mapped[str] = mapped_column(Text)
    latest: Mapped[bool] = mapped_column(default=True, index=True)


class CandidateFragment(Base):
    __tablename__ = "candidate_fragments"
    id: Mapped[int] = mapped_column(primary_key=True)
    candidate_id: Mapped[int] = mapped_column(ForeignKey("candidates.id"), index=True)
    protein_id: Mapped[int] = mapped_column(ForeignKey("proteins.id"))
    kind: Mapped[str]
    start: Mapped[int]
    end: Mapped[int]
    sequence: Mapped[str] = mapped_column(Text)
    interpretation: Mapped[str] = mapped_column(default="alignment-inferred; unconfirmed")


class Allele(Base):
    __tablename__ = "alleles"
    id: Mapped[int] = mapped_column(primary_key=True)
    candidate_id: Mapped[int] = mapped_column(ForeignKey("candidates.id"), index=True)
    protein_id: Mapped[int] = mapped_column(ForeignKey("proteins.id"))
    state: Mapped[str]  # putative_empty / contiguous_supported
    junction: Mapped[int]
    context: Mapped[str]
    explanation: Mapped[str] = mapped_column(Text)


class EvidenceItem(Base):
    __tablename__ = "evidence_items"
    id: Mapped[int] = mapped_column(primary_key=True)
    candidate_id: Mapped[int] = mapped_column(ForeignKey("candidates.id"), index=True)
    code: Mapped[str] = mapped_column(index=True)
    group: Mapped[str]
    polarity: Mapped[str]
    value: Mapped[float]
    contribution: Mapped[float] = mapped_column(default=0)
    explanation: Mapped[str] = mapped_column(Text)
    method: Mapped[str]
    software: Mapped[str]
    software_version: Mapped[str]
    database: Mapped[str]
    database_version: Mapped[str]
    parameters: Mapped[dict] = mapped_column(JSON)
    query: Mapped[str]
    target: Mapped[str]
    timestamp: Mapped[str] = mapped_column(default=now)
    raw_path: Mapped[str]


class UserReview(Base):
    __tablename__ = "user_reviews"
    id: Mapped[int] = mapped_column(primary_key=True)
    candidate_id: Mapped[int] = mapped_column(ForeignKey("candidates.id"), index=True)
    label: Mapped[str]
    note: Mapped[str] = mapped_column(Text)
    reviewer: Mapped[str]
    created_at: Mapped[str] = mapped_column(default=now)
    interpretation: Mapped[dict] = mapped_column(JSON, default=dict)


class Job(Base):
    __tablename__ = "jobs"
    id: Mapped[int] = mapped_column(primary_key=True)
    project_id: Mapped[int] = mapped_column(ForeignKey("projects.id"), index=True)
    kind: Mapped[str]
    status: Mapped[str] = mapped_column(default="QUEUED", index=True)
    parameters: Mapped[dict] = mapped_column(JSON)
    progress: Mapped[int] = mapped_column(default=0)
    total: Mapped[int] = mapped_column(default=0)
    created_at: Mapped[str] = mapped_column(default=now)
    updated_at: Mapped[str] = mapped_column(default=now)
    error: Mapped[str] = mapped_column(Text, default="")


class JobItem(Base):
    __tablename__ = "job_items"
    job_id: Mapped[int] = mapped_column(ForeignKey("jobs.id"), primary_key=True)
    genome_id: Mapped[int] = mapped_column(ForeignKey("genomes.id"), primary_key=True)
    status: Mapped[str] = mapped_column(default="QUEUED")
    error: Mapped[str] = mapped_column(Text, default="")


class Setting(Base):
    __tablename__ = "settings"
    key: Mapped[str] = mapped_column(primary_key=True)
    value: Mapped[dict] = mapped_column(JSON)


class ExternalMetadata(Base):
    __tablename__ = "external_metadata"
    id: Mapped[int] = mapped_column(primary_key=True)
    genome_id: Mapped[int] = mapped_column(ForeignKey("genomes.id"), index=True)
    protein_id: Mapped[int | None] = mapped_column(ForeignKey("proteins.id"))
    field: Mapped[str]
    value: Mapped[str]
    source: Mapped[str]
    imported_at: Mapped[str] = mapped_column(default=now)


class NucleotideComparison(Base):
    __tablename__ = "nucleotide_comparisons"
    id: Mapped[int] = mapped_column(primary_key=True)
    candidate_id: Mapped[int] = mapped_column(ForeignKey("candidates.id"), index=True)
    comparator_id: Mapped[int] = mapped_column(ForeignKey("proteins.id"))
    status: Mapped[str]
    conclusion: Mapped[str]
    query_start: Mapped[int]
    query_end: Mapped[int]
    query_strand: Mapped[int]
    target_start: Mapped[int] = mapped_column(default=0)
    target_end: Mapped[int] = mapped_column(default=0)
    identity: Mapped[float | None]
    coverage: Mapped[float | None]
    short_indels: Mapped[int] = mapped_column(default=0)
    internal_stops: Mapped[int] = mapped_column(default=0)
    query_alignment: Mapped[str] = mapped_column(Text, default="")
    target_alignment: Mapped[str] = mapped_column(Text, default="")
    explanation: Mapped[str] = mapped_column(Text)
    software_version: Mapped[str]
    raw_path: Mapped[str]


class FragmentFamily(Base):
    __tablename__ = "fragment_families"
    id: Mapped[int] = mapped_column(primary_key=True)
    run_id: Mapped[int] = mapped_column(ForeignKey("analysis_runs.id"), index=True)
    project_id: Mapped[int] = mapped_column(ForeignKey("projects.id"), index=True)
    kind: Mapped[str]
    name: Mapped[str]
    representative_sequence: Mapped[str] = mapped_column(Text)
    method: Mapped[str]
    raw_path: Mapped[str]


class FragmentMembership(Base):
    __tablename__ = "fragment_memberships"
    family_id: Mapped[int] = mapped_column(ForeignKey("fragment_families.id"), primary_key=True)
    fragment_id: Mapped[int] = mapped_column(ForeignKey("candidate_fragments.id"), primary_key=True)


class SiteAssignment(Base):
    __tablename__ = "site_assignments"
    candidate_id: Mapped[int] = mapped_column(ForeignKey("candidates.id"), primary_key=True)
    canonical_protein_id: Mapped[int] = mapped_column(ForeignKey("proteins.id"), index=True)
    position: Mapped[int] = mapped_column(index=True)
    context: Mapped[str]
    mapping_hit_id: Mapped[int | None] = mapped_column(ForeignKey("hits.id"))
    method: Mapped[str]
    independent_sequence_groups: Mapped[int] = mapped_column(default=1)


class FamilyObservation(Base):
    __tablename__ = "family_observations"
    id: Mapped[int] = mapped_column(primary_key=True)
    family_id: Mapped[int] = mapped_column(ForeignKey("protein_families.id"), index=True)
    protein_id: Mapped[int] = mapped_column(ForeignKey("proteins.id"), index=True)
    kind: Mapped[str]
    length_ratio: Mapped[float]
    query_start: Mapped[int]
    query_end: Mapped[int]
    reference_start: Mapped[int]
    reference_end: Mapped[int]
    hit_id: Mapped[int | None] = mapped_column(ForeignKey("hits.id"))
    explanation: Mapped[str] = mapped_column(Text)


class ReviewBoundary(Base):
    __tablename__ = "review_boundaries"
    id: Mapped[int] = mapped_column(primary_key=True)
    review_id: Mapped[int] = mapped_column(ForeignKey("user_reviews.id"), index=True)
    protein_id: Mapped[int] = mapped_column(ForeignKey("proteins.id"))
    kind: Mapped[str]
    start: Mapped[int]
    end: Mapped[int]
    sequence: Mapped[str] = mapped_column(Text)


class EvidenceReview(Base):
    __tablename__ = "evidence_reviews"
    review_id: Mapped[int] = mapped_column(ForeignKey("user_reviews.id"), primary_key=True)
    evidence_id: Mapped[int] = mapped_column(ForeignKey("evidence_items.id"), primary_key=True)
    valid: Mapped[bool]
    reason: Mapped[str] = mapped_column(Text)


class ExportRecord(Base):
    __tablename__ = "exports"
    id: Mapped[int] = mapped_column(primary_key=True)
    project_id: Mapped[int] = mapped_column(ForeignKey("projects.id"), index=True)
    candidate_id: Mapped[int | None] = mapped_column(ForeignKey("candidates.id"))
    kind: Mapped[str]
    format: Mapped[str]
    checksum: Mapped[str]
    count: Mapped[int]
    created_at: Mapped[str] = mapped_column(default=now)


class AdvancedResult(Base):
    __tablename__ = "advanced_results"
    id: Mapped[int] = mapped_column(primary_key=True)
    candidate_id: Mapped[int] = mapped_column(ForeignKey("candidates.id"), index=True)
    module: Mapped[str] = mapped_column(index=True)
    status: Mapped[str]
    query: Mapped[str]
    target: Mapped[str] = mapped_column(default="")
    metric: Mapped[str] = mapped_column(default="")
    value: Mapped[float | None]
    evalue: Mapped[float | None]
    software_version: Mapped[str] = mapped_column(default="")
    database: Mapped[str] = mapped_column(default="")
    database_version: Mapped[str] = mapped_column(default="")
    parameters: Mapped[dict] = mapped_column(JSON, default=dict)
    raw_path: Mapped[str] = mapped_column(default="")
    explanation: Mapped[str] = mapped_column(Text)
    created_at: Mapped[str] = mapped_column(default=now)

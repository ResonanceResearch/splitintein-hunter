import json
import shutil
from collections import defaultdict
from dataclasses import asdict
from pathlib import Path

import Bio
from sih import __version__
from sih.config import DATA, thresholds
from sih.ingest import sha256
from sih.models import (
    Allele,
    AnalysisRun,
    Candidate,
    CandidateFragment,
    DatabaseVersion,
    EvidenceItem,
    FamilyMember,
    Genome,
    GenomeSequence,
    Hit,
    Protein,
    ProteinFamily,
    ReferenceEntry,
    Stage,
    now,
)
from sqlalchemy import select, update

from .extended import ComparativeAnalyses
from .orfs import discover_orfs
from .reconstruction import coherent_pair, local_match, refine_overlap
from .scoring import classify, score_evidence
from .tools import Unavailable, cached_mmseqs_search, execute, fasta, parse_domtbl, parse_mmseqs

STAGES = [
    "Parse genomes and annotations",
    "Extract annotated proteins",
    "Supplemental local ORFs",
    "SIH protein-family clustering",
    "Known-intein similarity",
    "Profile-HMM searches",
    "Candidate IntN/IntC fragment evidence",
    "Fractured-gene reconstruction",
    "Empty-allele discovery",
    "Contiguous-intein allele discovery",
    "Homing-endonuclease context",
    "Nucleotide artifact assessment",
    "Neighborhood/synteny comparison",
    "Cross-genome recurrence",
    "Evidence integration and scoring",
    "Optional remote-homology / structure / PLM",
]


class Partial(RuntimeError):
    pass


class Paused(RuntimeError):
    pass


class Pipeline(ComparativeAnalyses):
    def __init__(self, session, run: AnalysisRun, selected: list[int], check_pause=lambda: False):
        self.s = session
        self.run = run
        self.selected = set(selected)
        self.params = thresholds(run.sensitivity) | run.configuration.get("threshold_overrides", {})
        self.root = DATA / "runs" / str(run.id)
        self.root.mkdir(parents=True, exist_ok=True)
        self.check_pause = check_pause
        self.threads = run.configuration.get("threads", 2)
        self.memory = run.configuration.get("memory", "2G")
        self.proteins = {}
        self.family = {}
        self.candidates = []
        self.reference_searched = defaultdict(set)

    def stage(self, number, fn):
        if self.check_pause():
            raise Paused("Paused at stage boundary")
        st = self.s.scalar(select(Stage).where(Stage.run_id == self.run.id, Stage.number == number))
        st.status = "RUNNING"
        st.started_at = now()
        self.s.commit()
        try:
            message = fn()
            st.status = "COMPLETED"
            st.explanation = message or "Completed"
        except Partial as exc:
            st.status = "PARTIAL"
            st.explanation = str(exc)
        except Unavailable as exc:
            st.status = (
                "DATABASE NOT INSTALLED" if "DATABASE NOT INSTALLED" in str(exc) else "DEPENDENCY UNAVAILABLE"
            )
            st.explanation = str(exc)
        except Exception as exc:
            self.s.rollback()
            st = self.s.get(Stage, st.id)
            st.status = "FAILED"
            st.explanation = str(exc)
            st.finished_at = now()
            self.s.commit()
            raise
        st.finished_at = now()
        self.s.commit()

    def proteins_for_project(self):
        return list(
            self.s.scalars(select(Protein).join(Genome).where(Genome.project_id == self.run.project_id))
        )

    def run_all(self):
        if not self.s.scalar(select(Stage.id).where(Stage.run_id == self.run.id)):
            self.s.add_all(Stage(run_id=self.run.id, number=i, name=n) for i, n in enumerate(STAGES, 1))
            self.s.commit()
        self.stage(1, lambda: f"{len(self.selected)} selected genomes; immutable parsed records reused")
        self.stage(2, self.extract)
        self.stage(3, self.orfs)
        self.stage(4, self.cluster)
        self.stage(5, lambda: self.search_references("intein_fasta"))
        self.stage(6, lambda: self.search_references("intein_hmm"))
        self.stage(7, self.fragment_summary)
        self.stage(8, self.reconstruct)
        self.stage(9, self.empty_alleles)
        self.stage(10, self.contiguous)
        self.stage(11, self.endonucleases)
        self.stage(12, self.artifacts)
        self.stage(13, self.synteny)
        self.stage(14, self.recurrence)
        self.stage(15, self.integrate)
        st = self.s.scalar(select(Stage).where(Stage.run_id == self.run.id, Stage.number == 16))
        from .advanced import optional_analyses

        st.started_at = now()
        st.status, st.explanation = optional_analyses(self)
        st.finished_at = now()
        incomplete = self.s.scalars(
            select(Stage).where(
                Stage.run_id == self.run.id,
                Stage.status.in_(["FAILED", "DEPENDENCY UNAVAILABLE", "DATABASE NOT INSTALLED", "PARTIAL"]),
            )
        ).all()
        self.run.status = "COMPLETED WITH WARNINGS" if incomplete else "COMPLETED"
        # Publish this run's candidates atomically; historical results and reviews remain intact.
        self.s.execute(
            update(Candidate)
            .where(
                Candidate.project_id == self.run.project_id,
                Candidate.genome_id.in_(self.selected),
                Candidate.run_id != self.run.id,
            )
            .values(latest=False)
        )
        for c in self.candidates:
            c.latest = True
        self.s.commit()

    def extract(self):
        self.proteins = {p.id: p for p in self.proteins_for_project() if p.source == "ANNOTATED CDS"}
        if not self.proteins:
            raise ValueError("No proteins available; fetch or upload annotated genomes first")
        self.query_fasta = self.root / "annotated-proteins.fasta"
        fasta(self.query_fasta, ((str(p.id), p.sequence.replace("*", "X")) for p in self.proteins.values()))
        return f"{len(self.proteins)} annotated proteins across the complete project comparator pool"

    def orfs(self):
        # Seed local nucleotide searches with partial cross-genome host matches.
        self.host_search(kind="seed_host")
        seeds = set()
        for h in self.s.scalars(select(Hit).where(Hit.run_id == self.run.id, Hit.kind == "seed_host")):
            if 0.15 <= (h.target_end - h.target_start) / h.target_length <= 0.85:
                seeds.add(h.protein_id)
        # Orphan IntN/IntC evidence also seeds independent nucleotide searches.
        orphan_sources = []
        for kind in ("intein_fasta", "intein_hmm"):
            try:
                self.search_references(kind)
                orphan_sources.append(kind)
            except Unavailable as exc:
                orphan_sources.append(str(exc))
        seeds.update(
            self.s.scalars(
                select(Hit.protein_id).where(
                    Hit.run_id == self.run.id, Hit.kind.in_(["IntN", "IntC", "complete"])
                )
            )
        )
        count = 0
        for gid in self.selected:
            genome = self.s.get(Genome, gid)
            dna = self.s.get(GenomeSequence, gid)
            if not dna:
                continue
            annotated = [
                p for p in self.proteins.values() if p.genome_id == gid and p.source == "ANNOTATED CDS"
            ]
            # Discovery near short annotated proteins and intergenic regions. Never replace a CDS.
            windows = [
                (max(0, p.start - 1500), min(genome.length, p.end + 1500))
                for p in annotated
                if p.id in seeds or (self.run.sensitivity <= 25 and len(p.sequence) < 60)
            ]
            if not annotated:
                windows = [(0, genome.length)]
            merged = []
            for a, b in sorted(windows):
                if merged and a <= merged[-1][1]:
                    merged[-1] = (merged[-1][0], max(b, merged[-1][1]))
                else:
                    merged.append((a, b))
            existing = {
                (p.start, p.end, p.strand): p
                for p in self.s.scalars(select(Protein).where(Protein.genome_id == gid))
            }
            for a, b in merged:
                for orf in discover_orfs(dna.sequence[a:b], int(self.params["min_orf_aa"]), a):
                    if (orf.start, orf.end, orf.strand) in existing:
                        p = existing[(orf.start, orf.end, orf.strand)]
                        self.proteins[p.id] = p
                        continue
                    # Suppress alternative starts entirely nested in an annotated same-frame CDS.
                    if any(
                        p.strand == orf.strand
                        and p.start <= orf.start
                        and p.end >= orf.end
                        and ((orf.start - p.start) if orf.strand == 1 else (p.end - orf.end)) % 3 == 0
                        for p in annotated
                    ):
                        continue
                    p = Protein(
                        genome_id=gid,
                        locus_tag=f"sih_orf_{orf.start + 1}_{orf.end}_{orf.strand}",
                        product="sequence-derived ORF; function unknown",
                        sequence=orf.sequence,
                        nucleotide=orf.nucleotide,
                        start=orf.start,
                        end=orf.end,
                        strand=orf.strand,
                        source="COMPUTATIONALLY PREDICTED ORF",
                        sequence_hash=sha256(orf.sequence),
                        location=f"[{orf.start}:{orf.end}]({orf.strand:+})",
                    )
                    self.s.add(p)
                    self.s.flush()
                    self.proteins[p.id] = p
                    existing[(p.start, p.end, p.strand)] = p
                    count += 1
        self.query_fasta = self.root / "proteins.fasta"
        fasta(self.query_fasta, ((str(p.id), p.sequence.replace("*", "X")) for p in self.proteins.values()))
        return f"{count} supplemental ORFs added. Six-frame start-to-stop search near partial host matches (plus short CDSs in sensitive mode); linear windows, no origin wrapping."

    def cluster(self):
        if not shutil.which("mmseqs"):
            raise Unavailable("DEPENDENCY UNAVAILABLE: MMseqs2 required for SIH family clustering")
        directory = self.root / "families"
        prefix = directory / "cluster"
        execute(
            [
                "mmseqs",
                "easy-linclust",
                str(self.query_fasta),
                str(prefix),
                str(directory / "tmp"),
                "--min-seq-id",
                "0.3",
                "-c",
                "0.8",
                "--cov-mode",
                "0",
                "--threads",
                str(self.threads),
            ],
            directory,
        )
        groups = defaultdict(list)
        for line in Path(f"{prefix}_cluster.tsv").read_text().splitlines():
            rep, member = map(int, line.split("\t"))
            groups[rep].append(member)
        for rep, members in groups.items():
            name = f"SIH-{self.proteins[rep].sequence_hash[:12]}"
            family = ProteinFamily(
                project_id=self.run.project_id, run_id=self.run.id, name=name, representative_id=rep
            )
            self.s.add(family)
            self.s.flush()
            for pid in members:
                self.s.add(FamilyMember(family_id=family.id, protein_id=pid))
                self.family[pid] = name
        return f"{len(groups)} SIH families; full-length coverage clustering, not official Phams"

    def search_references(self, kind):
        databases = list(
            self.s.scalars(
                select(DatabaseVersion).where(DatabaseVersion.active.is_(True), DatabaseVersion.kind == kind)
            )
        )
        if not databases:
            raise Unavailable(
                f"DATABASE NOT INSTALLED: {kind}; install a provenance-labelled reference in Reference Data"
            )
        count = 0
        for database in databases:
            pending = [p for p in self.proteins.values() if p.id not in self.reference_searched[database.id]]
            if not pending:
                continue
            directory = (
                self.root / f"reference-{database.id}" / str(len(self.reference_searched[database.id]))
            )
            directory.mkdir(parents=True, exist_ok=True)
            reference_query = directory / "query.fasta"
            fasta(reference_query, ((p.id, p.sequence.replace("*", "X")) for p in pending))
            entries = {
                e.name: e.kind
                for e in self.s.scalars(
                    select(ReferenceEntry).where(ReferenceEntry.database_id == database.id)
                )
            }
            if kind == "intein_fasta":
                path, ver = cached_mmseqs_search(
                    reference_query,
                    Path(database.path),
                    directory,
                    self.params["max_evalue"],
                    self.threads,
                    self.memory,
                )
                rows = parse_mmseqs(path)
                method = "MMseqs2 reference similarity"
            else:
                path = directory / "domains.tsv"
                _, ver = execute(
                    [
                        "hmmsearch",
                        "--cpu",
                        str(self.threads),
                        "--domtblout",
                        str(path),
                        "-E",
                        str(self.params["max_evalue"]),
                        "--domE",
                        str(self.params["max_evalue"]),
                        database.path,
                        str(reference_query),
                    ],
                    directory,
                )
                rows = parse_domtbl(path)
                method = "HMMER hmmsearch"
            for row in rows:
                pid = int(row.pop("query"))
                row["kind"] = entries.get(row["target"], "unknown")
                self.s.add(
                    Hit(
                        run_id=self.run.id,
                        protein_id=pid,
                        database_id=database.id,
                        method=method,
                        raw_path=str(path),
                        software_version=ver,
                        **row,
                    )
                )
                count += 1
            self.reference_searched[database.id].update(p.id for p in pending)
        self.s.flush()
        return f"{count} raw hits saved with coordinates and database versions"

    def fragment_summary(self):
        n = len(
            list(
                self.s.scalars(
                    select(Hit.id).where(Hit.run_id == self.run.id, Hit.kind.in_(["IntN", "IntC"]))
                )
            )
        )
        return (
            f"{n} explicitly labelled IntN/IntC hits. Complete-intein hits are not relabelled as fragments."
        )

    def host_search(self, kind="host"):
        directory = self.root / ("host-search" if kind == "host" else "seed-search")
        target_fasta = self.root / "host-comparators.fasta"
        fasta(
            target_fasta,
            (
                (str(p.id), p.sequence.replace("*", "X"))
                for p in self.proteins.values()
                if p.source == "ANNOTATED CDS"
            ),
        )
        if shutil.which("mmseqs"):
            path, ver = cached_mmseqs_search(
                self.query_fasta,
                target_fasta,
                directory,
                self.params["max_evalue"],
                self.threads,
                self.memory,
            )
            for row in parse_mmseqs(path):
                pid = int(row.pop("query"))
                target = int(row["target"])
                if pid == target or self.proteins[pid].genome_id == self.proteins[target].genome_id:
                    continue
                if row["identity"] < self.params["min_identity"]:
                    continue
                self.s.add(
                    Hit(
                        run_id=self.run.id,
                        protein_id=pid,
                        target_protein_id=target,
                        method="MMseqs2 host comparison",
                        kind=kind,
                        raw_path=str(path),
                        software_version=ver,
                        **row,
                    )
                )
        else:
            if len(self.proteins) > 250:
                raise Unavailable(
                    "DEPENDENCY UNAVAILABLE: MMseqs2. Local diagnostic aligner is capped at 250 proteins."
                )
            directory.mkdir(parents=True, exist_ok=True)
            path = directory / "biopython-alignments.jsonl"
            # Explicit, bounded diagnostic mode. Never used for hundreds of thousands of proteins.
            with path.open("w") as raw:
                for p in self.proteins.values():
                    for target in self.proteins.values():
                        if p.genome_id == target.genome_id or target.source != "ANNOTATED CDS":
                            continue
                        hit = local_match(p.sequence, target.sequence)
                        if (
                            not hit
                            or hit.identity < max(0.3, self.params["min_identity"])
                            or hit.query_end - hit.query_start < 20
                        ):
                            continue
                        d = asdict(hit)
                        d.pop("score")
                        raw.write(json.dumps(dict(query=p.id, target=target.id, **d)) + "\n")
                        self.s.add(
                            Hit(
                                run_id=self.run.id,
                                protein_id=p.id,
                                target_protein_id=target.id,
                                target=str(target.id),
                                method="Biopython local diagnostic alignment",
                                kind=kind,
                                raw_path=str(path),
                                software_version=Bio.__version__,
                                **d,
                            )
                        )
        self.s.flush()

    def evidence(
        self,
        c,
        code,
        group,
        explanation,
        value=1,
        method="SIH comparative inference",
        raw="",
        database="project proteins",
    ):
        weight = self.run.configuration["scoring"]["weights"].get(code, 0)
        e = EvidenceItem(
            candidate_id=c.id,
            code=code,
            group=group,
            polarity="supporting" if weight >= 0 else "contradictory",
            value=value,
            explanation=explanation,
            method=method,
            software="SplitIntein Hunter",
            software_version=__version__,
            database=database,
            database_version=self.run.fingerprint,
            parameters=self.params,
            query=f"{c.protein_a_id}+{c.protein_b_id}",
            target=str(c.reference_id),
            raw_path=raw or str(self.root / "parameters.json"),
        )
        self.s.add(e)
        return e

    def reconstruct(self):
        self.host_search()
        matches = defaultdict(list)
        for h in self.s.scalars(select(Hit).where(Hit.run_id == self.run.id, Hit.kind == "host")):
            if self.proteins[h.protein_id].genome_id in self.selected:
                matches[(self.proteins[h.protein_id].genome_id, h.target_protein_id)].append(h)
        known_occupied = set(
            self.s.scalars(
                select(Hit.protein_id).where(
                    Hit.run_id == self.run.id, Hit.kind.in_(["IntN", "IntC", "complete"])
                )
            )
        )
        chosen = {}
        for (gid, tid), hits in matches.items():
            if tid in known_occupied:
                continue  # An intein-positive precursor is not an empty host comparator.
            hits.sort(key=lambda h: h.target_start)
            for ai, ha in enumerate(hits):
                a = self.proteins[ha.protein_id]
                for hb in hits[ai + 1 :]:
                    b = self.proteins[hb.protein_id]
                    if a.id == b.id:
                        continue
                    distance = max(0, max(a.start, b.start) - min(a.end, b.end))
                    if distance > self.params["max_pair_distance"]:
                        continue
                    # Alternative same-frame translations of the same locus are not two genes.
                    overlap_nt = max(0, min(a.end, b.end) - max(a.start, b.start))
                    if overlap_nt > 0.5 * min(a.end - a.start, b.end - b.start):
                        continue
                    valid, coverage, gap = coherent_pair(ha, hb, self.params)
                    if not valid:
                        continue
                    quality = coverage * ((ha.identity or 0) + (hb.identity or 0))
                    key = (a.id, b.id)
                    if key not in chosen or quality > chosen[key][0]:
                        chosen[key] = (quality, ha, hb, coverage, gap, distance)
        # Alternative starts ending at the same coding stop describe one locus.
        # Preserve all ORFs/hits, but prefer a coherent annotated pair in the ranked table.
        loci = {}
        alternatives = []
        for value in chosen.values():
            quality, ha, hb, *_ = value
            a, b = self.proteins[ha.protein_id], self.proteins[hb.protein_id]
            key = tuple((p.genome_id, p.strand, p.end if p.strand == 1 else p.start) for p in (a, b))
            rank = (sum(p.source == "ANNOTATED CDS" for p in (a, b)), quality)
            if key not in loci or rank > loci[key][0]:
                if key in loci:
                    previous = loci[key][1]
                    alternatives.append([previous[1].protein_id, previous[2].protein_id])
                loci[key] = (rank, value)
            else:
                alternatives.append([a.id, b.id])
        (self.root / "alternative-start-pairs.json").write_text(
            json.dumps(
                {
                    "method": "Group same-strand identical coding-stop pairs; prefer coherent annotated proteins, then alignment quality",
                    "alternative_protein_pairs": alternatives,
                },
                indent=2,
            )
        )
        for _, value in loci.values():
            _, ha, hb, coverage, gap, distance = value
            # Preserve original tool hits; constrained breakpoint interpretations get their own rows.
            if gap < 0:
                from types import SimpleNamespace

                originals = (ha, hb)
                values = [
                    SimpleNamespace(**{col.name: getattr(h, col.name) for col in Hit.__table__.columns})
                    for h in originals
                ]
                refined = refine_overlap(*values)
                derived = []
                for original, value in zip(originals, refined):
                    fields = vars(value).copy()
                    fields.pop("id")
                    fields["parent_hit_id"] = original.id
                    fields["evalue"] = None
                    fields["bits"] = None
                    fields["method"] += " + joint breakpoint refinement"
                    h = Hit(**fields)
                    self.s.add(h)
                    self.s.flush()
                    derived.append(h)
                ha, hb = derived
                gap = hb.target_start - ha.target_end
            a, b = self.proteins[ha.protein_id], self.proteins[hb.protein_id]
            ref = self.proteins[ha.target_protein_id]
            c = Candidate(
                project_id=self.run.project_id,
                genome_id=a.genome_id,
                run_id=self.run.id,
                protein_a_id=a.id,
                protein_b_id=b.id,
                reference_id=ref.id,
                hit_a_id=ha.id,
                hit_b_id=hb.id,
                distance=distance,
                same_strand=a.strand == b.strand,
                breakpoint=ha.target_end,
                coverage=coverage,
                family=self.family.get(ref.id, f"reference-protein-{ref.id}"),
                reason="Two distinct proteins align to complementary regions of one comparator protein",
                latest=False,
            )
            self.s.add(c)
            self.s.flush()
            self.candidates.append(c)
            self.evidence(
                c,
                "reconstruction",
                "reconstruction",
                f"Complementary alignment covers {coverage:.1%} of protein {ref.id}; reference gap {gap} aa",
                raw=ha.raw_path,
            )
            for p, kind, start, end in (
                (a, "N-extein", ha.query_start, ha.query_end),
                (a, "IntN", ha.query_end, len(a.sequence)),
                (b, "IntC", 0, hb.query_start),
                (b, "C-extein", hb.query_start, hb.query_end),
            ):
                self.s.add(
                    CandidateFragment(
                        candidate_id=c.id,
                        protein_id=p.id,
                        kind=kind,
                        start=start,
                        end=end,
                        sequence=p.sequence[start:end],
                    )
                )
            if (
                len(a.sequence) - ha.query_end >= self.params["min_tail_aa"]
                and hb.query_start >= self.params["min_tail_aa"]
            ):
                self.evidence(
                    c,
                    "complementary_tails",
                    "reconstruction",
                    "Both proteins have unmatched terminal residues; these are inferred fragment intervals, not proven inteins",
                )
            if c.same_strand:
                self.evidence(c, "same_strand", "context", "Both ORFs are on the same DNA strand")
            else:
                self.evidence(
                    c, "opposite_strand", "artifacts", "Opposite strands need independent biological support"
                )
            between = [
                p
                for p in self.proteins.values()
                if p.genome_id == a.genome_id
                and p.source == "ANNOTATED CDS"
                and p.start >= min(a.end, b.end)
                and p.end <= max(a.start, b.start)
            ]
            if not between and distance < 1000:
                self.evidence(
                    c,
                    "adjacent",
                    "context",
                    "No annotated CDS between candidate proteins; adjacency is not proof",
                )
            if distance > 10000:
                self.evidence(c, "nonadjacent", "context", f"Distant pair: {distance} nucleotides apart")
            if gap < -5:
                self.evidence(
                    c,
                    "overlapping_reference",
                    "artifacts",
                    f"Reference alignments overlap by {-gap} residues",
                )
            self.intein_evidence(c, ha, hb)
        self.s.flush()
        self.terminal_search()
        return (
            f"{len(self.candidates)} complementary protein pairs; candidates need independent intein evidence"
        )

    def intein_evidence(self, c, ha, hb):
        hits = list(
            self.s.scalars(
                select(Hit).where(
                    Hit.run_id == self.run.id,
                    Hit.protein_id.in_([c.protein_a_id, c.protein_b_id]),
                    Hit.kind.in_(["IntN", "IntC", "complete"]),
                )
            )
        )
        support = False
        for method, code in (
            ("HMMER hmmsearch", "complementary_hmm"),
            ("MMseqs2 reference similarity", "complementary_homology"),
        ):
            n = [
                h
                for h in hits
                if h.method == method
                and h.kind == "IntN"
                and h.protein_id == c.protein_a_id
                and h.query_end > ha.query_end
            ]
            ct = [
                h
                for h in hits
                if h.method == method
                and h.kind == "IntC"
                and h.protein_id == c.protein_b_id
                and h.query_start < hb.query_start
            ]
            if n and ct:
                evidence = self.evidence(
                    c,
                    code,
                    "intein_sequence",
                    f"Complementary labelled IntN/IntC hits overlap inferred terminal fragments; hit IDs {n[0].id}, {ct[0].id}",
                    method=method,
                    raw=n[0].raw_path,
                )
                db = self.s.get(DatabaseVersion, n[0].database_id)
                evidence.software = "HMMER" if method.startswith("HMMER") else "MMseqs2"
                evidence.software_version = n[0].software_version
                evidence.database = db.name
                evidence.database_version = db.version
                evidence.parameters = dict(self.params) | {
                    "hit_ids": [n[0].id, ct[0].id],
                    "database_ids": [n[0].database_id, ct[0].database_id],
                }
                support = True
        if not support:
            if hits:
                self.evidence(
                    c,
                    "single_intein_hit",
                    "intein_sequence",
                    "Intein-related hit present, but both complementary terminal fragments are not independently supported",
                    raw=hits[0].raw_path,
                )
            else:
                assessed = self.s.scalar(
                    select(Stage.id).where(
                        Stage.run_id == self.run.id, Stage.number.in_([5, 6]), Stage.status == "COMPLETED"
                    )
                )
                self.evidence(
                    c,
                    "no_intein_evidence" if assessed else "intein_not_assessed",
                    "intein_sequence",
                    "No supporting intein hit available; inspect stage status to distinguish no match from analyses not run",
                )

    def empty_alleles(self):
        for c in self.candidates:
            ref = self.proteins[c.reference_id]
            # Require close junction coherence; a large unaligned comparator interval is not an empty allele.
            ha, hb = self.s.get(Hit, c.hit_a_id), self.s.get(Hit, c.hit_b_id)
            if abs(hb.target_start - ha.target_end) <= 5:
                self.s.add(
                    Allele(
                        candidate_id=c.id,
                        protein_id=ref.id,
                        state="putative_empty",
                        junction=c.breakpoint,
                        context=ref.sequence[max(0, c.breakpoint - 8) : c.breakpoint]
                        + "|"
                        + ref.sequence[c.breakpoint : c.breakpoint + 8],
                        explanation="Uninterrupted comparator spans the inferred junction; homology alone cannot exclude a divergent insertion",
                    )
                )
                self.evidence(
                    c,
                    "empty_allele",
                    "reconstruction",
                    "An uninterrupted comparator spans the breakpoint within five residues; putative empty allele, correlated with reconstruction",
                )
        return "Putative empty alleles stored with exact comparator junction contexts"

    def contiguous(self):
        return self.all_alleles()

    def endonucleases(self):
        dbs = self.s.scalar(
            select(DatabaseVersion.id).where(
                DatabaseVersion.active.is_(True), DatabaseVersion.kind == "endonuclease_hmm"
            )
        )
        if dbs:
            self.search_references("endonuclease_hmm")
        count = 0
        for c in self.candidates:
            a, b = self.proteins[c.protein_a_id], self.proteins[c.protein_b_id]
            for p in self.proteins.values():
                if p.genome_id != c.genome_id or not (
                    min(a.end, b.end) <= p.start and p.end <= max(a.start, b.start)
                ):
                    continue
                hit = self.s.scalar(
                    select(Hit).where(
                        Hit.run_id == self.run.id,
                        Hit.protein_id == p.id,
                        Hit.kind.in_(["HNH", "LAGLIDADG", "GIY-YIG", "other_HEG"]),
                    )
                )
                if hit:
                    self.evidence(
                        c,
                        "endonuclease_domain",
                        "context",
                        f"Intervening {p.locus_tag} has {hit.kind} profile support",
                        raw=hit.raw_path,
                    )
                    count += 1
                elif any(
                    term in p.product.lower()
                    for term in ("hnh", "laglidadg", "giy-yig", "homing endonuclease")
                ):
                    self.evidence(
                        c,
                        "endonuclease_annotation",
                        "context",
                        f"Intervening {p.locus_tag} is annotated {p.product}; annotation-only context, not domain confirmation",
                    )
        if not dbs:
            raise Unavailable(
                "DATABASE NOT INSTALLED: HEG profiles; annotation-only context was checked and retained"
            )
        return f"{count} domain-supported intervening HEGs; profile and annotation context retained"

    def artifacts(self):
        for c in self.candidates:
            a, b = self.proteins[c.protein_a_id], self.proteins[c.protein_b_id]
            ha, hb = self.s.get(Hit, c.hit_a_id), self.s.get(Hit, c.hit_b_id)
            tails = len(a.sequence) - ha.query_end + hb.query_start
            if c.same_strand and c.distance <= 9 and tails <= 6:
                phase = ((b.start - a.start) if a.strand == 1 else (a.end - b.end)) % 3
                code = "possible_frameshift" if phase else "possible_stop"
                self.evidence(
                    c,
                    code,
                    "artifacts",
                    f"Near-contiguous coding segments, phase offset {phase}, only {tails} unmatched aa. This is a screening warning, not a verified indel or sequencing error.",
                )
            if "Internal stop" in a.warnings + b.warnings or "pseudogene" in a.warnings + b.warnings:
                self.evidence(
                    c,
                    "possible_stop",
                    "artifacts",
                    "An annotated CDS contains an internal stop or pseudogene qualifier",
                )
        return self.dna_comparisons()

    def synteny(self):
        for c in self.candidates:
            ref = self.proteins[c.reference_id]
            a, b = self.proteins[c.protein_a_id], self.proteins[c.protein_b_id]

            def flanks(gid, start, end):
                ps = [p for p in self.proteins.values() if p.genome_id == gid and p.source == "ANNOTATED CDS"]
                left = sorted((p for p in ps if p.end <= start), key=lambda p: p.end, reverse=True)[:2]
                right = sorted((p for p in ps if p.start >= end), key=lambda p: p.start)[:2]
                return {self.family[p.id] for p in left + right if p.id in self.family}

            shared = flanks(c.genome_id, min(a.start, b.start), max(a.end, b.end)) & flanks(
                ref.genome_id, ref.start, ref.end
            )
            if len(shared) >= 2:
                self.evidence(
                    c,
                    "synteny",
                    "comparative",
                    f"At least two flanking SIH families shared with comparator: {', '.join(sorted(shared))}; not a phylogenetic independence test",
                )
        return "Compared flanking internal protein-family memberships where clustering was available"

    def recurrence(self):
        return self.mapped_recurrence()

    def integrate(self):
        for c in self.candidates:
            items = list(
                self.s.scalars(
                    select(EvidenceItem).where(EvidenceItem.candidate_id == c.id).order_by(EvidenceItem.id)
                )
            )
            c.score, values = score_evidence(items, self.run.configuration["scoring"])
            for item, contribution in zip(items, values):
                item.contribution = contribution
            c.classification = classify(items, c.score, self.run.configuration["scoring"])
        return f"{len(self.candidates)} candidates scored with capped evidence groups; scores are not probabilities"

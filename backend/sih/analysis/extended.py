"""Dataset-wide comparative evidence, using stored alignments and bounded follow-up work."""

import json
from collections import defaultdict
from dataclasses import asdict
from pathlib import Path

import Bio
from Bio.Seq import Seq
from sih.ingest import sha256
from sih.models import (
    Allele,
    Candidate,
    CandidateFragment,
    EvidenceItem,
    FamilyObservation,
    FragmentFamily,
    FragmentMembership,
    GenomeSequence,
    Hit,
    NucleotideComparison,
    ProteinFamily,
    SiteAssignment,
)
from sqlalchemy import delete, select

from .comparative import allele_at_site, insertions, map_boundary
from .nucleotide import compare_dna, provenance
from .tools import Unavailable, cached_mmseqs_search, execute, fasta, parse_domtbl, parse_mmseqs


class ComparativeAnalyses:
    def terminal_search(self):
        """Search inferred fragments independently, remapping hits to original protein residues."""
        from sih.models import DatabaseVersion, ReferenceEntry

        fs = list(
            self.s.scalars(
                select(CandidateFragment)
                .join(Candidate)
                .where(Candidate.run_id == self.run.id, CandidateFragment.kind.in_(["IntN", "IntC"]))
            )
        )
        by_id = {f.id: f for f in fs if f.sequence}
        if not by_id:
            return
        query = self.root / "terminal-fragments.fasta"
        fasta(query, ((f.id, f.sequence) for f in by_id.values()))
        for db in self.s.scalars(
            select(DatabaseVersion).where(
                DatabaseVersion.active.is_(True), DatabaseVersion.kind.in_(["intein_fasta", "intein_hmm"])
            )
        ):
            directory = self.root / f"terminals-{db.id}"
            kinds = {
                e.name: e.kind
                for e in self.s.scalars(select(ReferenceEntry).where(ReferenceEntry.database_id == db.id))
            }
            try:
                if db.kind == "intein_fasta":
                    path, version = cached_mmseqs_search(
                        query, Path(db.path), directory, self.params["max_evalue"], self.threads, self.memory
                    )
                    rows, method = parse_mmseqs(path), "MMseqs2 reference similarity"
                else:
                    path = directory / "domains.tsv"
                    _, version = execute(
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
                            db.path,
                            str(query),
                        ],
                        directory,
                    )
                    rows, method = parse_domtbl(path), "HMMER hmmsearch"
                for row in rows:
                    f = by_id[int(row.pop("query"))]
                    row["query_start"] += f.start
                    row["query_end"] += f.start
                    self.s.add(
                        Hit(
                            run_id=self.run.id,
                            protein_id=f.protein_id,
                            database_id=db.id,
                            kind=kinds.get(row["target"], "unknown"),
                            method=method,
                            raw_path=str(path),
                            software_version=version,
                            **row,
                        )
                    )
            except Unavailable:
                # The relevant full-protein stage already records the unavailable executable.
                continue
        self.s.flush()
        for c in self.candidates:
            self.s.execute(
                delete(EvidenceItem).where(
                    EvidenceItem.candidate_id == c.id,
                    EvidenceItem.code.in_(
                        [
                            "complementary_hmm",
                            "complementary_homology",
                            "single_intein_hit",
                            "no_intein_evidence",
                            "intein_not_assessed",
                        ]
                    ),
                )
            )
            self.intein_evidence(c, self.s.get(Hit, c.hit_a_id), self.s.get(Hit, c.hit_b_id))

    def all_alleles(self):
        by_target = defaultdict(list)
        for h in self.s.scalars(select(Hit).where(Hit.run_id == self.run.id, Hit.kind == "host")):
            by_target[h.target_protein_id].append(h)
        complete = defaultdict(list)
        for h in self.s.scalars(select(Hit).where(Hit.run_id == self.run.id, Hit.kind == "complete")):
            complete[h.protein_id].append(h)
        count = 0
        for c in self.candidates:
            seen = {a.protein_id for a in self.s.scalars(select(Allele).where(Allele.candidate_id == c.id))}
            occupied = 0
            for h in sorted(by_target[c.reference_id], key=lambda h: -(h.identity or 0)):
                p = self.proteins[h.protein_id]
                if p.id in seen or p.genome_id == c.genome_id or p.source != "ANNOTATED CDS":
                    continue
                found = allele_at_site(h, c.breakpoint)
                if not found:
                    continue
                state, position = found
                if state == "insertion":
                    ins = position
                    domains = [
                        d
                        for d in complete[p.id]
                        if d.query_start < ins.query_end and d.query_end > ins.query_start
                    ]
                    if ins.query_end - ins.query_start < 20 or not domains:
                        continue
                    state, position = "contiguous_supported", ins.query_start
                    explanation = f"Insertion {ins.query_start + 1}–{ins.query_end} at comparator site {c.breakpoint}; alignment hit {h.id}; complete intein hit {domains[0].id}."
                    occupied += 1
                else:
                    if any(d.query_start <= position <= d.query_end for d in complete[p.id]):
                        continue
                    state = "putative_empty"
                    explanation = f"Both aligned flanks span comparator site {c.breakpoint} without an insertion at the junction; alignment hit {h.id}."
                self.s.add(
                    Allele(
                        candidate_id=c.id,
                        protein_id=p.id,
                        state=state,
                        junction=position,
                        context=p.sequence[max(0, position - 8) : position]
                        + "|"
                        + p.sequence[position : position + 8],
                        explanation=explanation,
                    )
                )
                seen.add(p.id)
                count += 1
            if occupied:
                self.evidence(
                    c,
                    "contiguous_allele",
                    "comparative",
                    f"{occupied} distinct proteins have a same-site insertion overlapping complete-intein evidence; allele records retain alignment/hit IDs.",
                )
        self.s.flush()
        return f"{count} additional homologous alleles mapped through observed alignments; empty/contiguous state requires both junction flanks"

    def dna_comparisons(self):
        count = 0
        for c in self.candidates:
            a, b = self.proteins[c.protein_a_id], self.proteins[c.protein_b_id]
            # Preserve the original screening warnings, but add independently inspectable DNA.
            eligible = c.same_strand and (
                (a.strand == 1 and a.start < b.start) or (a.strand == -1 and a.start > b.start)
            )
            ref = self.proteins[c.reference_id]
            start, end = min(a.start, b.start), max(a.end, b.end)
            dna = self.s.get(GenomeSequence, c.genome_id)
            query = dna.sequence[start:end] if dna and eligible else ""
            if a.strand == -1:
                query = str(Seq(query).reverse_complement())
            result = compare_dna(query, ref.nucleotide, a.translation_table)
            if not eligible:
                result.explanation = "Opposite strands or incompatible transcript order; concatenating genomic DNA would be misleading."
            path = self.root / f"nucleotide-{c.id}.json"
            path.write_text(json.dumps(provenance(result), indent=2))
            values = asdict(result)
            values.pop("events")
            self.s.add(
                NucleotideComparison(
                    candidate_id=c.id,
                    comparator_id=ref.id,
                    query_start=start,
                    query_end=end,
                    query_strand=a.strand,
                    target_end=len(ref.nucleotide),
                    software_version=Bio.__version__,
                    raw_path=str(path),
                    **values,
                )
            )
            if result.conclusion == "SINGLE_INDEL_RESTORES_OPEN_READING_FRAME":
                self.evidence(
                    c,
                    "dna_single_indel",
                    "artifacts",
                    result.explanation,
                    method="Biopython nucleotide global alignment and in-silico gap correction",
                    raw=str(path),
                )
            elif result.conclusion == "ALIGNED_INTERNAL_STOP":
                self.evidence(
                    c,
                    "dna_internal_stop",
                    "artifacts",
                    result.explanation,
                    method="Biopython nucleotide alignment",
                    raw=str(path),
                )
            count += result.status == "COMPLETED"
        message = f"{count}/{len(self.candidates)} comparative DNA alignments completed; bounded to 25 million cells per locus. Intron/programmed frameshift/bypass mechanisms remain unresolved, never inferred from absence of a simple indel."
        if count < len(self.candidates):
            from .pipeline import Partial

            raise Partial(message)
        return message

    def fragment_families(self):
        from sih.models import Candidate

        for kind in ("IntN", "IntC"):
            fragments = list(
                self.s.scalars(
                    select(CandidateFragment)
                    .join(Candidate)
                    .where(Candidate.run_id == self.run.id, CandidateFragment.kind == kind)
                )
            )
            sequences = defaultdict(list)
            for f in fragments:
                if f.sequence:
                    sequences[f.sequence].append(f)
            representatives = {fs[0].id: fs[0] for fs in sequences.values()}
            groups = {fid: [fid] for fid in representatives}
            long = {fid: f for fid, f in representatives.items() if len(f.sequence) >= 20}
            raw = self.root / f"fragment-families-{kind}"
            raw.mkdir(exist_ok=True)
            method = "Exact sequence groups for fragments shorter than 20 aa"
            if len(long) > 1:
                query = raw / "fragments.fasta"
                fasta(query, ((fid, f.sequence) for fid, f in long.items()))
                try:
                    execute(
                        [
                            "mmseqs",
                            "easy-cluster",
                            str(query),
                            str(raw / "clusters"),
                            str(raw / "tmp"),
                            "--min-seq-id",
                            "0.3",
                            "-c",
                            "0.7",
                            "--cov-mode",
                            "0",
                            "--threads",
                            str(self.threads),
                        ],
                        raw,
                    )
                    for fid in long:
                        groups.pop(fid)
                    for line in (raw / "clusters_cluster.tsv").read_text().splitlines():
                        rep, member = map(int, line.split("\t"))
                        groups.setdefault(rep, []).append(member)
                    method = (
                        "MMseqs2 easy-cluster: identity 0.3, bidirectional coverage 0.7; <20 aa exact-only"
                    )
                except Unavailable:
                    method = (
                        "Exact sequence groups; MMseqs2 unavailable, remote family relationships NOT ASSESSED"
                    )
            (raw / "method.json").write_text(json.dumps(dict(method=method, sequences=len(representatives))))
            for rep, members in groups.items():
                seq = representatives[rep].sequence
                family = FragmentFamily(
                    project_id=self.run.project_id,
                    run_id=self.run.id,
                    kind=kind,
                    name=f"SIH-{kind}-{sha256(seq)[:12]}",
                    representative_sequence=seq,
                    method=method,
                    raw_path=str(raw),
                )
                self.s.add(family)
                self.s.flush()
                for member in members:
                    for f in sequences[representatives[member].sequence]:
                        self.s.add(FragmentMembership(family_id=family.id, fragment_id=f.id))

    def mapped_recurrence(self):
        by_family = defaultdict(list)
        for c in self.candidates:
            by_family[c.family].append(c)
        groups = defaultdict(list)
        for candidates in by_family.values():
            canonical = min(
                (self.proteins[c.reference_id] for c in candidates), key=lambda p: (p.sequence_hash, p.id)
            )
            for c in candidates:
                source = self.proteins[c.reference_id]
                mapped, hit_id = c.breakpoint, None
                method = "Identical comparator sequence"
                if source.sequence != canonical.sequence:
                    h = self.s.scalar(
                        select(Hit)
                        .where(
                            Hit.run_id == self.run.id,
                            Hit.protein_id == source.id,
                            Hit.target_protein_id == canonical.id,
                            Hit.kind == "host",
                        )
                        .order_by(Hit.identity.desc())
                    )
                    if h is None:
                        continue
                    mapped = map_boundary(h, c.breakpoint)
                    if mapped is None:
                        continue
                    hit_id, method = (
                        h.id,
                        "Observed homolog alignment; both junction residues map without a gap",
                    )
                assignment = SiteAssignment(
                    candidate_id=c.id,
                    canonical_protein_id=canonical.id,
                    position=mapped,
                    context=canonical.sequence[max(0, mapped - 8) : mapped]
                    + "|"
                    + canonical.sequence[mapped : mapped + 8],
                    mapping_hit_id=hit_id,
                    method=method,
                )
                self.s.add(assignment)
                groups[(canonical.id, mapped)].append((c, assignment))
        for group in groups.values():
            # Exact full-genome duplicates cannot supply recurrence support.
            hashes = {sha256(self.s.get(GenomeSequence, c.genome_id).sequence) for c, _ in group}
            genomes = {c.genome_id for c, _ in group}
            for c, assignment in group:
                assignment.independent_sequence_groups = len(hashes)
                if len(hashes) > 1:
                    self.evidence(
                        c,
                        "recurrence",
                        "comparative",
                        f"Mapped insertion site in {len(genomes)} genomes, {len(hashes)} distinct genome sequences. Exact duplicates collapsed; phylogenetic independence is NOT established.",
                    )
        self.fragment_families()
        self.family_architectures()
        return f"{len(groups)} alignment-mapped insertion sites; separate IntN/IntC families and family architecture observations stored"

    def family_architectures(self):
        families = list(self.s.scalars(select(ProteinFamily).where(ProteinFamily.run_id == self.run.id)))
        by_rep = {f.representative_id: f for f in families}
        observations = set()
        for h in self.s.scalars(
            select(Hit).where(
                Hit.run_id == self.run.id, Hit.kind == "host", Hit.target_protein_id.in_(by_rep)
            )
        ):
            p, ref = self.proteins[h.protein_id], self.proteins[h.target_protein_id]
            coverage = (h.target_end - h.target_start) / max(1, len(ref.sequence))
            kinds = []
            if coverage < 0.85 and h.target_start <= 0.1 * len(ref.sequence):
                kinds.append("N-terminal fragment")
            if coverage < 0.85 and h.target_end >= 0.9 * len(ref.sequence):
                kinds.append("C-terminal fragment")
            if len(p.sequence) > 1.3 * len(ref.sequence):
                kinds.append("Unusually long homolog")
            if len(p.sequence) < 0.7 * len(ref.sequence):
                kinds.append("Short/truncated homolog")
            kinds += [
                "Internal insertion"
                for i in insertions(h)
                if i.query_end - i.query_start >= 20
                and i.reference_position > 10
                and i.reference_position < len(ref.sequence) - 10
            ]
            for kind in set(kinds):
                key = (by_rep[ref.id].id, p.id, kind)
                if key in observations:
                    continue
                observations.add(key)
                self.s.add(
                    FamilyObservation(
                        family_id=key[0],
                        protein_id=p.id,
                        kind=kind,
                        length_ratio=len(p.sequence) / len(ref.sequence),
                        query_start=h.query_start,
                        query_end=h.query_end,
                        reference_start=h.target_start,
                        reference_end=h.target_end,
                        hit_id=h.id,
                        explanation="Alignment-based architecture relative to the family representative; not an intein call or an orthology assignment.",
                    )
                )

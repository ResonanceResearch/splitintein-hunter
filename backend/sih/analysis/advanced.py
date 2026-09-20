"""Optional local evidence adapters. Raw scores never become splicing probabilities.

Resources are supplied through checksum-verified manifests, not implicit downloads.
Optional failures are recorded per candidate and cannot abort core discovery.
"""

import csv
import hashlib
import json
import re
from pathlib import Path

from Bio import SeqIO
from sih.models import AdvancedResult, CandidateFragment, DatabaseVersion, FragmentMembership, ReferenceEntry
from sqlalchemy import select

from .tools import Unavailable, execute, fasta


def load_manifest(path: str, module: str):
    if not path or not Path(path).is_file():
        raise Unavailable(f"DATABASE NOT INSTALLED: {module} resource manifest")
    file = Path(path).resolve()
    data = json.loads(file.read_text())
    if not all(data.get(k) for k in ("name", "version", "source", "license", "files")):
        raise ValueError("Resource manifest requires name, version, source, license and checksummed files")
    base = file.parent
    verified = set()
    for name, expected in data["files"].items():
        p = (base / name).resolve()
        if not p.is_relative_to(base) or not p.is_file():
            raise ValueError(f"Resource file missing or outside manifest directory: {name}")
        digest = hashlib.sha256()
        with p.open("rb") as stream:
            for chunk in iter(lambda: stream.read(1024 * 1024), b""):
                digest.update(chunk)
        if digest.hexdigest() != expected:
            raise ValueError(f"Resource checksum mismatch: {name}")
        verified.add(p)
    data["_base"] = base
    data["_verified"] = verified
    data["_manifest_hash"] = hashlib.sha256(file.read_bytes()).hexdigest()
    return data


def resource(data, key, directory=False, prefix=False):
    p = (data["_base"] / data[key]).resolve()
    if not p.is_relative_to(data["_base"]):
        raise ValueError("Resource path escapes manifest directory")
    files = (
        list(p.rglob("*"))
        if directory and p.is_dir()
        else list(p.parent.glob(p.name + "*"))
        if prefix
        else [p]
    )
    files = [f for f in files if f.is_file()]
    if not files or any(f.resolve() not in data["_verified"] for f in files):
        raise ValueError(f"All files used by {key} must be covered by the resource manifest")
    return p


def parse_hhr(path):
    target = None
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            target = line[1:].strip()
        elif target and line.startswith("Probab="):
            fields = dict(re.findall(r"([A-Za-z_-]+)=\s*([^\s]+)", line))
            if "Probab" not in fields or "E-value" not in fields:
                raise ValueError("Unsupported HH-suite result schema")
            yield dict(
                target=target,
                metric="HH-suite homology probability (%)",
                value=float(fields["Probab"]),
                evalue=float(fields["E-value"]),
            )
            target = None


def parse_inteinfinder(path):
    with Path(path).open() as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        if not reader.fieldnames or not {"query", "intein_target", "overall_check"}.issubset(
            reader.fieldnames
        ):
            raise ValueError("Unsupported InteinFinder checked-results schema")
        for row in reader:
            yield row


def hhsearch(query, directory, manifest, threads):
    data = load_manifest(manifest, "HH-suite")
    prefix = resource(data, "database_prefix", prefix=True)
    output = directory / "matches.hhr"
    _, version = execute(
        ["hhsearch", "-i", str(query), "-d", str(prefix), "-o", str(output), "-cpu", str(threads)], directory
    )
    return list(parse_hhr(output)), version, data, output


def inteinfinder(query, directory, manifest, threads):
    data = load_manifest(manifest, "InteinFinder")
    inteins = resource(data, "inteins")
    smp = resource(data, "smp_dir", directory=True)
    config = directory / "config.toml"
    output = directory / "output"
    cfg = dict(
        queries=str(query),
        out_dir=str(output),
        inteins=str(inteins),
        smp_dir=str(smp),
        threads=threads,
        remove_aln_files=False,
    )
    config.write_text("\n".join(f"{k} = {json.dumps(v)}" for k, v in cfg.items()))
    _, version = execute(["InteinFinder", str(config)], directory)
    if not (output / "_done").is_file():
        raise ValueError("InteinFinder did not produce its completion marker")
    path = output / "results" / "2_intein_hit_checks.tsv"
    records = list(parse_inteinfinder(path))
    rows = [
        dict(
            target=r["intein_target"],
            metric="InteinFinder overall check",
            value=None,
            evalue=None,
            explanation=f"InteinFinder check: {r['overall_check']}; run on an inferred reconstructed precursor, not an observed single ORF.",
        )
        for r in records
    ]
    return rows, version, data, path


def foldseek(sequence, directory, manifest, threads, candidate_id):
    data = load_manifest(manifest, "Foldseek")
    structures = data.get("queries", {})
    record = structures.get(str(candidate_id))
    digest = hashlib.sha256(sequence.encode()).hexdigest()
    if not record or record.get("sequence_sha256") != digest or not record.get("method"):
        raise Unavailable(
            "DATABASE NOT INSTALLED: structure and prediction/experimental provenance for this exact reconstructed sequence"
        )
    data["query_structure"] = record["path"]
    query = resource(data, "query_structure")
    observed = [str(r.seq) for r in SeqIO.parse(query, "pdb-atom")]
    if sequence not in observed:
        raise ValueError("PDB chain sequence does not match the reconstructed candidate exactly")
    target = resource(data, "database_prefix", prefix=True)
    path = directory / "matches.tsv"
    _, version = execute(
        [
            "foldseek",
            "easy-search",
            str(query),
            str(target),
            str(path),
            str(directory / "tmp"),
            "--threads",
            str(threads),
            "--format-output",
            "query,target,evalue,bits,qtmscore,ttmscore",
        ],
        directory,
    )
    rows = []
    for line in path.read_text().splitlines():
        fields = line.split("\t")
        if len(fields) != 6:
            raise ValueError("Unexpected Foldseek output columns")
        rows.append(
            dict(
                target=fields[1],
                metric="Query-normalized TM-score",
                value=float(fields[4]),
                evalue=float(fields[2]),
                explanation=f"Target-normalized TM-score {fields[5]}. Structure provenance: {record['method']}. Structural similarity is not evidence of measured splicing.",
            )
        )
    return rows, version, data, path


def plm(sequences, directory, manifest, references):
    try:
        import torch
        import transformers
    except ImportError:
        raise Unavailable("DEPENDENCY UNAVAILABLE: torch and transformers for local ESM embeddings") from None
    data = load_manifest(manifest, "ESM embeddings")
    model_path = resource(data, "model_directory", directory=True)
    tokenizer = transformers.AutoTokenizer.from_pretrained(
        str(model_path), local_files_only=True, trust_remote_code=False
    )
    model = transformers.AutoModel.from_pretrained(
        str(model_path), local_files_only=True, trust_remote_code=False, use_safetensors=True
    ).eval()
    if getattr(model.config, "model_type", "") != "esm":
        raise ValueError("This adapter requires a local ESM model, not arbitrary remote model code")
    max_length = int(getattr(model.config, "max_position_embeddings", 1026)) - 2

    def embed(seq):
        if len(seq) > max_length:
            raise ValueError("Sequence exceeds the model context; implicit truncation is forbidden")
        inputs = tokenizer(seq, return_tensors="pt", return_special_tokens_mask=True)
        special = inputs.pop("special_tokens_mask")
        with torch.inference_mode():
            states = model(**inputs).last_hidden_state
        mask = (inputs["attention_mask"] * (1 - special)).unsqueeze(-1)
        return (states * mask).sum(1) / mask.sum(1).clamp(min=1)

    rows = []
    embeddings = {}
    for kind, sequence in sequences.items():
        if not sequence:
            continue
        query = embed(sequence)
        for name, seq, ref_kind in references:
            if ref_kind != kind:
                continue
            if seq not in embeddings:
                embeddings[seq] = embed(seq)
            score = float(torch.nn.functional.cosine_similarity(query, embeddings[seq]).item())
            rows.append(
                dict(
                    target=name, metric=f"ESM {kind} mean-residue embedding cosine", value=score, evalue=None
                )
            )
    rows.sort(key=lambda r: -r["value"])
    path = directory / "embedding-similarities.json"
    path.write_text(
        json.dumps(
            dict(
                model=data["name"],
                revision=data["version"],
                pooling="mean residue tokens; exclude padding/BOS/EOS",
                results=rows,
            ),
            indent=2,
        )
    )
    return rows[:20], f"transformers {transformers.__version__}; torch {torch.__version__}", data, path


def optional_analyses(pipeline):
    p = pipeline
    enabled = {
        name: p.run.configuration.get(name + "_enabled", False)
        for name in ("inteinfinder", "hhsearch", "plm", "foldseek")
    }
    if not any(enabled.values()):
        return "NOT RUN", "Optional local analyses disabled in this run configuration"
    selected = sorted(p.candidates, key=lambda c: -c.score)[
        : p.run.configuration.get("advanced_max_candidates", 10)
    ]
    statuses = []
    for c in selected:
        fs = {
            f.kind: f.sequence
            for f in p.s.scalars(select(CandidateFragment).where(CandidateFragment.candidate_id == c.id))
        }
        sequence = fs.get("IntN", "") + fs.get("IntC", "")
        if not sequence:
            continue
        for module, active in enabled.items():
            if not active:
                continue
            directory = p.root / "advanced" / str(c.id) / module
            directory.mkdir(parents=True, exist_ok=True)
            query = directory / "query.fasta"
            fasta(query, [(f"SIH_{c.id}_reconstructed_UNCONFIRMED", sequence)])
            params = dict(
                sequence_sha256=hashlib.sha256(sequence.encode()).hexdigest(),
                threads=p.threads,
                config_manifest=p.run.configuration.get(module + "_manifest", ""),
            )
            try:
                if module == "hhsearch":
                    # Only paired families shared with this candidate contribute homologues.
                    memberships = {}
                    for fragment, membership in p.s.execute(
                        select(CandidateFragment, FragmentMembership).join(
                            FragmentMembership, FragmentMembership.fragment_id == CandidateFragment.id
                        )
                    ):
                        memberships.setdefault(fragment.candidate_id, {})[fragment.kind] = (
                            membership.family_id,
                            fragment.sequence,
                        )
                    own = memberships.get(c.id, {})
                    homologues = [(f"SIH_{c.id}_reconstructed_UNCONFIRMED", sequence)]
                    seen = {sequence}
                    for cid, member in memberships.items():
                        if all(
                            k in own and k in member and own[k][0] == member[k][0] for k in ("IntN", "IntC")
                        ):
                            seq = member["IntN"][1] + member["IntC"][1]
                            if seq not in seen:
                                homologues.append((f"SIH_{cid}_reconstructed_UNCONFIRMED", seq))
                                seen.add(seq)
                    fasta(query, homologues)
                    params["distinct_family_sequences"] = len(homologues)
                    params["query_interpretation"] = (
                        "Inferred concatenated IntN/IntC sequences; no measured splicing implied"
                    )
                    if len(homologues) > 1:
                        alignment, _ = execute(
                            ["mafft", "--auto", "--thread", str(p.threads), str(query)],
                            directory / "family-alignment",
                        )
                        query = alignment
                    rows, version, data, path = hhsearch(
                        query, directory, params["config_manifest"], p.threads
                    )
                elif module == "inteinfinder":
                    precursor = fs.get("N-extein", "") + sequence + fs.get("C-extein", "")
                    fasta(query, [(f"SIH_{c.id}_inferred_precursor", precursor)])
                    params["sequence_sha256"] = hashlib.sha256(precursor.encode()).hexdigest()
                    rows, version, data, path = inteinfinder(
                        query, directory, params["config_manifest"], p.threads
                    )
                elif module == "foldseek":
                    rows, version, data, path = foldseek(
                        sequence, directory, params["config_manifest"], p.threads, c.id
                    )
                else:
                    refs = []
                    for db in p.s.scalars(
                        select(DatabaseVersion).where(
                            DatabaseVersion.active.is_(True), DatabaseVersion.kind == "intein_fasta"
                        )
                    ):
                        kinds = {
                            r.name: r.kind
                            for r in p.s.scalars(
                                select(ReferenceEntry).where(ReferenceEntry.database_id == db.id)
                            )
                        }
                        refs.extend(
                            (f"{db.id}:{r.id}", str(r.seq), kinds[r.id])
                            for r in SeqIO.parse(db.path, "fasta")
                            if kinds.get(r.id) in ("complete", "IntN", "IntC")
                        )
                    if not refs:
                        raise Unavailable("DATABASE NOT INSTALLED: intein sequences for PLM comparison")
                    rows, version, data, path = plm(
                        {"complete": sequence, "IntN": fs.get("IntN", ""), "IntC": fs.get("IntC", "")},
                        directory,
                        params["config_manifest"],
                        refs,
                    )
                for row in rows or [
                    dict(
                        target="",
                        metric="",
                        value=None,
                        evalue=None,
                        explanation="Completed with no reported matches; absence is not proof against intein identity.",
                    )
                ]:
                    row.setdefault(
                        "explanation",
                        "Optional supporting similarity on an inferred sequence. Raw method score is not a splicing probability and adds no uncalibrated bonus to the core score.",
                    )
                    p.s.add(
                        AdvancedResult(
                            candidate_id=c.id,
                            module=module,
                            status="COMPLETED",
                            query=str(query),
                            software_version=version,
                            database=data["name"],
                            database_version=data["version"],
                            parameters=params | {"manifest_sha256": data["_manifest_hash"]},
                            raw_path=str(path),
                            **row,
                        )
                    )
                statuses.append("COMPLETED")
            except Exception as exc:
                status = (
                    (
                        "DATABASE NOT INSTALLED"
                        if "DATABASE NOT INSTALLED" in str(exc)
                        else "DEPENDENCY UNAVAILABLE"
                    )
                    if isinstance(exc, Unavailable)
                    else "FAILED"
                )
                p.s.add(
                    AdvancedResult(
                        candidate_id=c.id,
                        module=module,
                        status=status,
                        query=str(query),
                        parameters=params,
                        explanation=str(exc),
                        raw_path=str(directory),
                    )
                )
                statuses.append(status)
    return (
        "COMPLETED" if all(s == "COMPLETED" for s in statuses) else "PARTIAL",
        f"{len(selected)} candidates selected; {len(statuses)} optional module executions. Inspect individual results for unavailable resources or failures. No opaque scores added.",
    )

"""No shell interpolation. Every tool execution records exact argv, version and raw output."""

import json
import shutil
import subprocess
from pathlib import Path

TOOLS = {
    "mmseqs": ["version"],
    "hmmsearch": ["-h"],
    "mafft": ["--version"],
    "diamond": ["version"],
    "hhsearch": ["-h"],
    "phanotate.py": ["-h"],
    "InteinFinder": ["--version"],
    "foldseek": ["version"],
}


class Unavailable(RuntimeError):
    pass


def version(executable: str) -> str:
    if not shutil.which(executable):
        raise Unavailable(f"DEPENDENCY UNAVAILABLE: {executable}")
    run = subprocess.run(
        [executable, *TOOLS.get(executable, ["--version"])],
        capture_output=True,
        text=True,
        timeout=20,
        check=False,
    )
    return (run.stdout + run.stderr).strip()[:1500]


def capabilities() -> list[dict]:
    result = []
    for name in TOOLS:
        try:
            result.append(dict(name=name, status="AVAILABLE", version=version(name)))
        except (Unavailable, subprocess.SubprocessError, OSError) as exc:
            result.append(dict(name=name, status="DEPENDENCY UNAVAILABLE", version=str(exc)))
    return result


def execute(argv: list[str], directory: Path, timeout: int = 7200) -> tuple[Path, str]:
    directory.mkdir(parents=True, exist_ok=True)
    ver = version(argv[0])
    (directory / "command.json").write_text(json.dumps(dict(argv=argv, version=ver), indent=2))
    out = directory / "stdout.txt"
    err = directory / "stderr.txt"
    with out.open("w") as stdout, err.open("w") as stderr:
        result = subprocess.run(argv, stdout=stdout, stderr=stderr, timeout=timeout, check=False)
    if result.returncode:
        raise RuntimeError(f"{argv[0]} exited {result.returncode}; inspect {err}")
    return out, ver


def fasta(path: Path, sequences):
    path.write_text("".join(f">{name}\n{seq}\n" for name, seq in sequences))


def mmseqs_search(query: Path, target: Path, directory: Path, evalue: float, threads: int, memory: str):
    output = directory / "matches.tsv"
    _, ver = execute(
        [
            "mmseqs",
            "easy-search",
            str(query),
            str(target),
            str(output),
            str(directory / "tmp"),
            "--format-output",
            "query,target,pident,alnlen,qstart,qend,tstart,tend,evalue,bits,qlen,tlen,qaln,taln",
            "-a",
            "1",
            "-e",
            str(evalue),
            "--threads",
            str(threads),
            "--max-seqs",
            "300",
            "--split-memory-limit",
            memory,
            "-s",
            "7.5",
        ],
        directory,
    )
    return output, ver


def parse_mmseqs(path: Path):
    for line in path.read_text().splitlines():
        if not line.strip():
            continue
        f = line.split("\t")
        yield dict(
            query=f[0],
            target=f[1],
            identity=float(f[2]) / 100,
            query_start=int(f[4]) - 1,
            query_end=int(f[5]),
            target_start=int(f[6]) - 1,
            target_end=int(f[7]),
            evalue=float(f[8]),
            bits=float(f[9]),
            target_length=int(f[11]),
            query_alignment=f[12],
            target_alignment=f[13],
        )


def parse_domtbl(path: Path):
    for line in path.read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        f = line.split(maxsplit=22)
        # hmmsearch: target=protein; query=HMM. Convert 1-based inclusive to 0-based half-open.
        yield dict(
            query=f[0],
            target=f[3],
            target_length=int(f[5]),
            evalue=float(f[12]),
            bits=float(f[13]),
            target_start=int(f[15]) - 1,
            target_end=int(f[16]),
            query_start=int(f[17]) - 1,
            query_end=int(f[18]),
            identity=None,
        )


def cached_mmseqs_search(
    query: Path, target: Path, directory: Path, evalue: float, threads: int, memory: str
):
    """Immutable content-addressed search results; changing reporting filters never calls this."""
    import hashlib

    from sih.config import DATA

    ver = version("mmseqs")
    digest = hashlib.sha256()
    for path in (query, target):
        digest.update(path.read_bytes())
    digest.update(
        json.dumps(
            dict(version=ver, evalue=evalue, threads=threads, memory=memory, format="mmseqs-14columns-v1"),
            sort_keys=True,
        ).encode()
    )
    cached = DATA / "tool-cache" / digest.hexdigest()
    marker = cached / "complete.json"
    if marker.exists():
        info = json.loads(marker.read_text())
        result = cached / "matches.tsv"
        if result.exists() and hashlib.sha256(result.read_bytes()).hexdigest() == info["sha256"]:
            directory.mkdir(parents=True, exist_ok=True)
            (directory / "cache-reuse.json").write_text(
                json.dumps(dict(source=str(result), cache_key=digest.hexdigest(), version=ver), indent=2)
            )
            return result, ver
    # Failed execution never creates the completion marker.
    result, ver = mmseqs_search(query, target, cached, evalue, threads, memory)
    marker.write_text(json.dumps(dict(sha256=hashlib.sha256(result.read_bytes()).hexdigest())))
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "cache-reuse.json").write_text(
        json.dumps(dict(source=str(result), cache_key=digest.hexdigest(), version=ver), indent=2)
    )
    return result, ver

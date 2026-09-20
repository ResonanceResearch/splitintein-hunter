"""Batch EFetch with per-record isolation, durable raw responses, and checksum-verified cache."""

import io
import json
import time
from pathlib import Path

import httpx
from Bio import SeqIO
from sqlalchemy.orm import Session

from .config import DATA
from .ingest import parse_record, sha256
from .models import Genome

ENDPOINT = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"


class Retriever:
    def __init__(self, email: str, api_key: str = "", client=None, sleep=time.sleep):
        self.email = email
        self.api_key = api_key
        self.client = client or httpx.Client(timeout=120, follow_redirects=True)
        self.sleep = sleep
        self.last_request = 0.0
        self.raw_dir = DATA / "raw"
        self.raw_dir.mkdir(parents=True, exist_ok=True)
        self.cache_dir = DATA / "accession-cache"
        self.cache_dir.mkdir(parents=True, exist_ok=True)

    def cache_path(self, accession: str) -> Path:
        return self.cache_dir / f"{sha256(accession)}.json"

    def cached(self, accession: str):
        pointer = self.cache_path(accession)
        if not pointer.exists():
            return None
        info = json.loads(pointer.read_text())
        path = Path(info["path"])
        if not path.exists() or sha256(path.read_text()) != info["checksum"]:
            return None
        records = list(SeqIO.parse(path, "genbank"))
        match = next((r for r in records if r.id == info["version"]), None)
        return (match, path) if match else None

    def request(self, accessions: list[str]):
        delay = 0.11 if self.api_key else 0.35
        body = dict(
            db="nuccore",
            id=",".join(accessions),
            rettype="gbwithparts",
            retmode="text",
            tool="SplitInteinHunter",
            email=self.email,
        )
        if self.api_key:
            body["api_key"] = self.api_key
        for attempt in range(5):
            self.sleep(max(0, delay - (time.monotonic() - self.last_request)))
            self.last_request = time.monotonic()
            try:
                response = self.client.post(ENDPOINT, data=body)
                if response.status_code == 429 or response.status_code >= 500:
                    self.sleep(min(60, max(2**attempt, float(response.headers.get("retry-after", 0)))))
                    continue
                response.raise_for_status()
                text = response.text
                path = self.raw_dir / f"efetch-{sha256(text)}.gbff"
                path.write_text(text)
                records = list(SeqIO.parse(io.StringIO(text), "genbank"))
                return records, path
            except (httpx.HTTPError, ValueError) as exc:
                if attempt == 4:
                    # Never persist request body, URL query, or API key in logs/errors.
                    raise RuntimeError(f"NCBI retrieval failed ({type(exc).__name__})") from None
                self.sleep(2**attempt)
        raise RuntimeError("NCBI rate limit or server unavailable after retries")

    def resolve(self, accessions: list[str]) -> tuple[dict, dict]:
        found, errors = {}, {}
        pending = []
        for acc in dict.fromkeys(accessions):
            cached = self.cached(acc)
            if cached:
                found[acc] = cached
            else:
                pending.append(acc)
        if not pending:
            return found, errors
        try:
            records, path = self.request(pending)
            for acc in pending:
                # Never match a replaced/retired accession by response position.
                record = next(
                    (
                        r
                        for r in records
                        if acc == r.id
                        or ("." not in acc and acc in r.annotations.get("accessions", [r.id.split(".")[0]]))
                    ),
                    None,
                )
                if record:
                    found[acc] = (record, path)
                    self.cache_path(acc).write_text(
                        json.dumps(dict(path=str(path), version=record.id, checksum=sha256(path.read_text())))
                    )
                else:
                    errors[acc] = "Accession not returned or replaced; identity not verified"
        except RuntimeError as exc:
            errors = dict.fromkeys(pending, str(exc))
        # Bisect failed subsets so one retired accession cannot poison a valid batch.
        if len(pending) > 1 and len(errors) == len(pending):
            mid = len(pending) // 2
            for subset in (pending[:mid], pending[mid:]):
                good, bad = self.resolve(subset)
                found.update(good)
                for acc in good:
                    errors.pop(acc, None)
                errors.update(bad)
        return found, errors

    def fetch(self, session: Session, genomes: list[Genome], prefer_refseq: bool = True):
        primary = {g.id: (g.refseq if prefer_refseq and g.refseq else g.genbank) for g in genomes}
        found, errors = self.resolve(list(primary.values()))
        fallback = {
            g.id: g.genbank if primary[g.id] == g.refseq else g.refseq
            for g in genomes
            if primary[g.id] not in found
        }
        fallback = {k: v for k, v in fallback.items() if v}
        if fallback:
            secondary, secondary_errors = self.resolve(list(fallback.values()))
            found.update(secondary)
            errors.update(secondary_errors)
        for genome in genomes:
            acc = primary[genome.id]
            if acc not in found and fallback.get(genome.id) in found:
                acc = fallback[genome.id]
                genome.warnings = (
                    genome.warnings + "; Preferred accession unavailable; alternate used"
                ).strip("; ")
            if acc not in found:
                genome.fetch_status = "FAILED"
                genome.error = errors.get(
                    acc, "Record unavailable; check accession or upload GenBank manually"
                )
            else:
                try:
                    with session.begin_nested():
                        record, path = found[acc]
                        parse_record(session, genome, record, path, acc)
                except (ValueError, TypeError) as exc:
                    genome.fetch_status = "FAILED"
                    genome.error = str(exc)
            session.commit()

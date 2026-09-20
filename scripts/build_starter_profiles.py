"""Build explicitly labelled single-sequence HMM controls, not a diverse family-profile database."""

import json
import subprocess
import tempfile
from pathlib import Path

from Bio import SeqIO

manifest = json.loads(Path("references/starter-controls.json").read_text())
with tempfile.TemporaryDirectory() as work:
    directory = Path(work)
    source = directory / "source.fasta"
    source.write_text(manifest["text"])
    profiles = []
    for record in SeqIO.parse(source, "fasta"):
        seq = directory / f"{record.id}.fasta"
        out = directory / f"{record.id}.hmm"
        SeqIO.write(record, seq, "fasta")
        subprocess.run(
            ["hmmbuild", "--amino", "--singlemx", "-n", record.id, str(out), str(seq)],
            check=True,
            capture_output=True,
        )
        profiles.append(out.read_text())
    version = subprocess.run(
        ["hmmbuild", "-h"], capture_output=True, text=True, check=True
    ).stdout.splitlines()[1]
manifest.update(
    name="SIH single-sequence HMM controls",
    kind="intein_hmm",
    text="".join(profiles),
    source=manifest["source"] + "; hmmbuild --amino --singlemx; " + version,
)
for entry in manifest["entries"]:
    entry["citation"] += (
        "; SINGLE-SEQUENCE profile derived from the same reference as homology; not independent evidence"
    )
Path("references/starter-profiles.json").write_text(json.dumps(manifest, indent=2))

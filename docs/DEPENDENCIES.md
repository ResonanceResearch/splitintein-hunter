# Dependency verification (2026-09-19)

Versions are pinned for reproducibility and every external run records the executable's actual reported version. Current upstream status was checked before implementing bioinformatics adapters. A verified newest upstream release does not imply that every package in a supported distribution supplies that version.

| Component | Upstream checked | Supported/tested behavior | License/source |
|---|---|---|---|
| Biopython | 1.88 release, 2026-08-06 | SeqIO GenBank parsing, strand-aware feature extraction; local alignment; runtime version recorded | [Biopython license / BSD-compatible](https://biopython.org/), [license](https://github.com/biopython/biopython/blob/master/LICENSE.rst) |
| MMseqs2 | 18-8cc5c | `easy-search`, `easy-linclust`, custom 14-column alignments, `-a 1`, `--split-memory-limit`, local ARM64 execution | [GPLv3 source](https://github.com/soedinglab/MMseqs2), [release](https://github.com/soedinglab/MMseqs2/releases/tag/18-8cc5c), [CLI guide](https://github.com/soedinglab/MMseqs2/wiki) |
| HMMER | Current upstream 3.4; local 3.3.2 supported; container builds 3.4 from source | `hmmsearch --domtblout --domE`, `hmmbuild --amino --singlemx`; parsed per-domain i-E-value | [BSD 3-Clause](https://github.com/EddyRivasLab/hmmer), [official guide](https://eddylab.org/software/hmmer/CURRENT/Userguide.pdf) |
| MAFFT | Upstream 7.526; Debian 7.505 supported | `mafft --auto input.fasta`; raw FASTA output/version saved | [MAFFT official](https://mafft.ddbj.nig.ac.jp/alignment/software/), core BSD; extension licenses differ |
| InteinFinder | Upstream repository/docs checked; no versioned release established | Not integrated; availability detection only | [MIT or Apache 2](https://github.com/mooreryan/InteinFinder), [docs](https://mooreryan.github.io/InteinFinder/) |
| Optional DIAMOND/HH-suite/PHANOTATE/Foldseek/PLM | Not implemented | Availability probes only; no unsupported command-line contract asserted | Verify version/license/data terms before adding adapters |

NCBI's [E-utilities guidance](https://www.ncbi.nlm.nih.gov/books/NBK25497/) specifies batching and default limits of 3 requests/s without a key and 10/s with one. SIH uses POST EFetch with `db=nuccore`, `rettype=gbwithparts`, `retmode=text`, tool/email, and the optional key. It spaces requests conservatively, backs off on 429/5xx and isolates failures. The worker is deliberately single-process for a clear local rate limiter.

Python direct versions are in `pyproject.toml`; resolved versions in `requirements.lock`. Frontend exact versions are in `frontend/package.json` and `package-lock.json`. The production frontend is a static bundle; Vite serves development only. The frontend audit was rerun after upgrading Vite to 6.4.3 and reported zero vulnerabilities at that time.

Docker compiles the versioned MMseqs source, uses pinned Python/Node base tags and source-built HMMER 3.4 and a versioned Debian MAFFT package. Apt transitive packages/base tags are not yet all digest-locked; rebuildability is stronger than a floating `latest` deployment but not a fully hermetic supply-chain guarantee.

The HMMER source archive SHA-256 is `ca70d94fd0cf271bd7063423aabb116d42de533117343a9b27a65c17ff06fbf3`, verified against [Homebrew's maintained formula](https://github.com/Homebrew/homebrew-core/blob/HEAD/Formula/h/hmmer.rb). The container downloads the same release from the HTTPS MacPorts mirror because the upstream archive host's HTTPS connection failed during validation. ARM64 MMseqs2 additionally requires `libatomic1` at runtime.

PDF generation uses [ReportLab 4.5.1](https://pypi.org/project/reportlab/4.5.1/) (BSD), pinned with Pillow 12.3.0 and charset-normalizer 3.5.1 in the lock file. The Linux image also pins greenlet 3.5.6, which SQLAlchemy requires on that platform. Optional model/tool dependencies are separately described in `OPTIONAL_METHODS.md`; no optional model weights are silently downloaded.

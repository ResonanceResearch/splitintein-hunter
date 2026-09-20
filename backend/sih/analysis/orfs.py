from dataclasses import dataclass

from Bio.Seq import Seq


@dataclass(frozen=True)
class ORF:
    start: int
    end: int
    strand: int
    sequence: str
    nucleotide: str


def discover_orfs(dna: str, minimum: int = 15, offset: int = 0, table: int = 11) -> list[ORF]:
    """All start-to-first-stop ORFs in six frames, including alternative starts.

    Bacterial starts ATG/GTG/TTG; a terminal stop is required. Window-edge truncated ORFs
    are not reported as complete. Minus coordinates are mapped to original genomic DNA.
    """
    dna = dna.upper()
    result = []
    for strand, seq in ((1, dna), (-1, str(Seq(dna).reverse_complement()))):
        for frame in range(3):
            starts = []
            for pos in range(frame, len(seq) - 2, 3):
                codon = seq[pos : pos + 3]
                if codon in ("ATG", "GTG", "TTG"):
                    starts.append(pos)
                if codon not in ("TAA", "TAG", "TGA"):
                    continue
                for start in starts:
                    if (pos - start) // 3 < minimum:
                        continue
                    nt = seq[start : pos + 3]
                    aa = "M" + str(Seq(nt[3:-3]).translate(table=table))
                    a, b = (start, pos + 3) if strand == 1 else (len(dna) - pos - 3, len(dna) - start)
                    result.append(ORF(a + offset, b + offset, strand, aa, nt))
                starts = []
    return result

"""GTF file reading (RefSeq / NCBI Datasets format)."""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Dict, IO, Iterable, Iterator, List, Set

from .io_utils import open_text

ATTRIBUTE_RE = re.compile(r'(\S+)\s+"([^"]*)"')


def open_gtf(path):
    """Open a GTF file, transparently handling .gtf and gzip-compressed .gtf.gz."""
    return open_text(path)


@dataclass
class GtfRecord:
    chrom: str
    source: str
    feature: str
    start: int
    end: int
    strand: str
    attributes: Dict[str, str]
    line: str

    @property
    def gene(self) -> str:
        return self.attributes.get("gene", "")

    @property
    def transcript(self) -> str:
        return self.attributes.get("transcript_id", "")


def iter_gtf(handle: IO[str]) -> Iterator[GtfRecord]:
    for line in handle:
        if not line or line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 9:
            continue
        yield GtfRecord(
            chrom=fields[0],
            source=fields[1],
            feature=fields[2],
            start=int(fields[3]),
            end=int(fields[4]),
            strand=fields[6],
            attributes=dict(ATTRIBUTE_RE.findall(fields[8])),
            line=line if line.endswith("\n") else line + "\n",
        )


def read_gene_list(path) -> List[str]:
    genes: List[str] = []
    seen: Set[str] = set()
    with open(path) as handle:
        for raw in handle:
            gene = raw.strip()
            if gene and not gene.startswith("#") and gene.upper() not in seen:
                seen.add(gene.upper())
                genes.append(gene)
    return genes


def filter_gtf_by_genes(
    records: Iterable[GtfRecord], genes: Iterable[str]
) -> Iterator[GtfRecord]:
    wanted = {gene.upper() for gene in genes}
    for record in records:
        if record.gene.upper() in wanted:
            yield record

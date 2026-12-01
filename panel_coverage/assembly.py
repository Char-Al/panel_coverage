"""Lecture du rapport d'assemblage NCBI (correspondance accessions RefSeq <-> noms de chromosomes)."""

from __future__ import annotations

from typing import Dict


def read_assembly_report(path, ucsc_names: bool = False) -> Dict[str, str]:
    """Retourne {accession RefSeq: nom de chromosome} (Sequence-Name ou UCSC-style-name)."""
    mapping: Dict[str, str] = {}
    with open(path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 7:
                continue
            refseq = fields[6]
            name = fields[9] if ucsc_names and len(fields) > 9 and fields[9] != "na" else fields[0]
            if refseq and name and refseq != "na":
                mapping[refseq] = name
    return mapping


def write_chrom_map(path, mapping: Dict[str, str]) -> None:
    with open(path, "w") as handle:
        for refseq, name in sorted(mapping.items()):
            handle.write(f"{refseq}\t{name}\n")


def read_chrom_map(path) -> Dict[str, str]:
    mapping: Dict[str, str] = {}
    with open(path) as handle:
        for line in handle:
            if not line.strip():
                continue
            refseq, name = line.rstrip("\n").split("\t")[:2]
            mapping[refseq] = name
    return mapping

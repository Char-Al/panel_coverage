"""Lecture et filtrage du VCF ClinVar (GRCh38, chrom  = accessions RefSeq type NC_)."""

from __future__ import annotations

import gzip
from dataclasses import dataclass
from typing import Dict, Iterator, List

PATHOGENIC_TERMS = {"pathogenic", "likely_pathogenic"}


def open_text(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, "rt", encoding="utf-8")


@dataclass
class ClinvarVariant:
    chrom: str
    pos: int
    rsid: str
    ref: str
    alts: List[str]
    info: Dict[str, str]
    line: str

    def clnsig_tokens(self) -> set:
        tokens = set()
        for part in self.info.get("CLNSIG", "").split("|"):
            for sub in part.split("/"):
                sub = sub.strip().lower().split(",")[0]
                if sub:
                    tokens.add(sub)
        return tokens

    def stars(self) -> int:
        return self.info.get("CLNREVSTAT", "").count("★")

    @property
    def key(self):
        return (self.chrom, self.pos, self.ref, tuple(self.alts))


def parse_info(field: str) -> Dict[str, str]:
    info: Dict[str, str] = {}
    for entry in field.split(";"):
        if "=" in entry:
            key, value = entry.split("=", 1)
            info[key] = value
        elif entry:
            info[entry] = ""
    return info


def iter_clinvar_vcf(path) -> Iterator[ClinvarVariant]:
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8:
                continue
            yield ClinvarVariant(
                chrom=fields[0],
                pos=int(fields[1]),
                rsid=fields[2],
                ref=fields[3],
                alts=fields[4].split(","),
                info=parse_info(fields[7]),
                line=line if line.endswith("\n") else line + "\n",
            )


def is_reported(variant: ClinvarVariant, min_stars: int = 2, include_likely: bool = True) -> bool:
    tokens = variant.clnsig_tokens()
    wanted = {"pathogenic"} | ({"likely_pathogenic"} if include_likely else set())
    if not tokens & wanted:
        return False
    return variant.stars() >= min_stars

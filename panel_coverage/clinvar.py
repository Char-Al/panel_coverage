"""Lecture et filtrage du VCF ClinVar (GRCh38, chrom  = accessions RefSeq type NC_)."""

from __future__ import annotations

import gzip
from dataclasses import dataclass
from typing import Dict, Iterator, List

REVIEW_STATUS_STARS = {
    "no_assertion_provided": 0,
    "no_assertion_criteria_provided": 0,
    "criteria_provided,_single_submitter": 1,
    "criteria_provided,_multiple_submitters,_no_conflicts": 2,
    "reviewed_by_expert_panel": 3,
    "practice_guideline": 4,
}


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
        """Nombre d'étoiles ClinVar déduit de CLNREVSTAT (statut textuel, ou ★ littéraux)."""
        raw = self.info.get("CLNREVSTAT", "")
        levels = []
        for entry in raw.split("|"):
            normalized = entry.strip().lower().replace(" ", "_")
            if normalized in REVIEW_STATUS_STARS:
                levels.append(REVIEW_STATUS_STARS[normalized])
        text_stars = max(levels) if levels else 0
        return max(text_stars, raw.count("★"))

    @property
    def key(self):
        return (self.chrom, self.pos, self.ref, tuple(self.alts))

    def size(self) -> int:
        """Taille de l'altération en pb : max(REF, ALT, |SVLEN| pour les ALT symboliques)."""
        sizes = [len(self.ref)]
        sv_sizes = []
        svlen = self.info.get("SVLEN", "")
        if svlen:
            try:
                sv_sizes = [abs(int(v)) for v in svlen.split(",") if v.strip()]
            except ValueError:
                sv_sizes = []
        for alt in self.alts:
            if alt.startswith("<"):
                sizes.extend(sv_sizes)
            elif alt not in {".", ""}:
                sizes.append(len(alt))
        return max(sizes) if sizes else 1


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

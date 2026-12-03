"""Pipeline: gene panel -> sequencing BEDs + uncovered ClinVar variants."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

from .assembly import read_chrom_map, write_chrom_map
from .clinvar import ClinvarVariant, is_reported, iter_clinvar_vcf, open_text
from .gtf import filter_gtf_by_genes, iter_gtf, read_gene_list
from .interval import (
    Interval,
    IntervalIndex,
    merge_with_names,
    read_bed,
    rename,
    split,
    subtract,
    write_bed,
)


@dataclass
class PanelBuild:
    genes: List[str]
    missing_genes: List[str]
    genes_without_feature_transcript: List[str]
    gene_bed: List[Interval]
    feature_bed: List[Interval]
    notcovered_bed: List[Interval]
    panel_gtf_lines: List[str]
    n_transcripts: int
    n_split_intervals: int = 0


def build_panel(
    genelist_path,
    gtf_path,
    flank: int = 50,
    features: Sequence[str] = ("CDS",),
    transcript_prefixes: Sequence[str] = ("NM_",),
    noncoding_prefixes: Sequence[str] = (),
    noncoding_features: Sequence[str] = ("exon",),
    chrom_prefixes: Sequence[str] = ("NC_",),
    max_len: Optional[int] = None,
) -> PanelBuild:
    """Build the panel BEDs, with per-class feature selection.

    Transcripts starting with one of ``transcript_prefixes`` (e.g. NM_) use
    ``features`` (default: CDS). Transcripts starting with one of
    ``noncoding_prefixes`` (e.g. NR_) use ``noncoding_features`` (default:
    exon) because non-coding transcripts have no CDS records. Transcripts
    matching no prefix are ignored. An empty feature sequence means "all
    features" for that class.
    """
    genes = read_gene_list(genelist_path)
    with open(gtf_path) as handle:
        records = list(filter_gtf_by_genes(iter_gtf(handle), genes))

    found = {rec.gene for rec in records}
    found_upper = {gene.upper() for gene in found}
    missing = [gene for gene in genes if gene.upper() not in found_upper]

    panel_gtf_lines = [rec.line for rec in records]

    gene_bed = [
        Interval(rec.chrom, rec.start - 1, rec.end, rec.gene)
        for rec in records
        if rec.feature == "gene"
    ]

    coding_prefixes = tuple(transcript_prefixes)
    noncoding = tuple(noncoding_prefixes)

    groups: Dict[Tuple[str, str], List] = {}
    for rec in records:
        if rec.transcript:
            groups.setdefault((rec.chrom, rec.transcript), []).append(rec)

    intervals: List[Interval] = []
    used_transcripts = set()
    for (chrom, tx), recs in sorted(groups.items()):
        if tx.startswith(coding_prefixes):
            wanted = set(features) if features else None
        elif noncoding and tx.startswith(noncoding):
            wanted = set(noncoding_features) if noncoding_features else None
        else:
            continue
        if not chrom.startswith(tuple(chrom_prefixes)):
            continue
        selected = recs if wanted is None else [rec for rec in recs if rec.feature in wanted]
        if not selected:
            continue
        used_transcripts.add(tx)
        gene = recs[0].gene
        for rec in selected:
            start = max(rec.start - 1 - flank, 0)
            end = rec.end + flank
            exon = rec.attributes.get("exon_number", "na")
            intervals.append(Interval(chrom, start, end, f"{gene}-{tx}-{rec.feature}-{exon}"))

    feature_bed = merge_with_names(intervals)
    n_split_intervals = 0
    if max_len:
        n_split_intervals = sum(1 for iv in feature_bed if iv.end - iv.start > max_len)
        feature_bed = split(feature_bed, max_len)
    notcovered_bed = subtract(gene_bed, feature_bed)

    genes_with_features = {recs[0].gene for (chrom, tx), recs in groups.items() if tx in used_transcripts}
    genes_without_feature_transcript = sorted(gene for gene in found if gene not in genes_with_features)

    return PanelBuild(
        genes=genes,
        missing_genes=missing,
        genes_without_feature_transcript=genes_without_feature_transcript,
        gene_bed=gene_bed,
        feature_bed=feature_bed,
        notcovered_bed=notcovered_bed,
        panel_gtf_lines=panel_gtf_lines,
        n_transcripts=len(used_transcripts),
        n_split_intervals=n_split_intervals,
    )


def write_panel_outputs(
    build: PanelBuild,
    outdir,
    chrom_map: Dict[str, str],
    prefix: str = "panels",
    flank: int = 50,
) -> dict:
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    with open(outdir / f"{prefix}.gtf", "w") as handle:
        handle.writelines(build.panel_gtf_lines)

    stats = {
        "genes": len(build.genes),
        "missing_genes": len(build.missing_genes),
        "transcripts": build.n_transcripts,
        "gene_intervals": write_bed(outdir / f"{prefix}.bed", rename(build.gene_bed, chrom_map)),
        "feature_intervals": write_bed(
            outdir / f"{prefix}.features_flank{flank}.bed", rename(build.feature_bed, chrom_map)
        ),
        "feature_split": build.n_split_intervals,
        "notcovered_intervals": write_bed(
            outdir / f"{prefix}.notcovered.bed", rename(build.notcovered_bed, chrom_map)
        ),
    }
    stats["notcovered_bases"] = sum(
        iv.end - iv.start for iv in rename(build.notcovered_bed, chrom_map)
    )
    stats["feature_bp"] = sum(iv.end - iv.start for iv in build.feature_bed)

    (outdir / f"{prefix}.missing_genes.txt").write_text(
        "".join(g + "\n" for g in build.missing_genes)
    )
    (outdir / f"{prefix}.genes_without_features.txt").write_text(
        "".join(g + "\n" for g in build.genes_without_feature_transcript)
    )
    write_chrom_map(outdir / f"{prefix}.chrom_map.tsv", chrom_map)
    return stats


def run_clinvar(
    clinvar_path,
    notcovered_bed_path,
    gene_bed_path,
    chrom_map: Dict[str, str],
    min_stars: int = 2,
    include_likely: bool = True,
    min_size: Optional[int] = None,
    max_size: Optional[int] = None,
    clinvar_pad: int = 0,
) -> Tuple[List[Tuple[ClinvarVariant, str]], int, int]:
    index = IntervalIndex(read_bed(notcovered_bed_path))
    gene_index = IntervalIndex(read_bed(gene_bed_path))

    patho: List[Tuple[ClinvarVariant, str]] = []
    total = 0
    excluded_by_size = 0
    for variant in iter_clinvar_vcf(clinvar_path):
        total += 1
        if min_size is not None and variant.size() < min_size:
            excluded_by_size += 1
            continue
        if max_size is not None and variant.size() > max_size:
            excluded_by_size += 1
            continue
        if not is_reported(variant, min_stars=min_stars, include_likely=include_likely):
            continue
        chrom = chrom_map.get(variant.chrom, variant.chrom)
        raw_start = variant.pos - 1
        raw_end = raw_start + max(len(variant.ref), 1)
        start = max(raw_start - clinvar_pad, 0)
        end = raw_end + clinvar_pad
        if index.contains(chrom, start, end):
            hit = gene_index.first_overlapping(chrom, start, end)
            gene = hit.name if hit else "."
            patho.append((variant, gene))
    return patho, total, excluded_by_size


def write_clinvar_outputs(
    clinvar_path,
    patho: List[Tuple[ClinvarVariant, str]],
    feature_bed: List[Interval],
    outdir,
    chrom_map: Dict[str, str],
    prefix: str = "panels",
    clinvar_pad: int = 0,
    merge_final: bool = False,
    max_len: Optional[int] = None,
) -> dict:
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    keys = {variant.key for variant, _ in patho}
    with open_text(clinvar_path) as src, open(outdir / f"{prefix}.notcovered.clinvar.patho.vcf", "w") as dst:
        for line in src:
            if line.startswith("#"):
                dst.write(line)
                continue
            fields = line.split("\t", 5)
            if len(fields) >= 5 and (fields[0], int(fields[1]), fields[3], tuple(fields[4].split(","))) in keys:
                dst.write(line)

    features_renamed = rename(feature_bed, chrom_map)
    panel_bp = sum(iv.end - iv.start for iv in features_renamed)

    clinvar_only: List[Interval] = []
    for variant, _ in patho:
        chrom = chrom_map.get(variant.chrom, variant.chrom)
        label = variant.rsid if variant.rsid != "." else str(variant.pos)
        start = max(variant.pos - 1 - clinvar_pad, 0)
        end = variant.pos - 1 + max(len(variant.ref), 1) + clinvar_pad
        clinvar_only.append(Interval(chrom, start, end, f"Clinvar:{label}"))
    clinvar_bp = sum(iv.end - iv.start for iv in clinvar_only)

    final_bed = list(features_renamed) + clinvar_only

    final_split = 0
    if merge_final:
        final_bed = merge_with_names(final_bed)
    if max_len:
        final_split = sum(1 for iv in final_bed if iv.end - iv.start > max_len)
        final_bed = split(final_bed, max_len)
    n_bed = write_bed(outdir / f"{prefix}.clinvar.bed", final_bed)

    final_bp = sum(iv.end - iv.start for iv in final_bed)
    union_bp = sum(
        iv.end - iv.start
        for iv in merge_with_names(
            [Interval(iv.chrom, iv.start, iv.end, iv.name) for iv in final_bed]
        )
    )

    with open(outdir / f"{prefix}.report.tsv", "w") as handle:
        handle.write("gene\tchrom\tpos\trs\tref\talt\tclnsig\tstars\n")
        for variant, gene in sorted(patho, key=lambda item: (item[0].chrom, item[0].pos)):
            handle.write(
                f"{gene}\t{chrom_map.get(variant.chrom, variant.chrom)}\t{variant.pos}\t"
                f"{variant.rsid}\t{variant.ref}\t{','.join(variant.alts)}\t"
                f"{variant.info.get('CLNSIG', '')}\t{variant.stars()}\n"
            )

    return {
        "clinvar_variants": len(patho),
        "final_bed_intervals": n_bed,
        "final_split": final_split,
        "panel_bp": panel_bp,
        "clinvar_bp": clinvar_bp,
        "added_bp": union_bp - panel_bp,
        "final_bp": final_bp,
    }


def load_chrom_map(outdir, prefix: str = "panels") -> Dict[str, str]:
    return read_chrom_map(Path(outdir) / f"{prefix}.chrom_map.tsv")

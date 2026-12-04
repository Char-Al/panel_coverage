"""Command line interface."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from .assembly import read_assembly_report
from .bedops import process_bed
from .interval import read_bed
from .pipeline import (
    build_panel,
    load_chrom_map,
    run_clinvar,
    write_clinvar_outputs,
    write_panel_outputs,
)


def _add_panel_args(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--genelist", required=True, help="gene list (1 gene per line)")
    parser.add_argument("--gtf", required=True, help="RefSeq GTF (genomic.gtf)")
    parser.add_argument("--assembly-report", required=True, help="GRCh38_latest_assembly_report.txt")
    parser.add_argument("--flank", type=int, default=50, help="bases added around features (default: 50)")
    parser.add_argument(
        "--max-len",
        type=int,
        default=None,
        help="split feature intervals longer than N bp into near-equal parts (default: no split)",
    )
    parser.add_argument(
        "--features",
        default="CDS",
        help=(
            "GTF feature types to keep, comma-separated "
            "(e.g. CDS,start_codon,stop_codon; default: CDS; empty = all features)"
        ),
    )
    parser.add_argument("--transcript-prefix", default="NM_", help="coding transcript prefixes, comma-separated (default: NM_)")
    parser.add_argument(
        "--noncoding-prefix",
        default="",
        help=(
            "non-coding transcript prefixes, comma-separated, e.g. NR_ "
            "(default: none); these transcripts use --noncoding-features"
        ),
    )
    parser.add_argument(
        "--noncoding-features",
        default="exon",
        help=(
            "GTF feature types kept for non-coding transcripts, comma-separated "
            "(default: exon; empty = all features)"
        ),
    )
    parser.add_argument("--chrom-prefix", default="NC_", help="chromosome prefixes kept for features, comma-separated (default: NC_)")
    parser.add_argument("--ucsc-names", action="store_true", help="use UCSC-style names (chr1) instead of Sequence-Name (1)")
    parser.add_argument("--outdir", default="results", help="output directory")
    parser.add_argument("--prefix", default="panels", help="output file prefix")


def _add_clinvar_args(parser: argparse.ArgumentParser, standalone: bool = True) -> None:
    parser.add_argument("--clinvar", required=True, help="clinvar.vcf.gz (GRCh38)")
    parser.add_argument("--min-stars", type=int, default=2, help="minimum ClinVar star count (default: 2)")
    parser.add_argument(
        "--min-size",
        type=int,
        default=None,
        help="minimum ClinVar alteration length in bp (e.g. 2000 for large rearrangements)",
    )
    parser.add_argument(
        "--max-size",
        type=int,
        default=None,
        help="maximum ClinVar alteration length in bp (e.g. 50 for short reads)",
    )
    parser.add_argument(
        "--pad",
        type=int,
        default=0,
        help="bases added on both sides of ClinVar positions (coverage test + final BED)",
    )
    parser.add_argument(
        "--merge-final",
        action="store_true",
        help="merge feature + ClinVar intervals in the final BED (concatenated names)",
    )
    parser.add_argument("--no-likely-pathogenic", action="store_true", help="exclude Likely_pathogenic")
    if standalone:
        parser.add_argument("--panel-dir", required=True, help="directory produced by the panel command")
        parser.add_argument("--prefix", default="panels", help="prefix used during the panel step")
        parser.add_argument("--outdir", default=None, help="output directory (default: --panel-dir)")


def cmd_panel(args: argparse.Namespace) -> int:
    chrom_map = read_assembly_report(args.assembly_report, ucsc_names=args.ucsc_names)
    build = build_panel(
        args.genelist,
        args.gtf,
        flank=args.flank,
        features=tuple(f for f in args.features.split(",") if f),
        transcript_prefixes=tuple(p for p in args.transcript_prefix.split(",") if p),
        noncoding_prefixes=tuple(p for p in args.noncoding_prefix.split(",") if p),
        noncoding_features=tuple(f for f in args.noncoding_features.split(",") if f),
        chrom_prefixes=tuple(p for p in args.chrom_prefix.split(",") if p),
        max_len=args.max_len,
    )
    stats = write_panel_outputs(build, args.outdir, chrom_map, prefix=args.prefix, flank=args.flank)

    print(f"Requested genes          : {stats['genes']}")
    print(f"Retained transcripts     : {stats['transcripts']}")
    print(f"Genes missing from GTF   : {stats['missing_genes']}")
    if build.missing_genes:
        print(f"  -> {', '.join(build.missing_genes)} (see {args.prefix}.missing_genes.txt)")
    if build.genes_without_feature_transcript:
        print(f"Genes without retained transcript: {', '.join(build.genes_without_feature_transcript)}")
    print(f"Gene intervals           : {stats['gene_intervals']} ({args.prefix}.bed)")
    split_txt = f" ({stats['feature_split']} split)" if stats['feature_split'] else ""
    print(f"Feature intervals        : {stats['feature_intervals']}{split_txt} ({args.prefix}.features_flank{args.flank}.bed)")
    print(f"Initial panel size       : {stats['feature_bp']} bp")
    print(
        f"Not covered intervals    : {stats['notcovered_intervals']} "
        f"({stats['notcovered_bases']} bp) ({args.prefix}.notcovered.bed)"
    )
    return 0


def cmd_clinvar(args: argparse.Namespace) -> int:
    outdir = Path(args.outdir or args.panel_dir)
    chrom_map = load_chrom_map(args.panel_dir, prefix=args.prefix)
    flank = _detect_flank(args.panel_dir, args.prefix)

    notcovered = Path(args.panel_dir) / f"{args.prefix}.notcovered.bed"
    genes = Path(args.panel_dir) / f"{args.prefix}.bed"
    features_bed = Path(args.panel_dir) / f"{args.prefix}.features_flank{flank}.bed"

    patho, total, excluded_by_size = run_clinvar(
        args.clinvar,
        notcovered,
        genes,
        chrom_map,
        min_stars=args.min_stars,
        include_likely=not args.no_likely_pathogenic,
        min_size=args.min_size,
        max_size=args.max_size,
        clinvar_pad=args.pad,
    )
    stats = write_clinvar_outputs(
        args.clinvar, patho, read_bed(features_bed), outdir, chrom_map, prefix=args.prefix,
        clinvar_pad=args.pad,
        merge_final=args.merge_final,
        max_len=args.max_len,
    )

    print(f"ClinVar variants scanned                      : {total}")
    if args.min_size is not None or args.max_size is not None:
        print(
            f"Size filter (bp)                              : "
            f"min={args.min_size if args.min_size is not None else '-'} / "
            f"max={args.max_size if args.max_size is not None else '-'}"
        )
        print(f"Variants excluded by size filter              : {excluded_by_size}")
    if args.pad:
        print(f"ClinVar padding (bp)                          : {args.pad}")
    if args.merge_final:
        print("Merged final BED (features + ClinVar)         : yes")
    print(f"Not covered Patho/LP variants (>= {args.min_stars} stars)  : {stats['clinvar_variants']}")
    print(f"  -> {outdir / f'{args.prefix}.notcovered.clinvar.patho.vcf'}")
    print(f"  -> {outdir / f'{args.prefix}.report.tsv'}")
    final_split_txt = f" ({stats['final_split']} split)" if stats['final_split'] else ""
    print(
        f"Final BED (features + ClinVar)                : {stats['final_bed_intervals']}{final_split_txt} "
        f"intervals ({outdir / f'{args.prefix}.clinvar.bed'})"
    )
    print(f"Initial panel size (features+flank)           : {stats['panel_bp']} bp")
    print(f"ClinVar additions (net, overlaps removed)     : {stats['added_bp']} bp")
    print(f"Final BED size                                : {stats['final_bp']} bp")
    return 0


def _add_bed_args(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--input", required=True, help="BED file to process")
    parser.add_argument("--output", default=None, help="output BED file (default: stdout)")
    parser.add_argument(
        "--merge",
        action="store_true",
        help="merge overlapping/adjacent intervals (names concatenated, sorted, deduplicated)",
    )
    parser.add_argument(
        "--max-len",
        type=int,
        default=None,
        help="split intervals longer than N bp into near-equal parts (default: no split)",
    )
    parser.add_argument(
        "--intersect",
        default=None,
        metavar="BED",
        help="keep only the parts of --input overlapping this BED (original names kept)",
    )
    parser.add_argument(
        "--subtract",
        default=None,
        metavar="BED",
        help="remove the parts of --input overlapping this BED",
    )


def cmd_bed(args: argparse.Namespace) -> int:
    to_stdout = args.output is None
    stats = process_bed(
        args.input,
        args.output or sys.stdout,
        do_merge=args.merge,
        max_len=args.max_len,
        intersect_path=args.intersect,
        subtract_path=args.subtract,
    )
    # Keep stdout pure BED when piping; write the summary to stderr in that case.
    stream = sys.stderr if to_stdout else sys.stdout
    print(f"Input intervals    : {stats['input_intervals']}", file=stream)
    if args.intersect is not None:
        print(f"After intersect    : {stats['intersect_intervals']} (with {args.intersect})", file=stream)
    if args.subtract is not None:
        print(f"After subtract     : {stats['subtract_intervals']} (with {args.subtract})", file=stream)
    if args.merge:
        print(f"After merge        : {stats['merged_intervals']}", file=stream)
    if stats["split_intervals"]:
        print(
            f"Split intervals    : {stats['split_intervals']} (max-len {args.max_len})",
            file=stream,
        )
    print(
        f"Output intervals   : {stats['output_intervals']} ({stats['output_bp']} bp)",
        file=stream,
    )
    if not to_stdout:
        print(f"  -> {args.output}", file=stream)
    return 0


def _detect_flank(panel_dir, prefix: str) -> int:
    for path in Path(panel_dir).glob(f"{prefix}.features_flank*.bed"):
        suffix = path.name[len(prefix) + len(".features_flank") : -len(".bed")]
        if suffix.isdigit():
            return int(suffix)
    raise FileNotFoundError(
        f"No {prefix}.features_flank*.bed file found in {panel_dir}: run the panel command first"
    )


def cmd_run(args: argparse.Namespace) -> int:
    args.panel_dir = args.outdir
    cmd_panel(args)
    args.outdir = None
    return cmd_clinvar(args)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="panel-coverage",
        description=(
            "Builds gene panel BED files from the RefSeq GTF, "
            "then identifies ClinVar pathogenic variants not covered by the CDS+flank design."
        ),
    )
    sub = parser.add_subparsers(dest="command", required=True)

    panel = sub.add_parser("panel", help="GTF + gene list -> panel BED files")
    _add_panel_args(panel)
    panel.set_defaults(func=cmd_panel)

    clinvar = sub.add_parser("clinvar", help="ClinVar -> uncovered pathogenic variants")
    _add_clinvar_args(clinvar)
    clinvar.set_defaults(func=cmd_clinvar)

    bed = sub.add_parser("bed", help="merge and/or split any BED file (pure Python, no BEDTools)")
    _add_bed_args(bed)
    bed.set_defaults(func=cmd_bed)

    run = sub.add_parser("run", help="run panel then clinvar in one go")
    _add_panel_args(run)
    _add_clinvar_args(run, standalone=False)
    run.set_defaults(func=cmd_run)
    return parser


def main(argv=None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())

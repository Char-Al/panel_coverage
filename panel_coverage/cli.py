"""Interface en ligne de commande."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from .assembly import read_assembly_report
from .interval import read_bed
from .pipeline import (
    build_panel,
    load_chrom_map,
    run_clinvar,
    write_clinvar_outputs,
    write_panel_outputs,
)


def _add_panel_args(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--genelist", required=True, help="liste de gènes (1 par ligne)")
    parser.add_argument("--gtf", required=True, help="GTF RefSeq (genomic.gtf)")
    parser.add_argument("--assembly-report", required=True, help="GRCh38_latest_assembly_report.txt")
    parser.add_argument("--flank", type=int, default=50, help="bases ajoutées autour des features (défaut : 50)")
    parser.add_argument(
        "--features",
        default="CDS",
        help=(
            "champs feature du GTF à retenir, séparés par des virgules "
            "(ex. CDS,start_codon,stop_codon ; défaut : CDS ; vide = tous les features)"
        ),
    )
    parser.add_argument("--transcript-prefix", default="NM_", help="préfixes de transcripts valides, séparés par des virgules (défaut : NM_)")
    parser.add_argument("--chrom-prefix", default="NC_", help="préfixes de chromosomes retenus pour les CDS, séparés par des virgules (défaut : NC_)")
    parser.add_argument("--ucsc-names", action="store_true", help="utiliser les noms UCSC (chr1) au lieu de Sequence-Name (1)")
    parser.add_argument("--outdir", default="results", help="répertoire de sortie")
    parser.add_argument("--prefix", default="panels", help="préfixe des fichiers de sortie")


def _add_clinvar_args(parser: argparse.ArgumentParser, standalone: bool = True) -> None:
    parser.add_argument("--clinvar", required=True, help="clinvar.vcf.gz (GRCh38)")
    parser.add_argument("--min-stars", type=int, default=2, help="nombre d'étoiles ClinVar minimum (défaut : 2)")
    parser.add_argument(
        "--min-size",
        type=int,
        default=None,
        help="taille minimale de l'altération ClinVar en pb (ex. 2000 pour les grands réarrangements)",
    )
    parser.add_argument(
        "--max-size",
        type=int,
        default=None,
        help="taille maximale de l'altération ClinVar en pb (ex. 50 en short read)",
    )
    parser.add_argument(
        "--pad",
        type=int,
        default=0,
        help="bases ajoutées de part et d'autre des positions ClinVar (test de couverture + BED final)",
    )
    parser.add_argument(
        "--merge-final",
        action="store_true",
        help="fusionner les intervalles features + ClinVar dans le BED final (noms concaténés)",
    )
    parser.add_argument("--no-likely-pathogenic", action="store_true", help="exclure Likely_pathogenic")
    if standalone:
        parser.add_argument("--panel-dir", required=True, help="répertoire produit par la commande panel")
        parser.add_argument("--prefix", default="panels", help="préfixe utilisé lors de l'étape panel")
        parser.add_argument("--outdir", default=None, help="répertoire de sortie (défaut : --panel-dir)")


def cmd_panel(args: argparse.Namespace) -> int:
    chrom_map = read_assembly_report(args.assembly_report, ucsc_names=args.ucsc_names)
    build = build_panel(
        args.genelist,
        args.gtf,
        flank=args.flank,
        features=tuple(f for f in args.features.split(",") if f),
        transcript_prefixes=tuple(p for p in args.transcript_prefix.split(",") if p),
        chrom_prefixes=tuple(p for p in args.chrom_prefix.split(",") if p),
    )
    stats = write_panel_outputs(build, args.outdir, chrom_map, prefix=args.prefix, flank=args.flank)

    print(f"Gènes demandés           : {stats['genes']}")
    print(f"Transcripts retenus      : {stats['transcripts']}")
    print(f"Gènes absents du GTF     : {stats['missing_genes']}")
    if build.missing_genes:
        print(f"  -> {', '.join(build.missing_genes)} (voir {args.prefix}.missing_genes.txt)")
    if build.genes_without_feature_transcript:
        print(f"Gènes sans transcript retenu : {', '.join(build.genes_without_feature_transcript)}")
    print(f"Intervalles gènes        : {stats['gene_intervals']} ({args.prefix}.bed)")
    print(f"Intervalles features     : {stats['feature_intervals']} ({args.prefix}.features_flank{args.flank}.bed)")
    print(f"Taille panel initial     : {stats['feature_bp']} bp")
    print(
        f"Intervalles non couverts : {stats['notcovered_intervals']} "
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
    )

    print(f"Variants ClinVar parcourus                    : {total}")
    if args.min_size is not None or args.max_size is not None:
        print(
            f"Filtre de taille (pb)                         : "
            f"min={args.min_size if args.min_size is not None else '-'} / "
            f"max={args.max_size if args.max_size is not None else '-'}"
        )
        print(f"Variants exclus par le filtre de taille       : {excluded_by_size}")
    if args.pad:
        print(f"Padding ClinVar (pb)                          : {args.pad}")
    if args.merge_final:
        print("BED final fusionné (features + ClinVar)       : oui")
    print(f"Variants Patho/LP (>= {args.min_stars} étoiles) non couverts : {stats['clinvar_variants']}")
    print(f"  -> {outdir / f'{args.prefix}.notcovered.clinvar.patho.vcf'}")
    print(f"  -> {outdir / f'{args.prefix}.report.tsv'}")
    print(
        f"BED final (features + ClinVar)                : {stats['final_bed_intervals']} "
        f"intervalles ({outdir / f'{args.prefix}.clinvar.bed'})"
    )
    print(f"Taille panel initial (features+flank)         : {stats['panel_bp']} bp")
    print(f"Ajouts ClinVar (net, chevauchements déduits)  : {stats['added_bp']} bp")
    print(f"Taille BED final                              : {stats['final_bp']} bp")
    return 0


def _detect_flank(panel_dir, prefix: str) -> int:
    for path in Path(panel_dir).glob(f"{prefix}.features_flank*.bed"):
        suffix = path.name[len(prefix) + len(".features_flank") : -len(".bed")]
        if suffix.isdigit():
            return int(suffix)
    raise FileNotFoundError(
        f"Aucun fichier {prefix}.features_flank*.bed trouvé dans {panel_dir} : lancez d'abord la commande panel"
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
            "Construit les BED d'un panel de gènes depuis le GTF RefSeq, "
            "puis identifie les variants ClinVar pathogènes non couverts par le CDS+flank."
        ),
    )
    sub = parser.add_subparsers(dest="command", required=True)

    panel = sub.add_parser("panel", help="GTF + liste de gènes -> BED du panel")
    _add_panel_args(panel)
    panel.set_defaults(func=cmd_panel)

    clinvar = sub.add_parser("clinvar", help="ClinVar -> variants pathogènes non couverts")
    _add_clinvar_args(clinvar)
    clinvar.set_defaults(func=cmd_clinvar)

    run = sub.add_parser("run", help="exécute panel puis clinvar en une fois")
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

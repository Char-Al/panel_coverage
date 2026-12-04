# panel-coverage

Python pipeline to build gene panel BED files from the RefSeq GTF
(GRCh38 / GCF_000001405.40) and identify ClinVar pathogenic variants located
in panel genes but **not covered** by the CDS±flank design.

External scientific dependencies (`grep`, `awk`, `bedtools`, `groupBy`) are
replaced by native standard-library Python code: no third-party installation
required.

## Project structure

```
panel_coverage/
├── panel_coverage/          # the project code
│   ├── interval.py          # BED operations: merge, subtract, overlap index
│   ├── gtf.py               # GTF reading, gene-list filtering
│   ├── assembly.py          # assembly report: RefSeq accessions <-> chromosomes
│   ├── clinvar.py           # ClinVar VCF reading (.gz ok), patho/star filtering
│   ├── pipeline.py          # orchestration + output writing
│   └── cli.py               # command line interface: panel / clinvar / run
├── inputs/                  # YOUR downloaded data (never committed)
├── examples/                # small synthetic dataset for quick testing
├── tests/                   # unit and end-to-end tests
└── pyproject.toml
```

## Input data (download into `inputs/`)

| File | Source |
|---|---|
| `panels.genelist` | your gene list (1 gene per line, official nomenclature) |
| `genomic.gtf` (or `genomic.gtf.gz`) | https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001405.40/ (unzip the `ncbi_dataset` folder) |
| `GRCh38_latest_assembly_report.txt` | https://ftp.ncbi.nlm.nih.gov/refseq/H_sapiens/annotation/GRCh38_latest/refseq_identifiers/GRCh38_latest_assembly_report.txt |
| `clinvar.vcf.gz` | https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/ |

These files are **inputs**: the code never modifies them and works with any
panel or assembly.

## Usage

Without installation (from the project root):

```bash
python -m panel_coverage run \
    --genelist  inputs/panels.genelist \
    --gtf       inputs/ncbi_dataset/ncbi_dataset/data/GCF_000001405.40/genomic.gtf \
    --assembly-report inputs/GRCh38_latest_assembly_report.txt \
    --clinvar   inputs/clinvar.vcf.gz \
    --outdir    results
```

Or step by step:

```bash
python -m panel_coverage panel  --genelist inputs/panels.genelist --gtf inputs/.../genomic.gtf \
    --assembly-report inputs/GRCh38_latest_assembly_report.txt --outdir results
python -m panel_coverage clinvar --clinvar inputs/clinvar.vcf.gz --panel-dir results
```

Useful options: `--flank 50` (bases around features), `--features CDS,start_codon,stop_codon`
(GTF feature types to keep; default: `CDS`; several values allowed; empty = all),
`--min-stars 2`, `--no-likely-pathogenic`, `--min-size`/`--max-size` (ClinVar
alteration length in bp, see below), `--pad` (padding around ClinVar positions,
see below), `--max-len N` (split feature intervals longer than N, see below),
`--ucsc-names` (chromosomes `chr1` instead of `1`),
`--transcript-prefix NM_` (coding transcripts) and `--noncoding-prefix NR_`
(non-coding transcripts, see below). The `--gtf` file may be plain (`.gtf`)
or gzip-compressed (`.gtf.gz`) — no need to decompress it first.

Quick test without real data:

```bash
python -m panel_coverage run \
    --genelist examples/panels.genelist \
    --gtf examples/genomic.gtf \
    --assembly-report examples/GRCh38_latest_assembly_report.txt \
    --clinvar examples/clinvar.vcf \
    --outdir /tmp/demo_results
```

Tests:

```bash
python -m unittest discover tests -v
```

## Post-processing any BED: the `bed` subcommand

The merge, split and set operations used by the pipeline are also available
standalone, on any BED file (replaces the old `bedtools` calls / ad-hoc shell
steps; the whole project has zero external dependencies):

```bash
python -m panel_coverage bed --input panel.bed --merge --max-len 200 --output panel.processed.bed
```

- `--merge`: merges overlapping or adjacent intervals, names concatenated
  (sorted, deduplicated) — same semantics as `bedtools merge -c 4 -o collapse`.
- `--max-len N`: splits intervals longer than N bp into near-equal contiguous
  parts, each strictly shorter than N.
- `--intersect other.bed`: keeps only the parts of `--input` overlapping
  `other.bed` (original names kept; no overlap = interval dropped) — same
  semantics as `bedtools intersect -a input -b other`.
- `--subtract other.bed`: removes the parts of `--input` overlapping
  `other.bed` — same semantics as `bedtools subtract`.
- Operations are chained in order: intersect → subtract → merge → split.
- Without `--output`, the processed BED is written to stdout and the summary
  goes to stderr, so the command can be used in pipes:
  `panel-coverage bed --input x.bed --merge | sort -k2,2n`
- With no operation requested, the BED is still normalised (sorted, 4 columns).

The log summary reports the interval counts (input, after merge, split) and
the output size in bp.

## Mapping to the original shell pipeline

| Output | Old shell file |
|---|---|
| `results/panels.gtf` | `refseq.panels.gtf` |
| `results/panels.bed` | `panels.bed` (whole genes, renamed chromosomes) |
| `results/panels.features_flank50.bed` | `panels.CDS+-50.bed` (one interval per GTF record, named `GENE-transcript-feature-exon`) |
| `results/panels.notcovered.bed` | `panels.notcovered.bed` |
| `results/panels.notcovered.clinvar.patho.vcf` | `panels.notcovered.clinvar.patho.vcf` |
| `results/panels.clinvar.bed` | `panels.CDS+-50.clinvar.bed` |
| `results/panels.report.tsv` | new: gene/variant/significance/stars summary |
| `results/panels.missing_genes.txt` | new: panel genes not found in the GTF |
| `results/panels.genes_without_features.txt` | new: panel genes with no retained transcript for the chosen features |

## Behaviour notes

- Output sizes: every run prints to the logs the size in bp of the initial
  panel (features±flank), the ClinVar additions (net, panel overlaps removed)
  and the final BED.
- Features±flank: `--features` selects which GTF `feature` values to keep
  (default: `CDS`; several comma-separated values, e.g.
  `CDS,start_codon,stop_codon`; `--features ""` = all features). Each record
  produces one interval `start-flank`, `end+flank` named
  `GENE-transcript-feature-exon_number` (e.g. `BRCA1-NM_007294.4-CDS-1`),
  restricted to `--transcript-prefix` transcripts on `--chrom-prefix`
  chromosomes. The flank is applied exactly (±N bp, 0-based half-open).
- Mixed coding / non-coding panels: non-coding RNAs (NR_, lncRNAs, miRNAs…)
  have no CDS records, so `--features CDS` alone retrieves nothing for them.
  Pass `--noncoding-prefix NR_` (comma-separated list) and those transcripts
  use `--noncoding-features` instead (default: `exon`), producing intervals
  named e.g. `MIR301A-NR_031890.1-exon-2`. Transcripts matching no prefix are
  still ignored, and the default (no `--noncoding-prefix`) keeps the previous
  behaviour.
- Duplicate-free merging: overlapping or adjacent feature intervals are merged
  (semantics of `bedtools merge -c 4 -o collapse`, implemented in pure Python,
  no BEDTools dependency) and their names are concatenated, sorted and
  deduplicated, comma-separated. Example with `--features CDS,exon`:
  `17  43044244  43044350  BRCA1-NM_007294.4-CDS-1,BRCA1-NM_007294.4-exon-1`.
- Interval splitting: `--max-len N` splits feature intervals longer than N bp
  into near-equal contiguous parts, each strictly shorter than N (default: no
  split). Sizes differ by at most 1 bp; the original coverage is preserved
  (the not-covered union is unchanged). Applied to the feature BED and, when
  `--merge-final` is used, to the final BED as well.
- Not covered: `panels.notcovered.bed` = gene intervals (`gene` feature) minus
  merged feature intervals. Unlike the original `groupBy` (one min→max interval
  per transcript), introns between CDS are now considered not covered: this is
  more precise to identify ClinVar positions truly outside the design.
- Chromosomes: BED files are written with assembly report names
  (`Sequence-Name` column, e.g. `17`). ClinVar uses `NC_...` accessions:
  the conversion is done internally (no manual renaming, and the
  ClinVar/not-covered intersection can no longer silently fail).
- ClinVar alteration size: `--min-size` and `--max-size` (in bp) filter
  variants by alteration size, defined as `max(REF length, ALT length)`; for
  symbolic ALTs (`<DUP>`, `<DEL>`...), the absolute `SVLEN` value is used when
  present. Examples: `--max-size 50` for short reads (excludes variants > 50 bp),
  `--min-size 2000` to keep only large rearrangements (shallow WGS).
- ClinVar padding: `--pad N` extends each ClinVar position by N bases on both
  sides, both for the overlap test against `panels.notcovered.bed` (a variant
  near the design edge is then flagged) and for the interval written to
  `panels.clinvar.bed` (the sequencing region includes the padding).
- Merged final BED: with `--merge-final`, feature + ClinVar (padded) intervals
  in `panels.clinvar.bed` are merged (`bedtools merge -c 4 -o collapse`
  semantics) with concatenated names, e.g. `BRCA1-NM_007294.4-CDS-2,Clinvar:rsX`
  when a padded variant touches a CDS. Without this option, features and
  ClinVar stay on separate lines.
- ClinVar filtering: `CLNSIG` contains `Pathogenic` and/or `Likely_pathogenic`
  (`Conflicting...` entries are excluded) and the star count is derived from
  the `CLNREVSTAT` field (textual in the official VCF) via the official table:
  `no_assertion_provided`/`no_assertion_criteria_provided` = 0 stars,
  `criteria_provided,_single_submitter` = 1 star,
  `criteria_provided,_multiple_submitters,_no_conflicts` = 2 stars,
  `reviewed_by_expert_panel` = 3 stars, `practice_guideline` = 4 stars. With
  multiple statuses (separated by `|`), the maximum is used. Literal `★`
  characters, if present, are still supported as a fallback.
- Panel genes missing from the GTF are reported (`panels.missing_genes.txt`).

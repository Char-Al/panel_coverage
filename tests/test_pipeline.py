import gzip
import tempfile
import unittest
from pathlib import Path

from panel_coverage.assembly import read_assembly_report
from panel_coverage.clinvar import ClinvarVariant, is_reported, parse_info
from panel_coverage.gtf import filter_gtf_by_genes, iter_gtf, read_gene_list
from panel_coverage.interval import rename, write_bed
from panel_coverage.pipeline import build_panel, run_clinvar

EXAMPLES = Path(__file__).resolve().parent.parent / "examples"


class TestClinvarFilter(unittest.TestCase):
    def make(self, clnsig, clnrevstat):
        info = parse_info(f"CLNSIG={clnsig};CLNREVSTAT={clnrevstat}")
        return ClinvarVariant("17", 100, "rs1", "A", ["G"], info, "line\n")

    def test_stars_from_clnrevstat_text(self):
        self.assertEqual(self.make("Pathogenic", "no_assertion_criteria_provided").stars(), 0)
        self.assertEqual(self.make("Pathogenic", "criteria_provided,_single_submitter").stars(), 1)
        self.assertEqual(
            self.make("Pathogenic", "criteria_provided,_multiple_submitters,_no_conflicts").stars(), 2
        )
        self.assertEqual(self.make("Pathogenic", "reviewed_by_expert_panel").stars(), 3)
        self.assertEqual(self.make("Pathogenic", "practice_guideline").stars(), 4)

    def test_stars_multiple_statuses_takes_max(self):
        variant = self.make(
            "Pathogenic",
            "criteria_provided,_single_submitter|criteria_provided,_multiple_submitters,_no_conflicts",
        )
        self.assertEqual(variant.stars(), 2)

    def test_stars_literal_fallback(self):
        self.assertEqual(self.make("Pathogenic", "criteria_provided,_single_submitter|★★").stars(), 2)

    def test_unknown_review_status_zero_stars(self):
        self.assertEqual(self.make("Pathogenic", "criteria_provided,_conflicting_classification").stars(), 0)

    def test_pathogenic_two_stars(self):
        self.assertTrue(
            is_reported(self.make("Pathogenic", "criteria_provided,_multiple_submitters,_no_conflicts"))
        )

    def test_likely_pathogenic_two_stars(self):
        self.assertTrue(is_reported(self.make("Likely_pathogenic", "criteria_provided,_multiple_submitters,_no_conflicts")))

    def test_combined_clnsig(self):
        self.assertTrue(is_reported(self.make("Pathogenic/Likely_pathogenic", "reviewed_by_expert_panel")))

    def test_low_penetrance_modifier(self):
        self.assertTrue(is_reported(self.make("Pathogenic,low_penetrance", "criteria_provided,_multiple_submitters,_no_conflicts")))

    def test_one_star_excluded(self):
        self.assertFalse(is_reported(self.make("Pathogenic", "criteria_provided,_single_submitter")))

    def test_no_assertion_excluded(self):
        self.assertFalse(is_reported(self.make("Pathogenic", "no_assertion_criteria_provided")))

    def test_conflicting_excluded(self):
        self.assertFalse(
            is_reported(
                self.make(
                    "Conflicting_classifications_of_pathogenicity",
                    "criteria_provided,_conflicting_classification|criteria_provided,_multiple_submitters,_no_conflicts",
                )
            )
        )

    def test_exclude_likely(self):
        self.assertFalse(
            is_reported(self.make("Likely_pathogenic", "criteria_provided,_multiple_submitters,_no_conflicts"), include_likely=False)
        )

    def test_size_snv(self):
        self.assertEqual(self.make("Pathogenic", "reviewed_by_expert_panel").size(), 1)

    def test_size_deletion(self):
        info = parse_info("CLNSIG=Pathogenic;CLNREVSTAT=reviewed_by_expert_panel")
        variant = ClinvarVariant("17", 100, "rs1", "A" * 101, ["A"], info, "line\n")
        self.assertEqual(variant.size(), 101)

    def test_size_insertion(self):
        info = parse_info("CLNSIG=Pathogenic;CLNREVSTAT=reviewed_by_expert_panel")
        variant = ClinvarVariant("17", 100, "rs1", "A", ["A" + "C" * 199], info, "line\n")
        self.assertEqual(variant.size(), 200)

    def test_size_symbolic_alt_with_svlen(self):
        info = parse_info("CLNSIG=Pathogenic;CLNREVSTAT=reviewed_by_expert_panel;SVLEN=-3000")
        variant = ClinvarVariant("17", 100, "rs1", "N", ["<DUP>"], info, "line\n")
        self.assertEqual(variant.size(), 3000)

    def test_size_symbolic_alt_without_svlen(self):
        info = parse_info("CLNSIG=Pathogenic;CLNREVSTAT=reviewed_by_expert_panel")
        variant = ClinvarVariant("17", 100, "rs1", "N", ["<DEL>"], info, "line\n")
        self.assertEqual(variant.size(), 1)

    def test_size_multiallelic_takes_max(self):
        info = parse_info("CLNSIG=Pathogenic;CLNREVSTAT=reviewed_by_expert_panel;SVLEN=-3000,-10")
        variant = ClinvarVariant("17", 100, "rs1", "A", ["<DUP>", "G" * 40], info, "line\n")
        self.assertEqual(variant.size(), 3000)


class TestGtf(unittest.TestCase):
    def test_read_gene_list_dedup_case_insensitive(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "genes.txt"
            path.write_text("BRCA1\nbrca1\nTP53\n\n# comment\n")
            self.assertEqual(read_gene_list(path), ["BRCA1", "TP53"])

    def test_filter_case_insensitive(self):
        with open(EXAMPLES / "genomic.gtf") as handle:
            records = list(filter_gtf_by_genes(iter_gtf(handle), ["brca1"]))
        self.assertTrue(all(rec.gene == "BRCA1" for rec in records))
        self.assertEqual(len(records), 7)


class TestPanel(unittest.TestCase):
    def test_build_panel_default_features_cds(self):
        build = build_panel(EXAMPLES / "panels.genelist", EXAMPLES / "genomic.gtf", flank=50)

        self.assertEqual(build.missing_genes, ["FAKEGENE"])
        self.assertEqual(build.n_transcripts, 2)

        features = {(iv.chrom, iv.start, iv.end, iv.name) for iv in build.feature_bed}
        self.assertEqual(
            features,
            {
                ("NC_000017.11", 43044244, 43044350, "BRCA1-NM_007294.4-CDS-1"),
                ("NC_000017.11", 43109949, 43110550, "BRCA1-NM_007294.4-CDS-2"),
                ("NC_000017.11", 7668370, 7668550, "TP53-NM_000546.6-CDS-1"),
                ("NC_000017.11", 7687309, 7687540, "TP53-NM_000546.6-CDS-10"),
            },
        )

        nc = {(iv.chrom, iv.start, iv.end, iv.name) for iv in build.notcovered_bed}
        self.assertEqual(
            nc,
            {
                ("NC_000017.11", 43044350, 43109949, "BRCA1"),
                ("NC_000017.11", 43110550, 43125482, "BRCA1"),
                ("NC_000017.11", 7668550, 7687309, "TP53"),
                ("NC_000017.11", 7687540, 7687900, "TP53"),
                ("NW_009646201.1", 999, 2000, "MIR21"),
            },
        )
        self.assertEqual(sum(iv.end - iv.start for iv in build.notcovered_bed), 100651)

    def test_build_panel_cds_and_exon_no_duplicate_regions(self):
        build = build_panel(
            EXAMPLES / "panels.genelist",
            EXAMPLES / "genomic.gtf",
            flank=50,
            features=("CDS", "exon"),
        )
        self.assertEqual(
            {(iv.chrom, iv.start, iv.end, iv.name) for iv in build.feature_bed},
            {
                ("NC_000017.11", 43044244, 43044350, "BRCA1-NM_007294.4-CDS-1,BRCA1-NM_007294.4-exon-1"),
                ("NC_000017.11", 43109949, 43110550, "BRCA1-NM_007294.4-CDS-2"),
                ("NC_000017.11", 7668370, 7668550, "TP53-NM_000546.6-CDS-1"),
                ("NC_000017.11", 7687309, 7687540, "TP53-NM_000546.6-CDS-10"),
            },
        )

    def test_build_panel_noncoding_fallback_to_exons(self):
        with tempfile.TemporaryDirectory() as tmp:
            genelist = Path(tmp) / "mixed.genelist"
            genelist.write_text("BRCA1\nMIR301A\n")
            build = build_panel(
                genelist,
                EXAMPLES / "genomic.gtf",
                flank=50,
                noncoding_prefixes=("NR_",),
            )

        self.assertEqual(build.missing_genes, [])
        self.assertEqual(build.n_transcripts, 2)
        features = {(iv.chrom, iv.start, iv.end, iv.name) for iv in build.feature_bed}
        self.assertEqual(
            features,
            {
                ("NC_000017.11", 43044244, 43044350, "BRCA1-NM_007294.4-CDS-1"),
                ("NC_000017.11", 43109949, 43110550, "BRCA1-NM_007294.4-CDS-2"),
                ("NC_000017.11", 49999949, 50000250, "MIR301A-NR_031890.1-exon-1"),
                ("NC_000017.11", 50000259, 50000550, "MIR301A-NR_031890.1-exon-2"),
            },
        )
        # Gene span minus padded exons: only the 9 bp gap remains not covered.
        nc = {(iv.chrom, iv.start, iv.end, iv.name) for iv in build.notcovered_bed}
        self.assertIn(("NC_000017.11", 50000250, 50000259, "MIR301A"), nc)
        self.assertEqual(
            sum(iv.end - iv.start for iv in build.notcovered_bed if iv.name == "MIR301A"), 9
        )

    def test_build_panel_noncoding_prefix_unchanged_behaviour_without_option(self):
        with tempfile.TemporaryDirectory() as tmp:
            genelist = Path(tmp) / "mixed.genelist"
            genelist.write_text("MIR301A\n")
            build = build_panel(genelist, EXAMPLES / "genomic.gtf", flank=50)

        self.assertEqual(build.feature_bed, [])
        self.assertEqual(build.genes_without_feature_transcript, ["MIR301A"])

    def test_build_panel_accepts_gzipped_gtf(self):
        with tempfile.TemporaryDirectory() as tmp:
            gz_path = Path(tmp) / "genomic.gtf.gz"
            data = (EXAMPLES / "genomic.gtf").read_bytes()
            with gzip.open(gz_path, "wb") as handle:
                handle.write(data)

            from_gz = build_panel(EXAMPLES / "panels.genelist", gz_path, flank=50)
            from_plain = build_panel(EXAMPLES / "panels.genelist", EXAMPLES / "genomic.gtf", flank=50)

        self.assertEqual(from_gz.feature_bed, from_plain.feature_bed)
        self.assertEqual(from_gz.n_transcripts, 2)
        self.assertEqual(from_gz.panel_gtf_lines, from_plain.panel_gtf_lines)

    def test_build_panel_multiple_features_merges_overlaps(self):
        build = build_panel(
            EXAMPLES / "panels.genelist",
            EXAMPLES / "genomic.gtf",
            flank=50,
            features=("CDS", "start_codon", "stop_codon"),
        )
        features = {(iv.chrom, iv.start, iv.end, iv.name) for iv in build.feature_bed}
        self.assertIn(
            ("NC_000017.11", 43044244, 43044350, "BRCA1-NM_007294.4-CDS-1,BRCA1-NM_007294.4-start_codon-1"),
            features,
        )
        self.assertIn(
            ("NC_000017.11", 43109949, 43110550, "BRCA1-NM_007294.4-CDS-2,BRCA1-NM_007294.4-stop_codon-2"),
            features,
        )
        self.assertIn(("NC_000017.11", 7668370, 7668550, "TP53-NM_000546.6-CDS-1"), features)

    def test_build_panel_all_features_no_overlap(self):
        build = build_panel(
            EXAMPLES / "panels.genelist",
            EXAMPLES / "genomic.gtf",
            flank=50,
            features=(),
        )
        brca1 = [iv for iv in build.feature_bed if "BRCA1" in iv.name]
        self.assertEqual(len(brca1), 1)
        self.assertEqual((brca1[0].start, brca1[0].end), (43044244, 43125532))
        self.assertIn("BRCA1-NM_007294.4-mRNA-na", brca1[0].name.split(","))

        ordered = sorted(build.feature_bed, key=lambda iv: (iv.chrom, iv.start, iv.end))
        for prev, curr in zip(ordered, ordered[1:]):
            if prev.chrom == curr.chrom:
                self.assertGreaterEqual(curr.start, prev.end)

    def test_build_panel_max_len_split(self):
        build = build_panel(
            EXAMPLES / "panels.genelist",
            EXAMPLES / "genomic.gtf",
            flank=50,
            max_len=150,
        )

        lengths = sorted(
            (iv.end - iv.start, iv.name) for iv in build.feature_bed
        )
        self.assertTrue(all(length < 150 for length, _ in lengths))
        self.assertEqual(sum(iv.end - iv.start for iv in build.feature_bed), 1118)

        tp53_parts = sorted(
            (iv.start, iv.end) for iv in build.feature_bed if "TP53-NM_000546.6-CDS-1" == iv.name.split(",")[0]
        )
        self.assertEqual(tp53_parts[0][0], 7668370)
        self.assertEqual(tp53_parts[-1][1], 7668550)
        self.assertTrue(
            all(a[1] == b[0] for a, b in zip(tp53_parts, tp53_parts[1:])),
            "split pieces must be contiguous",
        )

        self.assertEqual(
            sum(iv.end - iv.start for iv in build.notcovered_bed), 100651,
            "splitting must not change the not-covered union",
        )
        self.assertEqual(build.n_split_intervals, 3)

    def test_final_split_count(self):
        from panel_coverage.pipeline import write_clinvar_outputs

        chrom_map = read_assembly_report(EXAMPLES / "GRCh38_latest_assembly_report.txt")
        build = build_panel(EXAMPLES / "panels.genelist", EXAMPLES / "genomic.gtf", flank=50)

        with tempfile.TemporaryDirectory() as tmp:
            stats = write_clinvar_outputs(
                EXAMPLES / "clinvar.vcf", [], build.feature_bed, tmp, chrom_map, max_len=150
            )

        self.assertEqual(stats["final_split"], 3)
        self.assertEqual(stats["clinvar_variants"], 0)

        build_no_split = build_panel(EXAMPLES / "panels.genelist", EXAMPLES / "genomic.gtf", flank=50)
        self.assertEqual(build_no_split.n_split_intervals, 0)

    def test_clinvar_end_to_end(self):
        chrom_map = read_assembly_report(EXAMPLES / "GRCh38_latest_assembly_report.txt")
        build = build_panel(EXAMPLES / "panels.genelist", EXAMPLES / "genomic.gtf", flank=50)

        with tempfile.TemporaryDirectory() as tmp:
            write_bed(Path(tmp) / "notcovered.bed", rename(build.notcovered_bed, chrom_map))
            write_bed(Path(tmp) / "genes.bed", rename(build.gene_bed, chrom_map))

            patho, total, _ = run_clinvar(
                EXAMPLES / "clinvar.vcf",
                Path(tmp) / "notcovered.bed",
                Path(tmp) / "genes.bed",
                chrom_map,
            )

        self.assertEqual(total, 6)
        by_rs = {variant.rsid: (variant, gene) for variant, gene in patho}
        self.assertEqual(set(by_rs), {"rs1", "rs3", "rs4"})
        self.assertEqual(by_rs["rs1"][1], "BRCA1")
        self.assertEqual(by_rs["rs3"][1], "BRCA1")
        self.assertEqual(by_rs["rs4"][1], "TP53")

    def test_output_sizes(self):
        from panel_coverage.pipeline import write_clinvar_outputs

        chrom_map = read_assembly_report(EXAMPLES / "GRCh38_latest_assembly_report.txt")
        build = build_panel(EXAMPLES / "panels.genelist", EXAMPLES / "genomic.gtf", flank=50)

        with tempfile.TemporaryDirectory() as tmp:
            write_bed(Path(tmp) / "notcovered.bed", rename(build.notcovered_bed, chrom_map))
            write_bed(Path(tmp) / "genes.bed", rename(build.gene_bed, chrom_map))
            patho, _, _ = run_clinvar(
                EXAMPLES / "clinvar.vcf",
                Path(tmp) / "notcovered.bed",
                Path(tmp) / "genes.bed",
                chrom_map,
            )
            stats = write_clinvar_outputs(
                EXAMPLES / "clinvar.vcf", patho, build.feature_bed, tmp, chrom_map
            )

        self.assertEqual(stats["panel_bp"], 1118)
        self.assertEqual(stats["clinvar_bp"], 3)
        self.assertEqual(stats["final_bp"], 1121)
        self.assertEqual(stats["added_bp"], 3)

    def test_clinvar_size_filters(self):
        chrom_map = read_assembly_report(EXAMPLES / "GRCh38_latest_assembly_report.txt")
        build = build_panel(EXAMPLES / "panels.genelist", EXAMPLES / "genomic.gtf", flank=50)

        deletion = "A" * 100
        vcf_lines = [
            "##fileformat=VCFv4.2",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
            f"NC_000017.11\t43120000\tdel100\t{deletion}\tA\t.\t.\t"
            "CLNSIG=Pathogenic;CLNREVSTAT=reviewed_by_expert_panel",
            "NC_000017.11\t43121000\tsnv\tT\tC\t.\t.\t"
            "CLNSIG=Pathogenic;CLNREVSTAT=reviewed_by_expert_panel",
            "NC_000017.11\t43122000\tdup3kb\tN\t<DUP>\t.\t.\t"
            "CLNSIG=Pathogenic;CLNREVSTAT=reviewed_by_expert_panel;SVLEN=-3000;END=43125000",
        ]

        with tempfile.TemporaryDirectory() as tmp:
            write_bed(Path(tmp) / "notcovered.bed", rename(build.notcovered_bed, chrom_map))
            write_bed(Path(tmp) / "genes.bed", rename(build.gene_bed, chrom_map))
            vcf_path = Path(tmp) / "clinvar.vcf"
            vcf_path.write_text("\n".join(vcf_lines) + "\n")

            patho, total, excluded = run_clinvar(
                vcf_path, Path(tmp) / "notcovered.bed", Path(tmp) / "genes.bed", chrom_map
            )
            self.assertEqual({v.rsid for v, _ in patho}, {"del100", "snv", "dup3kb"})
            self.assertEqual(excluded, 0)

            patho, _, excluded = run_clinvar(
                vcf_path, Path(tmp) / "notcovered.bed", Path(tmp) / "genes.bed", chrom_map,
                max_size=50,
            )
            self.assertEqual({v.rsid for v, _ in patho}, {"snv"})
            self.assertEqual(excluded, 2)

            patho, _, excluded = run_clinvar(
                vcf_path, Path(tmp) / "notcovered.bed", Path(tmp) / "genes.bed", chrom_map,
                min_size=2000,
            )
            self.assertEqual({v.rsid for v, _ in patho}, {"dup3kb"})
            self.assertEqual(excluded, 2)

    def test_clinvar_padding(self):
        chrom_map = read_assembly_report(EXAMPLES / "GRCh38_latest_assembly_report.txt")
        build = build_panel(EXAMPLES / "panels.genelist", EXAMPLES / "genomic.gtf", flank=50)

        vcf_lines = [
            "##fileformat=VCFv4.2",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
            "NC_000017.11\t43110530\tedgevar\tT\tC\t.\t.\t"
            "CLNSIG=Pathogenic;CLNREVSTAT=reviewed_by_expert_panel",
        ]

        with tempfile.TemporaryDirectory() as tmp:
            write_bed(Path(tmp) / "notcovered.bed", rename(build.notcovered_bed, chrom_map))
            write_bed(Path(tmp) / "genes.bed", rename(build.gene_bed, chrom_map))
            vcf_path = Path(tmp) / "clinvar.vcf"
            vcf_path.write_text("\n".join(vcf_lines) + "\n")

            patho, _, _ = run_clinvar(
                vcf_path, Path(tmp) / "notcovered.bed", Path(tmp) / "genes.bed", chrom_map
            )
            self.assertEqual(patho, [])

            patho, _, _ = run_clinvar(
                vcf_path, Path(tmp) / "notcovered.bed", Path(tmp) / "genes.bed", chrom_map,
                clinvar_pad=30,
            )
            self.assertEqual({v.rsid for v, _ in patho}, {"edgevar"})

            from panel_coverage.pipeline import write_clinvar_outputs

            write_clinvar_outputs(
                vcf_path, patho, build.feature_bed, tmp, chrom_map, clinvar_pad=30
            )
            bed = Path(tmp) / "panels.clinvar.bed"
            clinvar_rows = [
                line.split("\t") for line in bed.read_text().splitlines()
                if line.startswith("17\t") and "Clinvar:" in line
            ]
            self.assertEqual(
                [(row[1], row[2], row[3]) for row in clinvar_rows],
                [("43110499", "43110560", "Clinvar:edgevar")],
            )

    def test_merge_final(self):
        chrom_map = read_assembly_report(EXAMPLES / "GRCh38_latest_assembly_report.txt")
        build = build_panel(EXAMPLES / "panels.genelist", EXAMPLES / "genomic.gtf", flank=50)

        vcf_lines = [
            "##fileformat=VCFv4.2",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
            "NC_000017.11\t43110530\tedgevar\tT\tC\t.\t.\t"
            "CLNSIG=Pathogenic;CLNREVSTAT=reviewed_by_expert_panel",
        ]

        with tempfile.TemporaryDirectory() as tmp:
            write_bed(Path(tmp) / "notcovered.bed", rename(build.notcovered_bed, chrom_map))
            write_bed(Path(tmp) / "genes.bed", rename(build.gene_bed, chrom_map))
            vcf_path = Path(tmp) / "clinvar.vcf"
            vcf_path.write_text("\n".join(vcf_lines) + "\n")

            patho, _, _ = run_clinvar(
                vcf_path,
                Path(tmp) / "notcovered.bed",
                Path(tmp) / "genes.bed",
                chrom_map,
                clinvar_pad=30,
            )
            self.assertEqual({v.rsid for v, _ in patho}, {"edgevar"})

            from panel_coverage.pipeline import write_clinvar_outputs

            write_clinvar_outputs(
                vcf_path, patho, build.feature_bed, tmp, chrom_map,
                clinvar_pad=30, merge_final=True,
            )
            names = [
                line.split("\t")[3]
                for line in (Path(tmp) / "panels.clinvar.bed").read_text().splitlines()
            ]
            self.assertIn("BRCA1-NM_007294.4-CDS-2,Clinvar:edgevar", names)
            self.assertNotIn("Clinvar:edgevar", names)
            self.assertNotIn("BRCA1-NM_007294.4-CDS-2", names)

            write_clinvar_outputs(
                vcf_path, patho, build.feature_bed, tmp, chrom_map,
                clinvar_pad=30, merge_final=False,
            )
            names = [
                line.split("\t")[3]
                for line in (Path(tmp) / "panels.clinvar.bed").read_text().splitlines()
            ]
            self.assertIn("BRCA1-NM_007294.4-CDS-2", names)
            self.assertIn("Clinvar:edgevar", names)


if __name__ == "__main__":
    unittest.main()

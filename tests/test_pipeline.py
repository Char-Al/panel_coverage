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

    def test_pathogenic_two_stars(self):
        self.assertTrue(is_reported(self.make("Pathogenic", "criteria_provided,_multiple_submitters|★★")))

    def test_likely_pathogenic_two_stars(self):
        self.assertTrue(is_reported(self.make("Likely_pathogenic", "★★")))

    def test_combined_clnsig(self):
        self.assertTrue(is_reported(self.make("Pathogenic/Likely_pathogenic", "reviewed_by_expert_panel|★★")))

    def test_low_penetrance_modifier(self):
        self.assertTrue(is_reported(self.make("Pathogenic,low_penetrance", "★★")))

    def test_one_star_excluded(self):
        self.assertFalse(is_reported(self.make("Pathogenic", "criteria_provided,_single_submitter|★")))

    def test_conflicting_excluded(self):
        self.assertFalse(is_reported(self.make("Conflicting_classifications_of_pathogenicity", "★★")))

    def test_exclude_likely(self):
        self.assertFalse(is_reported(self.make("Likely_pathogenic", "★★"), include_likely=False))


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

    def test_build_panel_multiple_features(self):
        build = build_panel(
            EXAMPLES / "panels.genelist",
            EXAMPLES / "genomic.gtf",
            flank=50,
            features=("CDS", "start_codon", "stop_codon"),
        )
        names = {iv.name for iv in build.feature_bed}
        self.assertIn("BRCA1-NM_007294.4-start_codon-1", names)
        self.assertIn("BRCA1-NM_007294.4-stop_codon-2", names)
        self.assertIn("TP53-NM_000546.6-CDS-10", names)

    def test_build_panel_all_features(self):
        build = build_panel(
            EXAMPLES / "panels.genelist",
            EXAMPLES / "genomic.gtf",
            flank=50,
            features=(),
        )
        names = {iv.name for iv in build.feature_bed}
        self.assertIn("BRCA1-NM_007294.4-exon-1", names)
        self.assertIn("BRCA1-NM_007294.4-mRNA-na", names)

    def test_clinvar_end_to_end(self):
        chrom_map = read_assembly_report(EXAMPLES / "GRCh38_latest_assembly_report.txt")
        build = build_panel(EXAMPLES / "panels.genelist", EXAMPLES / "genomic.gtf", flank=50)

        with tempfile.TemporaryDirectory() as tmp:
            write_bed(Path(tmp) / "notcovered.bed", rename(build.notcovered_bed, chrom_map))
            write_bed(Path(tmp) / "genes.bed", rename(build.gene_bed, chrom_map))

            patho, total = run_clinvar(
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


if __name__ == "__main__":
    unittest.main()

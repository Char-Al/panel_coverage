import contextlib
import io
import tempfile
import unittest
from pathlib import Path

from panel_coverage.bedops import process_bed
from panel_coverage.cli import main


def write_input(path: Path, content: str) -> Path:
    path.write_text(content)
    return path


class TestBedops(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.tmp = Path(self._tmp.name)

    def output_path(self) -> Path:
        return self.tmp / "out.bed"

    def test_merge_only(self):
        input = write_input(
            self.tmp / "in.bed",
            "17\t0\t100\tA\n17\t80\t150\tB\n17\t500\t600\tC\n",
        )
        out = self.output_path()
        stats = process_bed(input, out, do_merge=True)

        self.assertEqual(
            out.read_text(),
            "17\t0\t150\tA,B\n17\t500\t600\tC\n",
        )
        self.assertEqual(
            stats,
            {
                "input_intervals": 3,
                "intersect_intervals": 0,
                "subtract_intervals": 0,
                "merged_intervals": 2,
                "split_intervals": 0,
                "output_intervals": 2,
                "output_bp": 250,
            },
        )

    def test_split_only(self):
        input = write_input(self.tmp / "in.bed", "17\t0\t250\tbig\n")
        out = self.output_path()
        stats = process_bed(input, out, max_len=100)

        lines = out.read_text().splitlines()
        lengths = sorted(int(l.split("\t")[2]) - int(l.split("\t")[1]) for l in lines)
        self.assertEqual(lengths, [83, 83, 84])  # 250 bp -> 3 near-equal parts
        self.assertTrue(all(l.split("\t")[3] == "big" for l in lines))
        self.assertEqual(stats["input_intervals"], 1)
        self.assertEqual(stats["split_intervals"], 1)
        self.assertEqual(stats["output_intervals"], 3)
        self.assertEqual(stats["output_bp"], 250)

    def test_merge_then_split(self):
        input = write_input(
            self.tmp / "in.bed",
            "17\t0\t100\tA\n17\t80\t350\tB\n",
        )
        out = self.output_path()
        stats = process_bed(input, out, do_merge=True, max_len=100)

        # Merge produces 0-350 (name A,B), then split into 4 near-equal parts.
        lines = out.read_text().splitlines()
        lengths = sorted(int(l.split("\t")[2]) - int(l.split("\t")[1]) for l in lines)
        self.assertEqual(lengths, [87, 87, 88, 88])
        self.assertTrue(all(l.split("\t")[3] == "A,B" for l in lines))
        self.assertEqual(stats["merged_intervals"], 1)
        self.assertEqual(stats["split_intervals"], 1)
        self.assertEqual(stats["output_intervals"], 4)
        self.assertEqual(stats["output_bp"], 350)

    def test_no_operation_normalises_and_sorts(self):
        input = write_input(
            self.tmp / "in.bed",
            "17\t500\t600\tC\n17\t0\t100\tA\n",
        )
        out = self.output_path()
        stats = process_bed(input, out)

        self.assertEqual(
            out.read_text(),
            "17\t0\t100\tA\n17\t500\t600\tC\n",
        )
        self.assertEqual(
            stats,
            {
                "input_intervals": 2,
                "intersect_intervals": 0,
                "subtract_intervals": 0,
                "merged_intervals": 0,
                "split_intervals": 0,
                "output_intervals": 2,
                "output_bp": 200,
            },
        )

    def test_three_column_bed(self):
        input = write_input(
            self.tmp / "in.bed",
            "17\t0\t100\n17\t80\t150\n",
        )
        out = self.output_path()
        process_bed(input, out, do_merge=True)

        self.assertEqual(out.read_text(), "17\t0\t150\t\n")

    def test_adjacent_intervals_merge(self):
        input = write_input(
            self.tmp / "in.bed",
            "17\t0\t100\tA\n17\t100\t200\tB\n",
        )
        out = self.output_path()
        process_bed(input, out, do_merge=True)

        self.assertEqual(out.read_text(), "17\t0\t200\tA,B\n")

    def test_output_to_stream(self):
        input = write_input(self.tmp / "in.bed", "17\t0\t100\tA\n")
        stream = io.StringIO()
        stats = process_bed(input, stream, do_merge=False)

        self.assertEqual(stream.getvalue(), "17\t0\t100\tA\n")
        self.assertEqual(stats["output_intervals"], 1)


class TestSetOperations(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.tmp = Path(self._tmp.name)

    def output_path(self) -> Path:
        return self.tmp / "out.bed"

    def test_intersect_clips_and_keeps_names(self):
        input = write_input(
            self.tmp / "a.bed",
            "17\t0\t200\tA\n17\t500\t600\tB\n",
        )
        other = write_input(self.tmp / "b.bed", "17\t100\t150\tx\n")
        out = self.output_path()
        stats = process_bed(input, out, intersect_path=other)

        self.assertEqual(out.read_text(), "17\t100\t150\tA\n")
        self.assertEqual(stats["input_intervals"], 2)
        self.assertEqual(stats["intersect_intervals"], 1)
        self.assertEqual(stats["output_intervals"], 1)

    def test_intersect_multiple_overlaps_produces_fragments(self):
        input = write_input(self.tmp / "a.bed", "17\t0\t300\tA\n")
        other = write_input(self.tmp / "b.bed", "17\t50\t100\tx\n17\t150\t200\ty\n")
        out = self.output_path()
        process_bed(input, out, intersect_path=other)

        self.assertEqual(out.read_text(), "17\t50\t100\tA\n17\t150\t200\tA\n")

    def test_intersect_merges_b_before_clipping(self):
        input = write_input(self.tmp / "a.bed", "17\t0\t300\tA\n")
        # B's two touching intervals are merged internally before clipping
        # (same choice as subtract/IntervalIndex), so A yields one fragment.
        other = write_input(self.tmp / "b.bed", "17\t0\t150\tx\n17\t150\t300\ty\n")
        out = self.output_path()
        stats = process_bed(input, out, intersect_path=other)

        self.assertEqual(out.read_text(), "17\t0\t300\tA\n")
        self.assertEqual(stats["intersect_intervals"], 1)

    def test_subtract_removes_overlapping_parts(self):
        input = write_input(
            self.tmp / "a.bed",
            "17\t0\t200\tA\n17\t500\t600\tB\n",
        )
        other = write_input(self.tmp / "b.bed", "17\t50\t150\tx\n")
        out = self.output_path()
        stats = process_bed(input, out, subtract_path=other)

        self.assertEqual(out.read_text(), "17\t0\t50\tA\n17\t150\t200\tA\n17\t500\t600\tB\n")
        self.assertEqual(stats["subtract_intervals"], 3)

    def test_intersect_and_subtract_combined(self):
        input = write_input(self.tmp / "a.bed", "17\t0\t300\tA\n")
        keep = write_input(self.tmp / "keep.bed", "17\t0\t200\tx\n")
        drop = write_input(self.tmp / "drop.bed", "17\t100\t150\ty\n")
        out = self.output_path()
        process_bed(input, out, intersect_path=keep, subtract_path=drop)

        self.assertEqual(out.read_text(), "17\t0\t100\tA\n17\t150\t200\tA\n")


class TestBedCli(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.tmp = Path(self._tmp.name)

    def test_cli_with_output(self):
        input = self.tmp / "in.bed"
        input.write_text("17\t0\t100\tA\n17\t80\t350\tB\n")
        out = self.tmp / "out.bed"
        stdout = io.StringIO()
        with contextlib.redirect_stdout(stdout):
            rc = main(["bed", "--input", str(input), "--output", str(out), "--merge", "--max-len", "100"])

        self.assertEqual(rc, 0)
        self.assertIn("After merge        : 1", stdout.getvalue())
        self.assertIn(f"  -> {out}", stdout.getvalue())
        lines = out.read_text().splitlines()
        lengths = sorted(int(l.split("\t")[2]) - int(l.split("\t")[1]) for l in lines)
        self.assertEqual(lengths, [87, 87, 88, 88])
        self.assertTrue(all(l.split("\t")[3] == "A,B" for l in lines))

    def test_cli_intersect(self):
        input = self.tmp / "in.bed"
        input.write_text("17\t0\t200\tA\n17\t500\t600\tB\n")
        other = self.tmp / "keep.bed"
        other.write_text("17\t100\t150\tx\n")
        out = self.tmp / "out.bed"
        stdout = io.StringIO()
        with contextlib.redirect_stdout(stdout):
            rc = main(["bed", "--input", str(input), "--intersect", str(other), "--output", str(out)])

        self.assertEqual(rc, 0)
        self.assertEqual(out.read_text(), "17\t100\t150\tA\n")
        self.assertIn("After intersect    : 1", stdout.getvalue())

    def test_cli_stdout_mode(self):
        input = self.tmp / "in.bed"
        input.write_text("17\t0\t100\tA\n17\t80\t150\tB\n")
        stdout, stderr = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(stdout), contextlib.redirect_stderr(stderr):
            rc = main(["bed", "--input", str(input), "--merge"])

        self.assertEqual(rc, 0)
        self.assertEqual(stdout.getvalue(), "17\t0\t150\tA,B\n")
        self.assertIn("Input intervals    : 2", stderr.getvalue())
        self.assertIn("After merge        : 1", stderr.getvalue())
        self.assertIn("Output intervals   : 1 (150 bp)", stderr.getvalue())


if __name__ == "__main__":
    unittest.main()

import unittest

from panel_coverage.interval import (
    Interval,
    IntervalIndex,
    merge,
    merge_with_names,
    split,
    split_with_count,
    subtract,
)


class TestInterval(unittest.TestCase):
    def test_merge_overlapping(self):
        merged = merge(
            [
                Interval("1", 100, 200, "a"),
                Interval("1", 150, 300, "b"),
                Interval("1", 400, 500, "c"),
                Interval("2", 10, 20, "d"),
            ]
        )
        self.assertEqual(
            [(iv.chrom, iv.start, iv.end) for iv in merged],
            [("1", 100, 300), ("1", 400, 500), ("2", 10, 20)],
        )

    def test_subtract(self):
        a = [Interval("1", 100, 500, "gene")]
        b = [Interval("1", 150, 200), Interval("1", 400, 600)]
        result = subtract(a, b)
        self.assertEqual([(iv.start, iv.end) for iv in result], [(100, 150), (200, 400)])

    def test_subtract_full_overlap(self):
        result = subtract([Interval("1", 100, 200, "g")], [Interval("1", 50, 250)])
        self.assertEqual(result, [])

    def test_merge_with_names_identical(self):
        merged = merge_with_names(
            [
                Interval("17", 100, 200, "G-NM_1-CDS-1"),
                Interval("17", 100, 200, "G-NM_1-exon-1"),
            ]
        )
        self.assertEqual(len(merged), 1)
        self.assertEqual((merged[0].start, merged[0].end), (100, 200))
        self.assertEqual(merged[0].name, "G-NM_1-CDS-1,G-NM_1-exon-1")

    def test_merge_with_names_partial_overlap(self):
        merged = merge_with_names(
            [
                Interval("17", 100, 200, "a"),
                Interval("17", 150, 300, "b"),
                Interval("17", 400, 500, "c"),
            ]
        )
        self.assertEqual(
            [(iv.start, iv.end, iv.name) for iv in merged],
            [(100, 300, "a,b"), (400, 500, "c")],
        )

    def test_merge_with_names_touching_and_dedup(self):
        merged = merge_with_names(
            [
                Interval("1", 100, 200, "x"),
                Interval("1", 200, 300, "x"),
                Interval("1", 200, 300, "x"),
            ]
        )
        self.assertEqual(
            [(iv.start, iv.end, iv.name) for iv in merged],
            [(100, 300, "x")],
        )

    def test_split_noop(self):
        intervals = [Interval("1", 100, 200, "a"), Interval("1", 300, 400, "b")]
        result = split(intervals, 150)
        self.assertEqual(result, intervals)

    def test_split_exact_multiple_strict(self):
        result = split([Interval("1", 0, 200, "a")], 100)
        self.assertEqual(
            [(iv.start, iv.end, iv.name) for iv in result],
            [(0, 67, "a"), (67, 134, "a"), (134, 200, "a")],
        )

    def test_split_near_equal(self):
        result = split([Interval("1", 0, 101, "a")], 100)
        self.assertEqual(
            [(iv.start, iv.end) for iv in result],
            [(0, 51), (51, 101)],
        )

    def test_split_contiguous_covers_original(self):
        result = split([Interval("1", 500, 1500, "x")], 300)
        self.assertEqual(result[0].start, 500)
        self.assertEqual(result[-1].end, 1500)
        self.assertTrue(all(iv.end - iv.start < 300 for iv in result))
        self.assertTrue(
            all(a.end == b.start for a, b in zip(result, result[1:])),
            "pieces must be contiguous",
        )

    def test_split_with_count(self):
        intervals = [
            Interval("17", 0, 50, "a"),
            Interval("17", 100, 350, "b"),
        ]
        result, count = split_with_count(intervals, 100)
        self.assertEqual(count, 1)
        self.assertEqual(len(result), 4)  # a unchanged, b in three parts (84/83/83)
        self.assertEqual(sorted((iv.end - iv.start) for iv in result[1:]), [83, 83, 84])
        total = sum(iv.end - iv.start for iv in result)
        self.assertEqual(total, 300)

    def test_split_with_count_no_max(self):
        intervals = [Interval("17", 0, 500, "a")]
        result, count = split_with_count(intervals, None)
        self.assertEqual(count, 0)
        self.assertEqual(result, intervals)

    def test_split_invalid(self):
        with self.assertRaises(ValueError):
            split([Interval("1", 0, 10, "a")], 0)

    def test_index_contains(self):
        index = IntervalIndex([Interval("1", 100, 200), Interval("1", 300, 400)])
        self.assertTrue(index.contains("1", 100, 101))
        self.assertFalse(index.contains("1", 200, 201))
        self.assertTrue(index.contains("1", 350, 360))
        self.assertTrue(index.contains("1", 150, 350))
        self.assertFalse(index.contains("X", 100, 110))

    def test_index_first_overlapping_name(self):
        index = IntervalIndex([Interval("1", 100, 200, "BRCA1-NM_007294.4")])
        hit = index.first_overlapping("1", 150, 160)
        self.assertEqual(hit.name, "BRCA1-NM_007294.4")


if __name__ == "__main__":
    unittest.main()

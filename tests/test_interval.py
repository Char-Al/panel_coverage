import unittest

from panel_coverage.interval import Interval, IntervalIndex, merge, subtract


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

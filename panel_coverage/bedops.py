"""Standalone BED post-processing: intersect, subtract, merge and/or split."""

from __future__ import annotations

from typing import Optional

from .interval import (
    intersect,
    merge_with_names,
    read_bed,
    split_with_count,
    subtract,
    write_bed,
)


def process_bed(
    input_path,
    output_path,
    do_merge: bool = False,
    max_len: Optional[int] = None,
    intersect_path=None,
    subtract_path=None,
) -> dict:
    """Read a BED, apply optional set operations, and write the result.

    Operations are applied in this order: intersect with ``intersect_path``
    (keep only overlapping parts, original names preserved), subtract with
    ``subtract_path`` (remove overlapping parts), merge (overlapping/adjacent
    intervals, names concatenated sorted and deduplicated), then split of
    intervals longer than ``max_len`` into near-equal parts. With no
    operation requested, the BED is still normalised (sorted, 4 columns).

    ``output_path`` may be a file path or an open text stream (e.g.
    ``sys.stdout``).

    Returns a stats dict: ``input_intervals``, ``intersect_intervals`` and
    ``subtract_intervals`` (result after each set operation, 0 when off),
    ``merged_intervals`` (result after merging, 0 when merge is off),
    ``split_intervals`` (number of source intervals divided),
    ``output_intervals`` and ``output_bp``.
    """
    intervals = read_bed(input_path)

    result = intervals
    intersect_intervals = 0
    subtract_intervals = 0
    merged_intervals = 0
    if intersect_path is not None:
        result = intersect(result, read_bed(intersect_path))
        intersect_intervals = len(result)
    if subtract_path is not None:
        result = subtract(result, read_bed(subtract_path))
        subtract_intervals = len(result)
    if do_merge:
        result = merge_with_names(result)
        merged_intervals = len(result)

    result, split_intervals = split_with_count(result, max_len)

    n_output = write_bed(output_path, result)
    output_bp = sum(iv.end - iv.start for iv in result)
    return {
        "input_intervals": len(intervals),
        "intersect_intervals": intersect_intervals,
        "subtract_intervals": subtract_intervals,
        "merged_intervals": merged_intervals,
        "split_intervals": split_intervals,
        "output_intervals": n_output,
        "output_bp": output_bp,
    }

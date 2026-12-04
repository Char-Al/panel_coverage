"""Standalone BED post-processing: merge and/or split intervals."""

from __future__ import annotations

from typing import Optional

from .interval import merge_with_names, read_bed, split_with_count, write_bed


def process_bed(
    input_path,
    output_path,
    do_merge: bool = False,
    max_len: Optional[int] = None,
) -> dict:
    """Read a BED, optionally merge then split it, and write the result.

    Operations are applied in the same order as the panel pipeline: merge
    first (overlapping/adjacent intervals, names concatenated sorted and
    deduplicated), then split of intervals longer than ``max_len`` into
    near-equal parts. With no operation requested, the BED is still
    normalised (sorted, 4 columns).

    ``output_path`` may be a file path or an open text stream (e.g.
    ``sys.stdout``).

    Returns a stats dict: ``input_intervals``, ``merged_intervals``
    (result after merging, 0 when merge is off), ``split_intervals``
    (number of source intervals divided), ``output_intervals`` and
    ``output_bp``.
    """
    intervals = read_bed(input_path)

    result = intervals
    merged_intervals = 0
    if do_merge:
        result = merge_with_names(result)
        merged_intervals = len(result)

    result, split_intervals = split_with_count(result, max_len)

    n_output = write_bed(output_path, result)
    output_bp = sum(iv.end - iv.start for iv in result)
    return {
        "input_intervals": len(intervals),
        "merged_intervals": merged_intervals,
        "split_intervals": split_intervals,
        "output_intervals": n_output,
        "output_bp": output_bp,
    }

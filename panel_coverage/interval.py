"""Genomic interval operations (BED: 0-based, half-open)."""

from __future__ import annotations

import bisect
from dataclasses import dataclass
from typing import Dict, Iterable, List, Optional, Tuple


@dataclass
class Interval:
    chrom: str
    start: int
    end: int
    name: str = ""


def merge(intervals: Iterable[Interval]) -> List[Interval]:
    merged: List[Interval] = []
    for iv in sorted(intervals, key=lambda i: (i.chrom, i.start, i.end)):
        if merged and iv.chrom == merged[-1].chrom and iv.start <= merged[-1].end:
            merged[-1].end = max(merged[-1].end, iv.end)
        else:
            merged.append(Interval(iv.chrom, iv.start, iv.end, iv.name))
    return merged


def merge_with_names(intervals: Iterable[Interval]) -> List[Interval]:
    """Merge overlapping or adjacent intervals, concatenating their names (sorted, unique)."""
    merged: List[Interval] = []
    names_acc: List[List[str]] = []
    for iv in sorted(intervals, key=lambda i: (i.chrom, i.start, i.end)):
        if merged and iv.chrom == merged[-1].chrom and iv.start <= merged[-1].end:
            merged[-1].end = max(merged[-1].end, iv.end)
            names_acc[-1].append(iv.name)
        else:
            merged.append(Interval(iv.chrom, iv.start, iv.end, iv.name))
            names_acc.append([iv.name])
    for iv, names in zip(merged, names_acc):
        iv.name = ",".join(sorted({name for name in names if name}))
    return merged


def split(intervals: Iterable[Interval], max_len: int) -> List[Interval]:
    """Split intervals longer than max_len into near-equal parts, each shorter than max_len."""
    if max_len <= 0:
        raise ValueError("max_len must be a positive integer")

    result: List[Interval] = []
    for iv in intervals:
        length = iv.end - iv.start
        if length <= max_len:
            result.append(iv)
            continue
        parts = length // max_len + 1
        base, extra = divmod(length, parts)
        pos = iv.start
        for i in range(parts):
            size = base + (1 if i < extra else 0)
            result.append(Interval(iv.chrom, pos, pos + size, iv.name))
            pos += size
    return result


def split_with_count(
    intervals: Iterable[Interval], max_len: Optional[int]
) -> Tuple[List[Interval], int]:
    """Apply split() and count the source intervals that were divided.

    Returns (result, n_split). With no max_len (or 0/None), returns the
    intervals unchanged with a count of 0.
    """
    items = list(intervals)
    if not max_len:
        return items, 0
    count = sum(1 for iv in items if iv.end - iv.start > max_len)
    return split(items, max_len), count


def intersect(a: Iterable[Interval], b: Iterable[Interval]) -> List[Interval]:
    """Keep the parts of `a` overlapping `b` (bedtools intersect -a -b semantics).

    Each interval of `a` is clipped to its overlapping portions of `b` and
    keeps its original name; intervals of `a` with no overlap are dropped.
    """
    blocks: Dict[str, List[Interval]] = {}
    for iv in merge(b):
        blocks.setdefault(iv.chrom, []).append(iv)

    result: List[Interval] = []
    for iv in a:
        for b_iv in blocks.get(iv.chrom, []):
            if b_iv.start >= iv.end:
                break
            if b_iv.end <= iv.start:
                continue
            start = max(iv.start, b_iv.start)
            end = min(iv.end, b_iv.end)
            if end > start:
                result.append(Interval(iv.chrom, start, end, iv.name))
    return result


def subtract(a: Iterable[Interval], b: Iterable[Interval]) -> List[Interval]:
    blocked: Dict[str, List[Interval]] = {}
    for iv in merge(b):
        blocked.setdefault(iv.chrom, []).append(iv)

    result: List[Interval] = []
    for iv in a:
        current = iv
        for b_iv in blocked.get(iv.chrom, []):
            if b_iv.start >= current.end:
                break
            if b_iv.end <= current.start:
                continue
            if b_iv.start > current.start:
                result.append(Interval(current.chrom, current.start, b_iv.start, current.name))
            current = Interval(current.chrom, max(current.start, b_iv.end), current.end, current.name)
        if current.end > current.start:
            result.append(current)
    return result


class IntervalIndex:
    """Per-chromosome index for fast overlap queries."""

    def __init__(self, intervals: Iterable[Interval]) -> None:
        by_chrom: Dict[str, List[Interval]] = {}
        for iv in intervals:
            by_chrom.setdefault(iv.chrom, []).append(iv)
        self._by_chrom: Dict[str, List[Interval]] = {
            chrom: merge(ivs) for chrom, ivs in by_chrom.items()
        }
        self._starts: Dict[str, List[int]] = {
            chrom: [iv.start for iv in ivs] for chrom, ivs in self._by_chrom.items()
        }

    def first_overlapping(self, chrom: str, start: int, end: int) -> Optional[Interval]:
        data = self._by_chrom.get(chrom)
        if not data:
            return None
        i = bisect.bisect_right(self._starts[chrom], start) - 1
        i = max(i, 0)
        while i < len(data) and data[i].start < end:
            if data[i].end > start:
                return data[i]
            i += 1
        return None

    def contains(self, chrom: str, start: int, end: int) -> bool:
        return self.first_overlapping(chrom, start, end) is not None

    def contains_point(self, chrom: str, pos: int) -> bool:
        return self.contains(chrom, pos, pos + 1)


def read_bed(path) -> List[Interval]:
    intervals: List[Interval] = []
    with open(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.rstrip("\n").split("\t")
            name = fields[3] if len(fields) > 3 else ""
            intervals.append(Interval(fields[0], int(fields[1]), int(fields[2]), name))
    return intervals


def write_bed(path, intervals: Iterable[Interval]) -> int:
    """Write intervals sorted as a 4-column BED; `path` may be a path or an open text stream."""
    if hasattr(path, "write"):
        handle, close = path, False
    else:
        handle, close = open(path, "w"), True
    count = 0
    try:
        for iv in sorted(intervals, key=lambda i: (i.chrom, i.start, i.end)):
            handle.write(f"{iv.chrom}\t{iv.start}\t{iv.end}\t{iv.name}\n")
            count += 1
    finally:
        if close:
            handle.close()
    return count


def rename(intervals: Iterable[Interval], mapping: Dict[str, str]) -> List[Interval]:
    return [
        Interval(mapping.get(iv.chrom, iv.chrom), iv.start, iv.end, iv.name)
        for iv in intervals
    ]

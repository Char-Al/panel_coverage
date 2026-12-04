"""Shared file-opening helpers."""

from __future__ import annotations

import gzip


def open_text(path):
    """Open a text file, transparently handling plain and gzip-compressed (.gz) files."""
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, "rt", encoding="utf-8")

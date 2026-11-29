"""Open a text input that may be gzip-compressed."""

from __future__ import annotations

import gzip
from pathlib import Path
from typing import IO, Union

_GZIP_MAGIC = b"\x1f\x8b"


def is_gzip(path: Union[str, Path]) -> bool:
    """Whether the file starts with the gzip magic bytes (bgzip included).

    Decided from the content, not the name: an annotation downloaded as
    ``.gtf.gz`` and one renamed to ``.gtf`` without decompressing are the same
    bytes and must be read the same way.
    """
    with open(path, "rb") as handle:
        return handle.read(2) == _GZIP_MAGIC


def open_text(path: Union[str, Path], errors: str = "strict") -> IO[str]:
    """A text handle on ``path``, decompressing when the file is gzip."""
    if is_gzip(path):
        return gzip.open(path, "rt", errors=errors)
    return open(path, "r", errors=errors)


__all__ = ["is_gzip", "open_text"]

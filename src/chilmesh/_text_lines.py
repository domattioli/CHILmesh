"""Bulk reading of number tables in text files (fort.14)."""
from __future__ import annotations

import warnings
from collections.abc import Sequence
from typing import Iterator, Optional, Tuple

import numpy as np

__all__ = ["TextLines", "number_rows"]

_ROWS = 1 << 16  # rows parsed at a time, so the temporary arrays stay small
_BYTES = 1 << 24


class TextLines(Sequence):
    """The lines of a UTF-8 text file, like ``readlines()``, without a ``str`` for each line.

    A line is decoded when it is read. Line ends are translated as in text mode.
    """

    def __init__(self, data: bytes) -> None:
        data = bytes(data)
        if b"\r" in data:
            data = data.replace(b"\r\n", b"\n").replace(b"\r", b"\n")
        if not data.isascii():
            data.decode("utf-8")  # raise now, as a text-mode read does
        parts = [np.zeros(1, dtype=np.int64)]
        for s in range(0, len(data), _BYTES):
            chunk = np.frombuffer(data, np.uint8, min(_BYTES, len(data) - s), s)
            parts.append(np.flatnonzero(chunk == 10) + s + 1)
        if data and not data.endswith(b"\n"):
            parts.append(np.array([len(data)], dtype=np.int64))
        self._data = data
        self._at = np.concatenate(parts)  # line k is data[_at[k]:_at[k + 1]]

    @classmethod
    def from_file(cls, path) -> "TextLines":
        with open(path, "rb") as f:
            return cls(f.read())

    def __len__(self) -> int:
        return len(self._at) - 1

    def __getitem__(self, k):
        if isinstance(k, slice):
            return [self[j] for j in range(*k.indices(len(self)))]
        n = len(self)
        if not -n <= k < n:
            raise IndexError("list index out of range")
        k %= n
        return self._data[self._at[k]:self._at[k + 1]].decode("utf-8")

    def chunks(self, i: int, n: int) -> Iterator[Tuple[bytes, np.ndarray]]:
        """Lines ``i`` to ``i + n`` as ``(bytes, line offsets)`` pieces."""
        for s in range(i, i + n, _ROWS):
            at = self._at[s:min(s + _ROWS, i + n) + 1]
            yield self._data[at[0]:at[-1]], at - at[0]


def _ids_are_plain(b: np.ndarray, start: np.ndarray, first_id: int) -> bool:
    """True when the tokens at ``start`` are exactly ``first_id, first_id + 1, ...``."""
    ids = np.arange(first_id, first_id + len(start))
    width = np.searchsorted(10 ** np.arange(1, 19), ids, side="right") + 1
    if not (b[start + width] <= 32).all():
        return False
    pos = start + width - 1
    while True:
        if not (b[pos] == ids % 10 + 48).all():
            return False
        ids = ids // 10
        more = ids > 0
        if not more.any():
            return True
        ids, pos = ids[more], pos[more] - 1


def number_rows(lines, i: int, n: int, dtype) -> Optional[np.ndarray]:
    """Rows ``lines[i:i+n]`` as an ``(n, k)`` array, or None.

    None unless each line ends in a newline, holds the same number of tokens
    (at least two), starts with its row number (1, 2, ...) and holds only
    numbers of ``dtype``. The caller then reads the rows one by one, which
    also gives the exact error message. ``lines`` is a :class:`TextLines` or a
    list of ``str``.
    """
    if n <= 0 or i < 0 or i + n > len(lines):
        return None
    if not isinstance(lines, TextLines):
        text = "".join(lines[i:i + n])
        if not text.isascii() or "\r" in text:
            return None
        rows, lines = lines[i:i + n], TextLines(text.encode("ascii"))
        if len(lines) != n or any(not row.endswith("\n") for row in rows):
            return None
        i = 0
    out, done = None, 0
    for raw, at in lines.chunks(i, n):
        # NUL ends a C string, and numpy reads "nan(x)" as a number.
        if not raw.isascii() or not raw.endswith(b"\n") or b"\0" in raw or b"(" in raw:
            return None
        b = np.frombuffer(raw, np.uint8)
        blank = b <= 32  # other control characters make numpy stop, so they end in None
        first = ~blank
        first[1:] &= blank[:-1]
        starts = np.flatnonzero(first)
        rows = len(at) - 1
        k = len(starts) // rows if out is None else out.shape[1]
        if k < 2 or len(starts) != rows * k:
            return None
        starts = starts.reshape(rows, k)
        if not ((starts[:, 0] >= at[:-1]).all() and (starts[:, -1] < at[1:]).all()
                and _ids_are_plain(b, starts[:, 0], done + 1)):
            return None
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("error")  # numpy warns when it stops before the end
                values = np.fromstring(raw, dtype=dtype, sep=" ")
        except (ValueError, OverflowError, Warning):
            return None
        if len(values) != rows * k:
            return None
        if out is None:
            out = np.empty((n, k), dtype=dtype)
        out[done:done + rows] = values.reshape(rows, k)
        done += rows
    return out

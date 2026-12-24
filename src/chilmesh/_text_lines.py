"""Bulk reading of number tables in text files (fort.14)."""
from __future__ import annotations

import codecs
from collections.abc import Sequence
from typing import Callable, Iterator, Optional, Tuple

import numpy as np

__all__ = ["TextLines", "each_row", "number_rows"]

_ROWS = 1 << 16  # rows parsed at a time, so the temporary arrays stay small
_BYTES = 1 << 24
_DIGITS_AND_SPACES = b"0123456789 \t\n\v\f\r"
_INT_MAX = np.iinfo(np.int64).max


def _line_starts(blocks) -> Optional[np.ndarray]:
    """Offsets of the lines in the joined ``blocks``, then the total size.

    None when a ``\\r`` without a ``\\n`` after it also ends a line. Bytes that
    are not UTF-8 raise ``UnicodeDecodeError``.
    """
    decoder = codecs.getincrementaldecoder("utf-8")()
    parts, size, lone, last = [np.zeros(1, dtype=np.int64)], 0, 0, b""
    for block in blocks:
        if b"\r" in block:
            lone += block.count(b"\r") - block.count(b"\r\n")
        if last == b"\r" and block.startswith(b"\n"):
            lone -= 1
        if not block.isascii() or decoder.getstate()[0]:
            decoder.decode(block)
        parts.append(np.flatnonzero(np.frombuffer(block, np.uint8) == 10) + size + 1)
        size, last = size + len(block), block[-1:]
    decoder.decode(b"", True)
    if lone:
        return None
    if size and last != b"\n":
        parts.append(np.array([size], dtype=np.int64))
    return np.concatenate(parts)


class TextLines(Sequence):
    """The lines of a UTF-8 text file, like ``readlines()``, without a ``str`` for each line.

    A line is decoded when it is read. Line ends are translated as in text mode.
    :meth:`from_file` keeps the file open and holds one piece of it at a time.
    """

    def __init__(self, data: bytes) -> None:
        data = bytes(data)
        try:
            at = _line_starts(data[s:s + _BYTES] for s in range(0, len(data), _BYTES))
        except UnicodeDecodeError:
            at = None
        if at is None:
            data.decode("utf-8")  # raise now, as a text-mode read does
            data = data.replace(b"\r\n", b"\n").replace(b"\r", b"\n")
            at = _line_starts([data])
        self._file = None
        self._data, self._from = data, 0  # the bytes held, and their place in the file
        self._at = at  # line k is bytes _at[k] to _at[k + 1]

    @classmethod
    def from_file(cls, path) -> "TextLines":
        f = open(path, "rb")
        try:
            at = _line_starts(iter(lambda: f.read(_BYTES), b"")) if f.seekable() else None
        except UnicodeDecodeError:
            at = None
        if at is None:
            with f:
                if f.seekable():
                    f.seek(0)
                return cls(f.read())
        lines = cls(b"")
        lines._file, lines._at = f, at
        return lines

    def close(self) -> None:
        if self._file is not None:
            self._file.close()

    def __del__(self) -> None:
        if getattr(self, "_file", None) is not None:
            self._file.close()

    def __len__(self) -> int:
        return len(self._at) - 1

    def _bytes(self, i: int, j: int) -> bytes:
        """The bytes of lines ``i`` to ``j``, line ends as in the file."""
        a, b = self._at[i].item() - self._from, self._at[j].item() - self._from
        if self._file is not None and not 0 <= a <= b <= len(self._data):
            self._data = b""  # let go before the next piece is read
            self._from += a
            self._file.seek(self._from)
            self._data = self._file.read(max(b - a, _BYTES))
            a, b = 0, b - a
        return self._data[a:b]

    def text(self, i: int, n: int) -> str:
        """Lines ``i`` to ``i + n`` as one string."""
        return self._bytes(i, i + n).decode("utf-8").replace("\r\n", "\n")

    def __getitem__(self, k):
        if isinstance(k, slice):
            return [self[j] for j in range(*k.indices(len(self)))]
        n = len(self)
        if not -n <= k < n:
            raise IndexError("list index out of range")
        k %= n
        line = self._bytes(k, k + 1)
        return (line[:-2] + b"\n" if line.endswith(b"\r\n") else line).decode("utf-8")

    def chunks(self, i: int, n: int) -> Iterator[Tuple[bytes, np.ndarray]]:
        """Lines ``i`` to ``i + n`` as ``(bytes, line offsets)`` pieces; a line may end in CRLF."""
        for s in range(i, i + n, _ROWS):
            e = min(s + _ROWS, i + n)
            yield self._bytes(s, e), self._at[s:e + 1] - self._at[s]


def each_row(lines, i: int, n: int) -> Iterator[str]:
    """``lines[i]`` to ``lines[i + n - 1]`` in turn; the line end may be missing.

    Raises ``IndexError`` as ``lines[k]`` does. Faster than ``lines[k]`` on a
    :class:`TextLines`.
    """
    if not isinstance(lines, TextLines):
        for k in range(i, i + n):
            yield lines[k]
        return
    for s in range(i, i + n, _ROWS):
        e = min(s + _ROWS, i + n, len(lines))
        if s < e:
            yield from lines.text(s, e - s).removesuffix("\n").split("\n")
        if e < min(s + _ROWS, i + n):
            raise IndexError("list index out of range")


def _numbers(raw: bytes, k: int, first_id: int, count: int, dtype) -> Optional[np.ndarray]:
    """The ``count`` tokens of ``raw`` as numbers, or None.

    None also when the first of each ``k`` tokens is not the next row number.
    ``np.fromstring`` reads only digits here. On other text it warns, and for
    floats it gives up and takes back the interpreter lock for each number,
    which is very slow while another Python thread runs.
    """
    if dtype == np.int64 and not raw.translate(None, _DIGITS_AND_SPACES):
        values = np.fromstring(raw, dtype=dtype, sep=" ")
        ids = values[::k].tolist()
        if len(values) != count or values.max() == _INT_MAX:  # too large ends as the limit
            return None
    else:
        tokens = raw.split()
        if len(tokens) != count:
            return None
        try:
            ids = list(map(int, tokens[::k]))
            values = np.fromiter(map(float if dtype == np.float64 else int, tokens), dtype, count)
        except (ValueError, OverflowError):
            return None
    return values if ids == list(range(first_id, first_id + len(ids))) else None


def number_rows(lines, i: int, n: int, dtype,
                pick: Optional[Callable] = None) -> Optional[np.ndarray]:
    """Rows ``lines[i:i+n]`` as an ``(n, k)`` array, or None.

    None unless each line ends in a newline, holds the same number of tokens
    (at least two), starts with its row number (1, 2, ...) and holds only
    tokens that ``float`` or ``int`` reads, as ``dtype`` says. The caller then reads the rows one by one, which
    also gives the exact error message. ``lines`` is a :class:`TextLines` or a
    list of ``str``. ``pick`` gets the rows piece by piece and returns the part
    to keep, or None to refuse them all.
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
    out, done, k = None, 0, 0
    for raw, at in lines.chunks(i, n):
        if not raw.isascii() or not raw.endswith(b"\n"):
            return None
        blank = np.frombuffer(raw, np.uint8) <= 32
        first = ~blank
        first[1:] &= blank[:-1]
        starts = np.flatnonzero(first)
        rows = len(at) - 1
        k = k or len(starts) // rows
        if k < 2 or len(starts) != rows * k:
            return None
        if not ((starts[::k] >= at[:-1]).all() and (starts[k - 1::k] < at[1:]).all()):
            return None
        values = _numbers(raw, k, done + 1, rows * k, dtype)
        if values is None:
            return None
        values = values.reshape(rows, k)
        if pick is not None:
            values = pick(values)
            if values is None:
                return None
        if out is None:
            out = np.empty((n,) + values.shape[1:], dtype=values.dtype)
        out[done:done + rows] = values
        done += rows
    return out

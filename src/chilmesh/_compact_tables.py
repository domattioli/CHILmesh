"""Compact storage for the vertex adjacency tables (#380)."""
from __future__ import annotations

import operator
import threading
from collections.abc import ItemsView, KeysView
from typing import Any, Callable, Iterator, Optional, Set

import numpy as np

__all__ = ["CompactSetDict", "row_reader"]

_MISSING = object()
# Held while a table stores a row or expands, so threads that only read stay safe.
_LOCK = threading.RLock()


def as_index(value: Any) -> Optional[int]:
    """Return ``value`` as an int when it equals one, as dict keys compare; else None."""
    try:
        return operator.index(value)
    except TypeError:
        pass
    if isinstance(value, float) and value.is_integer():
        return int(value)
    return None


def smallest_int(a: np.ndarray) -> np.ndarray:
    """Copy of an integer array as int32 when every value fits, else int64."""
    fits = len(a) == 0 or (int(a.max()) <= np.iinfo(np.int32).max and int(a.min()) >= 0)
    return a.astype(np.int32 if fits else np.int64)


def group_order(keys: np.ndarray, n: int, width: int = 1) -> "tuple[np.ndarray, np.ndarray]":
    """Group the places of ``keys`` (ints in ``[0, n)``) by key, in order within a key.

    Returns ``(indptr, places)``: key ``k`` has ``places[indptr[k]:indptr[k + 1]]``, so
    ``places`` equals a stable argsort, floor-divided by ``width``. This is a counting
    sort: the keys are the columns of a sparse matrix with ``width`` entries in each row,
    and SciPy lists it by column.
    """
    from scipy.sparse import csr_matrix

    m = len(keys)
    if m == 0:
        return np.zeros(n + 1, dtype=np.int32), np.zeros(0, dtype=np.int32)
    n = max(n, int(keys.max()) + 1)  # ids past the table keep their rows
    index = np.int32 if max(m, n) < np.iinfo(np.int32).max else np.int64
    starts = np.arange(0, m + 1, width, dtype=index)
    rows = csr_matrix((np.ones(m, dtype=np.int8), keys.astype(index, copy=False), starts), shape=(m // width, n))
    columns = rows.tocsc()
    return smallest_int(columns.indptr), smallest_int(columns.indices)


class _CompactKeys(KeysView):
    """Key view that also runs backwards, as the view of a plain dict does."""

    def __reversed__(self) -> Iterator[int]:
        return reversed(self._mapping)


class CompactSetDict(dict):
    """A ``dict[int, set[int]]`` over ``range(n)`` that builds each set on first access.

    Row ``v`` lives in ``values[indptr[v]:indptr[v + 1]]`` until a caller asks for it.
    The set is then stored, so in-place edits last. Whole-table calls (``values()``,
    ``items()``, adding or removing a key) turn the object into an ordinary full dict.
    Use :meth:`peek` or :func:`row_reader` to read a row without storing it.
    """

    __slots__ = ("_indptr", "_values")
    __hash__ = None  # type: ignore[assignment]

    def __init__(self, *args: Any) -> None:
        """``CompactSetDict(indptr, values)``, or the arguments of ``dict`` for a plain table."""
        compact = len(args) == 2
        super().__init__(*(() if compact else args))
        indptr, values = args if compact else (None, None)
        self._indptr: Optional[np.ndarray] = indptr
        self._values: Optional[np.ndarray] = values

    @classmethod
    def from_pairs(cls, keys: np.ndarray, values: np.ndarray, n: int) -> "CompactSetDict":
        """Group ``values`` by ``keys`` (ints in ``[0, n)``), keeping their order per key."""
        indptr, order = group_order(keys, n)
        return cls.from_arrays(indptr, smallest_int(values[order]))

    @classmethod
    def from_arrays(cls, indptr: np.ndarray, values: np.ndarray) -> "CompactSetDict":
        """Table over ready offsets and rows. The arrays are not copied."""
        table = cls(indptr, values)
        if len(indptr) > 1:
            table[0]  # json writes "{}" for a dict whose own storage is empty
        return table

    def arrays(self) -> "Optional[tuple[np.ndarray, np.ndarray]]":
        """Offsets and rows as built, or None after a whole-table call; do not edit them."""
        return None if self._indptr is None else (self._indptr, self._values)

    # -- storage -----------------------------------------------------------------
    @property
    def is_compact(self) -> bool:
        """True until a whole-table call expands every row."""
        return self._indptr is not None

    @property
    def n_built(self) -> int:
        """Number of rows currently held as Python sets."""
        return dict.__len__(self)

    def flat(self) -> "tuple[np.ndarray, np.ndarray]":
        """All stored rows as ``(keys, values)``; rows held as sets can differ."""
        return np.repeat(np.arange(len(self._indptr) - 1), np.diff(self._indptr)), self._values

    def built_keys(self) -> list:
        """Keys of the rows held as Python sets."""
        return list(dict.__iter__(self))

    def _row(self, k: int) -> Set[int]:
        return set(self._values[self._indptr[k]:self._indptr[k + 1]].tolist())

    def _unbuilt(self, key: Any) -> Optional[int]:
        """The row number ``key`` names in the arrays, or None."""
        indptr = self._indptr
        if indptr is None:
            return None
        k = as_index(key)
        return k if k is not None and 0 <= k < len(indptr) - 1 else None

    def _key_order(self) -> np.ndarray:
        # Same order as the plain dict had: vertices with entries first, then the rest.
        used = self._indptr[1:] > self._indptr[:-1]
        return np.concatenate([np.flatnonzero(used), np.flatnonzero(~used)])

    def _expand(self) -> None:
        with _LOCK:
            if self._indptr is None:
                return
            ptr, vals = self._indptr.tolist(), self._values.tolist()
            built = {k: dict.__getitem__(self, k) for k in dict.__iter__(self)}
            full = {k: built[k] if k in built else set(vals[ptr[k]:ptr[k + 1]])
                    for k in self._key_order().tolist()}
            dict.clear(self)
            dict.update(self, full)
            self._indptr = self._values = None

    # -- reads -------------------------------------------------------------------
    def __missing__(self, key: Any) -> Set[int]:
        with _LOCK:
            row = dict.get(self, key, _MISSING)  # another thread may have stored it
            if row is not _MISSING:
                return row
            k = self._unbuilt(key)
            if k is None:
                raise KeyError(key)
            return dict.setdefault(self, k, self._row(k))

    def peek(self, key: Any) -> Set[int]:
        """Row ``key`` for reading only: a set that was not built yet is not stored."""
        row = dict.get(self, key, _MISSING)
        if row is not _MISSING:
            return row
        with _LOCK:
            row = dict.get(self, key, _MISSING)
            if row is not _MISSING:
                return row
            k = self._unbuilt(key)
            if k is None:
                raise KeyError(key)
            return self._row(k)

    def get(self, key: Any, default: Any = None) -> Any:
        try:
            return self[key]
        except KeyError:
            return default

    def __contains__(self, key: Any) -> bool:
        if dict.__contains__(self, key) or self._unbuilt(key) is not None:
            return True
        with _LOCK:  # the table may have been expanding
            return dict.__contains__(self, key)

    def __len__(self) -> int:
        indptr = self._indptr
        return dict.__len__(self) if indptr is None else len(indptr) - 1

    def __iter__(self) -> Iterator[int]:
        with _LOCK:
            return dict.__iter__(self) if self._indptr is None else iter(self._key_order().tolist())

    def __reversed__(self) -> Iterator[int]:
        return dict.__reversed__(self) if self._indptr is None else iter(self._key_order()[::-1].tolist())

    def keys(self) -> KeysView:
        return dict.keys(self) if self._indptr is None else _CompactKeys(self)

    def values(self):
        self._expand()
        return dict.values(self)

    def items(self) -> ItemsView:
        self._expand()
        return dict.items(self)

    def __eq__(self, other: Any) -> bool:
        if not isinstance(other, dict):
            return NotImplemented
        if len(self) != len(other):
            return False
        read = row_reader(other)
        return all(k in other and self.peek(k) == read(k) for k in self)

    def __ne__(self, other: Any) -> bool:
        equal = self.__eq__(other)
        return equal if equal is NotImplemented else not equal

    def __repr__(self) -> str:
        self._expand()
        return dict.__repr__(self)

    def __sizeof__(self) -> int:
        arrays = 0 if self._indptr is None else self._indptr.nbytes + self._values.nbytes
        return dict.__sizeof__(self) + arrays

    # -- writes ------------------------------------------------------------------
    def __setitem__(self, key: Any, value: Any) -> None:
        if not dict.__contains__(self, key):
            k = self._unbuilt(key)
            if k is None:
                self._expand()
            else:
                key = k
        dict.__setitem__(self, key, value)

    def setdefault(self, key: Any, default: Any = None) -> Any:
        if key in self:
            return self[key]
        self._expand()
        return dict.setdefault(self, key, default)

    def __delitem__(self, key: Any) -> None:
        self._expand()
        dict.__delitem__(self, key)

    def pop(self, *args: Any) -> Any:
        self._expand()
        return dict.pop(self, *args)

    def popitem(self):
        self._expand()
        return dict.popitem(self)

    def clear(self) -> None:
        self._indptr = self._values = None
        dict.clear(self)

    def update(self, *args: Any, **kwargs: Any) -> None:
        self._expand()
        dict.update(self, *args, **kwargs)

    def __or__(self, other: Any):
        self._expand()
        return dict.__or__(self, other)

    def __ror__(self, other: Any):
        self._expand()
        return dict.__ror__(self, other)

    def __ior__(self, other: Any):
        self._expand()
        return dict.__ior__(self, other)

    # -- copies ------------------------------------------------------------------
    def copy(self) -> dict:
        """Shallow copy as a plain dict that shares the sets, like ``dict.copy``."""
        self._expand()
        return dict(self)

    __copy__ = copy

    def __reduce_ex__(self, protocol: Any):
        # Pickle and deepcopy: keep the arrays, plus only the rows already built.
        built = {k: dict.__getitem__(self, k) for k in dict.__iter__(self)}
        return _restore, (self._indptr, self._values, built)


def _restore(indptr: Optional[np.ndarray], values: Optional[np.ndarray], built: dict) -> CompactSetDict:
    table = CompactSetDict(indptr, values)
    dict.update(table, built)
    return table


def row_reader(table: dict) -> Callable[[Any], Set[int]]:
    """Function that reads one row of ``table`` without storing a new set.

    ``table`` may be a :class:`CompactSetDict` or a plain dict. Do not edit the result.
    """
    return table.peek if isinstance(table, CompactSetDict) else table.__getitem__

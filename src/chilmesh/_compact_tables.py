"""Compact storage for the vertex adjacency tables (#380)."""
from __future__ import annotations

import operator
from collections.abc import ItemsView, KeysView
from typing import Any, Callable, Iterator, Optional, Set

import numpy as np

__all__ = ["CompactSetDict", "row_reader"]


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


def offsets(sorted_keys: np.ndarray, n: int) -> np.ndarray:
    """Row offsets (length ``n + 1``) of ascending keys in ``[0, n)``."""
    return smallest_int(np.concatenate([[0], np.cumsum(np.bincount(sorted_keys, minlength=n))]))


class CompactSetDict(dict):
    """A ``dict[int, set[int]]`` over ``range(n)`` that builds each set on first access.

    Row ``v`` lives in ``values[indptr[v]:indptr[v + 1]]`` until a caller asks for it.
    The set is then stored, so in-place edits last. Whole-table calls (``values()``,
    ``items()``, adding or removing a key) turn the object into an ordinary full dict.
    Use :meth:`peek` or :func:`row_reader` to read a row without storing it.
    """

    __slots__ = ("_indptr", "_values")
    __hash__ = None  # type: ignore[assignment]

    def __init__(self, indptr: np.ndarray, values: np.ndarray) -> None:
        super().__init__()
        self._indptr: Optional[np.ndarray] = indptr
        self._values: Optional[np.ndarray] = values

    @classmethod
    def from_pairs(cls, keys: np.ndarray, values: np.ndarray, n: int) -> "CompactSetDict":
        """Group ``values`` by ``keys`` (ints in ``[0, n)``), keeping their order per key."""
        order = np.argsort(keys, kind="stable")
        return cls(offsets(keys, n), smallest_int(values[order]))

    # -- storage -----------------------------------------------------------------
    @property
    def is_compact(self) -> bool:
        """True until a whole-table call expands every row."""
        return self._indptr is not None

    @property
    def n_built(self) -> int:
        """Number of rows currently held as Python sets."""
        return dict.__len__(self)

    def _row(self, k: int) -> Set[int]:
        return set(self._values[self._indptr[k]:self._indptr[k + 1]].tolist())

    def _unbuilt(self, key: Any) -> Optional[int]:
        """The row number ``key`` names in the arrays, or None."""
        if self._indptr is None:
            return None
        k = as_index(key)
        return k if k is not None and 0 <= k < len(self._indptr) - 1 else None

    def _key_order(self) -> np.ndarray:
        # Same order as the plain dict had: vertices with entries first, then the rest.
        used = self._indptr[1:] > self._indptr[:-1]
        return np.concatenate([np.flatnonzero(used), np.flatnonzero(~used)])

    def _expand(self) -> None:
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
        k = self._unbuilt(key)
        if k is None:
            raise KeyError(key)
        return dict.setdefault(self, k, self._row(k))

    def peek(self, key: Any) -> Set[int]:
        """Row ``key`` for reading only: a set that was not built yet is not stored."""
        if dict.__contains__(self, key):
            return dict.__getitem__(self, key)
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
        return dict.__contains__(self, key) or self._unbuilt(key) is not None

    def __len__(self) -> int:
        return dict.__len__(self) if self._indptr is None else len(self._indptr) - 1

    def __iter__(self) -> Iterator[int]:
        return dict.__iter__(self) if self._indptr is None else iter(self._key_order().tolist())

    def __reversed__(self) -> Iterator[int]:
        return dict.__reversed__(self) if self._indptr is None else iter(self._key_order()[::-1].tolist())

    def keys(self) -> KeysView:
        return dict.keys(self) if self._indptr is None else KeysView(self)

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

"""ADCIRC fort.14 (mesh) byte-faithful I/O for CHILmesh.

``CHILmesh.read_from_fort14`` is lossy by design for identity-preserving
consumers: it numbers nodes and elements by position (file ids that are not
1..N in order are kept beside the mesh), normalizes element **winding** to CCW in the constructor, and **pads**
mixed tri/quad connectivity to 4 columns. This module is the faithful
counterpart — it preserves id columns, original winding, true per-element
arity (no padding), and the full NOPE/NBOU boundary block including
barrier/weir columns — so a downstream identity/registry layer (Valence #214)
can re-derive byte-identical digests. The CCW-normalizing ``CHILmesh``
constructor is left untouched.

Additive module on the ``fort13_io`` / ``fort15_io`` precedent.
"""
from __future__ import annotations

import math
import warnings
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

# ADCIRC NBOU flow-boundary node-line column layouts, by IBTYPE:
#   1-sided (external) barrier {3,13,23}: NBVV BARLANHT BARLANCFSP
#   2-sided (internal) barrier {4,24,64} and pipe barriers {5,25}:
#       NBVV IBCONN BARINHT BARINCFSB BARINCFSP [PIPEHT PIPECOEF PIPEDIAM]
_IBTYPE_1SIDED_BARRIER = frozenset({3, 13, 23})
_IBTYPE_2SIDED_BARRIER = frozenset({4, 24, 64, 5, 25})


class Fort14ParseError(ValueError):
    """Raised when parsing a fort.14 file encounters an error."""


class LenientParseWarning(UserWarning):
    """A ``strict=False`` read accepted malformed values (#364).

    Emitted once per read, after a successful parse, when the lenient reader
    padded a short element row or truncated a fractional id. A clean file read
    with ``strict=False`` emits nothing.
    """


class TruncatedBoundaryWarning(UserWarning):
    """A fort.14 boundary block ends before the rows its header declares (#364).

    With ``strict=False`` both readers emit it when the file ends inside the
    NOPE/NBOU block: fewer segments than NOPE or NBOU declares, or fewer node
    rows than a segment header declares. The file still loads with what is
    present; by default it is refused. A missing total-node line after a count
    of 0 loses nothing and warns in both modes. The message names the file and
    the line where it ends.
    """


def _int_token(tok, what, notes=None, ctx="", lead=""):
    """Integer value of the file token ``tok`` (#364).

    A token is an integer when ``int(tok)`` works, or when ``float(tok)`` works
    and is integer-valued, so ``3``, ``+3``, ``3.0`` and ``1e0`` pass while
    ``1.9``, ``1e-1``, ``nan``, ``inf`` and ``x`` do not.

    With ``notes=None`` (strict) a bad token raises ``ValueError``
    ``"{ctx}non-integer {what} {tok!r}"``. With a ``notes`` list (lenient) the
    old expression ``int(float(tok))`` runs, so a fractional token truncates
    and ``nan``/``inf`` raise as they did before; each truncation appends
    ``"{lead}{ctx}non-integer {what} {tok!r}"`` to ``notes``.
    """
    try:
        return int(tok)
    except ValueError:
        pass
    if notes is None:
        try:
            val = float(tok)
        except ValueError:
            val = None
        if val is None or not val.is_integer():
            raise ValueError(f"{ctx}non-integer {what} {tok!r}") from None
        return int(val)
    val = float(tok)
    out = int(val)
    if out != val:
        notes.append(f"{lead}{ctx}non-integer {what} {tok!r}")
    return out


def _warn_lenient(fmt, notes, stacklevel) -> None:
    """Emit the one :class:`LenientParseWarning` for a ``strict=False`` read.

    ``stacklevel`` is relative to the public reader that calls this helper:
    2 points at that reader's caller.
    """
    if not notes:
        return
    warnings.warn(
        f"{fmt} read with strict=False accepted {len(notes)} malformed value(s); "
        f"first: {notes[0]}. The mesh may not match the file.",
        LenientParseWarning, stacklevel=stacklevel + 1)


def _boundary_tokens(line) -> list:
    """Tokens of a NOPE/NBOU row, without a trailing ``!`` comment (#346).

    The comment may touch the last token: ``75!c`` gives ``["75"]``.
    """
    return line.split("!", 1)[0].split()


def _boundary_int(lines, i, what) -> tuple:
    """Leading integer of boundary row ``lines[i]``; returns ``(value, tokens)`` (#346).

    Raises ``IndexError`` when the file has ended (only blank lines remain) and
    ``ValueError`` naming the 1-based line when the row holds no integer.
    """
    toks = _boundary_tokens(lines[i])
    if not toks:
        if not any(ln.strip() for ln in lines[i:]):
            raise IndexError(f"file ends before the {what}")
        raise ValueError(f"line {i + 1}: expected the {what}, found a blank or comment-only row")
    try:
        return int(toks[0]), toks
    except ValueError:
        raise ValueError(f"line {i + 1}: {what} is not an integer: {toks[0]!r}") from None


def _number(tok):
    """``float(tok)``, or None."""
    try:
        return float(tok)
    except ValueError:
        return None


def _bare_header_is_node_row(lines, spans, first, stop) -> bool:
    """True when a segment header stands among the node rows and total lines read so far.

    ``spans`` are the line ranges read as something other than a header, and
    ``first`` to ``stop`` the rows the doubtful header would claim. A header is
    a row of exactly two integers, which no node row is.
    """
    for a, b in spans + [(first, stop)]:
        for k in range(a, b):
            toks = _boundary_tokens(lines[k])
            if len(toks) == 2 and all(t.isdigit() for t in toks):
                return True
    return False


def _check_boundary_block(lines, i, path, stacklevel, error=Fort14ParseError, lenient=False) -> None:
    """Check the counts of the NOPE/NBOU block at line index ``i`` (#346, #364).

    The fort.14 and gr3 readers call this before they parse the block, so that
    all of them follow the same rules:

    * a negative count raises ``error``;
    * a node row where a segment header must stand raises ``error``, because a
      segment before it declares the wrong number of nodes;
    * a NETA or NVEL total that differs from the node rows warns. Good files
      count NVEL with or without the back nodes, so both are accepted;
    * a block that ends before all the segments and nodes it declares raises
      ``error``; with ``lenient`` it warns.

    No block, a file that ends after the NOPE block, and text after the last
    segment are all fine; rows of numbers there, such as ADCIRC's generic
    boundaries, warn because no reader keeps them. A row that is not a number is left to
    the parsers, which raise too.
    ``stacklevel`` is relative to the public reader that calls this helper: 2
    points at that reader's caller. With None nothing warns.
    """
    where = "" if path is None else f"{path}: "
    n = len(lines)
    while n > i and not lines[n - 1].strip():
        n -= 1

    def count(pos, what):
        try:
            value = int(_boundary_tokens(lines[pos])[0]) if pos < n else None
        except (IndexError, ValueError):
            return None
        if value is not None and value < 0:
            raise error(f"{where}line {pos + 1}: the {what} is negative: {value}")
        return value

    def ends(detail):
        text = f"{where}boundary block ends early at line {n}: {detail}"
        if not lenient:
            raise error(text)
        if stacklevel is not None:
            warnings.warn(f"{text}. The mesh loads with the rows that are present.",
                          TruncatedBoundaryWarning, stacklevel=stacklevel + 2)

    pos, spans, wrong = i, [], []
    for label, total in (("NOPE", "NETA"), ("NBOU", "NVEL")):
        declared = count(pos, f"{label} count")
        if declared is None:
            break
        if pos + 1 >= n:
            detail = f"{label} total-node count line is missing"
            if declared:
                ends(detail)
            elif stacklevel is not None:  # nothing is lost
                warnings.warn(f"{where}boundary block ends early at line {n}: {detail}.",
                              TruncatedBoundaryWarning, stacklevel=stacklevel + 1)
            return
        try:
            stated = int(_boundary_tokens(lines[pos + 1])[0])
        except (IndexError, ValueError):
            return
        spans.append((pos if label == "NBOU" else pos + 1, pos + 2))
        pos += 2
        rows = backs = 0
        typed = barrier = False
        for k in range(declared):
            if pos >= n:
                return ends(f"{label} declares {declared} segments, found {k}")
            want = count(pos, f"node count of {label} segment {k + 1}")
            if want is None:
                return
            toks = _boundary_tokens(lines[pos])
            left = n - pos - 1
            numbers = [_number(t) for t in toks]
            if len(toks) > 2 and None not in numbers[:3]:  # a barrier row
                misplaced = barrier or not all(t.lstrip("+-").isdigit() for t in toks[:3])
            elif len(toks) == 1 and (typed or label == "NBOU"):  # no type: a plain node row?
                misplaced = (typed and want > left) or _bare_header_is_node_row(
                    lines, spans, pos + 1, pos + 1 + min(want, left))
            else:
                misplaced = False
            if misplaced:
                raise error(
                    f"{where}line {pos + 1}: expected the header of {label} segment {k + 1}, found a "
                    f"node row: {' '.join(toks)!r}. A segment before it declares the wrong number of nodes")
            ibtype = numbers[1] if len(toks) > 1 else None
            typed = typed or ibtype is not None
            barrier = ibtype in _IBTYPE_1SIDED_BARRIER or ibtype in _IBTYPE_2SIDED_BARRIER
            if want > left:
                return ends(f"{label} segment {k + 1} (header at line {pos + 1}) "
                            f"declares {want} node rows, found {left}")
            pos += 1
            if ibtype != 94:  # periodic boundary: a row holds two node ids
                spans.append((pos, pos + want))
            if ibtype == 94 or ibtype in _IBTYPE_2SIDED_BARRIER:
                backs += want
            rows += want
            pos += want
        if stated not in (rows, rows + backs):
            wrong.append(f"{total} is {stated}, but the segments hold {rows} nodes")
    else:
        while pos < n and not lines[pos].strip():
            pos += 1
        if pos < n and stacklevel is not None and count(pos, "count after the boundary lists") is not None:
            warnings.warn(f"{where}the rows after the boundary lists, from line {pos + 1}, were not read",
                          UserWarning, stacklevel=stacklevel + 1)
    if wrong and stacklevel is not None:
        warnings.warn(f"{where}{'; '.join(wrong)}. The segments are read as they stand.",
                      UserWarning, stacklevel=stacklevel + 1)


def _check_table(lines, i, n, what, path) -> None:
    """Raise :class:`Fort14ParseError` if the file ends before the ``n`` rows from line index ``i``."""
    if n < 0:
        raise Fort14ParseError(f"{path}: line 2: the number of {what}s is negative: {n}")
    if n and (len(lines) - i < n or not lines[i + n - 1].strip()):
        last = len(lines)
        while last > i and not lines[last - 1].strip():
            last -= 1
        if last - i >= n:
            return  # a blank row, which the row reader refuses
        raise Fort14ParseError(f"{path}: the file ends at line {last}, inside the {what} table: "
                               f"{n} rows declared, {last - i} found")


def _check_depths(bare, n_nodes, path, notes, stacklevel, error=Fort14ParseError) -> None:
    """Deal with node rows that hold no depth; ``bare`` has their 1-based line numbers.

    ADCIRC and SCHISM need the depth: their read takes the next number of the
    file, which is the id of the next node. If only some rows lack it, those
    rows are damaged and ``error`` is raised (``notes`` a list: noted). If no
    row has a depth, the mesh has none: 0.0 is used, with one ``UserWarning``.
    """
    if not len(bare):
        return
    if len(bare) < n_nodes:
        text = "node row has no depth"
        if notes is None:
            raise error(f"{path}: line {bare[0]}: {text} ({len(bare)} of {n_nodes} rows have none)")
        notes.extend(f"line {k}: {text}" for k in bare)
    elif stacklevel is not None:
        warnings.warn(f"{path}: the node rows have no depth; 0.0 is used",
                      UserWarning, stacklevel=stacklevel + 1)


def _lead_int(tokens, idx, notes=None):
    """IBTYPE-style integer from ``tokens[idx]``, or None.

    Shared by ``read_fort14_raw`` and ``CHILmesh.read_from_fort14`` so both
    agree (#334). A token that starts with a non-numeric character (``!``,
    ``=``, a letter) is a trailing comment: None. A numeric-looking token
    parses as an integer, accepting integer-valued float form (``0.0``,
    ``1.0e0``). The callers strip ``!`` comments first, so ``0!c`` in a file
    reads as 0 (#346). A numeric-looking token that is not an integer (``2x``,
    ``1.9``, ``inf``) warns and reads as None. With a ``notes`` list
    (``strict=False``) a fractional token truncates instead (``1.9`` reads 1)
    and is recorded in ``notes``. (#364)
    """
    if idx >= len(tokens):
        return None
    tok = tokens[idx]
    if not tok or tok[0] not in "+-.0123456789":
        return None
    try:
        return _int_token(tok, "IBTYPE", notes, ctx="boundary header ")
    except (ValueError, OverflowError):
        warnings.warn(
            f"fort.14 boundary header token {tok!r} is not an integer IBTYPE; reading it as None",
            UserWarning, stacklevel=2)
        return None


@dataclass
class OpenBoundary:
    """An ADCIRC NOPE open-boundary segment (faithful)."""
    nodes: list                     # NBDV node ids, as written (1-based)
    ibtype: Optional[int] = None    # IBTYPEE (usually absent)


@dataclass
class FlowBoundary:
    """An ADCIRC NBOU flow/land-boundary segment (faithful).

    ``nodes`` is always the primary node column (NBVV). For internal-barrier
    ibtypes, ``back_nodes`` is the paired node (IBCONN) and ``heights`` the
    crest height; ``coeffs`` holds the remaining per-node coefficient columns.
    ``node_extra`` retains the raw trailing tokens per node verbatim so the
    segment round-trips losslessly regardless of ibtype. The writer uses the
    other three fields only when it is empty.
    """
    ibtype: Optional[int]
    nodes: list
    back_nodes: Optional[list] = None
    heights: Optional[list] = None
    coeffs: Optional[list] = None
    node_extra: list = field(default_factory=list)


@dataclass
class Fort14ReportEntry:
    """One finding of an opt-in fort.14 field report (#311).

    ``status`` is ``"missing"`` (the file lacks a field the format defines and
    the field stays missing), ``"defaulted"`` (a default value is filled in) or
    ``"dropped"`` (the file carries data the reader does not keep). ``index``
    lists the 0-based positions (segment, node or element row) concerned.
    """
    block: str
    field: str
    status: str
    count: int = 1
    index: list = field(default_factory=list)
    detail: str = ""


@dataclass
class Fort14Report:
    """Opt-in field report for a fort.14 read (#311).

    Entries are ordered with ``IBTYPEE`` first, then by block order in the
    file. An empty ``entries`` list means nothing was missing, defaulted or
    dropped.
    """
    entries: list = field(default_factory=list)

    def __bool__(self) -> bool:
        return bool(self.entries)

    def by_block(self, block: str) -> list:
        """Return the entries that belong to ``block``."""
        return [e for e in self.entries if e.block == block]


@dataclass
class Fort14Raw:
    """Faithful in-memory record of an ADCIRC fort.14 file."""
    grid_name: str
    n_nodes: int
    n_elems: int
    node_ids: list                  # column-0 node ids, in file order
    coords: dict                    # node id -> (x, y, depth)
    elem_ids: list                  # column-0 element ids, in file order
    elements: dict                  # element id -> tuple of node ids (true arity, file winding)
    open_boundaries: list = field(default_factory=list)
    flow_boundaries: list = field(default_factory=list)
    boundaries_present: bool = False  # True iff a NOPE/NBOU block was physically parsed (#259)
    report: Optional["Fort14Report"] = field(default=None, compare=False)  # set only by report=True (#311)


class _Cursor:
    """Mutable line index shared by the boundary-block helpers.

    The ``near line N`` text in :class:`Fort14ParseError` must report the
    position at the moment of failure, so helpers advance one shared index
    instead of returning a new one.
    """

    __slots__ = ("i",)

    def __init__(self, i: int) -> None:
        self.i = i


def _read_node_rows(lines: list, i: int, n_nodes: int, path, notes=None, bare=None) -> tuple:
    """Parse the node block starting at line ``i``.

    ``bare`` (a list) receives the 1-based line numbers of rows without a depth.

    Returns
    -------
    tuple
        ``(node_ids, coords, next_line_index)``.

    Raises
    ------
    Fort14ParseError
        On a short or non-numeric node row, or (``notes=None``) a node id
        that is not an integer.
    """
    node_ids: list = []
    coords: dict = {}
    try:
        for _ in range(n_nodes):
            p = lines[i].split(); i += 1
            nid = _int_token(p[0], "node id", notes,
                             lead=f"bad node row near line {i}: ")
            x, y = float(p[1]), float(p[2])
            dp = float(p[3]) if len(p) > 3 else 0.0
            if len(p) < 4 and bare is not None:
                bare.append(i)
            if nid in coords:
                raise ValueError(f"duplicate node id {nid}")
            node_ids.append(nid)
            coords[nid] = (x, y, dp)
    except (IndexError, ValueError) as e:
        why = "too few values" if isinstance(e, IndexError) else e
        raise Fort14ParseError(f"{path}: bad node row near line {i}: {why}") from e
    return node_ids, coords, i


def _read_element_rows(lines: list, i: int, n_elems: int, path, notes=None) -> tuple:
    """Parse the element block starting at line ``i``.

    Returns
    -------
    tuple
        ``(elem_ids, elements, next_line_index)``.

    Raises
    ------
    Fort14ParseError
        On a short row, non-numeric token, an arity mismatch, or (``notes=None``)
        an element id, node count or node id that is not an integer.
    """
    elem_ids: list = []
    elements: dict = {}
    try:
        for _ in range(n_elems):
            p = lines[i].split(); i += 1
            lead = f"bad element row near line {i}: "
            eid = _int_token(p[0], "element id", notes, lead=lead)
            nhy = _int_token(p[1], "node count", notes, lead=lead)
            verts = tuple(_int_token(v, "node id", notes, ctx=f"element {eid} has ", lead=lead)
                          for v in p[2:2 + nhy])
            if len(verts) != nhy:
                raise ValueError(f"element {eid} declares {nhy} nodes, found {len(verts)}")
            if eid in elements:
                raise ValueError(f"duplicate element id {eid}")
            elem_ids.append(eid)
            elements[eid] = verts
    except (IndexError, ValueError) as e:
        why = "too few values" if isinstance(e, IndexError) else e
        raise Fort14ParseError(f"{path}: bad element row near line {i}: {why}") from e
    return elem_ids, elements, i


def _parse_open_segment(lines: list, cur: _Cursor, notes=None) -> OpenBoundary:
    """Parse one NOPE segment: a header row then NVDLL node rows.

    Stops early (without error) if the file ends mid-segment, mirroring the
    tolerant legacy behaviour.
    """
    parts = _boundary_tokens(lines[cur.i]); cur.i += 1
    nvdll = int(parts[0])
    ibtypee = _lead_int(parts, 1, notes)
    nodes = []
    for _ in range(nvdll):
        if cur.i >= len(lines):
            break
        nodes.append(int(_boundary_tokens(lines[cur.i])[0])); cur.i += 1
    return OpenBoundary(nodes=nodes, ibtype=ibtypee)


def _parse_open_boundaries(lines: list, cur: _Cursor, nope: int, notes=None) -> list:
    """Parse ``nope`` open-boundary segments, stopping at end of file."""
    segments = []
    for _ in range(nope):
        if cur.i >= len(lines):
            break
        segments.append(_parse_open_segment(lines, cur, notes))
    return segments


def _accumulate_flow_node(toks: list, ibtype, nodes, back_nodes, heights, coeffs, node_extra,
                          notes=None, lead="", comment=()) -> None:
    """Append one flow-boundary node row to the per-segment accumulators.

    Barrier ibtypes carry extra numeric columns that are decoded into
    ``back_nodes`` / ``heights`` / ``coeffs``; the raw trailing tokens are
    always kept in ``node_extra``, followed by the tokens of a trailing ``!``
    comment (``comment``), so the row round-trips.
    """
    nodes.append(int(toks[0]))
    rest = toks[1:]
    node_extra.append(rest + list(comment))
    if ibtype in _IBTYPE_2SIDED_BARRIER:
        if len(rest) >= 1:
            back_nodes.append(_int_token(rest[0], "node id", notes, lead=lead))
        if len(rest) >= 2:
            heights.append(float(rest[1]))
        coeffs.append([float(t) for t in rest[2:]])
    elif ibtype in _IBTYPE_1SIDED_BARRIER:
        if len(rest) >= 1:
            heights.append(float(rest[0]))
        coeffs.append([float(t) for t in rest[1:]])


def _parse_flow_segment(lines: list, cur: _Cursor, notes=None) -> FlowBoundary:
    """Parse one NBOU segment: a header row then NVELL node rows."""
    parts = _boundary_tokens(lines[cur.i]); cur.i += 1
    nvell = int(parts[0])
    ibtype = _lead_int(parts, 1, notes)
    nodes: list = []
    back_nodes: list = []
    heights: list = []
    coeffs: list = []
    node_extra: list = []
    for _ in range(nvell):
        if cur.i >= len(lines):
            break
        row = lines[cur.i]; cur.i += 1
        toks = _boundary_tokens(row)
        comment = row[row.index("!"):].split() if "!" in row else ()
        _accumulate_flow_node(toks, ibtype, nodes, back_nodes, heights, coeffs, node_extra,
                              notes, f"malformed boundary block near line {cur.i}: ", comment)
    return FlowBoundary(
        ibtype=ibtype,
        nodes=nodes,
        back_nodes=back_nodes or None,
        heights=heights or None,
        coeffs=coeffs or None,
        node_extra=node_extra,
    )


def _parse_flow_boundaries(lines: list, cur: _Cursor, notes=None) -> list:
    """Parse the NBOU block; returns ``[]`` if the file ended after NOPE."""
    segments: list = []
    # Guard: if file truncated after open boundaries, skip flow boundaries
    if cur.i >= len(lines):
        return segments
    nbou = int(_boundary_tokens(lines[cur.i])[0]); cur.i += 1
    if cur.i < len(lines):
        _check_total(lines, cur.i, "NVEL", notes)
        cur.i += 1  # NVEL (total flow nodes)
    for _ in range(nbou):
        if cur.i >= len(lines):
            break
        segments.append(_parse_flow_segment(lines, cur, notes))
    return segments


def _check_total(lines, i, name, notes) -> None:
    """Raise when the total at ``lines[i]`` is not a number. The value itself is not used."""
    if notes is None and i < len(lines) and lines[i].strip():
        _boundary_int(lines, i, f"{name} total-node count")


def _read_boundary_block(lines: list, i: int, path, notes=None) -> tuple:
    """Parse the NOPE/NBOU block starting at line ``i``.

    Returns
    -------
    tuple
        ``(open_boundaries, flow_boundaries)``.

    Raises
    ------
    Fort14ParseError
        On a malformed boundary row, or (``notes=None``) a barrier back node
        that is not an integer.
    """
    cur = _Cursor(i)
    try:
        nope = int(_boundary_tokens(lines[cur.i])[0]); cur.i += 1
        _check_total(lines, cur.i, "NETA", notes)
        cur.i += 1  # NETA (total open nodes) — recomputed on write
        open_boundaries = _parse_open_boundaries(lines, cur, nope, notes)
        flow_boundaries = _parse_flow_boundaries(lines, cur, notes)
    except (IndexError, ValueError, OverflowError) as e:
        raise Fort14ParseError(f"{path}: malformed boundary block near line {cur.i}: {e}") from e
    return open_boundaries, flow_boundaries


def _truncation_entries(lines: list, raw: Fort14Raw) -> list:
    """Entries for boundary blocks whose declared counts exceed the rows present.

    The boundary parser stops quietly at end of file; this re-walks the block
    and compares each declared count (NOPE, NBOU, per-segment node counts)
    with what was read.
    """
    out: list = []

    def _count(pos: int):
        try:
            return int(_boundary_tokens(lines[pos])[0])
        except (IndexError, ValueError):
            return None

    pos = 2 + raw.n_nodes + raw.n_elems
    for block, label, segs in (
            ("open_boundaries", "NOPE", raw.open_boundaries),
            ("flow_boundaries", "NBOU", raw.flow_boundaries)):
        declared = _count(pos)
        if declared is None:
            if block == "open_boundaries":
                out.append(Fort14ReportEntry(
                    block, label, "missing", 1, [], "boundary block is truncated; count line absent"))
            break
        if declared > len(segs):
            out.append(Fort14ReportEntry(
                block, label, "missing", declared - len(segs), [],
                f"{label} declares {declared} segments but {len(segs)} are present"))
        short = []
        pos += 2  # count line and total-node line
        for k, seg in enumerate(segs):
            want = _count(pos)
            if want is not None and want > len(seg.nodes):
                short.append(k)
            pos += 1 + len(seg.nodes)
        if short:
            out.append(Fort14ReportEntry(
                block, "nodes", "missing", len(short), short,
                "segment has fewer node rows than its header declares"))
    return out


def _build_report(lines: list, raw: Fort14Raw, mesh_level: bool = False) -> Fort14Report:
    """Build the field report for a parsed file (#311).

    ``mesh_level=True`` adds the entries for data that ``CHILmesh.read_from_fort14``
    discards (id columns, flow-boundary extra columns) on top of the raw ones.
    """
    ibt: list = []
    rest: list = []
    add = rest.append

    # IBTYPEE first: open-boundary segments without the second header token.
    miss = [k for k, b in enumerate(raw.open_boundaries) if b.ibtype is None]
    if miss:
        ibt.append(Fort14ReportEntry(
            "open_boundaries", "IBTYPEE", "missing", len(miss), miss,
            "segment header has no IBTYPEE; stays missing on write"))

    # Nodes: depth column absent (reader fills 0.0), extra columns ignored.
    short, long_ = [], []
    for k in range(raw.n_nodes):
        if 2 + k >= len(lines):
            break
        n = len(lines[2 + k].split())
        if n < 4:
            short.append(k)
        elif n > 4:
            long_.append(k)
    if short:
        add(Fort14ReportEntry("nodes", "DP", "defaulted", len(short), short,
                              "no depth column; 0.0 used"))
    if long_:
        add(Fort14ReportEntry("nodes", "extra_columns", "dropped", len(long_), long_,
                              "columns after depth are not kept"))

    if not raw.boundaries_present:
        add(Fort14ReportEntry("boundaries", "NOPE/NBOU", "missing", 1, [],
                              "no boundary block; written as 0/0/0/0"))

    if raw.boundaries_present:
        for entry in _truncation_entries(lines, raw):
            add(entry)

    miss = [k for k, b in enumerate(raw.flow_boundaries) if b.ibtype is None]
    if miss:
        add(Fort14ReportEntry("flow_boundaries", "IBTYPE", "missing", len(miss), miss,
                              "segment header has no IBTYPE; stays missing on write"))

    if mesh_level:
        for block, name, ids, attr in (("nodes", "node_id", raw.node_ids, "source_node_ids"),
                                       ("elements", "element_id", raw.elem_ids, "source_element_ids")):
            dense = list(range(1, len(ids) + 1))
            if ids == dense:
                continue
            if sorted(ids) != dense:
                how = ("file row order is not kept: the mesh rows are in id order; "
                       f"the file ids are in mesh.{attr}")
            elif block == "elements":
                how = f"the mesh rows keep the file order; the file ids are in mesh.{attr}"
            else:
                how = "file row order is not kept: the mesh rows are in id order"
            add(Fort14ReportEntry(block, name, "dropped", len(ids), [], how))
        extra = [k for k, b in enumerate(raw.flow_boundaries)
                 if any(b.node_extra)]
        if extra:
            add(Fort14ReportEntry("flow_boundaries", "node_extra_columns", "dropped",
                                  len(extra), extra,
                                  "barrier/weir columns are not kept by the mesh reader"))
    return Fort14Report(ibt + rest)


def read_fort14_raw(filename, parse_boundaries: bool = True, report: bool = False, *,
                    strict: bool = True, _stacklevel: Optional[int] = 2) -> Fort14Raw:
    """Read an ADCIRC fort.14 preserving ids, winding, arity, and boundaries.

    Parameters:
        filename: path to the fort.14 file.
        parse_boundaries: if False, skip the boundary block and return empty
            ``open_boundaries`` / ``flow_boundaries``. Default True preserves
            all boundary data for byte-faithful I/O.
        strict: if True (default), a count or id that is not an integer raises
            :class:`Fort14ParseError`. Integer-valued float forms (``3.0``,
            ``1e0``) are accepted. If False, such a token is truncated as
            before (``1.9`` reads 1) and one :class:`LenientParseWarning`
            names the first of them. A short element row raises in both modes.
            So does a node row without a depth beside rows that have one; if no
            row has a depth, 0.0 is used with a ``UserWarning``.
            A fractional IBTYPEE or IBTYPE token reads as ``None`` with a
            ``UserWarning`` when strict. (#364)

    Raises:
        Fort14ParseError: on a malformed header, node/element block, or
            boundary block, on a file that ends inside a table, a negative
            count, a node row where a segment header must stand, on a short
            element row, and (``strict=True``) on a
            non-integer count or id. A legacy mesh with no boundary block is
            accepted (empty ``open_boundaries`` / ``flow_boundaries``).

    ``report`` (default False): when True, ``Fort14Raw.report`` holds a
    :class:`Fort14Report` listing missing, defaulted and dropped fields per
    block, ``IBTYPEE`` first. When False the attribute is ``None`` and the
    result is unchanged. (#311)

    Note:
        Text after the boundary lists is allowed but not kept; rows of numbers
        there, such as ADCIRC's generic boundaries, warn. ``boundaries_present`` is ``True`` only when a NOPE/NBOU block was
        physically parsed, distinguishing a present-but-empty (0/0) boundary
        section from an absent one (#259). It stays ``False`` when
        ``parse_boundaries=False`` (the block was skipped, not inspected).
    """
    path = Path(filename)
    notes = None if strict else []
    with open(path, encoding="utf-8") as fh:
        lines = fh.readlines()
    if len(lines) < 2:
        raise Fort14ParseError(f"{path}: too short to be a fort.14 file")

    i = 0
    grid_name = lines[i].rstrip("\n"); i += 1
    try:
        hdr = lines[i].split(); i += 1
        n_elems = _int_token(hdr[0], "count", notes, lead="bad NE/NP header: ")
        n_nodes = _int_token(hdr[1], "count", notes, lead="bad NE/NP header: ")
    except (IndexError, ValueError) as e:
        raise Fort14ParseError(f"{path}: bad NE/NP header: {e}") from e

    _check_table(lines, i, n_nodes, "node", path)
    bare: list = []
    node_ids, coords, i = _read_node_rows(lines, i, n_nodes, path, notes, bare)
    _check_depths(bare, n_nodes, path, notes, _stacklevel)
    _check_table(lines, i, n_elems, "element", path)
    elem_ids, elements, i = _read_element_rows(lines, i, n_elems, path, notes)

    open_boundaries: list = []
    flow_boundaries: list = []
    boundaries_present = False
    if parse_boundaries and i < len(lines) and lines[i].strip():
        boundaries_present = True
        _check_boundary_block(lines, i, path, _stacklevel, lenient=notes is not None)
        open_boundaries, flow_boundaries = _read_boundary_block(lines, i, path, notes)

    elif parse_boundaries and i < len(lines):
        k = next((k for k in range(i, len(lines)) if lines[k].strip()), None)
        if k is not None and lines[k].split()[0].isdigit():
            raise Fort14ParseError(f"{path}: blank line {i + 1} before the boundary block at line {k + 1}")

    raw = Fort14Raw(
        grid_name=grid_name, n_nodes=n_nodes, n_elems=n_elems,
        node_ids=node_ids, coords=coords, elem_ids=elem_ids, elements=elements,
        open_boundaries=open_boundaries, flow_boundaries=flow_boundaries,
        boundaries_present=boundaries_present,
    )
    if report:
        raw.report = _build_report(lines, raw)
    if _stacklevel is not None:
        _warn_lenient("fort.14", notes, _stacklevel)
    return raw


def _flow_node_columns(b: FlowBoundary, k: int) -> list:
    """Tokens after the node id for each row of flow boundary ``b``.

    They come from ``node_extra``, or, when that is empty, from ``back_nodes``,
    ``heights`` and ``coeffs``. ``ValueError`` if these do not fit the segment.
    """
    n = len(b.nodes)
    if any(len(row) for row in b.node_extra or ()):
        if len(b.node_extra) != n:
            raise ValueError(f"flow boundary {k}: node_extra has {len(b.node_extra)} rows for {n} nodes")
        return b.node_extra
    fields = {"back_nodes": b.back_nodes, "heights": b.heights, "coeffs": b.coeffs}
    if b.ibtype in _IBTYPE_1SIDED_BARRIER and fields.pop("back_nodes") is not None:
        raise ValueError(f"flow boundary {k}: ibtype {b.ibtype} has no back nodes")
    rows: list = [[] for _ in range(n)]
    missing = None
    for name, values in fields.items():
        if values is None or not any(name != "coeffs" or len(v) for v in values):
            missing = missing or name
            continue
        if missing:  # the columns have no names in the file, so none can be left out
            raise ValueError(f"flow boundary {k}: {name} needs {missing}")
        if len(values) != n:
            raise ValueError(f"flow boundary {k}: {name} has {len(values)} rows for {n} nodes")
        for row, value in zip(rows, values):
            row.extend(value if name == "coeffs" else [value])
    if not all(math.isfinite(v) for row in rows for v in row):
        raise ValueError(f"flow boundary {k}: a height, coefficient or back node is not finite")
    return rows


def write_fort14_raw(raw: Fort14Raw, filename) -> bool:
    """Write a :class:`Fort14Raw` back to ADCIRC fort.14 format.

    Node/element id columns, winding, and arity are emitted as stored; flow
    boundary node lines are reproduced from ``node_extra`` (raw tokens), so a
    record obtained from :func:`read_fort14_raw` round-trips losslessly. For a
    :class:`FlowBoundary` with an empty ``node_extra`` they are written from
    ``back_nodes``, ``heights`` and ``coeffs``. After a change to these fields
    of a boundary that was read from a file, set ``node_extra = []``.

    Returns ``True`` on success.

    Raises:
        ValueError: a coordinate or depth is NaN or infinite, or the fields of
            a flow boundary do not fit its nodes. No file is written.
    """
    path = Path(filename)
    for nid in raw.node_ids:
        if not all(map(math.isfinite, raw.coords[nid])):
            raise ValueError(f"fort.14 write: node {nid} has a coordinate or depth that is NaN or "
                             f"infinite: {tuple(raw.coords[nid])}")
    columns = [_flow_node_columns(b, k) for k, b in enumerate(raw.flow_boundaries)]
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write(f"{raw.grid_name}\n")
        f.write(f"{raw.n_elems} {raw.n_nodes}\n")
        for nid in raw.node_ids:
            x, y, dp = raw.coords[nid]
            f.write(f"{nid} {x:.10f} {y:.10f} {dp:.10f}\n")
        for eid in raw.elem_ids:
            verts = raw.elements[eid]
            f.write(f"{eid} {len(verts)} {' '.join(str(v) for v in verts)}\n")

        # NOPE open boundaries
        f.write(f"{len(raw.open_boundaries)}\n")
        f.write(f"{sum(len(b.nodes) for b in raw.open_boundaries)}\n")
        for b in raw.open_boundaries:
            hdr = f"{len(b.nodes)}" + (f" {b.ibtype}" if b.ibtype is not None else "")
            f.write(hdr + "\n")
            for n in b.nodes:
                f.write(f"{n}\n")

        # NBOU flow boundaries
        f.write(f"{len(raw.flow_boundaries)}\n")
        f.write(f"{sum(len(b.nodes) for b in raw.flow_boundaries)}\n")
        for b, extras in zip(raw.flow_boundaries, columns):
            hdr = f"{len(b.nodes)}" + (f" {b.ibtype}" if b.ibtype is not None else "")
            f.write(hdr + "\n")
            for n, extra in zip(b.nodes, extras):
                if extra:
                    f.write(f"{n} " + " ".join(str(t) for t in extra) + "\n")
                else:
                    f.write(f"{n}\n")
    return True


__all__ = [
    "Fort14Raw", "OpenBoundary", "FlowBoundary", "Fort14Report", "Fort14ReportEntry",
    "read_fort14_raw", "write_fort14_raw", "Fort14ParseError", "LenientParseWarning",
    "TruncatedBoundaryWarning",
]

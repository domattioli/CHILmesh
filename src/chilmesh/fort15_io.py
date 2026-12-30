"""ADCIRC fort.15 (model control / run parameters) file I/O for CHILmesh.

fort.15 is version-dependent and heavily conditional (block ordering depends on
NWS / NTIP / NBFR / ... flags). ``read_fort15`` therefore keeps the full original
text and extracts only the leading header fields, and ``write_fort15`` writes that
text back byte for byte. ``edit_fort15`` changes single values.
"""
from __future__ import annotations

import math
import re
from dataclasses import dataclass
from pathlib import Path


class Fort15ParseError(ValueError):
    """Raised when parsing a fort.15 file encounters an error."""
    pass


def _first_value(line: str) -> str:
    """Return the first whitespace-delimited token before any ``!`` comment."""
    body = line.split("!", 1)[0].replace(",", " ")
    tokens = body.split()
    if not tokens:
        return ""
    return tokens[0]


def _fortran_float(token: str) -> float:
    """``float`` that also takes the Fortran exponent letter D (``1.0d-3``)."""
    return float(token.lower().replace("d", "e"))


def _tau0_has_extra_line(tau0: float) -> bool:
    """True when ADCIRC reads a Tau0FullDomainMin/Max line after TAU0.

    ADCIRC read_input.F (adcirc/adcirc@456d454, line 2535) reads both values
    from ONE line: ``IF (Tau0 <= -5 .and. Tau0 > -6) READ(15,*) Min, Max``.
    """
    return -6.0 < tau0 <= -5.0


def _has_iden_line(im: int) -> bool:
    """True when ADCIRC reads an IDEN line after IM (3D baroclinic runs).

    ADCIRC read_input.F (adcirc/adcirc@452678a, lines 1173-1409): IM 21 and 31,
    a six-digit IM that starts with 7, and one that starts with 6 and ends in a
    digit above 3. IM 20 and 30 are read as before; ADCIRC now refuses them.
    """
    if im in (20, 21, 30, 31):
        return True
    return 111111 <= im <= 734323 and (im // 100000 == 7 or (im // 100000 == 6 and im % 10 > 3))


def _parse_deep_block(lines: list[str], im: int, index: dict | None = None) -> dict:
    """Parse the fort.15 leading scalar block after IM through REFTIM.

    Order (2DDI ADCIRC): [IDEN if 3D IM], NOLIBF, NOLIFA, NOLICA, NOLICAT, NWP,
    <NWP nodal-attribute-name lines>, NCOR, NTIP, NWS, NRAMP, G, TAU0,
    [one Tau0FullDomainMin/Max line if -6 < TAU0 <= -5], DTDP, STATIM, REFTIM.

    If ``index`` is a dict, it is filled with ``field name -> 0-based line
    index`` for every scalar the parse reads (used by :func:`edit_fort15`).

    Best-effort: on any structural surprise raises Fort15ParseError; the caller
    swallows it and leaves the deep fields None so the header parse never breaks.
    """
    idx = 8  # first line after the 8 unconditional header lines (0-based)
    if _has_iden_line(im):
        idx += 1

    def _int(i: int, name: str) -> int:
        try:
            return int(_first_value(lines[i]))
        except (ValueError, IndexError) as e:
            raise Fort15ParseError(f"fort.15 deep field {name} (line {i + 1}): {e}")

    def _float(i: int, name: str) -> float:
        try:
            v = _fortran_float(_first_value(lines[i]))
        except (ValueError, IndexError) as e:
            raise Fort15ParseError(f"fort.15 deep field {name} (line {i + 1}): {e}")
        if not math.isfinite(v):
            raise Fort15ParseError(
                f"fort.15 deep field {name} (line {i + 1}): non-finite value {v!r}")
        return v

    out: dict = {}
    if index is not None:
        index["nolibf"] = idx
    out["nolibf"] = _int(idx, "NOLIBF"); idx += 1
    if index is not None:
        index["nolifa"] = idx
    out["nolifa"] = _int(idx, "NOLIFA"); idx += 1
    if index is not None:
        index["nolica"] = idx
    out["nolica"] = _int(idx, "NOLICA"); idx += 1
    if index is not None:
        index["nolicat"] = idx
    out["nolicat"] = _int(idx, "NOLICAT"); idx += 1
    if index is not None:
        index["nwp"] = idx
    nwp = _int(idx, "NWP"); idx += 1
    out["nwp"] = nwp
    names: list[str] = []
    for _ in range(nwp):
        if idx >= len(lines):
            raise Fort15ParseError("fort.15 deep: NWP attribute-name block truncated")
        names.append(lines[idx].split("!", 1)[0].strip())
        idx += 1
    if index is not None and nwp:
        index["nodal_attribute_names"] = idx - nwp
    out["nodal_attribute_names"] = names
    if index is not None:
        index["ncor"] = idx
    out["ncor"] = _int(idx, "NCOR"); idx += 1
    if index is not None:
        index["ntip"] = idx
    out["ntip"] = _int(idx, "NTIP"); idx += 1
    if index is not None:
        index["nws"] = idx
    out["nws"] = _int(idx, "NWS"); idx += 1
    if index is not None:
        index["nramp"] = idx
    out["nramp"] = _int(idx, "NRAMP"); idx += 1
    if index is not None:
        index["g"] = idx
    out["g"] = _float(idx, "G"); idx += 1
    if index is not None:
        index["tau0"] = idx
    tau0 = _float(idx, "TAU0"); idx += 1
    out["tau0"] = tau0
    if _tau0_has_extra_line(tau0):
        idx += 1  # Tau0FullDomainMin, Tau0FullDomainMax share one line
    if index is not None:
        index["dtdp"] = idx
    out["dtdp"] = _float(idx, "DTDP"); idx += 1
    if index is not None:
        index["statim"] = idx
    out["statim"] = _float(idx, "STATIM"); idx += 1
    if index is not None:
        index["reftim"] = idx
    out["reftim"] = _float(idx, "REFTIM"); idx += 1
    return out


# Values ADCIRC reads from the meteorology line after REFTIM, by |NWS| without
# its hundreds (waves) and thousands (ice), as (count, position of WTIMINC).
# From read_input.F (adcirc/adcirc@452678a, lines 2589-2839).
_MET_LINE = {
    2: (1, 0), 4: (1, 0), 5: (1, 0), 6: (7, 6), 7: (7, 6), 8: (6, None), 9: (1, 0),
    10: (1, 0), 12: (1, 0), 13: (1, 0), 14: (1, 0), 15: (1, 0), 16: (1, 0), 17: (1, 0),
    19: (6, None), 20: (7, None), 29: (9, 6), 30: (10, 7),
}
# DRAMP and its companions share one line; NRAMP says how many (ramp.F90, readRampLengths).
_RAMP_COUNT = {0: 1, 1: 1, 2: 3, 3: 4, 4: 5, 5: 6, 6: 7, 7: 8, 8: 9}
_FRICTION_COUNT = {0: 1, 1: 1, 2: 4, 3: 3}


def _met_lines(nws: int) -> list[tuple[int, int | None]]:
    """Lines ADCIRC reads for ``nws`` between REFTIM and RNDAY, as (count, WTIMINC position)."""
    ice, rest = divmod(abs(nws), 1000)
    waves, base = divmod(rest, 100)
    extra = (waves > 0) + (ice > 0)
    if nws < 0 and base in (1, 3, 6, 10, 11):
        raise Fort15ParseError(f"fort.15: NWS {nws} has no known layout")
    if base in (0, 1):
        return [(1, None)] if waves else []
    if base == 3:
        return [(6, None), (7 + extra, 6)]
    if base == 11:
        return [(extra, None)] if extra else []
    if base not in _MET_LINE:
        raise Fort15ParseError(f"fort.15: NWS {nws} has no known layout")
    count, wtiminc = _MET_LINE[base]
    if nws < 0 and base == 14:
        count += 1  # a second interval, for the OWI files
    return [(count + (extra if base != 29 else waves > 0), wtiminc)]


def _same_met_layout(a: int, b: int) -> bool:
    if a == b:
        return True
    try:
        return _met_lines(a) == _met_lines(b)
    except Fort15ParseError:
        return False


def _parse_run_block(lines: list[str], idx: int, im: int, deep: dict,
                     values: dict, index: dict) -> None:
    """Parse the lines from the meteorology line after REFTIM (``idx``) through CORI.

    Order: [meteorology lines, by NWS], RNDAY, DRAMP..., A00 B00 C00,
    H0 [NODEDRYMIN NODEWETMIN VELMIN], SLAM0 SFEA0, TAU or CF..., ESLM [ESLC],
    CORI. The lines after CORI depend on the boundaries in the fort.14 and are
    not read.

    Fills ``values`` (``name -> number``) and ``index`` (``name -> (line,
    position)``) line by line, so both hold all fields before the first line
    that does not fit. That line raises Fort15ParseError.
    """
    def take(count: int, what: str, names: dict[str, int]) -> None:
        nonlocal idx
        if not any(ln.strip() for ln in lines[idx:]):  # also the "" after the last newline
            raise Fort15ParseError(f"fort.15 {what}: the file ends before line {idx + 1}")
        tokens = lines[idx].split("!", 1)[0].replace(",", " ").split()
        try:
            found = [_fortran_float(t) for t in tokens[:count]]
        except ValueError as e:
            raise Fort15ParseError(f"fort.15 {what} (line {idx + 1}): {e}")
        if len(found) < count or not all(map(math.isfinite, found)):
            raise Fort15ParseError(
                f"fort.15 {what} (line {idx + 1}): expected {count} finite value(s), got {tokens[:count]}")
        for name, pos in names.items():
            values[name] = found[pos]
            index[name] = (idx, pos)
        idx += 1

    for count, wtiminc in _met_lines(deep["nws"]):
        take(count, "wind line", {} if wtiminc is None else {"wtiminc": wtiminc})
    take(1, "RNDAY", {"rnday": 0})
    if deep["nramp"] not in _RAMP_COUNT:
        raise Fort15ParseError(f"fort.15: NRAMP {deep['nramp']} has no known layout")
    take(_RAMP_COUNT[deep["nramp"]], "DRAMP", {"dramp": 0})
    take(3, "A00, B00, C00", {"a00": 0, "b00": 1, "c00": 2})
    if deep["nolifa"] == 2:
        take(4, "H0", {"h0": 0, "velmin": 3})
    else:
        take(1, "H0", {"h0": 0})
    take(2, "SLAM0, SFEA0", {"slam0": 0, "sfea0": 1})
    if deep["nolibf"] not in _FRICTION_COUNT:
        raise Fort15ParseError(f"fort.15: NOLIBF {deep['nolibf']} has no known layout")
    take(_FRICTION_COUNT[deep["nolibf"]], "bottom friction",
         {"tau" if deep["nolibf"] == 0 else "cf": 0})
    take(2 if im == 10 else 1, "ESLM", {"eslm": 0})
    take(1, "CORI", {"cori": 0})


@dataclass
class Fort15:
    """Container for an ADCIRC fort.15 file.

    ``raw_text`` holds the full original text, which ``write_fort15`` writes.
    """
    rundes: str          # run description (line 1)
    runid: str           # run identification (line 2)
    nfover: int
    nabout: int
    nscreen: int
    ihot: int
    ics: int
    im: int
    raw_text: str        # exact original file content (lossless write source)
    # --- opt-in deep-parse fields (populated only when read_fort15(deep=True); None otherwise (#249) ---
    nolibf: int | None = None
    nolifa: int | None = None
    nolica: int | None = None
    nolicat: int | None = None
    nwp: int | None = None
    nodal_attribute_names: list[str] | None = None
    ncor: int | None = None
    ntip: int | None = None
    nws: int | None = None
    nramp: int | None = None
    g: float | None = None
    tau0: float | None = None
    dtdp: float | None = None
    statim: float | None = None
    reftim: float | None = None
    # --- lines after REFTIM; None from the first line that cannot be read ---
    wtiminc: float | None = None
    rnday: float | None = None
    dramp: float | None = None
    a00: float | None = None
    b00: float | None = None
    c00: float | None = None
    h0: float | None = None
    velmin: float | None = None
    slam0: float | None = None
    sfea0: float | None = None
    tau: float | None = None
    cf: float | None = None
    eslm: float | None = None
    cori: float | None = None


def read_fort15(filename: str | Path, deep: bool = False) -> Fort15:
    """Read an ADCIRC fort.15 file.

    Parses the leading header (RUNDES, RUNID, NFOVER, NABOUT, NSCREEN, IHOT,
    ICS, IM). The whole text is kept in ``Fort15.raw_text``.

    Parameters:
        filename: Path to the fort.15 file.
        deep: When True, also parse the scalars NOLIBF to REFTIM, incl. the NWP
            nodal-attribute names, into the optional Fort15 fields. When that
            block cannot be parsed, a warning says so and they stay ``None``.
            The lines after it, from the wind interval WTIMINC and the run
            length RNDAY to CORI, are read as far as they fit ADCIRC's layout.
            Fields from the first line that does not fit stay ``None``, without
            a warning, as do fields the run does not have. Default False.

    Returns:
        Fort15 object with extracted header fields and the raw text.

    Raises:
        Fort15ParseError: If the file has fewer than 8 header lines or an
            expected integer header field cannot be parsed.
    """
    filename = Path(filename)
    with open(filename, "r", encoding="utf-8", newline="") as f:
        raw_text = f.read()

    lines = raw_text.split("\n")
    if len(lines) < 8:
        raise Fort15ParseError(
            f"fort.15 file too short: need at least 8 header lines, got {len(lines)}"
        )

    rundes = lines[0].split("!", 1)[0].rstrip()
    runid = lines[1].split("!", 1)[0].rstrip()

    int_fields = ["NFOVER", "NABOUT", "NSCREEN", "IHOT", "ICS", "IM"]
    values: list[int] = []
    for offset, name in enumerate(int_fields, start=2):
        tok = _first_value(lines[offset])
        try:
            values.append(int(tok))
        except ValueError as e:
            raise Fort15ParseError(
                f"fort.15 header field {name} (line {offset + 1}) parse error: {e}"
            )

    nfover, nabout, nscreen, ihot, ics, im = values

    deep_fields: dict = {}
    if deep:
        import warnings
        try:
            index: dict = {}
            deep_fields = _parse_deep_block(lines, im, index)
            run_fields: dict = {}
            try:
                _parse_run_block(lines, index["reftim"] + 1, im, deep_fields, run_fields, {})
            except Fort15ParseError:
                pass
            deep_fields.update(run_fields)
        except Fort15ParseError as e:
            warnings.warn(
                f"fort.15 deep parse failed ({e}); leaving deep fields None",
                stacklevel=2,
            )
            deep_fields = {}

    return Fort15(
        rundes=rundes,
        runid=runid,
        nfover=nfover,
        nabout=nabout,
        nscreen=nscreen,
        ihot=ihot,
        ics=ics,
        im=im,
        raw_text=raw_text,
        **deep_fields,
    )


def write_fort15(f15: Fort15, filename: str | Path) -> None:
    """Write ``f15.raw_text`` byte for byte.

    Changes to the parsed header fields are not written; use :func:`edit_fort15`.

    Parameters:
        f15: Fort15 object to write (must carry ``raw_text``).
        filename: Output path.

    Raises:
        Fort15ParseError: If ``f15.raw_text`` is empty (nothing to preserve).
    """
    if not f15.raw_text:
        raise Fort15ParseError(
            "Fort15.raw_text is empty; fort.15 is byte-preserving and cannot be "
            "regenerated from header fields alone."
        )
    filename = Path(filename)
    with open(filename, "w", encoding="utf-8", newline="") as f:
        f.write(f15.raw_text)


_HEADER_LINES = {"nfover": 2, "nabout": 3, "nscreen": 4, "ihot": 5}
_INT_FIELDS = frozenset({*_HEADER_LINES, "nolibf", "nolifa", "nolica", "nolicat",
                         "ncor", "ntip", "nws", "nramp"})
_RUN_FIELDS = frozenset({"wtiminc", "rnday", "dramp", "a00", "b00", "c00", "h0", "velmin",
                         "slam0", "sfea0", "tau", "cf", "eslm", "cori"})
_FLOAT_FIELDS = frozenset({"g", "tau0", "dtdp", "statim", "reftim"}) | _RUN_FIELDS
# Fields whose change would alter the line count of the file.
_LINE_COUNT_FIELDS = frozenset({"nwp", "nodal_attribute_names"})


def _locate(lines: list[str]) -> tuple[dict, dict, str]:
    """Return ``(values, {name: (line, position)}, reason the walk stopped)``."""
    im = int(_first_value(lines[7]))
    first: dict = {}
    values = _parse_deep_block(lines, im, first)
    where = {name: (i, 0) for name, i in {**_HEADER_LINES, **first}.items()}
    stopped = "the file does not have it for these settings"
    try:
        _parse_run_block(lines, first["reftim"] + 1, im, values, values, where)
    except Fort15ParseError as e:
        stopped = str(e)
    return values, where, stopped


def edit_fort15(path: str | Path, out: str | Path, **fields) -> None:
    r"""Copy a fort.15 file to ``out`` with named scalar values replaced.

    Only the value token on the line that holds each named scalar is replaced.
    Whitespace, trailing ``!`` comments, line endings and every other line stay
    byte-identical. Line positions come from the ``deep=True`` parse of
    :func:`read_fort15`. The editable names are:

    - the header fields ``nfover``, ``nabout``, ``nscreen`` and ``ihot``;
    - ``nolibf``, ``nolifa``, ``nolica``, ``nolicat``, ``ncor``, ``ntip``,
      ``nws``, ``nramp``, ``g``, ``tau0``, ``dtdp``, ``statim`` and ``reftim``;
    - the wind interval ``wtiminc``, the run length ``rnday``, ``dramp`` (the
      first value of its line), ``a00``, ``b00``, ``c00``, ``h0``, ``velmin``
      (NOLIFA 2), ``slam0``, ``sfea0``, ``tau`` (NOLIBF 0) or ``cf``, ``eslm``
      and ``cori``.

    With no ``fields`` the output is a byte-identical copy.

    Parameters:
        path: Input fort.15 file.
        out: Output path.
        **fields: ``name=value``. Integer fields need an ``int``; float fields
            accept ``int`` or ``float``.

    Raises:
        NotImplementedError: For a field whose change alters the line count
            (``nwp``, ``nodal_attribute_names``, or ``tau0`` set to or from
            ``-5.0``), or an ``nws``, ``nramp``, ``nolifa`` or ``nolibf`` that
            makes ADCIRC read other values from the lines after REFTIM.
        ValueError: For an unknown field name or a value of the wrong type.
        Fort15ParseError: If the deep parse of ``path`` fails, or the file has
            no readable line for a named field.

    Examples:
        >>> import tempfile, os
        >>> d = tempfile.mkdtemp()
        >>> src = os.path.join(d, "fort.15")
        >>> lines = ["run", "id", "1", "1", "0", "0", "1", "1",
        ...          "0", "0", "0", "0", "0", "0", "0", "0", "0",
        ...          "9.81 ! G", "0.005", "0.5 ! DTDP", "0.0", "0.0"]
        >>> _ = open(src, "w").write("\n".join(lines) + "\n")
        >>> edit_fort15(src, os.path.join(d, "new"), dtdp=1.0)
        >>> read_fort15(os.path.join(d, "new"), deep=True).dtdp
        1.0
    """
    with open(path, "r", encoding="utf-8", newline="") as f:
        text = f.read()
    for name in fields:
        if name in _LINE_COUNT_FIELDS:
            raise NotImplementedError(
                f"edit_fort15: field {name!r} changes the fort.15 line count")
        if name not in _INT_FIELDS and name not in _FLOAT_FIELDS:
            raise ValueError(f"edit_fort15: unknown or non-editable field {name!r}")

    plain = text.split("\n")  # same split as read_fort15; "\r" and \x0c stay in-line
    lines = [p + "\n" for p in plain[:-1]] + [plain[-1]]
    if len(plain) < 8:
        raise Fort15ParseError(
            f"fort.15 file too short: need at least 8 header lines, got {len(plain)}")
    try:
        deep, where, stopped = _locate(plain)
    except ValueError as e:  # includes Fort15ParseError
        raise Fort15ParseError(f"edit_fort15: deep parse failed: {e}")

    for name, value in fields.items():
        if name in _INT_FIELDS:
            if isinstance(value, bool) or not isinstance(value, int):
                raise ValueError(f"edit_fort15: field {name!r} needs an int, got {value!r}")
            token = str(value)
        else:
            if isinstance(value, bool) or not isinstance(value, (int, float)):
                raise ValueError(f"edit_fort15: field {name!r} needs a number, got {value!r}")
            value = float(value)
            if not math.isfinite(value):
                raise ValueError(f"edit_fort15: field {name!r} must be finite, got {value!r}")
            if name == "tau0" and (
                    _tau0_has_extra_line(value) != _tau0_has_extra_line(deep["tau0"])):
                raise NotImplementedError(
                    "edit_fort15: field 'tau0' set to or from the (-6, -5] range changes the fort.15 line count")
            token = repr(value)
        if name == "nws" and not _same_met_layout(deep["nws"], value):
            raise NotImplementedError(
                f"edit_fort15: field 'nws' set from {deep['nws']} to {value} needs other wind lines after REFTIM")
        if name not in where:
            raise Fort15ParseError(f"edit_fort15: no line for {name!r}: {stopped}")
        i, pos = where[name]
        line = lines[i]
        found = list(re.finditer(r"[^\s!,]+", line.split("!", 1)[0]))
        if len(found) <= pos:
            raise Fort15ParseError(f"edit_fort15: no value token for {name!r} on line {i + 1}")
        lines[i] = line[:found[pos].start()] + token + line[found[pos].end():]

    # NRAMP, NOLIFA and NOLIBF say how many values their later lines hold.
    if _locate([ln.rstrip("\n") for ln in lines])[1] != where:
        raise NotImplementedError(
            f"edit_fort15: {', '.join(map(repr, fields))} would change how ADCIRC reads the lines after REFTIM")

    with open(out, "w", encoding="utf-8", newline="") as f:
        f.write("".join(lines))


__all__ = ["Fort15", "read_fort15", "write_fort15", "edit_fort15", "Fort15ParseError"]

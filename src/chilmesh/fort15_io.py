"""ADCIRC fort.15 (model control / run parameters) file I/O for CHILmesh.

fort.15 is version-dependent and heavily conditional (block ordering depends on
NWS / NTIP / NBFR / ... flags), so it is stored **byte-preserving**: ``read_fort15``
retains the full original text and extracts only the leading, unconditional header
fields; ``write_fort15`` emits the preserved bytes verbatim. This mirrors the
operator directive on issue #201 (fort.15 is a run-config sidecar, kept out of the
``.chil`` Identity hash, and must not be parse-and-rewritten).

Additive module on the ``fort13_io`` / ``gmsh_io`` precedent — no locked stage
module or constitution surface is touched.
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


def _tau0_has_extra_line(tau0: float) -> bool:
    """True when ADCIRC reads a Tau0FullDomainMin/Max line after TAU0.

    ADCIRC read_input.F (adcirc/adcirc@456d454, line 2535) reads both values
    from ONE line: ``IF (Tau0 <= -5 .and. Tau0 > -6) READ(15,*) Min, Max``.
    """
    return -6.0 < tau0 <= -5.0


def _parse_deep_block(lines: list[str], im: int, index: dict | None = None) -> dict:
    """Parse the fort.15 leading scalar block after IM through REFTIM (#249).

    Order (2DDI ADCIRC): [IDEN if 3D IM], NOLIBF, NOLIFA, NOLICA, NOLICAT, NWP,
    <NWP nodal-attribute-name lines>, NCOR, NTIP, NWS, NRAMP, G, TAU0,
    [one Tau0FullDomainMin/Max line if -6 < TAU0 <= -5], DTDP, STATIM, REFTIM.

    If ``index`` is a dict, it is filled with ``field name -> 0-based line
    index`` for every scalar the parse reads (used by :func:`edit_fort15`).

    Best-effort: on any structural surprise raises Fort15ParseError; the caller
    swallows it and leaves the deep fields None so the header parse never breaks.
    """
    idx = 8  # first line after the 8 unconditional header lines (0-based)
    if im in (20, 21, 30, 31):
        idx += 1  # 3D baroclinic: skip the IDEN line

    def _int(i: int, name: str) -> int:
        try:
            return int(_first_value(lines[i]))
        except (ValueError, IndexError) as e:
            raise Fort15ParseError(f"fort.15 deep field {name} (line {i + 1}): {e}")

    def _float(i: int, name: str) -> float:
        try:
            v = float(_first_value(lines[i]))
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


@dataclass
class Fort15:
    """Container for an ADCIRC fort.15 file.

    Only the leading, unconditional header fields are extracted. The full
    original file text is retained in ``raw_text`` so ``write_fort15`` can
    reproduce the file byte-for-byte.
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


def read_fort15(filename: str | Path, deep: bool = False) -> Fort15:
    """Read an ADCIRC fort.15 file, byte-preserving.

    Parses only the leading unconditional header (RUNDES, RUNID, NFOVER, NABOUT,
    NSCREEN, IHOT, ICS, IM); everything after IM is version-conditional and is
    retained verbatim in ``Fort15.raw_text`` rather than parsed.

    Parameters:
        filename: Path to the fort.15 file.
        deep: When True, additionally parse the leading scalar block through
            REFTIM (NOLIBF..REFTIM, incl. NWP nodal-attribute names) into the
            optional Fort15 fields. Best-effort; raw_text and the byte-preserving
            write contract are unaffected. Default False (#249).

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
            deep_fields = _parse_deep_block(lines, im)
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
    """Write a fort.15 file byte-for-byte from the preserved raw text.

    fort.15 is intentionally not regenerated from the parsed header fields
    (version-specific block ordering is not safely reproducible); the original
    bytes captured at read time are emitted verbatim.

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


_INT_FIELDS = frozenset({"nolibf", "nolifa", "nolica", "nolicat", "ncor", "ntip", "nws", "nramp"})
_FLOAT_FIELDS = frozenset({"g", "tau0", "dtdp", "statim", "reftim"})
# Fields whose change would alter the line count of the file.
_LINE_COUNT_FIELDS = frozenset({"nwp", "nodal_attribute_names"})


def edit_fort15(path: str | Path, out: str | Path, **fields) -> None:
    r"""Copy a fort.15 file to ``out`` with named scalar values replaced.

    Only the value token on the line that holds each named scalar is replaced.
    Whitespace, trailing ``!`` comments, line endings and every other line stay
    byte-identical. Line positions come from the ``deep=True`` parse of
    :func:`read_fort15`, so the editable names are the deep fields
    ``nolibf``, ``nolifa``, ``nolica``, ``nolicat``, ``ncor``, ``ntip``,
    ``nws``, ``nramp``, ``g``, ``tau0``, ``dtdp``, ``statim`` and ``reftim``.
    With no ``fields`` the output is a byte-identical copy.

    Parameters:
        path: Input fort.15 file.
        out: Output path.
        **fields: ``name=value``. Integer fields need an ``int``; float fields
            accept ``int`` or ``float``.

    Raises:
        NotImplementedError: For a field whose change alters the line count
            (``nwp``, ``nodal_attribute_names``, or ``tau0`` set to or from
            ``-5.0``).
        ValueError: For an unknown field name or a value of the wrong type.
        Fort15ParseError: If the deep parse of ``path`` fails.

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
        im = int(_first_value(plain[7]))
        index: dict = {}
        deep = _parse_deep_block(plain, im, index)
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
        i = index[name]
        line = lines[i]
        m = re.match(r"([ \t]*)([^\s!,]+)", line)
        if m is None or line[m.start(2):m.end(2)].startswith("!"):
            raise Fort15ParseError(f"edit_fort15: no value token for {name!r} on line {i + 1}")
        lines[i] = line[:m.start(2)] + token + line[m.end(2):]

    with open(out, "w", encoding="utf-8", newline="") as f:
        f.write("".join(lines))


__all__ = ["Fort15", "read_fort15", "write_fort15", "edit_fort15", "Fort15ParseError"]

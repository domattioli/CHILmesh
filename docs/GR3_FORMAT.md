# SCHISM hgrid.gr3 writer and reader

`CHILmesh.write_to_gr3` writes a SCHISM `hgrid.gr3` file and `CHILmesh.read_from_gr3` reads it back. `CHILmesh.save` and `CHILmesh.load` accept a `.gr3` path. The module is `chilmesh.gr3_io` and uses only the standard library and NumPy.

Reference: SCHISM manual, hgrid.gr3 section, <https://schism-dev.github.io/schism/master/input-output/hgrid.html>.

**Verification status.** The boundary block was checked only by CHILmesh's own reader round trip (`tests/test_gr3_io.py`). SCHISM itself has not parsed these files, because no SCHISM reader is installed in the development environment. Check a written file with SCHISM before a production run.

## Signature

```python
report = mesh.write_to_gr3(filename, title=None, boundaries=True)  # -> dict
mesh = CHILmesh.read_from_gr3(filename)
```

## File layout

1. A title line (`title`, else `grid_name`, else `CHILmesh`).
2. `NE NP`.
3. `NP` node rows: `id x y depth`.
4. `NE` element rows: `id nv n1..nv`, with `nv` 3 or 4. Mixed triangle and quad meshes are kept.
5. When `boundaries=True`:
   - `NOPE = Number of open boundaries`, `NETA = Total number of open boundary nodes`, then for each open segment `n = Number of nodes for open boundary k` and its node ids;
   - `NBOU = Number of land boundaries`, `NVEL = Total number of land boundary nodes`, then for each land segment `n flag = Number of nodes for land boundary k` (flag 0 = land, 1 = island) and its node ids.

## Depth sign

SCHISM depth is positive below the datum. ADCIRC fort.14 `DP` uses the same sign. CHILmesh keeps the value in `points[:, 2]`; the writer and the reader pass it through unchanged, with no sign flip.

## Ids

The writer always numbers nodes and elements `1..N` in array order. A mesh read from a `.gr3` file whose ids are not `1..N` in order keeps the file ids as `source_node_ids` and `source_element_ids`; a later write renumbers to `1..N` and reports the `{old: new}` maps. The runtime fort.14 reader ignores the id columns, so a mesh read from fort.14 never reports a renumbering.

## IBTYPE mapping

The type sets come from `fort14_io` (barrier types) and the ADCIRC island types.

| Segment `kind` | fort.14 IBTYPE | gr3 block | gr3 flag | Dropped |
|---|---|---|---|---|
| `open` | any (IBTYPEE, if present) | open boundary | none | nothing |
| `flow` or `nodestring` | 1, 11, 21 (island) | land boundary | 1 | nothing |
| `flow` or `nodestring` | 3, 13, 23 (one-sided weir) | land boundary | 0 | attribute columns (`BARLANHT`, `BARLANCFSP`) |
| `flow` | 4, 24, 64 (two-sided weir) | land boundary | 0 | paired back-node (`IBCONN`); attribute columns (`BARINHT`, `BARINCFSB`, `BARINCFSP`) |
| `flow` | 5, 25 (pipe barrier) | land boundary | 0 | paired back-node (`IBCONN`); attribute columns (`BARINHT`, `BARINCFSB`, `BARINCFSP`, `PIPEHT`, `PIPECOEF`, `PIPEDIAM`) |
| `flow` or `nodestring` | any other type, or none | land boundary | 0 | nothing |

The runtime fort.14 reader keeps only the main node column of a flow boundary, so a mesh read from fort.14 no longer holds the back-node or the attribute columns. The drop is still reported, because gr3 cannot carry them.

On read, an open segment returns `{"kind": "open", "ibtype": None}` and a land segment returns `{"kind": "flow", "ibtype": flag}` with flag 0 or 1. The original fort.14 IBTYPE is not recoverable from gr3.

Text from `!` on is a comment in every boundary row, also when it touches the number (`285!c`). A land header without an integer flag (`285 ! land`) reads as flag 0. A malformed boundary row raises `Gr3ParseError` naming the line. A block that ends before its declared counts are met emits `fort14_io.TruncatedBoundaryWarning` and keeps the rows present.

## Loss report

`write_to_gr3` returns the dict below and stores it as `mesh.last_gr3_report`.

```python
{
    "renumbered_nodes": bool,
    "node_id_map": {old: new} or {},
    "renumbered_elements": bool,
    "element_id_map": {old: new} or {},
    "boundary_type_map": [{"segment": int, "ibtype": int | None,
                           "gr3_kind": "open" | "land", "gr3_flag": 0 | 1 | None}],
    "dropped": [{"segment": int, "ibtype": int | None, "what": str, "reason": str}],
}
```

`segment` is the index into `mesh.boundary_segments`. With `boundaries=False`, `boundary_type_map` and `dropped` are empty.

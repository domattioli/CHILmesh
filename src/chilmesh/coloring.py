"""Element, node and edge coloring of a mesh.

Items of one color never conflict, so a graph algorithm can treat a color as a
set: independent nodes, independent elements, or a matching of edges.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from ._compact_tables import row_reader

__all__ = [
    "Coloring", "ElementColoring", "check_coloring", "color_edges", "color_elements",
    "color_nodes",
]


@dataclass
class Coloring:
    """``colors[i]`` is the color of item ``i``, or -1 for an item that has none."""

    colors: np.ndarray
    n_colors: int

    def groups(self) -> list[np.ndarray]:
        """Item ids of each color, ascending; -1 items are in no group."""
        return [np.flatnonzero(self.colors == c) for c in range(self.n_colors)]


class ElementColoring(Coloring):
    """Result of :func:`color_elements`: ``colors[i]`` is element ``i``'s color."""


def _element_vertices(mesh, e: int) -> set:
    row = mesh.connectivity_list[e]
    if len(row) == 4 and row[3] == row[0]:
        row = row[:3]
    return {int(v) for v in row if v >= 0}  # -1 marks a deleted row or padding


def _neighbors(mesh) -> list:
    elems_of = row_reader(mesh.adjacencies["Vert2Elem"])
    nbrs = []
    for e in range(mesh.n_elems):
        s: set = set()
        for v in _element_vertices(mesh, e):
            s |= elems_of(v)
        s.discard(e)
        nbrs.append(s)
    return nbrs


def color_elements(mesh) -> ElementColoring:
    """Greedy-color elements so no two sharing a node get the same color.

    Elements are visited largest node-sharing degree first, ties by element
    id, each taking the smallest free color. Deterministic; uses at most
    ``max_degree + 1`` colors.

    Example:
        >>> from chilmesh import examples
        >>> mesh = examples.donut()
        >>> c = color_elements(mesh)
        >>> check_coloring(mesh, c)
        True
    """
    n = mesh.n_elems
    if "Vert2Elem" not in mesh.adjacencies:
        mesh._build_adjacencies()
    nbrs = _neighbors(mesh)
    order = sorted(range(n), key=lambda e: (-len(nbrs[e]), e))
    colors = np.full(n, -1, dtype=int)
    for e in order:
        used = {int(colors[m]) for m in nbrs[e] if colors[m] >= 0}
        c = 0
        while c in used:
            c += 1
        colors[e] = c
    return ElementColoring(colors=colors, n_colors=int(colors.max()) + 1 if n else 0)


def _live_pairs(table) -> tuple[np.ndarray, np.ndarray]:
    """Edge ids and rows of an edge table without a -1 (boundary, deleted or padding)."""
    table = np.asarray(table)[:, :2].astype(int)
    ids = np.flatnonzero((table >= 0).all(axis=1) & (table[:, 0] != table[:, 1]))
    return ids, table[ids]


def _edge_table(mesh, name: str) -> np.ndarray:
    if name not in mesh.adjacencies:
        mesh._build_adjacencies()
    return mesh.adjacencies[name]


def color_nodes(mesh, by: str = "edge") -> Coloring:
    """Color nodes so that no two neighbors get the same color.

    Each color is an independent set. A loop that reads a node's neighbors and
    writes the node, such as Gauss-Seidel smoothing, can update a whole color at
    once.

    Nodes are colored in smallest-last order. The nodes of a planar mesh then
    need at most 6 colors with ``by="edge"``.

    Args:
        mesh: The mesh.
        by: ``"edge"`` makes the two ends of a mesh edge neighbors.
            ``"element"`` makes all nodes of an element neighbors. They differ
            for quads only, whose opposite corners share no edge.

    Example:
        >>> from chilmesh import color_nodes, examples
        >>> mesh = examples.donut()
        >>> c = color_nodes(mesh)
        >>> ends = c.colors[mesh.adjacencies["Edge2Vert"]]
        >>> bool((ends[:, 0] != ends[:, 1]).all())
        True
        >>> sum(len(g) for g in c.groups()) == mesh.n_verts
        True
    """
    if by not in ("edge", "element"):
        raise ValueError(f'by must be "edge" or "element", not {by!r}')
    n = mesh.n_verts
    nbrs: list[set] = [set() for _ in range(n)]
    if by == "edge":
        for a, b in _live_pairs(_edge_table(mesh, "Edge2Vert"))[1].tolist():
            nbrs[a].add(b)
            nbrs[b].add(a)
    else:
        for e in range(mesh.n_elems):
            row = _element_vertices(mesh, e)
            for v in row:
                nbrs[v] |= row - {v}

    # Smallest-last: take out a node of least remaining degree, color in reverse.
    degree = [len(s) for s in nbrs]
    buckets: list[list[int]] = [[] for _ in range(max(degree, default=0) + 1)]
    for v in reversed(range(n)):
        buckets[degree[v]].append(v)
    removed = [False] * n
    order = []
    d = 0
    while len(order) < n:
        if not buckets[d]:
            d += 1
            continue
        v = buckets[d].pop()
        if removed[v] or degree[v] != d:
            continue  # an entry from before a neighbor was taken out
        removed[v] = True
        order.append(v)
        for w in nbrs[v]:
            if not removed[w]:
                degree[w] -= 1
                buckets[degree[w]].append(w)
        d = max(d - 1, 0)

    colors = np.full(n, -1, dtype=int)
    for v in reversed(order):
        used = {int(colors[w]) for w in nbrs[v]}
        c = 0
        while c in used:
            c += 1
        colors[v] = c
    return Coloring(colors=colors, n_colors=int(colors.max()) + 1 if n else 0)


def _misra_gries(pairs: list[tuple[int, int]]) -> list[int]:
    """Edge colors of a simple graph, at most ``max_degree + 1`` of them.

    Misra and Gries (1992), "A constructive proof of Vizing's theorem".
    """
    at: dict[int, dict[int, int]] = {}  # node -> color -> neighbor
    color: dict[tuple[int, int], int] = {}  # both directions

    def free(v):
        c = 0
        while c in at[v]:
            c += 1
        return c

    def paint(u, v, c):
        at[u][c], at[v][c] = v, u
        color[u, v] = color[v, u] = c

    def erase(u, v):
        c = color.pop((u, v))
        del color[v, u], at[u][c], at[v][c]

    for u, v in pairs:
        at.setdefault(u, {})
        at.setdefault(v, {})
    for u, v in pairs:
        fan, in_fan = [v], {v}
        while True:  # grow a maximal fan of u
            for c, w in at[u].items():
                if w not in in_fan and c not in at[fan[-1]]:
                    fan.append(w)
                    in_fan.add(w)
                    break
            else:
                break
        c, d = free(u), free(fan[-1])
        if d in at[u]:  # swap c and d on the path from u that starts with d
            path, x, want = [], u, d
            while want in at[x]:
                y = at[x][want]
                path.append((x, y, want))
                x, want = y, c if want == d else d
            for x, y, _ in path:
                erase(x, y)
            for x, y, old in path:
                paint(x, y, c if old == d else d)
        # The proof guarantees a fan node free of d; the fan up to the first one is valid.
        for k, w in enumerate(fan):
            if d not in at[w]:
                break
        shifted = [color[u, w] for w in fan[1 : k + 1]]
        for w in fan[1 : k + 1]:
            erase(u, w)
        for w, new in zip(fan, [*shifted, d]):
            paint(u, w, new)
    return [color[p] for p in pairs]


def color_edges(mesh, graph: str = "nodes") -> Coloring:
    """Color edges so that two edges that meet get different colors.

    Each color is a matching: no node (or element) is in two of its edges.
    ``colors`` follows the edge ids of ``mesh.adjacencies["Edge2Vert"]``.

    The result has at most one color more than the largest degree of the graph
    (Vizing's bound, method of Misra and Gries). In the rare mesh where two
    elements share more than one edge, ``graph="elements"`` can need more.

    Args:
        mesh: The mesh.
        graph: ``"nodes"`` colors every edge; edges meet at a shared node.
            ``"elements"`` colors the interior edges, seen as links between
            their two elements; edges meet at a shared element. Each color then
            pairs up elements, and a triangle mesh needs at most 4 colors.
            Boundary edges get -1.

    Example:
        >>> from chilmesh import color_edges, examples
        >>> mesh = examples.donut()
        >>> pairing = color_edges(mesh, graph="elements")
        >>> pairing.n_colors <= 4
        True
        >>> pairs = mesh.adjacencies["Edge2Elem"][pairing.groups()[0]]
        >>> len(set(pairs.ravel().tolist())) == pairs.size
        True
    """
    if graph not in ("nodes", "elements"):
        raise ValueError(f'graph must be "nodes" or "elements", not {graph!r}')
    table = _edge_table(mesh, "Edge2Vert" if graph == "nodes" else "Edge2Elem")
    ids, rows = _live_pairs(table)
    colors = np.full(len(table), -1, dtype=int)
    first: dict[tuple[int, int], int] = {}
    parallel = []  # a second edge between the same two items
    for i, (a, b) in zip(ids.tolist(), rows.tolist()):
        key = (min(a, b), max(a, b))
        if key in first:
            parallel.append((i, key))
        else:
            first[key] = i
    if first:
        colors[list(first.values())] = _misra_gries(list(first))
    if parallel:
        used: dict[int, set] = {}
        for (a, b), i in first.items():
            used.setdefault(a, set()).add(int(colors[i]))
            used.setdefault(b, set()).add(int(colors[i]))
        for i, (a, b) in parallel:
            c = 0
            while c in used[a] or c in used[b]:
                c += 1
            colors[i] = c
            used[a].add(c)
            used[b].add(c)
    return Coloring(colors=colors, n_colors=int(colors.max()) + 1 if len(colors) else 0)


def check_coloring(mesh, colors) -> bool:
    """Return True when no two node-sharing elements share a color.

    Example:
        >>> from chilmesh import examples
        >>> mesh = examples.donut()
        >>> check_coloring(mesh, color_elements(mesh))
        True
        >>> check_coloring(mesh, [0] * mesh.n_elems)
        False
    """
    c = colors.colors if isinstance(colors, ElementColoring) else np.asarray(colors)
    if len(c) != mesh.n_elems:
        return False
    if "Vert2Elem" not in mesh.adjacencies:
        mesh._build_adjacencies()
    for e, nb in enumerate(_neighbors(mesh)):
        if any(c[m] == c[e] for m in nb):
            return False
    return True

from __future__ import annotations

from contextlib import closing
from pathlib import Path
import warnings

from .utils.plot_utils import CHILmeshPlotMixin
from ._compact_tables import CompactSetDict, group_order, row_reader, smallest_int
from . import _date_line
from ._deleted_rows import check_finite, live_connectivity, live_mask
from ._text_lines import TextLines, each_row, number_rows
from ._progress import track as _track
from .quality import broken_corners, pad_rows
from .fort14_io import (
    Fort14ParseError, _int_token, _warn_lenient, _check_boundary_block, _check_depths, _check_table,
    _boundary_int, _boundary_tokens, _lead_int as _fort14_lead_int,
    _IBTYPE_1SIDED_BARRIER, _IBTYPE_2SIDED_BARRIER,
)

import numpy as np
from scipy.spatial import Delaunay, cKDTree
from typing import Callable, List, Tuple, Optional as Opt, Dict, Set, Union, Any
from scipy.sparse.linalg import spsolve
from copy import deepcopy

__all__ = ['CHILmesh', 'write_fort14']

_BLOCK = 1 << 18  # elements oriented at a time
_FIND_ELEMENT_K = 20          # nearest-centroid fast path of find_element
_BARY_TOL = 1e-10             # barycentric slack, dimensionless
_DEGENERATE_TOL = 1e-12       # |2*area| <= tol * (longest edge)^2 means a triangle contains nothing
_REACH_PAD = 1e-6             # relative inflation of the reach radii in find_element's second pass
_REACH_BIN_FACTOR = 4.0       # geometric width of one element-size class
_AREA_BLOCK = 1 << 16         # elements per step of signed_area on triangles

def _unique_in_order(row: np.ndarray) -> list:
    """Vertex IDs of one connectivity row without padding repeats, order kept."""
    seen: set = set()
    out = []
    for x in row.tolist():
        if x not in seen:
            seen.add(x)
            out.append(x)
    return out


class _OwnTable:
    """An element table that a reader of this package made, so the constructor may change it in place.

    That saves a second table when a large file is read. For any other table the
    constructor copies before a change.
    """

    def __init__(self, table: np.ndarray) -> None:
        self.table = table


def _shoelace(xy: np.ndarray) -> float:
    """Signed polygon area of vertices ``xy`` (K, 2); positive for CCW."""
    x, y = xy[:, 0], xy[:, 1]
    return 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))


class CHILmesh(CHILmeshPlotMixin):
    """
    A 2D mesh class supporting triangular, quadrilateral, and mixed-element meshes.

    Supports multiple file formats (ADCIRC `.fort.14`, SMS `.2dm`) and integrates
    with Valence catalog. Provides mesh analysis (layer structure, element
    quality, interior angles), geometric operations (smoothing), and metadata
    queries for bulk loading.

    Key Features:
    - Element Types: Triangles, quads, and mixed-element meshes (padded convention)
    - Init without layers: pass compute_layers=False to skip the layer peel
    - Metadata: Node count, element count, element type, bounding box (Valence compatible)
    - Entry Point: CHILmesh.from_admesh_domain() for catalog integration (duck-typed, zero deps)
    - File I/O: Read/write ADCIRC `.fort.14` (geometry, topology and open/flow boundary node lists;
      barrier back nodes, heights and coefficients are not kept, see `fort14_io.read_fort14_raw`) and SMS `.2dm`
      (geometry, topology and boundary node lists as `NS` nodestrings; segment kind and IBTYPE are lost)
    - Analysis: Layers (concentric layer peel), element quality, interior angles

    Based on the MATLAB CHILmesh class from the Computational Hydrodynamics &
    Informatics Laboratory (CHIL) at The Ohio State University, focusing on the
    mesh layers approach described in Mattioli's thesis.

    Layer Structure (Layerization):
        After initialization, the mesh is decomposed into concentric layers via layerization.
        Access layers via the ``layers`` property (or ``Layers`` for backwards compatibility):

        - mesh.layers['OE'][i]: Array of **element indices** in the outer boundary of layer i
        - mesh.layers['IE'][i]: Array of **element indices** one step deeper than layer i's boundary
        - mesh.layers['OV'][i]: Array of **vertex indices** on the outer boundary of layer i
        - mesh.layers['IV'][i]: Array of **vertex indices** interior to layer i
          (OV and IV are sorted by id. They are not a walk around the ring; use
          mesh.paths_on_outer_vertices(i) for the vertices in ring order.)
        - mesh.layers['bEdgeIDs'][i]: Array of **edge indices** that form the boundary between layer i and i+1

        Layer 0 is the outermost boundary; layers progress inward toward the mesh interior.
        Use mesh.elements_in_layer(i) for a convenience method that returns all element indices
        (union of OE[i] and IE[i]) for a layer.

    Adjacency Structures:
        The mesh maintains multiple representations of topology:

        Core Mesh Representation:
        - points: ndarray[n_verts, 3] - Vertex coordinates (x, y, z)
        - connectivity_list: ndarray[n_elems, 3|4] - Element vertex indices
          * Triangles: [v0, v1, v2]
          * Quads: [v0, v1, v2, v3]
          * Triangles in a 4-column table: [v0, v1, v2, v0]. The constructor
            also takes [v0, v1, v2, -1] and a repeated vertex in any other
            place, and stores this form.
          * Deleted elements (see MutableMesh): [-1, -1, -1, -1]

        Adjacency Dictionary (self.adjacencies):
        - Edge2Vert: ndarray[n_edges, 2] - Edge endpoints (canonical form: min, max)
        - Elem2Edge: ndarray[n_elems, 3|4] - Element edge IDs
        - Edge2Elem: ndarray[n_edges, 2] - Adjacent elements per edge (boundary: -1)
        - Vert2Edge: Dict[int, Set[int]] - Vertex incident edges (access via get_vertex_edges())
        - Vert2Elem: Dict[int, Set[int]] - Vertex incident elements (access via get_vertex_elements())
        - EdgeMap: Internal edge lookup, a scan of one vertex's edges (not part of public API)

        Access Patterns:
        >>> edges = mesh.get_vertex_edges(v)  # Set[int]
        >>> elems = mesh.get_vertex_elements(v)  # Set[int]
        >>> v1, v2 = mesh.edge2vert(edge_id)[0]
        >>> elem_ids = mesh.edge2elem(edge_id)[0]

    Examples:
        Load from Valence catalog:
            mesh = CHILmesh.from_admesh_domain(record)

        Metadata query:
            metadata = mesh.admesh_metadata()
            print(f"Nodes: {metadata['node_count']}, Type: {metadata['element_type']}")

        Read SMS format:
            mesh = CHILmesh.read_from_2dm(Path("mesh.2dm"))

        Query vertex neighborhoods:
            edges = mesh.get_vertex_edges(5)
            elems = mesh.get_vertex_elements(5)
    """

    # (offsets, edge ids) by vertex, set only from the table build to the end of the first peel.
    _vert_edges: Any = None

    @property
    def grid_name(self):
        """Grid name property."""
        return self._grid_name
    
    @grid_name.setter
    def grid_name(self, value):
        """Set grid name."""
        self._grid_name = value
    
    @property
    def Layers(self):
        """
        Backwards compatibility property to access layers with uppercase name.

        Returns:
            The layers dictionary
        """
        return self.layers

    def elements_in_layer(self, layer_idx: int) -> np.ndarray:
        """
        Get all element indices for a given layerization layer.

        This is a convenience method that returns the union of outer and inner
        elements for the specified layer.

        Parameters:
            layer_idx: Zero-based layer index (0 = outermost)

        Returns:
            Array of element indices (sorted) belonging to this layer

        Raises:
            IndexError: If layer_idx is outside [0, n_layers)

        Example:
            >>> mesh = chilmesh.examples.annulus()
            >>> elements = mesh.elements_in_layer(0)  # All elements in outermost layer
        """
        if layer_idx < 0 or layer_idx >= self.n_layers:
            raise IndexError(f"Layer index {layer_idx} out of range [0, {self.n_layers})")
        outer = self.layers["OE"][layer_idx]
        inner = self.layers["IE"][layer_idx]
        return np.sort(np.concatenate([outer, inner]).astype(int))

    def submesh(
        self,
        elem_ids: Union[np.ndarray, List[int], Tuple[int, ...]],
        compute_layers: bool = True,
        compute_adjacencies: Opt[bool] = None,
    ) -> "CHILmesh":
        """
        Return a new :class:`CHILmesh` restricted to the given element indices (#138).

        The sub-mesh holds a compact copy of the selected elements: vertex indices
        are renumbered into [0, k) where k is the number of distinct vertices the
        selection references, and ``points`` is sliced accordingly. The original
        mesh is unchanged.

        Parameters:
            elem_ids: Indices of elements to include. May contain duplicates; the
                method deduplicates internally. Must be non-empty.
            compute_layers: Whether to peel the sub-mesh into layers (default: True).
                Forwarded to :class:`CHILmesh` constructor.
            compute_adjacencies: Whether to build adjacency dicts on the sub-mesh.
                ``None`` tracks ``compute_layers``. See :meth:`__init__`.

        Returns:
            A new :class:`CHILmesh` containing only the selected elements, with
            vertex indices remapped to a compact local numbering. ``grid_name`` is
            suffixed with ``"_submesh"`` when the parent grid had a name.

        Raises:
            ValueError: If ``elem_ids`` is empty or contains out-of-range indices.

        Notes:
            * Element ordering in the sub-mesh follows the **sorted** order of the
              unique input indices, not the input order. This keeps the operation
              deterministic regardless of caller iteration order.
            * For 4-column (quad or mixed) connectivity, padded triangle rows
              ``[v0, v1, v2, v0]`` remain padded after remapping (duplicates are
              preserved bit-for-bit through ``np.unique`` + dict lookup).
            * Boundary detection is recomputed from the sub-mesh topology: edges
              that were interior in the parent may become boundary edges in the
              sub-mesh when their partner element falls outside the selection.

        Example:
            >>> # Extract the outermost layerization layer as its own mesh.
            >>> outer = mesh.submesh(mesh.elements_in_layer(0))
            >>> outer.n_elems
            42
        """
        elem_ids = np.asarray(elem_ids, dtype=np.int64).ravel()
        if elem_ids.size == 0:
            raise ValueError("submesh requires at least one element id")
        if elem_ids.min() < 0 or elem_ids.max() >= self.n_elems:
            raise ValueError(
                f"elem_ids out of range [0, {self.n_elems}): "
                f"got min={int(elem_ids.min())}, max={int(elem_ids.max())}"
            )

        # Deduplicate and sort — np.unique gives both in one pass.
        unique_elems = np.unique(elem_ids)
        sub_conn = self.connectivity_list[unique_elems].copy()

        # -1 is the sentinel for triangle padding in 4-column mixed meshes.
        # Exclude it from the vertex remap; points[-1] is a real vertex and
        # must not be pulled into sub_points.
        valid_mask = sub_conn >= 0
        unique_verts = np.unique(sub_conn[valid_mask])
        remap_table = np.searchsorted(unique_verts, sub_conn)
        remap = np.where(valid_mask, remap_table, -1)

        sub_points = self.points[unique_verts].copy()

        sub_grid_name = (
            f"{self.grid_name}_submesh" if self.grid_name is not None else None
        )

        sub = CHILmesh.__new__(CHILmesh)
        # The selection alone may hold too few elements to see the date line; the whole mesh knows.
        sub._cut_at_date_line = self._on_globe()
        sub.__init__(
            connectivity=remap,
            points=sub_points,
            grid_name=sub_grid_name,
            compute_layers=compute_layers,
            compute_adjacencies=compute_adjacencies,
        )
        return sub

    def change_points(self, new_points, acknowledge_change=False):
        """
        Change the mesh's (x,y,z) locations of its points.

        Parameters:
            new_points: New coordinates for the points
            acknowledge_change: If True, acknowledges the change in the mesh
        """
        assert acknowledge_change, "acknowledge_change must be True to change points -- this will change the mesh, make sure you understand this before using this method within a broader algorithm."
        if new_points.shape[1] == 2:
            self.points = np.array(self.points)  # not in the array the caller made the mesh from
            self.points[:, :2] = new_points
        elif new_points.shape[1] == 3:
            self.points = new_points
        else:
            raise ValueError("new_points must have 2 or 3 columns")
        self._date_line = self._pole_ids = self._cut_at_date_line = None  # decided anew for the new coordinates
        self._invalidate_spatial_indices()

    def __init__( self, connectivity: Opt[np.ndarray] = None, points: Opt[np.ndarray] = None, grid_name: Opt[str] = None, compute_layers: bool = True, compute_adjacencies: Opt[bool] = None, seed_boundary_kinds: Opt[List[str]] = None, seed_ibtypes: Opt[List[int]] = None, build_spatial_indices: bool = True, validate: bool = True ) -> None:
        """
        Initialize a CHILmesh object.

        Parameters:
            connectivity: Element connectivity list (n_elems × 3 for triangles, n_elems × 4 for quads/mixed).
                A triangle in a 4-column list may be padded with -1 or with one of its own vertices; the mesh
                stores it as [a, b, c, a]. Clockwise elements are turned. The constructor never changes your
                array: it works on a copy when a row must change. Without such a row the mesh keeps the array
                itself, so later edits of the mesh show in it.
            points: Vertex coordinates (n_verts × 3, with z=0 for 2D meshes). Never changed by the constructor;
                a 3-column array is kept, not copied.
            grid_name: Name of the mesh
            compute_layers: If False, skip layerization for fast init (default: True).
                Layerization requires adjacencies, so when True, adjacencies are
                always built regardless of ``compute_adjacencies``.
            compute_adjacencies: Whether to build adjacency dicts (Vert2Edge, Vert2Elem,
                Edge2Vert, Edge2Elem, Elem2Edge, EdgeMap). If None (default), tracks
                ``compute_layers`` for backward compatibility. Set explicitly to True
                with ``compute_layers=False`` to obtain a mesh with usable adjacency
                queries (``get_vertex_edges``, ``edge2vert``, ``boundary_edges`` etc.)
                but no layer sweep — useful when downstream consumers need topology
                without paying the layerization cost (#134).
            seed_boundary_kinds: When provided, layer-0 peeling seeds only from boundary
                edges whose nodes belong to segments with a matching ``kind`` value
                (``'open'`` or ``'flow'``). ``None`` (default) uses all boundary edges
                — backward compatible. Ignored when ``compute_layers=False``. (#129)
            seed_ibtypes: When provided, layer-0 peeling seeds only from boundary edges
                whose nodes belong to segments with a matching ADCIRC IBTYPE value.
                Combined with ``seed_boundary_kinds`` via intersection. ``None``
                (default) applies no ibtype filter. Ignored when
                ``compute_layers=False``. (#129)
            build_spatial_indices: If False, do not build the vertex and centroid KD-trees
                during construction (default: True). They are then built by the first
                spatial query (``find_element``, ``find_elements_in_radius``,
                ``nearest_vertices``, ``nearest_elements``), which pays the one-time build
                cost. Set to False when downstream consumers need only topology
                adjacencies. (#204, #366)
            validate: If False, skip adjacency validation checks (default: True). Set to
                False when consumer trusts mesh coherence and can skip validation overhead
                on large meshes. (#204)

        Attributes set during initialization:
            layers (dict): Layerization result with keys:
                - 'OE': List of arrays (outer elements per layer, **element indices**)
                - 'IE': List of arrays (inner elements per layer, **element indices**)
                - 'OV': List of arrays (outer vertices per layer, **vertex indices**, sorted by id)
                - 'IV': List of arrays (inner vertices per layer, **vertex indices**, sorted by id)
                - 'bEdgeIDs': List of arrays (boundary edges per layer, **edge indices**)
            n_layers (int): Number of layerization layers
        """
        # Public properties
        self.grid_name = grid_name
        self.last_fort14_report = None
        self.last_fort14_write_report = None
        self.points = points
        # The constructor may write into the element table when it is its own, or from a reader.
        self._own_table = connectivity is None
        if isinstance(connectivity, _OwnTable):
            connectivity = connectivity.table
            self._own_table = connectivity.flags.writeable
        self.connectivity_list = connectivity
        self.boundary_condition = None
        # ADCIRC NOPE/NBOU boundary segments parsed from fort.14 (#129). Empty for
        # node+element-only meshes. Each entry: {"kind": "open"|"flow",
        # "ibtype": Optional[int], "nodes": np.ndarray of 0-based node indices}.
        self.boundary_segments: List[Dict[str, Any]] = []
        # True iff a NOPE/NBOU boundary block was physically present in the
        # source fort.14; distinguishes present-but-empty from absent (#259).
        self.boundaries_present: bool = False

        # Hidden properties
        self.adjacencies: Dict[str, Any] = {}
        self.n_verts: int = 0
        self.n_elems: int = 0
        self.n_edges: int = 0
        self.n_layers: int = 0
        self.layers: Dict[str, List] = {"OE": [], "IE": [], "OV": [], "IV": [], "bEdgeIDs": []}
        self._peel_backend: Opt[str] = None  # "cpp" or "python" after a peel
        self._adjacency_backend: Opt[str] = None  # edge numbering source, same values
        self.type: Opt[str] = None

        # If no inputs are provided, create a random Delaunay triangulation
        if connectivity is None and points is None:
            self._create_random_triangulation()

        # Default compute_adjacencies follows compute_layers so old callers see
        # identical behavior; layer sweep cannot run without adjacencies, so
        # force-enable when layers are requested.
        if compute_adjacencies is None:
            compute_adjacencies = compute_layers
        if compute_layers:
            compute_adjacencies = True

        # Initialize the mesh
        self._initialize_mesh(
            compute_layers=compute_layers,
            compute_adjacencies=compute_adjacencies,
            seed_boundary_kinds=seed_boundary_kinds,
            seed_ibtypes=seed_ibtypes,
            build_spatial_indices=build_spatial_indices,
            validate=validate,
        )
        del self._own_table
    
    def _create_random_triangulation( self ) -> None:
        """Create a random Delaunay triangulation for testing"""
        # Generate random points in a 10x10 domain
        points = np.random.rand( 20, 2 ) * 10
        # Create Delaunay triangulation
        tri = Delaunay( points )
        # Store points and connectivity
        self.points = np.column_stack( ( tri.points, np.zeros( tri.points.shape[0] ) ) )
        self.connectivity_list = tri.simplices
        self.grid_name = "Random Delaunay"

    def _initialize_mesh( self, compute_layers: bool = True, compute_adjacencies: bool = True, seed_boundary_kinds: Opt[List[str]] = None, seed_ibtypes: Opt[List[int]] = None, build_spatial_indices: bool = True, validate: bool = True ) -> None:
        """Initialize the mesh properties.

        Parameters:
            compute_layers: If False, skip layerization (default: True)
            compute_adjacencies: If False, skip adjacency dict construction (default: True).
                Cannot be False when ``compute_layers`` is True — caller is responsible
                for that consistency (enforced in ``__init__``).
            seed_boundary_kinds: Forwarded to ``_peel``; see ``__init__`` docs. (#129)
            seed_ibtypes: Forwarded to ``_peel``; see ``__init__`` docs. (#129)
            build_spatial_indices: If False, defer the spatial index build to the first spatial query (default: True). (#204, #366)
            validate: If False, skip adjacency validation (default: True). (#204)
        """
        if self.points is not None and self.connectivity_list is not None:
            self.n_verts = self.points.shape[0]
            self.n_elems = self.connectivity_list.shape[0]

            # Ensure points have z-coordinate
            if self.points.shape[1] == 2:
                self.points = np.column_stack( ( self.points, np.zeros( self.n_verts ) ) )

            # One form for triangles in a 4-column table, then counter-clockwise order
            self._pad_triangles()
            self._ensure_ccw_orientation()

            # Set element type (triangular, quadrilateral, or mixed-element)
            tri_elems, quad_elems = self._elem_type()
            if len(quad_elems) == 0:
                self.type = "Triangular"
            elif len(tri_elems) == 0:
                self.type = "Quadrilateral"
            else:
                self.type = "Mixed-Element"

            self._init_adjacency_and_layers(
                compute_adjacencies, compute_layers, validate,
                seed_boundary_kinds, seed_ibtypes)

            # Spatial indices, unless caller opts out (#204): built when first used
            if build_spatial_indices:
                self._defer_spatial_indices()

    def _init_adjacency_and_layers(self, compute_adjacencies: bool, compute_layers: bool,
                                   validate: bool, seed_boundary_kinds: Opt[List[str]],
                                   seed_ibtypes: Opt[List[int]]) -> None:
        """Adjacency and layer steps of ``_initialize_mesh``."""
        if compute_adjacencies:
            self._build_adjacencies( validate=validate )
        if compute_layers:
            # The tables are new here, so the peel can use the edges of each vertex too.
            self._vert_edges = self.adjacencies["Vert2Edge"].arrays()
            try:
                self._peel(
                    seed_boundary_kinds=seed_boundary_kinds,
                    seed_ibtypes=seed_ibtypes,
                )
            finally:
                del self._vert_edges

    def _writable_table(self) -> np.ndarray:
        """The element table to change rows of: a copy, unless the constructor owns the array."""
        if not self.__dict__.get("_own_table"):
            self.connectivity_list = np.array(self.connectivity_list)
            if "_own_table" in self.__dict__:
                self._own_table = True
        return self.connectivity_list

    def _pad_triangles(self) -> None:
        """Store every triangle of a 4-column table as ``[a, b, c, a]``; deleted elements stay as they are."""
        if self.connectivity_list.ndim != 2 or self.connectivity_list.shape[1] != 4:
            return
        for s in range(0, len(self.connectivity_list), _BLOCK):
            ids, rows = pad_rows(self.connectivity_list[s:s + _BLOCK])
            if ids.size:
                self._writable_table()[s + ids] = rows

    def _ensure_ccw_orientation( self ) -> None:
        """Turn clockwise elements, and warn once about elements at a pole.

        A triangle padded as ``[a, b, c, a]`` becomes ``[a, c, b, a]``; a quad
        keeps its first corner and runs the other way.
        """
        # In pieces, so the corner coordinates of a large mesh are never all in memory.
        wide: list = []
        cw_elements = np.concatenate([
            s + np.flatnonzero(self._signed_area(np.arange(s, min(s + _BLOCK, self.n_elems)), wide) < 0)
            for s in range(0, max(self.n_elems, 1), _BLOCK)])
        if cw_elements.size:
            table = self._writable_table()
            rows = table[cw_elements]
            if table.shape[1] == 3:
                table[cw_elements] = rows[:, [0, 2, 1]]
            else:
                turned = rows[:, [0, 3, 2, 1]]
                tri = rows[:, 3] == rows[:, 0]
                turned[tri] = rows[tri][:, [0, 2, 1, 0]]
                table[cw_elements] = turned
        self._find_pole_elements(np.concatenate(wide) if wide else np.empty(0, dtype=np.intp))
        if self._pole_ids.size:
            _date_line.warn_pole(self._pole_ids)

    def _find_pole_elements(self, wide=None) -> np.ndarray:
        """Ids of elements that enclose a pole or are wide and touch it, found once like ``_on_date_line``."""
        if self.__dict__.get("_pole_ids") is None:
            self._pole_ids = _date_line.pole_rows(self.points, self.connectivity_list, self._on_date_line, wide)
        return self._pole_ids

    def _on_globe(self) -> bool:
        """True when elements cross the date line or lie at a pole."""
        return self._on_date_line() or bool(self._find_pole_elements().size)

    def signed_area( self, elem_ids: Opt[Union[int, List[int], np.ndarray]] = None ) -> np.ndarray:
        """
        Calculate the signed area of elements (float64 shoelace formula).

        Numeric contract (#217):
            - **Signed:** positive for counter-clockwise (CCW) vertex order,
              negative for clockwise; use ``abs(signed_area(...))`` for
              unsigned area. The constructor runs ``_ensure_ccw_orientation``,
              so a constructed mesh's areas are positive — the sign is
              meaningful only for hand-built connectivity rows.
            - **Includes the 1/2 factor** (true geometric area, not 2*area).
            - **float64 summation:** for a *near*-degenerate (nearly collinear)
              element the numpy shoelace sum returns a tiny non-zero float from
              rounding, **not** exactly ``0.0``. Exactly ``0.0`` occurs only
              when the terms cancel exactly (e.g. exactly-collinear,
              exactly-representable coords). A caller using an exact
              ``== 0.0`` zero-area test must account for this (prefer a
              tolerance for robustness).

        Parameters:
            elem_ids: Indices of elements to evaluate.
                If None, all elements are evaluated.

        Returns:
            np.ndarray of signed areas (one per element).
        """
        if elem_ids is None:
            elem_ids = np.arange( self.n_elems )
        if np.isscalar( elem_ids ):
            elem_ids = np.array( [elem_ids] )
        return self._signed_area(np.asarray(elem_ids, dtype=np.intp))

    def _signed_area(self, elem_ids: np.ndarray, wide: Opt[list] = None) -> np.ndarray:
        """``signed_area``; ids of elements wider than half the globe are appended to ``wide``."""
        if self.connectivity_list.shape[1] == 3:
            # Pure triangular mesh. In blocks, so that the corners of a large mesh
            # are not all held at once.
            areas = np.empty(len(elem_ids))
            px, py = self.points[:, 0], self.points[:, 1]
            if len(elem_ids) > len(px):
                px, py = px.copy(), py.copy()  # contiguous: faster to index
            for i in range(0, len(elem_ids), _AREA_BLOCK):
                a, b, c = self.connectivity_list[elem_ids[i:i + _AREA_BLOCK]].T
                xa, xb, xc = px[a], px[b], px[c]
                ya, yb, yc = py[a], py[b], py[c]
                span = np.maximum(np.maximum(xa, xb), xc) - np.minimum(np.minimum(xa, xb), xc)
                if (far := np.flatnonzero(span > _date_line.POLE_SPAN)).size:
                    if wide is not None:
                        wide.append(elem_ids[i + far])
                    xa, xb, xc = self._corner_xy(np.column_stack([a, b, c]))[:, :, 0].T
                areas[i:i + _AREA_BLOCK] = 0.5 * (
                    xa * (yb - yc) + xb * (yc - ya) + xc * (ya - yb))
            return areas

        # 4-column connectivity: separate padded triangles from quads
        rows = self.connectivity_list[elem_ids]               # (n, 4)
        if wide is not None:
            wide.append(elem_ids[_date_line.wide_rows(self.points, rows)])
        tri_mask = (
            (rows[:, 0] == rows[:, 1])
            | (rows[:, 1] == rows[:, 2])
            | (rows[:, 2] == rows[:, 3])
            | (rows[:, 3] == rows[:, 0])
            | (rows[:, 0] == rows[:, 2])
            | (rows[:, 1] == rows[:, 3])
        )
        areas = np.zeros(len(elem_ids))

        if tri_mask.any():
            verts = rows[tri_mask, :3]
            xy = self._corner_xy(verts)
            x, y = xy[:, :, 0], xy[:, :, 1]
            areas[tri_mask] = 0.5 * (
                x[:, 0] * (y[:, 1] - y[:, 2])
                + x[:, 1] * (y[:, 2] - y[:, 0])
                + x[:, 2] * (y[:, 0] - y[:, 1])
            )

        quad_mask = ~tri_mask
        if quad_mask.any():
            verts = rows[quad_mask]
            xy = self._corner_xy(verts)
            x, y = xy[:, :, 0], xy[:, :, 1]
            areas[quad_mask] = 0.5 * (
                x[:, 0] * (y[:, 1] - y[:, 3])
                + x[:, 1] * (y[:, 2] - y[:, 0])
                + x[:, 2] * (y[:, 3] - y[:, 1])
                + x[:, 3] * (y[:, 0] - y[:, 2])
            )

        return areas
    
    def _on_date_line(self, sample=None) -> bool:
        """True when elements of this mesh cross the date line; decided once, again with the spatial indices.

        ``sample``: vertex-id rows of some elements that could, to decide without a search for them.
        """
        if self.__dict__.get("_date_line") is None:
            self._date_line = bool(self.__dict__.get("_cut_at_date_line")) or _date_line.mesh_crosses(
                self.points, self.connectivity_list, sample if np.shape(sample)[1:] in ((3,), (4,)) else None)
        return self._date_line

    def _corner_xy(self, rows: np.ndarray) -> np.ndarray:
        """Plane corners of vertex-id rows; rows that cross the date line are unwrapped."""
        return _date_line.corner_xy(self.points, rows, self._on_date_line)

    def _refuse_date_line(self, what: str) -> None:
        """Raise when an element crosses the date line or lies at a pole; ``what`` works on raw x and y."""
        n = 0
        if self._on_date_line():
            x, y = self.points[:, 0], self.points[:, 1]
            conn = live_connectivity(self.connectivity_list)
            n = int(_date_line.crosses(x[conn], y[conn]).sum())
        _date_line.refuse(what, n, 0 if n else self._find_pole_elements().size)

    def _elem_type( self, elem_ids: Opt[Union[int, List[int], np.ndarray]] = None 
                  ) -> Tuple[np.ndarray, np.ndarray]:
        """
        Identify triangular and quadrilateral elements.
        
        Parameters:
            elem_ids: Indices of elements to check.
                If None, all elements are checked.
        
        Returns:
            Tuple of (tri_elems, quad_elems) arrays of element indices
        """
        # Convert to numpy array if not already
        elem_ids = np.arange( self.n_elems ) if elem_ids is None else np.array( elem_ids )
        
        if self.connectivity_list.shape[1] == 3:
            # All triangular elements
            return elem_ids, np.array( [] )
        
        # Detect padded triangles in a 4-column connectivity table by
        # looking for any repeated vertex within the row. Vertex id ``0`` is a
        # *valid* vertex in this Python (0-indexed) port — the original code
        # treated ``vertices[3] == 0`` as a sentinel, which silently demoted
        # any quad whose 4th vertex happened to be 0 (B3).
        rows = self.connectivity_list[elem_ids]
        # A triangle padded into a quad row will have at least one repeated
        # vertex (typically ``v3 == v0`` or ``v3 == v2``).
        tri_mask = (
            (rows[:, 0] == rows[:, 1])
            | (rows[:, 1] == rows[:, 2])
            | (rows[:, 2] == rows[:, 3])
            | (rows[:, 3] == rows[:, 0])
            | (rows[:, 0] == rows[:, 2])
            | (rows[:, 1] == rows[:, 3])
        )

        tri_elems = elem_ids[tri_mask]
        quad_elems = elem_ids[~tri_mask]

        return tri_elems, quad_elems
    
    def _build_adjacencies( self, validate: bool = True ) -> None:
        """Build adjacency lists for the mesh (vectorized)."""
        from .mesh_topology import EdgeMap

        tri_elems, quad_elems = self._elem_type()
        if len(quad_elems) == 0:
            self.type = "Triangular"
        elif len(tri_elems) == 0:
            self.type = "Quadrilateral"
        else:
            self.type = "Mixed-Element"
        if len(tri_elems):
            self._pad_triangles()  # one padding rule everywhere, also after an edit of the table by hand

        conn = self.connectivity_list
        n_verts = self.n_verts
        tables = self._cpp_tables(conn, n_verts)
        self._adjacency_backend = "python" if tables is None else "cpp"
        if tables is None:
            tables = self._numpy_tables(conn, n_verts)
        self.n_edges = len(tables["Edge2Vert"])
        self.adjacencies = {
            "Elem2Vert": conn,
            "Edge2Vert": tables["Edge2Vert"],
            "EdgeMap": EdgeMap._from_arrays(*tables["EdgeMap"]),
            "Elem2Edge": tables["Elem2Edge"].astype(int, copy=False),  # -1 = padded slot (#343)
            "Vert2Edge": CompactSetDict.from_arrays(*tables["Vert2Edge"]),
            "Vert2Elem": CompactSetDict.from_arrays(*tables["Vert2Elem"]),
            "Edge2Elem": tables["Edge2Elem"].astype(int, copy=False),
        }
        if validate:
            self._validate_adjacencies()

    @staticmethod
    def _cpp_tables(conn: np.ndarray, n_verts: int) -> Opt[Dict[str, Any]]:
        """The tables of ``_numpy_tables`` from the C++ backend, or None.

        None means that C++ is not the selected backend (``chilmesh.backend_info()``,
        ``CHILMESH_BACKEND``), that the installed ``chilmesh_cpp`` has no
        ``edge_tables``, or that a vertex id is not below ``n_verts``.
        """
        from . import backend_info
        if backend_info()["selected"] != "cpp":
            return None
        from .backends import cpp_backend
        return cpp_backend.edge_tables(conn, n_verts)

    @staticmethod
    def _numpy_tables(conn: np.ndarray, n_verts: int) -> Dict[str, Any]:
        """Edge and vertex tables of ``conn``, with edges numbered as the sides first meet them.

        Arrays are dropped early: they set the peak memory.
        """
        n_elems, n_cols = conn.shape
        # Element sides in element-major, slot-minor order. A negative id or two
        # equal ids is not a side.
        v0 = smallest_int(conn.ravel())
        v1 = smallest_int(np.roll(conn, -1, axis=1).ravel())
        valid = (v0 >= 0) & (v1 >= 0) & (v0 != v1)
        used = None if valid.all() else np.flatnonzero(valid)  # None: every slot is a side
        if used is not None:
            v0, v1 = v0[used], v1[used]
        del valid
        lo, hi = np.minimum(v0, v1), np.maximum(v0, v1)
        del v0, v1
        n_sides = len(lo)

        # Sort the sides by (lo, hi); equal pairs are one edge and keep their order.
        order = group_order(hi, n_verts)[1]
        order = order[group_order(lo[order], n_verts)[1]]
        starts = np.ones(n_sides, dtype=bool)
        a = lo[order]
        same = a[1:] == a[:-1]
        a = hi[order]
        same &= a[1:] == a[:-1]
        np.logical_not(same, out=starts[1:])
        del a, same
        first = order[starts]  # first side of each edge
        is_first = np.zeros(n_sides, dtype=bool)
        is_first[first] = True
        edge2vert = np.column_stack([lo[is_first], hi[is_first]]).astype(np.int64)
        # The edges in (lo, hi) order, and the edge of each side.
        edge_id = (np.cumsum(is_first) - 1)[first]
        del is_first, first, lo, hi
        n_edges = len(edge2vert)
        inverse = np.empty(n_sides, dtype=int)
        inverse[order] = np.repeat(edge_id, np.diff(np.append(np.flatnonzero(starts), n_sides)))
        del order, starts, edge_id

        if used is None:
            elem2edge = inverse.reshape(n_elems, n_cols)
        else:
            elem2edge = np.full((n_elems, n_cols), -1, dtype=int)
            elem2edge.ravel()[used] = inverse

        # First element of each edge, then the last other one. A later write wins.
        edge2elem = np.full((n_edges, 2), -1, dtype=int)
        elem = smallest_int(np.arange(n_elems))
        elem = np.repeat(elem, n_cols) if used is None else elem[used // n_cols]
        edge2elem[inverse[::-1], 0] = elem[::-1]
        other = np.flatnonzero(edge2elem[inverse, 0] != elem)
        edge2elem[inverse[other], 1] = elem[other]
        del inverse, elem, other, used

        ptr, ids = group_order(edge2vert[:, 0], n_verts)
        edge_map = ptr, smallest_int(edge2vert[ids, 1]), ids
        ends = np.concatenate([smallest_int(edge2vert[:, 0]), smallest_int(edge2vert[:, 1])])
        ptr, ids = group_order(ends, n_verts)
        del ends
        ids %= max(n_edges, 1)
        vert2edge = ptr, ids
        flat_v = conn.ravel()
        if flat_v.min(initial=0) >= 0:
            vert2elem = group_order(flat_v, n_verts, width=n_cols)
        else:
            place = np.flatnonzero(flat_v >= 0)
            ptr, ids = group_order(flat_v[place], n_verts)
            vert2elem = ptr, smallest_int(place[ids] // n_cols)
        return {"Edge2Vert": edge2vert, "Elem2Edge": elem2edge, "Edge2Elem": edge2elem,
                "EdgeMap": edge_map, "Vert2Edge": vert2edge, "Vert2Elem": vert2elem}

    def _validate_adjacencies(self) -> None:
        """
        Validate adjacency structure invariants.

        Checks:
        - All vertices have entries in Vert2Edge and Vert2Elem
        - All edge IDs are valid [0, n_edges)
        - All element IDs are valid [0, n_elems)
        - Vert2Edge and Vert2Elem are dicts with set values
        - Edge ordering consistency (edges stored in canonical form)

        Raises:
            AssertionError: If any invariant is violated
        """
        v2e = self.adjacencies['Vert2Edge']
        v2m = self.adjacencies['Vert2Elem']
        edges_of, elems_of = row_reader(v2e), row_reader(v2m)
        e2v = self.adjacencies['Edge2Vert']

        # Check: All vertices have entries
        assert len(v2e) == self.n_verts, f"Vert2Edge has {len(v2e)} entries, expected {self.n_verts}"
        assert len(v2m) == self.n_verts, f"Vert2Elem has {len(v2m)} entries, expected {self.n_verts}"

        # Whole-array checks first. Only a table that fails, or rows that were read
        # or edited as sets, need the row-by-row checks (and their exact messages).
        edge_rows = elem_rows = range(self.n_verts)
        if isinstance(v2e, CompactSetDict) and v2e.is_compact:
            verts, edges = v2e.flat()
            if not len(edges) or (edges.min() >= 0 and edges.max() < self.n_edges
                                  and (e2v[edges] == verts[:, None]).any(axis=1).all()):
                edge_rows = v2e.built_keys()
        if isinstance(v2m, CompactSetDict) and v2m.is_compact:
            _, elems = v2m.flat()
            if not len(elems) or (elems.min() >= 0 and elems.max() < self.n_elems):
                elem_rows = v2m.built_keys()

        # Check: Vert2Edge structure
        for vert_id in edge_rows:
            assert vert_id in v2e, f"Vertex {vert_id} missing from Vert2Edge"
            row = edges_of(vert_id)
            assert isinstance(row, set), f"Vert2Edge[{vert_id}] is not a set"
            for edge_id in row:
                assert 0 <= edge_id < self.n_edges, f"Invalid edge ID {edge_id} in Vert2Edge[{vert_id}]"
                # Verify vertex is endpoint of edge
                v1, v2 = e2v[edge_id]
                assert vert_id in [v1, v2], f"Vertex {vert_id} not endpoint of edge {edge_id}"

        # Check: Vert2Elem structure
        for vert_id in elem_rows:
            assert vert_id in v2m, f"Vertex {vert_id} missing from Vert2Elem"
            row = elems_of(vert_id)
            assert isinstance(row, set), f"Vert2Elem[{vert_id}] is not a set"
            for elem_id in row:
                assert 0 <= elem_id < self.n_elems, f"Invalid element ID {elem_id} in Vert2Elem[{vert_id}]"

    def boundary_edges( self ) -> np.ndarray:
        """
        Identify boundary edges of the mesh.

        Returns:
            Indices of boundary edges
        """
        if "Edge2Elem" in self.adjacencies:
            # Fast path: adjacency structure already built
            edge2elem = self.adjacencies["Edge2Elem"]
            boundary_mask = (edge2elem[:, 1] == -1)
            return np.where(boundary_mask)[0]

        # Fallback for meshes constructed with compute_layers=False:
        # count edge occurrences; boundary edges appear exactly once.
        edge_count: dict[tuple, int] = {}
        edge_list: list[tuple] = []
        for row in self.connectivity_list:
            verts = list(row[:3]) if (len(row) == 4 and row[3] == row[0]) else list(row)
            for i in range(len(verts)):
                a, b = int(verts[i]), int(verts[(i + 1) % len(verts)])
                key = (min(a, b), max(a, b))
                if key not in edge_count:
                    edge_list.append(key)
                edge_count[key] = edge_count.get(key, 0) + 1
        return np.array([i for i, key in enumerate(edge_list) if edge_count[key] == 1], dtype=int)

    def boundary_node_indices( self ) -> np.ndarray:
        """
        Return the indices of all boundary vertices.

        Returns:
            Sorted array of vertex indices that lie on at least one boundary edge.
        """
        edge_verts = self.edge2vert(self.boundary_edges())
        return np.unique(edge_verts.flatten())
    
    def edge2vert( self, edge_ids: Opt[Union[int, List[int], np.ndarray]] = None ) -> np.ndarray:
        """
        Get vertices that define specified edges.
        
        Parameters:
            edge_ids: Indices of edges to query.
                If None, all edges are queried.
        
        Returns:
            Array of vertex indices for each edge
        """
        if edge_ids is None:
            edge_ids = np.arange( self.n_edges )
        
        if np.isscalar( edge_ids ):
            edge_ids = [edge_ids]
        
        return self.adjacencies["Edge2Vert"][edge_ids]
    
    def elem2edge( self, elem_ids: Opt[Union[int, List[int], np.ndarray]] = None ) -> np.ndarray:
        """
        Get edges that define specified elements.
        
        Parameters:
            elem_ids: Indices of elements to query.
                If None, all elements are queried.
        
        Returns:
            Array of edge indices for each element. A slot without an edge
            (the padded fourth slot of a triangle in a mixed mesh) holds -1.
        """
        if elem_ids is None:
            elem_ids = np.arange( self.n_elems )
        
        if np.isscalar( elem_ids ):
            elem_ids = [elem_ids]
        
        return self.adjacencies["Elem2Edge"][elem_ids]
    
    def edge2elem( self, edge_ids: Opt[Union[int, List[int], np.ndarray]] = None ) -> np.ndarray:
        """
        Get elements adjacent to specified edges.
        
        Parameters:
            edge_ids: Indices of edges to query.
                If None, all edges are queried.
        
        Returns:
            Array of element indices for each edge
        """
        if edge_ids is None:
            edge_ids = np.arange( self.n_edges )
        
        if np.isscalar( edge_ids ):
            edge_ids = [edge_ids]
        
        return self.adjacencies["Edge2Elem"][edge_ids]

    def get_vertex_edges(self, vert_id: int) -> Set[int]:
        """
        Get all edges incident to a vertex.

        Returns a set of edge IDs where the vertex appears as an endpoint.
        For an isolated vertex (degree 0), returns empty set.

        Parameters:
            vert_id: Vertex index [0, n_verts)

        Returns:
            Set of edge IDs incident to this vertex

        Raises:
            ValueError: If vert_id is out of range

        Complexity:
            Time: O(k) where k=degree
            Space: O(k) for returned set

        Example:
            >>> edges = mesh.get_vertex_edges(5)
            >>> for edge_id in edges:
            ...     v1, v2 = mesh.edge2vert(edge_id)
        """
        if not 0 <= vert_id < self.n_verts:
            raise ValueError(f"Vertex {vert_id} out of range [0, {self.n_verts})")
        return set(row_reader(self.adjacencies['Vert2Edge'])(vert_id))

    def get_vertex_elements(self, vert_id: int) -> Set[int]:
        """
        Get all elements incident to a vertex.

        Returns a set of element IDs that contain this vertex.
        For an isolated vertex (degree 0), returns empty set.

        Parameters:
            vert_id: Vertex index [0, n_verts)

        Returns:
            Set of element IDs incident to this vertex

        Raises:
            ValueError: If vert_id is out of range

        Complexity:
            Time: O(k) where k=degree
            Space: O(k) for returned set

        Example:
            >>> elems = mesh.get_vertex_elements(5)
            >>> for elem_id in elems:
            ...     verts = mesh.connectivity_list[elem_id]
        """
        if not 0 <= vert_id < self.n_verts:
            raise ValueError(f"Vertex {vert_id} out of range [0, {self.n_verts})")
        return set(row_reader(self.adjacencies['Vert2Elem'])(vert_id))

    def ccw_edges_around_vert(self, vert_id: int) -> List[int]:
        """
        Return the edge IDs incident to ``vert_id`` in counterclockwise order.

        Order is the geometric one in the XY plane: each incident edge is parameterised
        by ``atan2(dy, dx)`` from ``vert_id`` to its other endpoint, then sorted ascending
        (CCW from the positive x-axis). For a vertex with no incident edges this returns
        an empty list. Stable across runs given the same mesh (ties broken by edge ID).

        Parameters:
            vert_id: Vertex index [0, n_verts)

        Returns:
            List of edge IDs in CCW order around the vertex.

        Raises:
            ValueError: If vert_id is out of range
            RuntimeError: If adjacencies were not built (initialise with
                ``compute_adjacencies=True`` or ``compute_layers=True``)

        Complexity:
            Time: O(k log k) where k = degree of the vertex
            Space: O(k)

        Example:
            >>> # Walk neighbors of vertex 5 in CCW order
            >>> for edge_id in mesh.ccw_edges_around_vert(5):
            ...     v0, v1 = mesh.edge2vert(edge_id)
            ...     other = v1 if v0 == 5 else v0
        """
        if not 0 <= vert_id < self.n_verts:
            raise ValueError(f"Vertex {vert_id} out of range [0, {self.n_verts})")
        if "Vert2Edge" not in self.adjacencies or "Edge2Vert" not in self.adjacencies:
            raise RuntimeError(
                "Adjacencies not built. Re-initialise with compute_adjacencies=True "
                "(or compute_layers=True)."
            )

        edge_ids = list(row_reader(self.adjacencies["Vert2Edge"])(vert_id))
        if not edge_ids:
            return []

        edge2vert = self.adjacencies["Edge2Vert"]
        endpoints = edge2vert[edge_ids]
        # Pick the "other" endpoint per edge in one vectorised step.
        other = np.where(endpoints[:, 0] == vert_id, endpoints[:, 1], endpoints[:, 0])
        ends = self._corner_xy(np.column_stack([np.full(len(other), vert_id), other]))
        deltas = ends[:, 1] - ends[:, 0]
        angles = np.arctan2(deltas[:, 1], deltas[:, 0])
        order = np.lexsort((np.asarray(edge_ids), angles))
        return [int(edge_ids[i]) for i in order]

    def rebuild_adjacencies(self, rebuild_spatial_indices: bool = True) -> None:
        """Force a full rebuild of the adjacency cache from current connectivity.

        Use after a mid-sweep mutation of ``connectivity_list`` (or ``points``)
        where the cached adjacency dicts (``Edge2Vert``, ``Edge2Elem``,
        ``Vert2Edge``, ``Vert2Elem``, ``Elem2Edge``, ``EdgeMap``) are now stale.
        This is the public, non-private alternative to constructing a fresh
        ``CHILmesh(connectivity, points)`` and is the supported entry point for
        downstream consumers that mutate topology between adjacency queries.

        Parameters:
            rebuild_spatial_indices: When True (default), also rebuild the
                vertex / centroid KD-trees, which become stale when ``points``
                or ``connectivity_list`` change. Set False if only adjacency
                metadata changed without geometry shifts.

        Notes:
            - Does NOT recompute layerization layers. If the topology
              change altered the peel structure, also call ``_peel()``
              or invalidate layers separately.
            - Preserves ``grid_name``, ``type``, and other metadata.
        """
        self._build_adjacencies()
        if rebuild_spatial_indices:
            self._build_spatial_indices()

    def invalidate_adjacencies(self) -> None:
        """Drop the cached adjacency dicts.

        Clears ``self.adjacencies`` so that subsequent adjacency-dependent
        accesses raise rather than return stale data. Call ``rebuild_adjacencies()``
        before any further adjacency queries. Spatial indices and layer caches
        are left untouched; spatial indices refresh automatically on the next
        spatial query after a mesh edit.
        """
        self.adjacencies = {}
        self.n_edges = 0

    def _build_spatial_indices(self) -> None:
        """Build KD-trees for fast spatial queries on vertices and element centroids.

        Also drops the cached centroids and the reach structure used by
        ``find_element`` so they are recomputed from the current mesh (#366).
        """
        self._date_line = self._pole_ids = None  # decided anew for the current mesh
        self._on_date_line()
        self._vertex_tree = cKDTree(self.points[:, :2])
        self._centroid_tree = cKDTree(self._get_centroids())
        self._centroids_cache = None      # `centroids` recomputes on next access
        self._reach_index = None          # built on the first find_element fallback query
        self._spatial_dirty = False
        self._spatial_deferred = False

    def _defer_spatial_indices(self) -> None:
        """Let the first use build the KD-trees; refuse now what the build would refuse."""
        if not np.isfinite(self.points[:, :2]).all():
            raise ValueError("data must be finite, check for nan or inf values")
        for name in ("_vertex_tree", "_centroid_tree"):
            self.__dict__.pop(name, None)
        self._centroids_cache = None
        self._reach_index = None
        self._spatial_dirty = False
        self._spatial_deferred = True

    def __getattr__(self, name: str) -> Any:
        # Called only for a missing attribute: a deferred KD-tree is built on first use.
        if name in ("_vertex_tree", "_centroid_tree") and self.__dict__.get("_spatial_deferred"):
            self._build_spatial_indices()
            return self.__dict__[name]
        return object.__getattribute__(self, name)  # raises the original error, also one from inside a property

    def _live_centroids(self) -> tuple:
        """Centroid KD-tree without deleted elements, and its element ids (None = all)."""
        tree = self._centroid_tree
        cached = getattr(self, '_live_tree', None)
        if cached is None or cached[0] is not tree:
            keep = live_mask(self.connectivity_list)
            if keep.all():
                cached = (tree, tree, None)
            else:
                ids = np.flatnonzero(keep)
                cached = (tree, cKDTree(np.asarray(tree.data)[ids]), ids)
            self._live_tree = cached
        return cached[1:]

    def _invalidate_spatial_indices(self) -> None:
        """Mark the KD-trees and cached centroids stale; the next spatial query rebuilds them."""
        self._spatial_dirty = True
        self._centroids_cache = None
        self._reach_index = None

    def _ensure_spatial_indices(self) -> None:
        """Build or rebuild the KD-trees when missing, invalidated, or sized for another mesh."""
        ct = getattr(self, '_centroid_tree', None)
        vt = getattr(self, '_vertex_tree', None)
        if (getattr(self, '_spatial_dirty', False) or ct is None or vt is None
                or ct.n != self.connectivity_list.shape[0]
                or vt.n != self.points.shape[0]):
            self._build_spatial_indices()

    def _get_centroids(self) -> np.ndarray:
        """Compute element centroids (mean of vertex coordinates).

        Vectorized over all elements. For padded triangles (``[v0,v1,v2,v0]``)
        the repeated column is included in the mean — exactly matching the
        prior per-element loop (bit-identical) — so layer / layerization behaviour
        is unchanged.
        """
        n_cols = self.connectivity_list.shape[1]
        mean = self._corner_xy(self.connectivity_list[:, :n_cols]).mean(axis=1)
        if _date_line.may_cross(self.points[:, 0]) and self._on_date_line():  # an unwrapped element can end up past the last longitude
            mean[mean[:, 0] > self.points[:, 0].max(), 0] -= 360
        return mean

    @property
    def centroids(self) -> np.ndarray:
        """Get element centroids (lazy computation, recomputed after mesh edits)."""
        c = getattr(self, '_centroids_cache', None)
        if c is None or c.shape[0] != self.connectivity_list.shape[0]:
            c = self._centroids_cache = self._get_centroids()
        return c

    def _point_in_triangle(self, point: np.ndarray, v0: np.ndarray, v1: np.ndarray, v2: np.ndarray) -> bool:
        """Check if point is inside triangle using barycentric coordinates.

        A triangle whose twice-signed-area is within ``1e-12`` of ``(longest
        edge)^2`` (a sliver, a zero-size row, or NaN coordinates) contains
        nothing. The test is relative, so it does not depend on the units of the
        coordinates (#365).
        """
        e1x, e1y = v0[0] - v2[0], v0[1] - v2[1]
        e2x, e2y = v1[0] - v2[0], v1[1] - v2[1]
        denom = e1x * e2y - e2x * e1y                      # 2 * signed area
        scale = max(e1x * e1x + e1y * e1y, e2x * e2x + e2y * e2y,
                    (e1x - e2x) ** 2 + (e1y - e2y) ** 2)   # longest edge squared
        if not abs(denom) > _DEGENERATE_TOL * scale:       # also catches 0 and NaN
            return False
        px, py = point[0] - v2[0], point[1] - v2[1]
        a = (e2y * px - e2x * py) / denom
        b = (e1x * py - e1y * px) / denom
        c = 1 - a - b
        return a >= -_BARY_TOL and b >= -_BARY_TOL and c >= -_BARY_TOL

    def _point_in_quad(self, point: np.ndarray, v0: np.ndarray, v1: np.ndarray, v2: np.ndarray, v3: np.ndarray) -> bool:
        """Check if point is inside quad by checking two triangles.

        The quad is split along v0-v2. When v1 or v3 is a reflex corner that
        diagonal lies outside the quad, so the split is along v1-v3 instead (#374).
        """
        def side(a, b, p):
            return (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0])

        if (side(v0, v2, v1) * side(v0, v2, v3) > 0
                and side(v1, v3, v0) * side(v1, v3, v2) < 0):
            return (self._point_in_triangle(point, v1, v2, v3) or
                    self._point_in_triangle(point, v1, v3, v0))
        return (self._point_in_triangle(point, v0, v1, v2) or
                self._point_in_triangle(point, v0, v2, v3))

    def _point_in_element(self, point: np.ndarray, elem_id: int) -> bool:
        """Check if point is inside element (handles tri and quad)."""
        elem = self.connectivity_list[elem_id]
        verts = self.points[elem, :2]
        if verts[:, 0].max() - verts[:, 0].min() > _date_line.MIN_SPAN:
            raw, verts = verts, self._corner_xy(elem)
            if not np.array_equal(raw, verts):
                point = min(_date_line.images(point), key=lambda p: abs(p[0] - verts[0, 0]))
        if elem.size == 3 or elem[3] == elem[0]:
            return self._point_in_triangle(point, verts[0], verts[1], verts[2])
        else:
            return self._point_in_quad(point, verts[0], verts[1], verts[2], verts[3])

    def _contains(self, point: np.ndarray, elem_id: int) -> bool:
        """``_point_in_element`` that skips deleted (all-zero) rows."""
        if np.all(self.connectivity_list[elem_id] == 0):
            return False
        return self._point_in_element(point, elem_id)

    def _build_reach_index(self):
        """Group elements by size for the exact fallback search of ``find_element`` (#365).

        The reach of an element is the largest distance from its stored centroid to
        one of its vertices; the centroid is a mean of the vertices, so every point
        of the element lies within that distance of the centroid. Elements with reach
        0 (tombstoned rows) are left out. The rest are grouped by
        ``floor(log4(reach / smallest reach))`` and each group gets its own
        centroid tree.
        """
        data = self._centroid_tree.data
        verts = self.points[self.connectivity_list, :2]
        delta = verts - data[:, None, :]
        if getattr(self, "_date_line", False):
            rows = _date_line.crosses(verts[:, :, 0], verts[:, :, 1])
            delta[rows, :, 0] -= 360 * np.round(delta[rows, :, 0] / 360)
        reach = np.sqrt((delta ** 2).sum(axis=2).max(axis=1))
        live = np.flatnonzero(reach > 0)
        levels = []
        if live.size:
            lev = np.floor(np.log(reach[live] / reach[live].min())
                           / np.log(_REACH_BIN_FACTOR)).astype(np.intp)
            for j in np.unique(lev):
                ids = live[lev == j]
                levels.append((cKDTree(data[ids]), ids, float(reach[ids].max())))
        cmax = float(np.abs(data).max()) if data.size else 0.0
        self._reach_index = (reach, levels, cmax)
        return self._reach_index

    def find_element(self, point: np.ndarray) -> int:
        """
        Find the element containing a point, in two passes.

        Pass 1 tests the 20 elements with the nearest centroids (KD-tree order) and
        returns the first that contains the point. If none does and the mesh has
        more than 20 elements, pass 2 searches exactly: every element whose reach
        (largest centroid-to-vertex distance) covers the point is tested, nearest
        centroid first. Pass 2 keeps large elements next to much smaller ones from
        being missed.

        Parameters:
            point: 2D coordinate [x, y]

        Returns:
            Element ID (``int``) of the containing element with the nearest centroid;
            boundary points count as inside. -1 when no element contains the point.

        Example:
            >>> elem_id = mesh.find_element(np.array([0.5, 0.5]))
        """
        self._ensure_spatial_indices()
        point = np.asarray(point)
        for p in _date_line.images(point) if getattr(self, "_date_line", False) else [point]:
            if (e := self._find_element_near(p)) >= 0:
                return e
        return -1

    def _find_element_near(self, point: np.ndarray) -> int:
        """The two passes of ``find_element`` for one copy of the point."""
        n = self._centroid_tree.n
        k = min(_FIND_ELEMENT_K, n)
        _, cand = self._centroid_tree.query(point, k=k)
        # k=1 returns a bare scalar (Python int or numpy int); normalise to 1-D.
        cand = np.atleast_1d(cand)
        for e in cand:
            if self._contains(point, e):
                return int(e)
        if k == n:
            return -1
        reach, levels, cmax = self._reach_index or self._build_reach_index()
        slack = 8 * np.spacing(max(cmax, float(np.abs(point[:2]).max())))
        hits = [ids[h] for tree, ids, rmax in levels
                if (h := tree.query_ball_point(point, rmax * (1 + _REACH_PAD) + slack))]
        if not hits:
            return -1
        ids = np.concatenate(hits)
        data = self._centroid_tree.data
        d = np.hypot(data[ids, 0] - point[0], data[ids, 1] - point[1])
        keep = d <= reach[ids] * (1 + _REACH_PAD) + slack
        ids, d = ids[keep], d[keep]
        tested = {int(e) for e in cand}
        for e in ids[np.lexsort((ids, d))]:                # nearest centroid first, then id
            if int(e) not in tested and self._contains(point, e):
                return int(e)
        return -1

    def find_elements_in_radius(self, point: np.ndarray, radius: float) -> np.ndarray:
        """
        Find all elements within radius of point.

        Parameters:
            point: 2D coordinate [x, y]
            radius: Search radius (must be >= 0)

        Returns:
            Array of element IDs within radius

        Example:
            >>> elems = mesh.find_elements_in_radius(np.array([0.5, 0.5]), radius=0.1)
        """
        if radius < 0:
            raise ValueError(f"radius must be >= 0, got {radius}")
        self._ensure_spatial_indices()
        point = np.asarray(point)
        tree, ids = self._live_centroids()
        if getattr(self, "_date_line", False):
            elem_ids = np.unique(np.concatenate(
                [np.array(tree.query_ball_point(p, radius), dtype=int) for p in _date_line.images(point)]))
        else:
            elem_ids = np.array(tree.query_ball_point(point, radius), dtype=int)
        return elem_ids if ids is None else ids[elem_ids]

    def _nearest(self, tree: cKDTree, point: np.ndarray, k: int):
        """Ids of the ``k`` nearest tree points; the distance runs across the date line when the mesh does."""
        if not getattr(self, "_date_line", False):
            return tree.query(point, k=k)[1]
        found = [tree.query(p, k=k) for p in _date_line.images(point)]
        d = np.concatenate([np.atleast_1d(f[0]) for f in found])
        ids = np.concatenate([np.atleast_1d(f[1]) for f in found])
        ids = ids[np.argsort(d, kind="stable")]
        ids = ids[np.sort(np.unique(ids, return_index=True)[1])][:k]
        return ids if k > 1 else int(ids[0])

    def nearest_vertices(self, point: np.ndarray, k: int = 1) -> np.ndarray:
        """
        Find k nearest vertices to point.

        Parameters:
            point: 2D coordinate [x, y]
            k: Number of nearest vertices to return

        Returns:
            Array of k nearest vertex IDs

        Example:
            >>> verts = mesh.nearest_vertices(np.array([0.5, 0.5]), k=3)
        """
        point = np.asarray(point)
        k = min(k, self.n_verts)
        if k <= 0:
            return np.array([], dtype=int)
        self._ensure_spatial_indices()
        vert_ids = self._nearest(self._vertex_tree, point, k)
        if k == 1:
            return np.array([vert_ids], dtype=int)
        return np.array(vert_ids, dtype=int)

    def nearest_elements(self, point: np.ndarray, k: int = 1) -> np.ndarray:
        """
        Find k nearest elements (by centroid) to point.

        Parameters:
            point: 2D coordinate [x, y]
            k: Number of nearest elements to return

        Returns:
            Array of k nearest element IDs

        Example:
            >>> elems = mesh.nearest_elements(np.array([0.5, 0.5]), k=5)
        """
        point = np.asarray(point)
        if min(k, self.n_elems) <= 0:
            return np.array([], dtype=int)
        self._ensure_spatial_indices()
        tree, ids = self._live_centroids()
        k = min(k, tree.n)
        if k <= 0:
            return np.array([], dtype=int)
        elem_ids = self._nearest(tree, point, k)
        elem_ids = np.atleast_1d(np.asarray(elem_ids, dtype=int))
        return elem_ids if ids is None else ids[elem_ids]

    def _resolve_seed_nodes(self, seed_boundary_kinds: Opt[List[str]], seed_ibtypes: Opt[List[int]]) -> Opt[np.ndarray]:
        """Return the union of node arrays from boundary segments matching the filter (#129).

        Falls back to ``None`` (use all boundary edges) with a warning when
        ``boundary_segments`` is empty. Raises ``ValueError`` when segments exist but
        none match the filter.
        """
        if not self.boundary_segments:
            warnings.warn(
                "seed_boundary_kinds/seed_ibtypes specified but boundary_segments is "
                "empty; falling back to all boundary edges.",
                UserWarning,
                stacklevel=4,
            )
            return None
        matching = [
            seg for seg in self.boundary_segments
            if (seed_boundary_kinds is None or seg.get("kind") in seed_boundary_kinds)
            and (seed_ibtypes is None or seg.get("ibtype") in seed_ibtypes)
        ]
        if not matching:
            available_kinds = sorted({s.get("kind") for s in self.boundary_segments})
            available_ibtypes = sorted(
                {s.get("ibtype") for s in self.boundary_segments},
                key=lambda x: (x is None, x if x is not None else 0),
            )
            raise ValueError(
                f"No boundary segments match seed_boundary_kinds={seed_boundary_kinds!r}, "
                f"seed_ibtypes={seed_ibtypes!r}. "
                f"Available kinds: {available_kinds}, ibtypes: {available_ibtypes}"
            )
        return np.unique(np.concatenate([seg["nodes"] for seg in matching]))

    def _edges_by_vertex(self) -> Tuple[np.ndarray, np.ndarray]:
        """Offsets and edge ids by vertex; a last row holds ends that are no vertex (-1)."""
        n = len(self.points)
        ends = self.adjacencies["Edge2Vert"].ravel()
        ptr, ids = group_order(np.where(ends < 0, n, ends), n + 1)
        ids //= 2
        return ptr, ids

    def _elem2edge_for_peel(self) -> Opt[np.ndarray]:
        """``Elem2Edge`` when it lists every edge under the elements of ``Edge2Elem``, else None.

        A caller can replace the tables. The peel finds the next frontier through this
        one, so a table that misses an edge would lose a part of a layer.
        """
        elem2edge = self.adjacencies.get("Elem2Edge")
        if self._vert_edges is not None:
            return elem2edge  # just built
        edge2elem = self.adjacencies["Edge2Elem"]
        n_edges = len(edge2elem)
        if elem2edge is None or elem2edge.shape != self.connectivity_list.shape or not n_edges:
            return None
        if elem2edge.max(initial=-1) >= n_edges or edge2elem[:, 0].min() < 0 or edge2elem.max() >= len(elem2edge):
            return None
        for k in (0, 1):
            edges = np.flatnonzero(edge2elem[:, k] >= 0)
            if not (elem2edge[edge2elem[edges, k]] == edges[:, None]).any(axis=1).all():
                return None
        return elem2edge

    def _peel_cpp(self) -> bool:
        """Run the layer peel on the C++ backend when it is selected.

        Returns ``True`` when ``self.layers`` and ``self.n_layers`` were filled, with the
        layers the Python peel gives (sorted int64 arrays). Returns ``False`` (caller runs
        the Python peel) when C++ is not selected, when the installed ``chilmesh_cpp`` has
        no ``peel_tables``, or when a caller replaced the adjacency tables with ones that
        do not fit together.
        """
        self._peel_backend = "python"
        from . import backend_info
        if "Edge2Vert" not in self.adjacencies or backend_info()["selected"] != "cpp":
            return False
        elem2edge = self._elem2edge_for_peel()
        if elem2edge is None:
            return False
        from .backends import cpp_backend
        ptr, ids = self._vert_edges or self._edges_by_vertex()
        layers = cpp_backend.peel_tables(
            self.connectivity_list, self.adjacencies["Edge2Vert"], elem2edge,
            self.adjacencies["Edge2Elem"], ptr[:len(self.points) + 1], ids[:ptr[len(self.points)]])
        if layers is None:
            return False
        self.layers = layers
        self.n_layers = len(layers["OE"])
        self._peel_backend = "cpp"
        return True

    def _peel(self, seed_boundary_kinds: Opt[List[str]] = None, seed_ibtypes: Opt[List[int]] = None,
              *, _progress=None, _tick=None) -> None:
        """
        Peel the mesh by iteratively peeling concentric layers inward.

        Peels the mesh into concentric layers (``OE``/``IE``/``OV``/``IV``).
        This approximates but is distinct from the geometric medial axis and
        from a topological skeleton (see issue #221).

        Faithful Python port of the MATLAB ``meshLayers`` function.  Each
        iteration of layer ``iL`` produces:

        - ``OV[iL]``: outer ring of vertices bounding the layer's outer side.
        - ``OE[iL]``: elements adjacent to the boundary edges of ``OV[iL]``.
        - ``IE[iL]``: active elements adjacent to ANY edge whose
          ``Edge2Vert`` entry references a vertex in ``OV[iL]``.
        - ``IV[iL]``: vertices of (``OE`` ∪ ``IE``) not in ``OV[iL]``.
        - ``bEdgeIDs[iL]``: boundary edges defining this layer's outer frontier.

        The vertex-adjacency definition of IE (broader than element-adjacency)
        guarantees the layer separation invariant: vertices from layer k cannot
        appear in any element of layer k+2 or beyond.

        Indexing: layers are 0-indexed; ``-1`` is the sentinel for consumed
        vertices/elements in the working copies of Edge2Vert/Edge2Elem.

        Parameters:
            seed_boundary_kinds: When not None, layer-0 seeds only from edges whose
                both vertices belong to boundary segments with matching ``kind``.
                ``None`` uses all boundary edges (default, MATLAB-parity). (#129)
            seed_ibtypes: When not None, layer-0 seeds only from edges whose both
                vertices belong to segments with matching IBTYPE. Combined with
                ``seed_boundary_kinds`` via intersection. (#129)
        """
        if _tick is None:
            # Private progress line (spec 008 FR-8..FR-14): re-enter once with a tick callback.
            with _track("Peeling layers", "layer", past="Peeled", _progress=_progress) as _t:
                return self._peel(seed_boundary_kinds, seed_ibtypes, _tick=_t.tick)
        self.layers = {"OE": [], "IE": [], "OV": [], "IV": [], "bEdgeIDs": []}
        self._peel_backend = "python"

        # Compute boundary-type seed node set for layer-0 filtering (#129).
        seed_nodes: Opt[np.ndarray] = None
        if seed_boundary_kinds is not None or seed_ibtypes is not None:
            seed_nodes = self._resolve_seed_nodes(seed_boundary_kinds, seed_ibtypes)
        elif self._peel_cpp():
            return

        edge2vert = self.adjacencies["Edge2Vert"]
        edge2elem = self.adjacencies["Edge2Elem"]
        elem2edge = self._elem2edge_for_peel()
        # Each layer reads only the rows next to its frontier, so the cost of the
        # whole peel follows the mesh size, not layers x mesh size. take() reads rows
        # faster than an index array does.
        n_edges = len(edge2vert)
        first_edge, order = self._vert_edges or self._edges_by_vertex()
        # The extra last slot reads -1, which marks "no element", as consumed.
        consumed = np.zeros(len(self.connectivity_list) + 1, dtype=bool)
        consumed[-1] = True
        vert_consumed = np.zeros(len(self.points) + 1, dtype=bool)
        vert_consumed[-1] = True
        is_ov = np.zeros(len(self.points) + 1, dtype=bool)

        iL = 0
        # Defensive termination guard (#203): a valid mesh cannot have more
        # layers than it has elements. If the peel ever exceeds this bound the
        # working set is not shrinking (malformed/non-manifold adjacency) — fail
        # loudly instead of spinning forever (the #155 hang class).
        max_layers = len(self.connectivity_list) + 1
        # Step 1 of layer 0: boundary edges
        iLbEdgeIDs = np.where(edge2elem[:, 1] == -1)[0] if (edge2elem >= 0).any() else np.empty(0, dtype=int)
        if seed_nodes is not None and len(iLbEdgeIDs) > 0:
            ev = edge2vert[iLbEdgeIDs]  # (n, 2)
            mask = np.isin(ev[:, 0], seed_nodes) & np.isin(ev[:, 1], seed_nodes)
            iLbEdgeIDs = iLbEdgeIDs[mask]
            if len(iLbEdgeIDs) == 0:
                raise ValueError(
                    "seed_boundary_kinds/seed_ibtypes matched segments but no "
                    "boundary edges have both vertices in the seed node set. "
                    "Check that segment nodes lie on actual boundary edges."
                )
        while len(iLbEdgeIDs) > 0:
            if iL > max_layers:
                raise RuntimeError(
                    f"_peel did not converge: exceeded max layer count "
                    f"({max_layers}). The layer peel is not shrinking the active "
                    f"element set, indicating a malformed or non-manifold mesh."
                )
            # Step 2: OV = vertices on boundary edges that no earlier layer took
            ov_raw = edge2vert.take(iLbEdgeIDs, axis=0).ravel()
            iLOV = _sorted_unique(ov_raw[~vert_consumed[ov_raw]])
            self.layers["OV"].append(iLOV)
            self.layers["bEdgeIDs"].append(iLbEdgeIDs)

            # Steps 3 and 4: OE = active elements adjacent to those boundary edges
            oe_raw = edge2elem.take(iLbEdgeIDs, axis=0).ravel()
            iLOE = _sorted_unique(oe_raw[~consumed[oe_raw]])
            self.layers["OE"].append(iLOE)
            consumed[iLOE] = True

            # Steps 5 to 7: IE = active elements adjacent to ANY edge that touches
            # an OV vertex (broader than just boundary edges)
            start = first_edge[iLOV]
            count = first_edge[iLOV + 1] - start
            shift = np.repeat(start - (np.cumsum(count) - count), count)
            ie_raw = edge2elem.take(order[shift + np.arange(len(shift))], axis=0).ravel()
            iLIE = _sorted_unique(ie_raw[~consumed[ie_raw]])
            self.layers["IE"].append(iLIE)
            consumed[iLIE] = True
            vert_consumed[iLOV] = True

            # Step 8: IV = vertices of (OE ∪ IE) connectivity, minus OV
            layer_elems = np.concatenate((iLOE, iLIE))
            lv = _sorted_unique(self.connectivity_list.take(layer_elems, axis=0))
            is_ov[iLOV] = True
            iLIV = lv[(lv >= 0) & ~is_ov[lv]]
            is_ov[iLOV] = False
            self.layers["IV"].append(iLIV)

            iL += 1
            _tick()

            # Step 1 of the next layer: edges with one active element left. Only
            # edges of consumed elements can have become one, except after layer 0,
            # when a seed filter can leave boundary edges behind.
            if elem2edge is None or (iL == 1 and seed_nodes is not None):
                near = np.arange(n_edges)
            else:
                near = elem2edge.take(layer_elems, axis=0).ravel()
                near = near[near >= 0]
            beside = edge2elem.take(near, axis=0)
            # -1 reads as consumed, so the flags differ when one element is left.
            iLbEdgeIDs = _sorted_unique(near[consumed[beside[:, 0]] != consumed[beside[:, 1]]])

        self.n_layers = iL

    def peel_layers(self, seed_boundary_kinds: Opt[List[str]] = None, seed_ibtypes: Opt[List[int]] = None,
                    *, _progress=None) -> dict:
        """Recompute the mesh's onion-peel layer decomposition (public entry).

        Iteratively peels boundary elements inward, recording each ring as a
        layer (a discrete level set of the graph-distance-to-boundary). This is
        the canonical public verb for the layer peel; the medial-axis
        ``skeletonize`` name is reserved for a distinct future operation.

        Returns
        -------
        dict
            ``self.layers`` after the peel.
        """
        self._peel(seed_boundary_kinds=seed_boundary_kinds, seed_ibtypes=seed_ibtypes,
                   _progress=_progress)
        return self.layers

    def get_layer( self, layer_idx: int ) -> Dict[str, np.ndarray]:
        """
        Get the components of a specific mesh layer.

        Parameters:
            layer_idx: Index of the layer to retrieve

        Returns:
            Dictionary with outer elements (OE), inner elements (IE),
            outer vertices (OV), and inner vertices (IV) of the layer. OV and
            IV are sorted by id, not in order around the ring; see
            :meth:`paths_on_outer_vertices` for that.
        """
        if self.n_layers == 0:
            raise RuntimeError(
                "Layers not computed. Re-initialise with compute_layers=True."
            )
        if layer_idx < 0 or layer_idx >= self.n_layers:
            raise ValueError( f"Layer index {layer_idx} out of range [0, {self.n_layers-1}]" )

        return {
            "OE": self.layers["OE"][layer_idx],
            "IE": self.layers["IE"][layer_idx],
            "OV": self.layers["OV"][layer_idx],
            "IV": self.layers["IV"][layer_idx],
            "bEdgeIDs": self.layers["bEdgeIDs"][layer_idx]
        }

    def paths_on_outer_vertices(self, layer_idx: int) -> List[np.ndarray]:
        """Ordered vertex paths along the outer boundary of a layer.

        Thin wrapper around :func:`chilmesh.layer_paths.paths_on_outer_vertices`.
        Returns the layer's outer-vertex subgraph as a sequence of closed
        walks covering every boundary edge, with junction-aware ordering
        used by downstream layer-based heuristics (Tri2Quad, etc.).
        """
        from .layer_paths import paths_on_outer_vertices
        return paths_on_outer_vertices(self, layer_idx)

    def element_quality( self, metric: str = "aspect_ratio", elem_ids: Opt[Union[int, List[int], np.ndarray]] = None ) -> np.ndarray:
        """
        Compute element quality metric for elements in the mesh.

        Supported metrics:
            aspect_ratio (default): 2 * inradius / circumradius, range [0, 1].
                1 = equilateral, 0 = degenerate.
            min_angle: The minimum interior angle across all angles in the element (radians).
                Range [0, pi/3] for triangles, [0, pi/2] for quads.
            max_angle: The maximum interior angle across all angles in the element (radians).

        A quad is scored on all four vertices, as ``chilmesh.element_quality``
        does: ``aspect_ratio`` is the lower value of triangles (v0, v1, v2) and
        (v0, v2, v3); the angle metrics use the four corner angles, each in
        [0, pi]. Before 2.0.0 a quad was scored as the triangle (v0, v1, v2). (#344)

        Parameters:
            metric: Quality metric to compute. One of 'aspect_ratio', 'min_angle', 'max_angle'.
            elem_ids: Indices of elements to evaluate.
                If None, all elements are evaluated.

        Returns:
            Array of quality values, one per element. An element that crosses
            itself, is inverted (after an edit of the points), has no area or
            repeats a corner gets 0 in every metric; so does a deleted element
            (a row of -1). A valid concave quad keeps its value.

        Raises:
            ValueError: If metric is unknown.

        Example:
            >>> quality = mesh.element_quality()
            >>> print(f"Mean quality: {quality.mean():.3f}")
        """
        if metric not in ("aspect_ratio", "min_angle", "max_angle"):
            raise ValueError(f"Unknown metric: {metric!r}")

        if elem_ids is None:
            elem_ids = np.arange(self.n_elems)
        if np.isscalar(elem_ids):
            elem_ids = np.array([elem_ids])
        elem_ids = np.asarray(elem_ids, dtype=int)

        rows = self.connectivity_list[elem_ids]
        xy = self._corner_xy(rows)
        out = self._tri_quality(xy[:, :3], metric)
        broken = broken_corners(xy[:, :3])
        if rows.shape[1] == 4:
            quad = ~self._padded_tri_mask(rows)
            if quad.any():
                q = xy[quad]
                broken[quad] = broken_corners(q)
                if metric == "aspect_ratio":
                    out[quad] = np.minimum(out[quad], self._tri_quality(q[:, [0, 2, 3]], metric))
                else:
                    ang = np.radians(self._corner_angles(q))
                    out[quad] = ang.min(axis=1) if metric == "min_angle" else ang.max(axis=1)
        out[broken] = 0.0
        return out

    def _broken_elements(self, elem_ids: np.ndarray) -> np.ndarray:
        """True for elements that cross themselves, are inverted, have no area or repeat a corner."""
        out = np.zeros(len(elem_ids), dtype=bool)
        for s in range(0, len(elem_ids), _BLOCK):
            rows = self.connectivity_list[elem_ids[s:s + _BLOCK]]
            xy = self._corner_xy(rows)
            part = broken_corners(xy[:, :3])
            if rows.shape[1] == 4 and (quad := ~self._padded_tri_mask(rows)).any():
                part[quad] = broken_corners(xy[quad])
            out[s:s + _BLOCK] = part
        return out

    @staticmethod
    def _padded_tri_mask(rows: np.ndarray) -> np.ndarray:
        """True for 4-column rows that repeat a vertex (padded triangles, deleted rows)."""
        return (
            (rows[:, 0] == rows[:, 1])
            | (rows[:, 1] == rows[:, 2])
            | (rows[:, 2] == rows[:, 3])
            | (rows[:, 3] == rows[:, 0])
            | (rows[:, 0] == rows[:, 2])
            | (rows[:, 1] == rows[:, 3])
        )

    @staticmethod
    def _tri_quality(xy: np.ndarray, metric: str) -> np.ndarray:
        """``element_quality`` metric for triangle corners ``xy`` of shape (n, 3, 2)."""
        v0, v1, v2 = xy[:, 0], xy[:, 1], xy[:, 2]
        a = v1 - v0
        b = v2 - v1
        c = v0 - v2
        # Batched 2-vector dots go through the same BLAS ddot as the legacy
        # per-element np.dot / np.linalg.norm, so x86 FMA rounding matches.
        def _dot(u, v):
            return np.matmul(u[:, None, :], v[:, :, None])[:, 0, 0]
        la = np.sqrt(_dot(a, a))
        lb = np.sqrt(_dot(b, b))
        lc = np.sqrt(_dot(c, c))
        if metric == "aspect_ratio":
            qualities = np.zeros(len(xy))
            s = (la + lb + lc) / 2
            d2 = v2 - v0
            area = np.abs(a[:, 0] * d2[:, 1] - a[:, 1] * d2[:, 0]) / 2
            ok = (s > 0) & (la > 0) & (lb > 0) & (lc > 0) & (area > 0)
            r_in = area[ok] / s[ok]
            r_circ = (la[ok] * lb[ok] * lc[ok]) / (4 * area[ok])
            good = r_circ > 0
            q = np.zeros(r_in.shape)
            q[good] = 2 * r_in[good] / r_circ[good]
            qualities[ok] = q
            return qualities
        ang = np.stack([
            np.arccos(np.clip(_dot(-c, a) / (lc * la + 1e-300), -1, 1)),
            np.arccos(np.clip(_dot(-a, b) / (la * lb + 1e-300), -1, 1)),
            np.arccos(np.clip(_dot(-b, c) / (lb * lc + 1e-300), -1, 1)),
        ], axis=1)
        out = ang.min(axis=1) if metric == "min_angle" else ang.max(axis=1)
        return out.astype(np.float64, copy=False)

    def elem_quality(self, elem_ids=None, quality_type='skew', *, _progress=None, _tick=None) -> Tuple[np.ndarray, np.ndarray, dict]:
        """
        Calculate the quality of mesh elements.

        Parameters:
            elem_ids: Indices of elements to evaluate.
                If None, all elements are evaluated.
            quality_type: Type of quality metric to use.
                'skew', 'skewness', 'angular skewness': Measures deviation from ideal angles

        Returns:
            Tuple of (Quality, Angles, stats) where:
            - Quality: Array of quality measurements for each element; 0 for
              one that crosses itself, is inverted, has no area or repeats a corner
            - Angles: Array of interior angles for each element
            - stats: Dict with mean, median, min, max, std
        """
        if elem_ids is None:
            elem_ids = np.arange(self.n_elems)
        if np.isscalar(elem_ids):
            elem_ids = np.array([elem_ids])
        elem_ids = np.asarray(elem_ids)

        if _tick is None:
            # Private progress line (spec 008 FR-8..FR-14): re-enter once with a tick callback.
            with _track("Analyzing quality", "element", len(elem_ids),
                        past="Analyzed", _progress=_progress) as _t:
                result = self.elem_quality(elem_ids, quality_type, _tick=_t.tick)
                _t.tick(len(elem_ids))
                return result

        # Compute boolean masks without O(n²) membership checks
        if self.connectivity_list.shape[1] == 3:
            tri_mask = np.ones(len(elem_ids), dtype=bool)
            quad_mask = np.zeros(len(elem_ids), dtype=bool)
        else:
            rows = self.connectivity_list[elem_ids]
            tri_mask = self._padded_tri_mask(rows)
            quad_mask = ~tri_mask

        # Calculate interior angles
        angles = self.interior_angles(elem_ids)

        # Initialize quality array
        quality = np.zeros(len(elem_ids))

        if quality_type in ['skew', 'skewness', 'angular skewness']:
            if tri_mask.any():
                tri_angles = angles[tri_mask, :3]
                tri_max = np.max(tri_angles, axis=1)
                tri_min = np.min(tri_angles, axis=1)
                quality[tri_mask] = 1 - np.maximum(
                    (tri_max - 60) / (180 - 60),
                    (60 - tri_min) / 60
                )

            if quad_mask.any():
                quad_angles = angles[quad_mask, :]
                quad_max = np.max(quad_angles, axis=1)
                quad_min = np.min(quad_angles, axis=1)
                quality[quad_mask] = 1 - np.maximum(
                    (quad_max - 90) / (180 - 90),
                    (90 - quad_min) / 90
                )

            # Zero out elements with degenerate angle sums
            tri_sum_mask = tri_mask & (np.sum(angles[:, :3], axis=1) <= 179.99)
            quality[tri_sum_mask] = 0
            quad_sum_mask = quad_mask & (np.sum(angles, axis=1) <= 359.99)
            quality[quad_sum_mask] = 0
            quality[self._broken_elements(elem_ids)] = 0

        else:
            raise ValueError(f"Unknown quality type: {quality_type}")

        stats = {
            'mean': float(np.mean(quality)),
            'median': float(np.median(quality)),
            'min': float(np.min(quality)),
            'max': float(np.max(quality)),
            'std': float(np.std(quality))
        }
        return quality, angles, stats

    @staticmethod
    def read_from_msh(full_file_name: str, compute_layers: bool = False, compute_adjacencies: Opt[bool] = None) -> "CHILmesh":
        """
        Load a mesh from a Gmsh ASCII .msh file.

        Supports both format 2.2 and 4.1. Parses nodes and elements, supporting
        triangular and quadrilateral elements only. Mixed-element meshes use
        the padded-triangle convention in a 4-column array.

        Parameters:
            full_file_name: Path to the .msh file
            compute_layers: If False, skip layerization for fast init (default: False)
            compute_adjacencies: See ``CHILmesh.__init__``. If None (default), tracks
                ``compute_layers``.

        Returns:
            A CHILmesh object

        Raises:
            GmshParseError: If file format is unsupported or malformed.
        """
        from . import gmsh_io

        m = gmsh_io.read_msh(full_file_name)
        return CHILmesh(
            connectivity=m.connectivity_list,
            points=m.points,
            grid_name="Gmsh",
            compute_layers=compute_layers,
            compute_adjacencies=compute_adjacencies,
        )

    def write_to_msh(self, filename: str, grid_name: str = "CHILmesh Grid", version: str = "4.1") -> bool:
        """
        Export the current mesh to Gmsh ASCII .msh format.

        Supports format versions 2.2 and 4.1. Triangles in mixed-element meshes
        (padded convention) are written as 3-node triangles; quads as 4-node quads.

        Parameters:
            filename: Path to save the file
            grid_name: Optional title for the mesh
            version: Gmsh format version, "2.2" or "4.1" (default: "4.1")

        Returns:
            ``True`` on success.

        The third coordinate is the depth, ``points[:, 2]``, positive down and
        written without a sign change. Gmsh draws z upward, so deep water shows
        as a hill.

        Raises:
            ValueError: If version is not "2.2" or "4.1".

        Tested by: tests/test_gmsh_io.py.
        """
        from . import gmsh_io

        return gmsh_io.write_msh(
            filename,
            self.points,
            self.connectivity_list,
            grid_name,
            version,
        )

    def write_to_gr3(self, filename: str, title: Opt[str] = None, boundaries: bool = True) -> dict:
        """Write the mesh as a SCHISM ``hgrid.gr3`` file and return a loss report.

        Layout, per the SCHISM manual hgrid.gr3 section
        (https://schism-dev.github.io/schism/master/input-output/hgrid.html):
        a title line; ``NE NP``; ``NP`` rows ``id x y depth``; ``NE`` rows
        ``id nv n1..nv`` with ``nv`` 3 or 4 (mixed tri/quad kept); then, when
        ``boundaries`` is true, the open-boundary block (``NOPE``, ``NETA``,
        one node list per segment) and the land-boundary block (``NBOU``,
        ``NVEL``, per segment ``n flag`` with flag 0 = land, 1 = island).

        Islands: a closed island ring (flag 1, first node repeated at the end,
        as in fort.14) is written without the repeated node, as the SCHISM
        manual asks. :meth:`read_from_gr3` closes it again.

        Depth: SCHISM depth is positive below the datum, the same sign as the
        ADCIRC fort.14 ``DP`` column (SCHISM manual, hgrid.gr3). ``points[:, 2]``
        is written unchanged, with no sign flip.

        Ids are written as consecutive ``1..N``. When the mesh carries
        non-sequential ``source_node_ids`` or ``source_element_ids`` (set by
        :meth:`read_from_gr3`), the report holds the ``{old: new}`` maps.

        IBTYPE mapping: ``open`` segments become open boundaries. Land and flow
        segments become land boundaries: island types 1, 11, 21 get flag 1,
        every other type (including ``None``) gets flag 0. Weir, barrier and
        pipe types 3, 4, 5, 13, 23, 24, 25, 64 are written as their main node
        string with flag 0; the paired back-node and the attribute columns are
        dropped and each drop is listed. The runtime fort.14 reader keeps only
        the main node column, so those columns are already absent from a mesh
        read from fort.14.

        Parameters:
            filename: Output path.
            title: Title line (default ``grid_name`` or ``"CHILmesh"``).
            boundaries: Write the boundary block (default True).

        Returns:
            Dict with keys ``renumbered_nodes`` (bool), ``node_id_map``,
            ``renumbered_elements`` (bool), ``element_id_map``,
            ``boundary_type_map`` (list of ``{segment, ibtype, gr3_kind,
            gr3_flag}``) and ``dropped`` (list of ``{segment, ibtype, what,
            reason}``). Also stored as ``self.last_gr3_report``.

        Raises:
            ValueError: a coordinate or depth is NaN or infinite. No file is
                written.

        Note:
            The boundary block was checked only by CHILmesh's own reader round
            trip, not by SCHISM; no SCHISM reader is installed in the
            development environment.

        Example:
            >>> import os, tempfile
            >>> from chilmesh import examples
            >>> mesh = examples.donut()
            >>> p = os.path.join(tempfile.mkdtemp(), "hgrid.gr3")
            >>> report = mesh.write_to_gr3(p)
            >>> report["renumbered_nodes"], mesh.last_gr3_report is report
            (False, True)
            >>> CHILmesh.read_from_gr3(p).n_elems == mesh.n_elems
            True

        Tested by: tests/test_gr3_io.py.
        """
        from . import gr3_io

        report = gr3_io.write_gr3(self, filename, title=title, boundaries=boundaries)
        self.last_gr3_report = report
        return report

    @classmethod
    def read_from_gr3(cls, filename: Path, compute_layers: bool = True, compute_adjacencies: Opt[bool] = None,
                      *, _stacklevel: int = 2) -> "CHILmesh":
        """Read a SCHISM ``hgrid.gr3`` file (see :meth:`write_to_gr3`).

        Non-sequential node and element ids are mapped to positions and kept
        as ``source_node_ids`` / ``source_element_ids``. The boundary block is
        optional: open segments read as kind ``"open"``, land segments as kind
        ``"flow"`` with ``ibtype`` 0 (land) or 1 (island). An island of three or
        more nodes gets its first node again at the end, as in fort.14. Depth is
        read unchanged into ``points[:, 2]``.
        """
        from . import gr3_io

        return gr3_io.read_gr3(filename, compute_layers=compute_layers, compute_adjacencies=compute_adjacencies,
                               _stacklevel=_stacklevel + 1)

    @classmethod
    def read_from_netcdf(cls, filename: Path, compute_layers: bool = True, compute_adjacencies: Opt[bool] = None,
                         *, mesh: Opt[str] = None, _stacklevel: int = 2) -> "CHILmesh":
        """Read a mesh from a NetCDF file (needs the optional extra ``netcdf``).

        The file content decides the layout:

        * **UGRID 1.0**, a 2D ``mesh_topology``. ``start_index`` is 0 unless the
          file says 1. Padded triangles in a table with quads, and a table with
          the face dimension last (attribute ``face_dimension``), are read.
        * **ADCIRC output** (fort.63.nc, maxele.63.nc and others): ``x``, ``y``,
          ``element`` (one-based), ``depth`` and the open and flow boundary
          segments. Results such as ``zeta`` are read by
          :func:`~chilmesh.read_adcirc_output_nc`.

        Depth goes to ``points[:, 2]``, positive down as in
        :meth:`read_from_fort14`. ADCIRC files use ``depth`` unchanged. In a
        UGRID file the depth is the one variable on the nodes, without a time
        dimension, whose ``standard_name`` is a depth (``depth``,
        ``sea_floor_depth_*``) or an altitude (``altitude``,
        ``height_above_mean_sea_level`` and similar), or that has no
        ``standard_name`` but the attribute ``positive``. An altitude, or
        ``positive = "up"``, changes sign. With several such variables, or a
        ``standard_name`` that contradicts ``positive``, no depth is read and a
        ``UserWarning`` names them. Without any, the depth is 0.

        Coordinates keep their values and units. x and y are told apart by
        ``standard_name``, else by their order in ``node_coordinates``.

        Parameters:
            filename: Path to the file.
            compute_layers: If False, skip layerization for fast init.
            compute_adjacencies: See :meth:`read_from_fort14`.
            mesh: Name of the ``mesh_topology`` variable to read. Needed only
                when the file has several 2D meshes.

        Raises:
            ImportError: netCDF4 is not installed.
            ValueError: no mesh in the file, several meshes and no ``mesh``, a
                1D or 3D topology, a face with more than 4 nodes, a node id
                out of range, a missing or non-finite coordinate, or a file
                that is damaged or cut short.

        Warns:
            UserWarning: something of the mesh is not kept, such as the heights
                and back nodes of ADCIRC barriers or a 1D mesh beside the 2D one.
        """
        from . import netcdf_mesh_io

        return netcdf_mesh_io.read_netcdf_mesh(
            filename, compute_layers=compute_layers, compute_adjacencies=compute_adjacencies, mesh=mesh,
            _stacklevel=_stacklevel + 1)

    def write_to_fort14( self, filename: str, grid_name: Opt[str] = None, *, strict: bool = False,
                         report: bool = False, _progress=None) -> bool:
        """
        Export the current mesh to ADCIRC .fort.14 format.

        Parameters:
            filename: Path to save the file
            grid_name: Optional title for the mesh (if None, uses mesh.grid_name or "CHILmesh")
            strict: If True, raise ``ValueError`` instead of warning when the
                write would lose data (barrier or weir flow segments, ``NS``
                nodestring segments). Default False warns with ``UserWarning``.
            report: If True, also set ``self.last_fort14_write_report`` to a
                :class:`~chilmesh.fort14_io.Fort14Report` listing what this
                write left missing, defaulted or dropped (see
                :func:`write_fort14`). Default False leaves the attribute
                unchanged; the file is the same either way. (#311)

        Returns:
            ``True`` on success.

        Note:
            Prior to 0.1.1 this method recursed into itself instead of
            delegating to the module-level ``write_fort14`` writer (B1).
            A write is read-only on the mesh: a custom ``grid_name`` applies
            to the OUTPUT header only and never mutates ``self`` — mutating a
            shared/cached instance poisoned later tests (xdist-ordering flake).

        Note:
            Node and element ids are written as 1..N in mesh order. A mesh read
            from a file with sparse or non-sequential ids keeps the file ids in
            ``source_node_ids`` / ``source_element_ids``, but this writer does
            not reproduce them and reports no map (only :meth:`write_to_gr3`
            reports one). Use ``fort14_io.read_fort14_raw`` /
            ``write_fort14_raw`` to keep the original ids.
        """
        if grid_name is not None and grid_name != self.grid_name:
            saved = self.grid_name
            self.grid_name = grid_name
            try:
                write_fort14(self, filename, strict=strict, report=report, _progress=_progress,
                             _stacklevel=3)
            finally:
                self.grid_name = saved
        else:
            write_fort14(self, filename, strict=strict, report=report, _progress=_progress,
                         _stacklevel=3)
        return True

    @staticmethod
    def _corner_angles(xy: np.ndarray, reflex: bool = False) -> np.ndarray:
        """Corner angles in degrees for polygons ``xy`` of shape (n, k, 2).

        Uses ``atan2(cross, dot)``, which stays accurate near 180 degrees where
        ``arccos`` loses about half its digits. With ``reflex=False`` the angle
        between the two edges is returned in [0, 180]. With ``reflex=True`` each
        polygon is read in its counter-clockwise sense (a clockwise polygon is
        mirrored) and the interior angle is returned in [0, 360), so a reflex
        corner reports more than 180.
        """
        k = xy.shape[1]
        if reflex:
            nxt = np.roll(xy, -1, axis=1)
            area2 = (xy[..., 0] * nxt[..., 1] - nxt[..., 0] * xy[..., 1]).sum(axis=1)
            orient = np.where(area2 < 0, -1.0, 1.0)
        angles = np.zeros(xy.shape[:2])
        for j in range(k):
            e_next = xy[:, (j + 1) % k, :] - xy[:, j, :]
            e_prev = xy[:, (j - 1) % k, :] - xy[:, j, :]
            cross = e_next[:, 0] * e_prev[:, 1] - e_next[:, 1] * e_prev[:, 0]
            dot = (e_next * e_prev).sum(axis=1)
            if reflex:
                ang = np.degrees(np.arctan2(orient * cross, dot))
                angles[:, j] = np.mod(ang, 360.0)
            else:
                angles[:, j] = np.degrees(np.arctan2(np.abs(cross), dot))
        return angles

    def interior_angles(self, elem_ids=None, reflex: bool = False) -> np.ndarray:
        """
        Calculate interior angles of mesh elements.

        Angles come from ``atan2(cross, dot)``, so they stay accurate near 180
        degrees (``arccos`` is ill-conditioned there).

        Parameters:
            elem_ids: Indices of elements to evaluate.
                If None, all elements are evaluated.
            reflex: If False (default), each angle is the unsigned angle
                between the two edges, in [0, 180]. If True, each element is
                read counter-clockwise (clockwise elements are mirrored) and a
                reflex corner of a non-convex quad is reported above 180, in
                [0, 360). The polygon must be simple (no bowtie, nonzero
                area); otherwise the orientation sign, and so the reflex
                result, is arbitrary.

        Returns:
            Array of interior angles (degrees) with shape (n_elems, 3) for
            triangular meshes or (n_elems, 4) for quad/mixed meshes.
        """
        if elem_ids is None:
            elem_ids = np.arange(self.n_elems)
        if np.isscalar(elem_ids):
            elem_ids = np.array([elem_ids])
        elem_ids = np.asarray(elem_ids)

        if self.connectivity_list.shape[1] == 3:
            verts = self.connectivity_list[elem_ids]   # (n, 3)
            return self._corner_angles(self._corner_xy(verts), reflex)

        # 4-column connectivity
        rows = self.connectivity_list[elem_ids]        # (n, 4)
        tri_mask = (
            (rows[:, 0] == rows[:, 1])
            | (rows[:, 1] == rows[:, 2])
            | (rows[:, 2] == rows[:, 3])
            | (rows[:, 3] == rows[:, 0])
            | (rows[:, 0] == rows[:, 2])
            | (rows[:, 1] == rows[:, 3])
        )
        quad_mask = ~tri_mask
        n_angle_cols = 4 if quad_mask.any() else 3
        angles = np.zeros((len(elem_ids), n_angle_cols))

        if tri_mask.any():
            xy = self._corner_xy(rows[tri_mask, :3])   # (n_tri, 3, 2)
            angles[tri_mask, :3] = self._corner_angles(xy, reflex)

        if quad_mask.any():
            xy = self._corner_xy(rows[quad_mask])      # (n_quad, 4, 2)
            angles[quad_mask, :4] = self._corner_angles(xy, reflex)

        return angles

    def smooth(self, n_iter: int = 5, weight: float = 0.5, fixed_boundary: bool = True) -> None:
        """
        Apply Laplacian smoothing to the mesh (in-place).

        This method moves each interior vertex toward the average of its
        neighbors, optionally fixing boundary vertices. It modifies
        ``self.points`` in-place.

        Parameters:
            n_iter: Number of smoothing iterations (default: 5).
            weight: Relaxation weight in [0, 1] (default: 0.5).
                0 = no movement, 1 = full Laplacian step.
            fixed_boundary: If True (default), boundary vertices are not moved.

        Raises:
            ValueError: If weight is not in [0, 1].

        Note:
            Smoothing may reduce element quality for highly non-convex domains.
            Use small ``n_iter`` and ``weight`` values for such cases.

        Example:
            >>> mesh.smooth(n_iter=10, weight=0.3)
            >>> print(mesh.element_quality().mean())
        """
        if not 0 <= weight <= 1:
            raise ValueError(f"weight must be in [0, 1], got {weight}")
        self._refuse_date_line("smoothing")

        boundary_nodes = set(self.boundary_node_indices().tolist()) if fixed_boundary else set()

        edges_of = row_reader(self.adjacencies['Vert2Edge'])
        for _ in range(n_iter):
            new_pts = self.points.copy()
            for v in range(self.n_verts):
                if v in boundary_nodes:
                    continue
                neighbors = set()
                for e_id in edges_of(v):
                    v1, v2 = self.adjacencies['Edge2Vert'][e_id]
                    neighbors.add(v1 if v2 == v else v2)
                if not neighbors:
                    continue
                neighbor_pts = self.points[list(neighbors), :2]
                avg = neighbor_pts.mean(axis=0)
                new_pts[v, :2] = (1 - weight) * self.points[v, :2] + weight * avg
            self.points = new_pts

        # Invalidate spatial indices after moving points
        self._build_spatial_indices()

    def smooth_mesh(self, method: str, acknowledge_change: bool=False, *, sdf=None, size_fn=None, **kwargs) -> np.ndarray:
        """
        Perform mesh smoothing using a modified FEM-based approach.

        Parameters:
            method: Smoothing method ('FEM','angle-based','sdf')
                'fem' / 'angle-based': size-blind by default. When ``size_fn`` is
                given it is forwarded to ``direct_smoother`` /
                ``angle_based_smoother``, which then pull nodes toward edge
                lengths that follow ``size_fn`` (see those docstrings).
                'sdf': spring-based truss optimization against a signed-distance
                function (ADMESH warm-start). Requires sdf=<callable>; triangle-only;
                rebuilds the mesh (geometry + topology). Depths are interpolated;
                boundary segments are kept. Extra keywords go to the optimizer.
            acknowledge_change: If True, acknowledges the change in the mesh
        """
        assert acknowledge_change, "acknowledge_change must be True to change mesh -- this will change the mesh, make sure you understand this before using this method within a broader algorithm."
        self._refuse_date_line("smoothing")
        if method.lower() == 'sdf':
            if sdf is None:
                raise ValueError("method='sdf' requires sdf=<callable>")
            from .admesh_warmstart import optimize_with_admesh_truss
            saved_grid_name = self.grid_name
            optimized = optimize_with_admesh_truss(self, sdf, size_fn=size_fn, **kwargs)
            self.__dict__.update(optimized.__dict__)
            # The optimized mesh may carry no trees, and the update keeps this
            # mesh's old centroid cache: make the next query rebuild (#366).
            self._invalidate_spatial_indices()
            # In-place smooth preserves mesh identity: the internal truss mesh is
            # unnamed, so __dict__.update would clobber grid_name to None. Restore
            # it so a named mesh keeps its name across smoothing (matches copy()).
            if optimized.grid_name is None:
                self.grid_name = saved_grid_name
            return self.points
        # size_fn is forwarded only when given so the default call is exactly
        # the pre-size_fn call (byte-identical output, #197).
        if size_fn is not None:
            kwargs['size_fn'] = size_fn
        if method.lower() == 'fem':
            new_points = self.direct_smoother( **kwargs )
        elif method.lower() == 'angle-based':
            new_points = self.angle_based_smoother( **kwargs )
        else:
            raise ValueError(f"Unknown smoothing method: {method}")
        self.change_points( new_points, acknowledge_change=True )
        return new_points

    def _ordered_vertex_ring(self, v_idx: int, elem_ids: list) -> list | None:
        """
        Return CCW-ordered ring of neighbor vertices around interior vertex v_idx.

        Uses element connectivity to chain pred->succ pairs. Returns None if
        non-manifold or the vertex is on the boundary (open ring).
        """
        succ_map: dict[int, int] = {}

        for eid in elem_ids:
            row = self.connectivity_list[eid]
            if row.shape[0] == 4 and row[3] == row[0]:
                verts = row[:3].tolist()
            elif row.shape[0] == 4 and (
                row[0] == row[1] or row[1] == row[2]
                or row[2] == row[3] or row[1] == row[3]
                or row[0] == row[2]
            ):
                seen: set[int] = set()
                verts = []
                for x in row.tolist():
                    if x not in seen:
                        seen.add(x)
                        verts.append(x)
            else:
                verts = row.tolist()

            n_local = len(verts)
            try:
                i = verts.index(v_idx)
            except ValueError:
                continue

            pred = verts[(i - 1) % n_local]
            succ = verts[(i + 1) % n_local]
            succ_map[pred] = succ

        if len(succ_map) != len(elem_ids):
            return None

        start = next(iter(succ_map))
        ring = [start]
        cur = start
        for _ in range(len(succ_map) - 1):
            nxt = succ_map.get(cur)
            if nxt is None or nxt == start:
                break
            ring.append(nxt)
            cur = nxt

        if succ_map.get(ring[-1]) != start or len(ring) != len(succ_map):
            return None

        return ring

    # Angle-based size term: strength of the edge-length correction, relative to
    # the angle correction. See ``angle_based_smoother``.
    _SIZE_PULL_BETA = 1.0

    def angle_based_smoother(self, n_iter: int = 100, omega: float = 0.5,
                              tol: float = 1e-8,
                              size_fn: Opt[Callable[[np.ndarray], np.ndarray]] = None,
                              *, _progress=None, _tick=None) -> np.ndarray:
        """
        Iterative angle-based smoother (Zhou & Shimada 2000).

        For each interior vertex, computes a bisector-weighted correction that
        drives each sector angle toward the equiangular target 2pi/m. Deficit
        is clamped to +/-pi/3 to prevent overshoot in near-degenerate sectors.
        Updates are Gauss-Seidel and accepted only when the local minimum-quality
        metric strictly improves, guaranteeing monotone quality growth.

        Parameters:
            n_iter: Maximum number of passes over all interior vertices
            omega:  Initial relaxation factor (halved up to 6x in line search)
            tol:    Convergence threshold on max per-vertex displacement
            size_fn: Optional size function ``size_fn(points) -> h`` taking an
                ``(K, 2)`` array and returning ``(K,)`` positive target edge
                lengths (same convention as ``size_fn`` of
                ``admesh_warmstart.optimize_with_admesh_truss``). ``None``
                (default) runs the unchanged size-blind algorithm.

                When given, ``h`` is evaluated once at the input vertices and
                every move gets a second term, an edge-length correction of
                strength ``beta = 1`` (class constant ``_SIZE_PULL_BETA``, applied with the
                same ``omega`` as the angle term):
                ``mean_j (|d_j| - h_vj) * d_j / |d_j|`` with ``d_j = p_j - p_v``
                and ``h_vj = (h_v + h_j) / 2``. Why: an edge longer than its
                target pulls the node toward that neighbour and a shorter edge
                pushes it away, so the term vanishes when edges already match
                ``h`` (the angle term alone only equalizes angles and says
                nothing about edge length). The acceptance rule is relaxed
                by one case: a move is kept when it strictly improves the local
                minimum quality, or when the resulting quality is positive (no
                inversion) and not lower than before, since a size-driven move
                often leaves the worst element unchanged. Boundary nodes stay
                fixed.

        Reference:
            Zhou, M., & Shimada, K. (2000).
            "An angle-based approach to two-dimensional mesh smoothing".
            Proceedings of the 9th International Meshing Roundtable, 373-384.
        """
        if _tick is None:
            # Private progress line (spec 008 FR-8..FR-14): re-enter once with a tick callback.
            with _track("Smoothing", "iteration", n_iter, past="Smoothed", _progress=_progress) as _t:
                return self.angle_based_smoother(n_iter, omega, tol, size_fn, _tick=_t.tick)
        self._refuse_date_line("smoothing")
        p = self.points[:, :2].copy()
        n = self.n_verts

        edge_verts = self.edge2vert(self.boundary_edges())
        boundary_set = set(np.unique(edge_verts.flatten()).tolist())

        elems_of = row_reader(self.adjacencies['Vert2Elem'])
        two_pi = 2.0 * np.pi
        deficit_cap = np.pi / 3.0
        h_vert = self._eval_size_fn(size_fn, p) if size_fn is not None else None

        def _elem_verts(row):
            if row.shape[0] == 4 and row[3] == row[0]:
                return row[:3].tolist()
            if row.shape[0] == 4 and (
                row[0] == row[1] or row[1] == row[2]
                or row[2] == row[3] or row[1] == row[3]
                or row[0] == row[2]
            ):
                seen: set[int] = set()
                out = []
                for x in row.tolist():
                    if x not in seen:
                        seen.add(x)
                        out.append(x)
                return out
            return row.tolist()

        import math as _math
        _R2D = 180.0 / _math.pi

        def _acos_deg(px0, py0, px1, py1, px2, py2):
            ux = px1 - px0; uy = py1 - py0
            wx = px2 - px0; wy = py2 - py0
            lu2 = ux*ux + uy*uy
            lw2 = wx*wx + wy*wy
            if lu2 < 1e-28 or lw2 < 1e-28:
                return 0.0
            c = (ux*wx + uy*wy) / _math.sqrt(lu2 * lw2)
            return _math.acos(max(-1.0, min(1.0, c))) * _R2D

        def _local_min_quality_fast(v_idx, vpos, p_cur, cached_elem_verts):
            vpx, vpy = vpos[0], vpos[1]
            min_q = 1e9
            for ev in cached_elem_verts:
                n_v = len(ev)
                px = np.empty(n_v); py = np.empty(n_v)
                for i, vi in enumerate(ev):
                    if vi == v_idx:
                        px[i] = vpx; py[i] = vpy
                    else:
                        px[i] = p_cur[vi, 0]; py[i] = p_cur[vi, 1]

                if n_v == 3:
                    dx1 = px[1]-px[0]; dy1 = py[1]-py[0]
                    dx2 = px[2]-px[0]; dy2 = py[2]-py[0]
                    if dx1*dy2 - dy1*dx2 <= 0.0:
                        return -1.0
                    a0 = _acos_deg(px[0],py[0], px[1],py[1], px[2],py[2])
                    a1 = _acos_deg(px[1],py[1], px[0],py[0], px[2],py[2])
                    a2 = 180.0 - a0 - a1
                    amax = max(a0, a1, a2); amin = min(a0, a1, a2)
                    q = 1.0 - max((amax - 60.0) / 120.0, (60.0 - amin) / 60.0)
                else:
                    dx1 = px[1]-px[0]; dy1 = py[1]-py[0]
                    dx2 = px[2]-px[0]; dy2 = py[2]-py[0]
                    if dx1*dy2 - dy1*dx2 <= 0.0:
                        return -1.0
                    dx1 = px[2]-px[0]; dy1 = py[2]-py[0]
                    dx2 = px[3]-px[0]; dy2 = py[3]-py[0]
                    if dx1*dy2 - dy1*dx2 <= 0.0:
                        return -1.0
                    # All-corner scaled-Jacobian check (#306): a reflex corner
                    # can hide behind two positive diagonal triangles.
                    if not _quad_corners_ok(px, py):
                        return -1.0
                    a0 = _acos_deg(px[0],py[0], px[3],py[3], px[1],py[1])
                    a1 = _acos_deg(px[1],py[1], px[0],py[0], px[2],py[2])
                    a2 = _acos_deg(px[2],py[2], px[1],py[1], px[3],py[3])
                    a3 = 360.0 - a0 - a1 - a2
                    amax = max(a0, a1, a2, a3); amin = min(a0, a1, a2, a3)
                    q = 1.0 - max((amax - 90.0) / 90.0, (90.0 - amin) / 90.0)
                if q < min_q:
                    min_q = q
            return min_q

        for _iter in range(n_iter):
            max_move = 0.0
            elem_verts_cache = {}

            for v in range(n):
                if v in boundary_set:
                    continue

                elem_ids = list(elems_of(v))
                if not elem_ids:
                    continue

                ring = self._ordered_vertex_ring(v, elem_ids)
                if ring is None or len(ring) < 2:
                    continue

                if v not in elem_verts_cache:
                    elem_verts_cache[v] = [_elem_verts(self.connectivity_list[eid]) for eid in elem_ids]
                cached_ev = elem_verts_cache[v]

                m_ring = len(ring)
                theta_star = two_pi / m_ring
                v_pos = p[v]

                ring_arr = np.array(ring)
                ring_next = np.roll(ring_arr, -1)

                a_vecs = p[ring_arr]
                b_vecs = p[ring_next]

                da = a_vecs - v_pos
                db = b_vecs - v_pos

                la = np.linalg.norm(da, axis=1)
                lb = np.linalg.norm(db, axis=1)

                valid = (la >= 1e-14) & (lb >= 1e-14)

                ua = np.zeros_like(da)
                ub = np.zeros_like(db)
                ua[valid] = da[valid] / la[valid, np.newaxis]
                ub[valid] = db[valid] / lb[valid, np.newaxis]

                cos_a = np.sum(ua * ub, axis=1)
                cos_a = np.clip(cos_a, -1.0, 1.0)
                alpha_k = np.arccos(cos_a)

                bisector = ua + ub
                bl = np.linalg.norm(bisector, axis=1)

                normalized_bisector = np.zeros_like(bisector)
                large_bl = bl > 1e-10
                normalized_bisector[large_bl] = bisector[large_bl] / bl[large_bl, np.newaxis]
                normalized_bisector[~large_bl] = np.column_stack([-ua[~large_bl, 1], ua[~large_bl, 0]])

                deficits = np.clip(theta_star - alpha_k, -deficit_cap, deficit_cap)
                avg_lens = (la + lb) * 0.5

                deficits[~valid] = 0.0
                avg_lens[~valid] = 0.0

                correction = np.sum(deficits[:, np.newaxis] * avg_lens[:, np.newaxis] * normalized_bisector, axis=0)

                step = self._angle_move_step(correction, m_ring, omega, v, ring_arr, p, h_vert)
                if step is None:
                    continue

                current_q = _local_min_quality_fast(v, v_pos, p, cached_ev)

                scale = 1.0
                accepted = False
                for _ in range(6):
                    candidate = v_pos + scale * step
                    new_q = _local_min_quality_fast(v, candidate, p, cached_ev)
                    if self._angle_move_accepted(new_q, current_q, h_vert is not None):
                        accepted = True
                        break
                    scale *= 0.5

                if accepted:
                    p[v] = candidate
                    move = np.linalg.norm(scale * step)
                    if move > max_move:
                        max_move = move

            _tick()
            if max_move < tol:
                break

        new_points = np.zeros_like(self.points)
        new_points[:, :2] = p
        new_points[:, 2] = self.points[:, 2]
        return new_points

    def _angle_move_step(self, correction: np.ndarray, m_ring: int, omega: float,
                         v: int, ring: np.ndarray, p: np.ndarray,
                         h_vert: Opt[np.ndarray]) -> Opt[np.ndarray]:
        """Trial displacement for vertex ``v`` in ``angle_based_smoother``, or None if negligible.

        Without a size field this is the angle correction alone (and the 1e-14
        skip test uses the correction, as before). With one, the step adds a pull
        along the ring edges so that each edge approaches its target length.
        """
        step = omega * correction / m_ring
        if h_vert is None:
            return step if np.linalg.norm(correction) >= 1e-14 else None
        d = p[ring] - p[v]
        length = np.linalg.norm(d, axis=1)
        h_edge = 0.5 * (h_vert[v] + h_vert[ring])
        # (length - h) > 0: edge too long, node moves toward that neighbour.
        err = (length - h_edge) / np.where(length > 1e-14, length, np.inf)
        step = step + omega * self._SIZE_PULL_BETA * (err[:, np.newaxis] * d).mean(axis=0)
        return step if np.linalg.norm(step) >= 1e-14 else None

    def _angle_move_accepted(self, new_q: float, current_q: float, sized: bool) -> bool:
        """Line-search acceptance: strict improvement, or (sized) valid and not worse."""
        if new_q > current_q:
            return True
        return sized and new_q > 0.0 and new_q >= current_q

    def _detect_element_types(self) -> tuple[np.ndarray, np.ndarray]:
        """
        Detect element types from connectivity_list.

        Returns:
            (tris, quads): Arrays of triangle and quad element indices.
        """
        n_cols = self.connectivity_list.shape[1]

        if n_cols == 3:
            all_indices = np.arange(self.connectivity_list.shape[0])
            return all_indices, np.array([], dtype=int)
        elif n_cols == 4:
            rows = self.connectivity_list
            tri_mask = self._padded_tri_mask(rows)
            all_indices = np.arange(len(rows))
            return all_indices[tri_mask], all_indices[~tri_mask]
        else:
            raise ValueError(f"Unexpected connectivity_list shape: {self.connectivity_list.shape}")

    def _tri_stiffness_assembly(self, tri_indices: np.ndarray, p: np.ndarray, n: int) -> tuple:
        """Assemble stiffness matrix contributions from triangle elements (Balendran 1999)."""
        t = self.connectivity_list[tri_indices, :3]

        D = 2.0 * np.eye(2)
        T = np.array([[-1.0, -np.sqrt(3)], [np.sqrt(3), -1.0]])

        rows, cols, data = [], [], []
        for tri in t:
            for i in range(3):
                for j in range(3):
                    block = D if i == j else T if j == (i+1)%3 else T.T
                    for di in range(2):
                        for dj in range(2):
                            rows.append(2*tri[i] + di)
                            cols.append(2*tri[j] + dj)
                            data.append(block[di, dj])

        return rows, cols, data

    def _quad_stiffness_assembly(self, quad_indices: np.ndarray, p: np.ndarray, n: int) -> tuple:
        """Assemble stiffness from quad elements via the Q4 bilinear Laplacian."""
        q = self.connectivity_list[quad_indices, :4]

        KL = (1.0 / 6.0) * np.array(
            [[4.0, -1.0, -2.0, -1.0],
             [-1.0, 4.0, -1.0, -2.0],
             [-2.0, -1.0, 4.0, -1.0],
             [-1.0, -2.0, -1.0, 4.0]]
        )

        rows, cols, data = [], [], []
        for quad in q:
            for i in range(4):
                for j in range(4):
                    k = KL[i, j]
                    if k == 0.0:
                        continue
                    vi, vj = int(quad[i]), int(quad[j])
                    for d in range(2):
                        rows.append(2 * vi + d)
                        cols.append(2 * vj + d)
                        data.append(k)

        return rows, cols, data

    def _mixed_stiffness_assembly(self, tri_indices: np.ndarray, quad_indices: np.ndarray,
                                   p: np.ndarray, n: int) -> tuple:
        """Assemble stiffness matrix for mixed element mesh."""
        rows, cols, data = [], [], []

        if len(tri_indices) > 0:
            tri_rows, tri_cols, tri_data = self._tri_stiffness_assembly(tri_indices, p, n)
            rows.extend(tri_rows)
            cols.extend(tri_cols)
            data.extend(tri_data)

        if len(quad_indices) > 0:
            quad_rows, quad_cols, quad_data = self._quad_stiffness_assembly(quad_indices, p, n)
            rows.extend(quad_rows)
            cols.extend(quad_cols)
            data.extend(quad_data)

        return rows, cols, data

    @staticmethod
    def _eval_size_fn(size_fn: Callable, pts: np.ndarray) -> np.ndarray:
        """Evaluate ``size_fn(points (K, 2)) -> (K,)`` and validate the result.

        Same calling convention as ``size_fn`` of
        ``admesh_warmstart.optimize_with_admesh_truss``. Raises ``ValueError``
        for a wrong shape or non-finite / non-positive sizes, since a size of
        zero or less has no meaning as a target edge length.
        """
        h = np.asarray(size_fn(np.asarray(pts, dtype=float)), dtype=float)
        if h.ndim == 0:
            h = np.full(len(pts), float(h))
        if h.shape != (len(pts),):
            raise ValueError(f"size_fn must return shape ({len(pts)},), got {h.shape}")
        if not np.isfinite(h).all() or (h <= 0.0).any():
            raise ValueError("size_fn must return finite, strictly positive sizes")
        return h

    # Strength of the size-weighted edge-spring term relative to the shape
    # (Balendran / Q4) stiffness. See ``direct_smoother`` for the rationale.
    _SIZE_SPRING_ALPHA = 1.0

    def _size_spring_stiffness(self, size_fn: Callable, p: np.ndarray, n: int) -> tuple:
        """Rest-length edge springs for ``direct_smoother``: COO stiffness plus load vector.

        Each unique edge (a, b) is a linear spring with stiffness
        ``k = alpha * h_ref / h(mid)`` and a rest vector ``h(mid) * u_ab``, where
        ``mid`` and the unit direction ``u_ab`` (a toward b) come from the input
        mesh and ``h_ref`` is the mean of ``h`` over all edge midpoints (so ``k``
        is dimensionless and stays comparable to the shape stiffness in any
        units). The spring energy ``k/2 |x_b - x_a - h u_ab|^2`` gives the
        Laplacian stiffness block plus the load ``b_a = -k h u_ab``,
        ``b_b = +k h u_ab``.

        Why rest-length springs, not weights alone (measured, #197): the
        Balendran and Q4 element energies are scale-free, so scaling element
        blocks by 1/h leaves each element's own optimum (equilateral / square)
        intact and moves nodes almost nowhere; a bare 1/h-weighted Laplacian
        pulls nodes to weighted centroids and degrades a mesh whose edges
        already match ``h``. With rest vectors the input is a fixed point of the
        spring term whenever its edge lengths equal ``h``, so the term resists
        only the size erosion caused by the shape stiffness.

        Returns ``(rows, cols, data, load)`` with ``load`` of shape ``(2n,)``.
        """
        pairs = []
        for row in self.connectivity_list:
            v = _unique_in_order(row)
            m = len(v)
            pairs.extend((v[i], v[(i + 1) % m]) for i in range(m))
        e = np.unique(np.sort(np.asarray(pairs, dtype=int), axis=1), axis=0)
        d = p[e[:, 1]] - p[e[:, 0]]
        length = np.linalg.norm(d, axis=1)
        h = self._eval_size_fn(size_fn, p[e[:, 0]] + 0.5 * d)
        k = self._SIZE_SPRING_ALPHA * h.mean() / h
        rest = (k * h / np.where(length > 1e-14, length, np.inf))[:, np.newaxis] * d
        rows, cols, data = [], [], []
        load = np.zeros(2 * n)
        for dim in range(2):
            ia, ib = 2 * e[:, 0] + dim, 2 * e[:, 1] + dim
            rows += [ia, ib, ia, ib]
            cols += [ia, ib, ib, ia]
            data += [k, k, -k, -k]
            np.add.at(load, ia, -rest[:, dim])
            np.add.at(load, ib, rest[:, dim])
        return np.concatenate(rows), np.concatenate(cols), np.concatenate(data), load

    def _smoother_pinned_nodes(self, quad_indices: np.ndarray, freeze_quad_nodes: bool) -> set:
        """Vertex IDs held fixed by ``direct_smoother``: boundary (+ quad corners if asked)."""
        if "Edge2Elem" in self.adjacencies:
            edge_verts = self.edge2vert(self.boundary_edges())
            boundary_nodes = np.unique(edge_verts.flatten())
        else:
            edge_count: dict[tuple, int] = {}
            for row in self.connectivity_list:
                verts = list(row[:3]) if (len(row) == 4 and row[3] == row[0]) else list(row)
                for i in range(len(verts)):
                    a, b = int(verts[i]), int(verts[(i + 1) % len(verts)])
                    key = (min(a, b), max(a, b))
                    edge_count[key] = edge_count.get(key, 0) + 1
            boundary_nodes = np.unique([v for key, cnt in edge_count.items() if cnt == 1 for v in key])

        pinned = set(int(v) for v in boundary_nodes)
        if freeze_quad_nodes and len(quad_indices) > 0:
            quad_corner_nodes = np.unique(self.connectivity_list[quad_indices, :4].flatten())
            pinned |= set(int(v) for v in quad_corner_nodes)
        return pinned

    @staticmethod
    def _solve_pinned_penalty(K, F: np.ndarray, p: np.ndarray, pinned: set, kinf) -> np.ndarray:
        """Penalty (large-stiffness) Dirichlet enforcement, solved with spsolve.

        Byte-identical to the prior shared-penalty path; spsolve handles the
        resulting ill-conditioning via exact LU.
        """
        for v in pinned:
            F[2*v:2*v+2] = kinf * p[v]
            K[2*v, 2*v] = kinf
            K[2*v+1, 2*v+1] = kinf
        return spsolve(K, F)

    @staticmethod
    def _solve_pinned_minres(K, F: np.ndarray, p: np.ndarray, pinned: set, n: int,
                             tol: float, maxiter: Opt[int]) -> np.ndarray:
        """Dirichlet-eliminated, Jacobi-preconditioned MINRES solve (#168 follow-up).

        Rather than the kinf penalty (which gives K a ~1e12 condition number and
        makes MINRES' residual stop converge to a different solution than spsolve
        at scale), remove the pinned DOFs and solve the well-conditioned reduced
        system K_ff x_f = -K_fp x_p. Pinned coords are known (= original
        positions), so the free-DOF MINRES converges to the true Dirichlet
        solution while staying matrix-free (no LU fill-in, no OOM at WNAT scale).
        """
        from scipy.sparse import diags
        from scipy.sparse.linalg import minres
        pin_idx = np.array(sorted(2 * v + d for v in pinned for d in (0, 1)),
                           dtype=int)
        is_pinned = np.zeros(2 * n, dtype=bool)
        is_pinned[pin_idx] = True
        free = np.where(~is_pinned)[0]
        x_full = np.zeros(2 * n)
        flat_p = p.reshape(-1)
        x_full[pin_idx] = flat_p[pin_idx]
        K_ff = K[free][:, free].tocsr()
        # F[free] is zero (size_fn=None) or the size-spring load; the eliminated
        # pinned coupling is subtracted from it.
        rhs = F[free] - K[free][:, pin_idx] @ x_full[pin_idx]
        diag_vals = K_ff.diagonal()
        diag_vals = np.where(diag_vals != 0.0, diag_vals, 1.0)
        M = diags(1.0 / diag_vals)
        try:
            c_free, info = minres(K_ff, rhs, rtol=tol, maxiter=maxiter, M=M)
        except TypeError:
            # scipy < 1.12 uses `tol` instead of `rtol`
            c_free, info = minres(K_ff, rhs, tol=tol, maxiter=maxiter, M=M)
        if info != 0:
            import warnings
            warnings.warn(
                f"MINRES did not converge (info={info}) in direct_smoother; "
                "result may be inaccurate — raise maxiter or loosen tol.",
                RuntimeWarning, stacklevel=3)
        x_full[free] = c_free
        return x_full

    def _backtrack_to_valid(self, p_old: np.ndarray, p_new: np.ndarray) -> np.ndarray:
        """Largest blend ``p_old + t (p_new - p_old)``, t in {1, 1/2, ...}, with no inverted element.

        The size-weighted spring term has no positivity guarantee, so the full
        linear-solve step can fold an element. Elements whose signed area
        (shoelace, padded triangles collapsed) was already non-positive in
        ``p_old`` are ignored so a mesh that starts with bad elements still
        smooths. Returns ``p_old`` if even t = 2^-8 inverts something.
        """
        polys = [_unique_in_order(row) for row in self.connectivity_list]

        def _bad(pts: np.ndarray) -> np.ndarray:
            return np.array([_shoelace(pts[v]) <= 0.0 for v in polys])

        was_bad = _bad(p_old)
        t = 1.0
        for _ in range(9):
            cand = p_old + t * (p_new - p_old)
            if not (_bad(cand) & ~was_bad).any():
                return cand
            t *= 0.5
        return p_old

    def direct_smoother(self, kinf=1e12, freeze_quad_nodes: bool = False,
                        solver: str = "direct", tol: float = 1e-8,
                        maxiter: int | None = None,
                        size_fn: Opt[Callable[[np.ndarray], np.ndarray]] = None) -> np.ndarray:
        """
        Perform direct (non-iterative) FEM smoothing with fixed boundary nodes.
        Supports triangle, quad, and mixed-element meshes.

        Triangles use the Balendran rotation-based stiffness (equilateral target);
        quads use the Q4 bilinear Laplacian (square target).

        Interior RHS F = 0 per Balendran/MATLAB FEMSmooth.m — only boundary
        pinning terms are non-zero. (#173 fix: removed incorrect
        _compute_angle_based_forces call from interior RHS.)

        Note (size-field behavior, #168, #197): by default this smoother is
        **isotropic**. The Balendran stiffness targets a uniform equilateral
        triangle (60 deg) / square quad (90 deg) and takes **no size-field
        input** — it equalizes element *shape*, not *size*. Applied to a graded
        mesh it grows fine (e.g. coastal) edges and shrinks coarse (offshore)
        edges, eroding the original sizing. Pass ``size_fn`` to make it
        size-aware.

        Parameters:
            kinf: Large stiffness value for fixed (pinned) vertices.
            freeze_quad_nodes: When True, pin every vertex that is a corner of any
                quad element in addition to the boundary.
            solver: Linear solver choice. 'direct' (default) uses scipy spsolve (dense LU);
                'iterative' or 'minres' uses a Jacobi-preconditioned MINRES Krylov solve
                with far lower peak memory for large meshes (#168). The iterative path
                eliminates pinned DOFs (Dirichlet reduction) so it converges to the same
                solution as the direct path (parity ~1e-4 absolute at WNAT scale).
            tol: Convergence tolerance for the iterative solver (ignored if solver='direct').
            maxiter: Iteration cap for the iterative solver; None uses scipy default.
            size_fn: Optional size function ``size_fn(points) -> h`` taking an
                ``(K, 2)`` array of coordinates and returning ``(K,)`` positive
                target edge lengths (same convention as ``size_fn`` of
                ``admesh_warmstart.optimize_with_admesh_truss``). ``None``
                (default) runs the unchanged size-blind algorithm.

                When given, a rest-length spring is added on every edge:
                stiffness ``k = h_ref / h(mid)``, rest vector ``h(mid)`` along
                the input edge direction (see ``_size_spring_stiffness``), all
                evaluated once on the input geometry, so the result is still
                one linear solve. Why: the Balendran / Q4 shape energy is
                scale-free and shrinks or grows edges toward uniform size,
                while the springs hold each edge near ``h``; the input is a
                fixed point of the spring term when its edges already equal
                ``h``. The shape and size terms compromise (the spring strength
                is the class constant ``_SIZE_SPRING_ALPHA``). If the full
                step would invert an element it is backtracked (halved) until
                no element that was valid on input is inverted. The boundary
                stays pinned. Works with both ``solver`` choices and on tri,
                quad and mixed meshes.

        Reference:
            Balendran, B. (1999).
            "A direct smoothing method for surface meshes".
            Proceedings of the 8th International Meshing Roundtable, 189-193.
        """
        from scipy.sparse import csr_matrix

        self._refuse_date_line("smoothing")
        p = self.points[:, :2]
        n = self.n_verts

        tri_indices, quad_indices = self._detect_element_types()
        live = live_mask(self.connectivity_list)
        tri_indices = np.asarray(tri_indices, dtype=int)
        quad_indices = np.asarray(quad_indices, dtype=int)
        tri_indices, quad_indices = tri_indices[live[tri_indices]], quad_indices[live[quad_indices]]

        if len(quad_indices) == 0:
            rows, cols, data = self._tri_stiffness_assembly(tri_indices, p, n)
        elif len(tri_indices) == 0:
            rows, cols, data = self._quad_stiffness_assembly(quad_indices, p, n)
        else:
            rows, cols, data = self._mixed_stiffness_assembly(tri_indices, quad_indices, p, n)

        # Interior RHS = 0 per Balendran/MATLAB FEMSmooth.m (#173 fix); only the
        # optional size springs add a load.
        F = np.zeros(2 * n)
        if size_fn is not None:
            s_rows, s_cols, s_data, F = self._size_spring_stiffness(size_fn, p, n)
            rows, cols, data = (np.concatenate([rows, s_rows]),
                                np.concatenate([cols, s_cols]),
                                np.concatenate([data, s_data]))

        K = csr_matrix((data, (rows, cols)), shape=(2*n, 2*n))

        pinned = self._smoother_pinned_nodes(quad_indices, freeze_quad_nodes)
        # A vertex without an element has no stiffness: keep it where it is.
        loose = np.ones(n, dtype=bool)
        loose[self.connectivity_list[live].ravel()] = False
        if loose.any():
            pinned = set(pinned) | set(np.flatnonzero(loose).tolist())

        if solver == "direct":
            c = self._solve_pinned_penalty(K, F, p, pinned, kinf)
        elif solver in ("iterative", "minres"):
            c = self._solve_pinned_minres(K, F, p, pinned, n, tol, maxiter)
        else:
            raise ValueError(
                f"unknown solver {solver!r}; expected 'direct' or 'iterative'")
        new_xy = c.reshape(-1, 2)
        # The kinf penalty and the MINRES reduction only approximate the pin;
        # restore pinned nodes exactly so boundary displacement is 0.
        if pinned:
            pin_idx = np.fromiter(pinned, dtype=np.intp, count=len(pinned))
            new_xy[pin_idx] = p[pin_idx]
        domain_diag = float(np.linalg.norm(np.ptp(p, axis=0)))
        max_disp = float(np.max(np.linalg.norm(new_xy - p, axis=1)))
        if not np.isfinite(c).all() or max_disp > domain_diag:
            return self.points.copy()
        if size_fn is not None:
            new_xy = self._backtrack_to_valid(p, new_xy)
        new_points = np.zeros_like(self.points)
        new_points[:, :2] = new_xy
        new_points[:, 2] = self.points[:, 2]
        return new_points

    def advancing_front_boundary_edges(self) -> List[int]:
        """
        Get boundary edge IDs for advancing-front mesh generation.

        Returns edge IDs on the current mesh boundary, suitable for placing
        new elements during advancing-front generation.

        Returns:
            List of boundary edge IDs (sorted)

        Complexity:
            Time: O(n_edges)
            Space: O(n_boundary_edges)

        Example:
            >>> boundary = mesh.advancing_front_boundary_edges()
            >>> for edge_id in boundary:
            ...     v1, v2 = mesh.edge2vert(edge_id)[0]
        """
        boundary_edge_ids = self.boundary_edges()
        return sorted(boundary_edge_ids.tolist())

    def add_advancing_front_element(
        self, vertices: List[int], elem_type: str = "tri"
    ) -> int:
        """
        Add element to mesh during advancing-front generation.

        Adds a single element (triangle or quad) to the mesh and updates all
        adjacency structures. This is the primary method for MADMESHR advancing-front
        generation. Elements are added in order; mesh is valid after each call.

        Parameters:
            vertices: Vertex indices for new element
                - Triangle: [v0, v1, v2]
                - Quad: [v0, v1, v2, v3]
            elem_type: Element type ('tri' or 'quad')

        Returns:
            ID of newly added element

        Raises:
            ValueError: If vertices out of range or elem_type invalid
            RuntimeError: If adjacency update fails

        Complexity:
            Time: O(n_elems): each call copies the element table and rebuilds all
                adjacencies. To add many elements, build one mesh from the whole table.
            Space: O(n_elems)

        Example:
            >>> new_elem_id = mesh.add_advancing_front_element([v1, v2, v3], 'tri')
            >>> print(f"Added element {new_elem_id}")
        """
        if elem_type not in ("tri", "quad"):
            raise ValueError(f"Invalid elem_type: {elem_type}. Use 'tri' or 'quad'.")

        # Validate vertices
        for v in vertices:
            if not 0 <= v < self.n_verts:
                raise ValueError(f"Vertex {v} out of range [0, {self.n_verts})")

        # Detect connectivity format (3-column all triangles or 4-column mixed)
        elem_cols = self.connectivity_list.shape[1]

        # Prepare new element with matching format
        if elem_type == "tri":
            if len(vertices) != 3:
                raise ValueError(f"Triangle requires 3 vertices, got {len(vertices)}")
            if elem_cols == 3:
                new_elem = np.array(vertices)  # Pure triangle format
            else:
                new_elem = np.array(vertices + [vertices[0]])  # Pad to 4-column
        else:  # quad
            if len(vertices) != 4:
                raise ValueError(f"Quad requires 4 vertices, got {len(vertices)}")
            if elem_cols != 4:
                raise ValueError("Cannot add quad to triangle-only mesh (3-column connectivity)")
            new_elem = np.array(vertices)

        # Add to connectivity
        new_elem_id = self.n_elems
        self.connectivity_list = np.vstack([self.connectivity_list, new_elem])
        self.n_elems = self.connectivity_list.shape[0]  # Update element count

        # Rebuild adjacencies (invalidates layers)
        self._build_adjacencies()
        self.layers = {}  # Clear layers since mesh changed
        self._invalidate_spatial_indices()

        return new_elem_id

    def remove_boundary_loop(self, edge_ids: List[int]) -> None:
        """
        Remove boundary loop elements (residual closure).

        Removes elements adjacent to the specified boundary edges. Used in
        advancing-front generation to discard the residual boundary loop
        when it shrinks to ≤4 vertices.

        Parameters:
            edge_ids: List of boundary edge IDs to remove adjacent elements

        Raises:
            ValueError: If any edge_id is out of range or not a boundary edge

        Complexity:
            Time: O(m + n) where m = number of edges, n = mesh size
            Space: O(m) for tracking removals

        Example:
            >>> small_boundary = [e1, e2, e3, e4]
            >>> mesh.remove_boundary_loop(small_boundary)
        """
        # Collect elements to remove (before any deletion)
        elems_to_remove = set()

        for edge_id in edge_ids:
            if not 0 <= edge_id < self.n_edges:
                raise ValueError(f"Edge {edge_id} out of range [0, {self.n_edges})")

            # Get adjacent elements
            e1, e2 = self.edge2elem(edge_id)[0]

            # Boundary edge: e2 == -1, remove e1
            if e2 == -1:
                if e1 >= 0:
                    elems_to_remove.add(e1)
            else:
                # Interior edge: remove both (or neither if not at boundary)
                # For now, only handle boundary edges
                pass

        if len(elems_to_remove) == 0:
            return  # Nothing to remove

        # Create mask for elements to keep
        keep_mask = np.ones(self.n_elems, dtype=bool)
        for elem_id in elems_to_remove:
            if elem_id < len(keep_mask):
                keep_mask[elem_id] = False

        # Remove elements (keeping valid indices)
        self.connectivity_list = self.connectivity_list[keep_mask]
        self.n_elems = self.connectivity_list.shape[0]  # Update element count

        # Rebuild adjacencies (will create new valid indices)
        self._build_adjacencies()
        self.layers = {}  # Clear layers
        self._invalidate_spatial_indices()

    def pinch_points(self, width_threshold: float = 0.5) -> List[int]:
        """
        Identify bottleneck vertices (pinch points) in the mesh.

        Detects vertices where the local mesh width drops below a threshold.
        Useful for domain splitting in advancing-front generation.

        Parameters:
            width_threshold: Relative width threshold [0, 1]
                - Vertices where min_neighbor_distance / max_neighbor_distance < threshold
                  are considered pinch points

        Returns:
            List of vertex IDs identified as pinch points (sorted)

        Complexity:
            Time: O(n_verts * avg_degree)
            Space: O(n_pinch_points)

        Example:
            >>> pinches = mesh.pinch_points(width_threshold=0.3)
            >>> for v in pinches:
            ...     print(f"Bottleneck at vertex {v}")
        """
        pinches = []

        for vert_id in range(self.n_verts):
            edges = self.get_vertex_edges(vert_id)

            if len(edges) < 2:  # pragma: no cover -- unreachable: every valid-mesh vertex has >=2 incident edges
                continue

            # Compute distances to neighbors
            distances = []
            for edge_id in edges:
                v1, v2 = self.edge2vert(edge_id)[0]
                other_vert = v2 if v1 == vert_id else v1
                p1, p2 = self._corner_xy(np.array([vert_id, other_vert]))
                dist = np.linalg.norm(p2 - p1)
                distances.append(dist)

            if len(distances) >= 2:
                min_dist = min(distances)
                max_dist = max(distances)
                if max_dist > 0:
                    ratio = min_dist / max_dist
                    if ratio < width_threshold:
                        pinches.append(vert_id)

        return sorted(pinches)

    def copy( self ) -> "CHILmesh":
        """ Returns: a deep copy of the  new CHILmesh object with the same properties."""
        return deepcopy(self)

    def admesh_metadata(self) -> dict:
        """
        Return a metadata dictionary compatible with the Valence catalog schema.

        The returned dict contains all fields that Valence expects from a
        mesh record: node count, element count, element type, and bounding box.
        Designed to be callable on a ``compute_layers=False`` mesh for fast bulk
        loading.

        Returns:
            dict with keys:
                - 'node_count' (int)
                - 'element_count' (int)
                - 'element_type' (str): 'Triangular', 'Quadrilateral' or 'Mixed-Element'
                - 'bounding_box' (dict): with keys 'min_x', 'max_x', 'min_y', 'max_y', the range of the
                  stored coordinates. For a mesh across the date line that is nearly -180 to 180, also when
                  the mesh itself is narrow.

        Example:
            >>> mesh = CHILmesh.from_admesh_domain(record)
            >>> info = mesh.admesh_metadata()
            >>> print(info['node_count'])
        """
        type_map = {"Triangular": "Triangular", "Quadrilateral": "Quadrilateral", "Mixed-Element": "Mixed-Element"}
        xy = self.points[:, :2]
        bounding_box = {
            "min_x": float(xy[:, 0].min()),
            "min_y": float(xy[:, 1].min()),
            "max_x": float(xy[:, 0].max()),
            "max_y": float(xy[:, 1].max()),
        }
        return {
            "node_count": self.n_verts,
            "element_count": self.n_elems,
            "element_type": type_map.get(self.type, "Triangular"),
            "bounding_box": bounding_box,
        }

    @classmethod
    def from_admesh_domain(cls, record: object, compute_layers: bool = True, compute_adjacencies: Opt[bool] = None) -> "CHILmesh":
        """
        Construct a CHILmesh from an Valence catalog record.

        The catalog record is duck-typed: any object with ``connectivity``
        (ndarray, n_elems × 3|4) and ``points`` (ndarray, n_verts × 2|3)
        attributes qualifies. This avoids a hard dependency on the
        ``valence_domains`` package — consumers can pass any compatible object.

        Alternatively, a record that names a mesh file is read with the
        matching reader. The file is ``record.path`` when that exists, else
        ``record.filename``. ``record.type``, or ``record.format`` in current
        Valence records, names the reader (upper or lower case):
        - "SMS_2DM" or "2dm": read_from_2dm
        - "fort14", "ADCIRC" or "ADCIRC_GRD": read_from_fort14
        - none: read_from_fort14; any other: the same with a UserWarning

        Parameters:
            record: An object with ``.connectivity`` and ``.points`` attributes,
                or with ``.path`` or ``.filename`` for file-based loading.
                Optionally ``.grid_name`` (str) for naming the mesh.
            compute_layers: If False, skip layerization for fast init.
            compute_adjacencies: Forwarded to the file reader / constructor. (#192)

        Returns:
            A CHILmesh instance.

        Raises:
            FileNotFoundError: If the record names a file that is not on this
                computer. A Valence record's ``load()`` downloads it and
                returns the path; pass that to :meth:`load`.

        Example:
            >>> from valence_domains import get_mesh
            >>> record = get_mesh("WNAT/hagen@v1")
            >>> mesh = CHILmesh.from_admesh_domain(record)  # a mesh of a local registry
            >>> mesh = CHILmesh.load(record.load())         # or a downloaded one
        """
        # A file, unless the record holds the arrays; then only ``filename`` asks for one.
        filename = getattr(record, "filename", None)
        has_arrays = getattr(record, "connectivity", None) is not None and getattr(record, "points", None) is not None
        path = None if has_arrays and filename is None else getattr(record, "path", None)
        names = [Path(name) for name in (path, filename) if name is not None]
        if names:
            filepath = next((name for name in names if name.exists()), None)
            if filepath is None:
                raise FileNotFoundError(
                    f"File not found: {names[0]}. "
                    "If using Valence, call mesh_record.load() first and pass the path it returns to CHILmesh.load()."
                )

            record_type = getattr(record, "type", None)
            if record_type is None:
                record_type = getattr(record, "format", None)
            kind = "adcirc" if record_type is None else str(record_type).lower()
            if kind not in ("sms_2dm", "2dm", "fort14", "adcirc", "adcirc_grd"):
                warnings.warn(
                    f"Unrecognised mesh type '{record_type}', falling back to ADCIRC reader.",
                    UserWarning,
                    stacklevel=2,
                )
            reader = cls.read_from_2dm if kind in ("sms_2dm", "2dm") else cls.read_from_fort14
            return reader(filepath, compute_layers=compute_layers, compute_adjacencies=compute_adjacencies,
                          _stacklevel=3)

        # Fall through to duck-typed path (connectivity + points attributes)
        name = getattr(record, "grid_name", None)
        return cls(
            connectivity=np.asarray(record.connectivity),
            points=np.asarray(record.points),
            grid_name=name,
            compute_layers=compute_layers,
            compute_adjacencies=compute_adjacencies,
        )

    def save(self, filename: str, *, crs: Opt[str] = None, limits=None,
             strict: bool = False) -> None:
        """
        Save the mesh to a file.

        Supported formats: ADCIRC fort.14 (`.14`, `.fort14`), SMS 2dm (`.2dm`),
        SCHISM hgrid (`.gr3`), experimental `.chil` container.

        Parameters:
            filename: Output file path (format inferred from extension).
            crs: CRS label recorded in a `.chil` manifest (``None`` records
                ``"unknown"``). Coordinates are not transformed. Any other
                target with a non-None ``crs`` raises ``ValueError``.
            limits: ``chil_io.ChilLimits`` for a `.chil` target; ignored otherwise.
            strict: For `.14`, `.fort14` and `.chil` targets, raise ``ValueError``
                before any file is created when the write would lose barrier
                data or nodestring segments (default: warn once). Ignored for
                `.2dm` and `.gr3`.

        Raises:
            ValueError: If the file format is not recognized, or ``crs`` is
                given for a non-`.chil` target.

        Example:
            >>> mesh.save("output.14")
            >>> mesh.save("output.2dm")
            >>> mesh.save("output.chil", crs="EPSG:4326")  # label only, no transform
            >>> from chilmesh.chil_io import ChilLimits
            >>> mesh.save("small.chil", limits=ChilLimits(max_members=8))
        """
        path = Path(filename)
        suffix = path.suffix
        is_chil = suffix.lower() == ".chil"
        if crs is not None and not is_chil:
            raise ValueError("crs is only supported for a .chil target")
        if is_chil:
            from . import chil_io
            chil_io.save_chil(self, filename, crs=crs, limits=limits, strict=strict,
                              _stacklevel=3)
        elif suffix in (".14", ".fort14"):
            write_fort14(self, filename, strict=strict, _stacklevel=3)
        elif suffix == ".2dm":
            self.write_to_2dm(filename)
        elif suffix == ".gr3":
            self.write_to_gr3(filename)
        else:
            raise ValueError(f"Unrecognized file format: {suffix!r}. Supported: .14, .fort14, .2dm, .gr3, .chil")

    @classmethod
    def load(cls, filename: str, compute_layers: bool = True, compute_adjacencies: Opt[bool] = None, *, limits=None, strict: bool = True) -> "CHILmesh":
        """
        Load a mesh from a file.

        Supported formats: ADCIRC fort.14 (`.14`, `.fort14`), SMS 2dm (`.2dm`),
        SCHISM hgrid (`.gr3`), NetCDF (`.nc`, UGRID or ADCIRC output, needs the
        ``netcdf`` extra; see :meth:`read_from_netcdf`), experimental `.chil`
        container.

        Parameters:
            filename: Input file path.
            compute_layers: If False, skip layerization for fast init.
            compute_adjacencies: Forwarded to the reader. (#192)
            limits: ``chil_io.ChilLimits`` for a `.chil` file; ignored otherwise.
            strict: Forwarded to ``read_from_fort14`` (`.14`, `.fort14`) and
                ``read_from_2dm`` (`.2dm`); ignored for `.chil`, `.gr3` and
                `.nc`, which are always strict. Default True raises on a short
                element row or a non-integer node id; False reads the old
                lossy way and warns. (#364)

        Returns:
            A CHILmesh instance.

        Raises:
            FileNotFoundError: If the file does not exist.
            ValueError: If the file format is not recognized, or a `.14` or
                `.2dm` file has a malformed element row (``Fort14ParseError``
                for fort.14, a subclass of ``ValueError``).

        Example:
            >>> mesh = CHILmesh.load("input.14")
            >>> mesh = CHILmesh.load("output.chil", limits=ChilLimits(max_member_bytes=2**20))
        """
        path = Path(filename)
        if not path.exists():
            raise FileNotFoundError(f"File not found: {filename}")
        if path.suffix.lower() == ".chil":
            from . import chil_io
            return chil_io.load_chil(path, compute_layers=compute_layers,
                                     compute_adjacencies=compute_adjacencies, limits=limits,
                                     _stacklevel=3)
        if path.suffix in (".14", ".fort14"):
            return cls.read_from_fort14(path, compute_layers=compute_layers, compute_adjacencies=compute_adjacencies,
                                        strict=strict, _stacklevel=3)
        elif path.suffix == ".2dm":
            return cls.read_from_2dm(path, compute_layers=compute_layers, compute_adjacencies=compute_adjacencies,
                                     strict=strict, _stacklevel=3)
        elif path.suffix == ".gr3":
            return cls.read_from_gr3(path, compute_layers=compute_layers, compute_adjacencies=compute_adjacencies,
                                     _stacklevel=3)
        elif path.suffix == ".nc":
            return cls.read_from_netcdf(path, compute_layers=compute_layers, compute_adjacencies=compute_adjacencies,
                                        _stacklevel=3)
        else:
            raise ValueError(f"Unrecognized file format: {path.suffix!r}. "
                             "Supported: .14, .fort14, .2dm, .gr3, .nc, .chil")

    def write_to_2dm(self, filename: str, *, nodestrings: bool = True) -> None:
        """Write mesh to SMS 2dm format.

        Serializes node coordinates (ND), element connectivity (E3T/E4Q) and,
        when ``nodestrings`` is true, one ``NS`` card group per boundary
        segment in ``boundary_segments``. Node order is kept and the last node
        of each string is negative (SMS convention). Meshes without boundary
        segments write no NS cards.

        Node and element ids are written as 1..N in mesh order. Sparse or
        non-sequential ids read from a file stay in ``source_node_ids`` /
        ``source_element_ids`` and are not reproduced; no id map is reported
        (only :meth:`write_to_gr3` reports one).

        Example:
            >>> import os, tempfile
            >>> from chilmesh import examples
            >>> mesh = examples.donut()
            >>> p = os.path.join(tempfile.mkdtemp(), "out.2dm")
            >>> mesh.write_to_2dm(p)
            >>> back = CHILmesh.read_from_2dm(p)
            >>> back.n_elems == mesh.n_elems, back.boundary_segments == mesh.boundary_segments
            (True, True)

        Raises ``ValueError`` if a coordinate or depth is NaN or infinite.

        Tested by: tests/test_2dm_nodestrings.py::test_tri_nodestrings_roundtrip.
        """
        segs = (getattr(self, 'boundary_segments', None) or []) if nodestrings else []
        conn = live_connectivity(self.connectivity_list, "2dm write")
        check_finite(self.points, "2dm write")
        with open(filename, 'w', encoding='utf-8', newline='\n') as f:
            f.write("MESH2D\n")
            for i, elem in enumerate(conn):
                if elem.size == 3 or (elem.size == 4 and elem[3] == elem[0]):
                    verts = elem[:3]
                    f.write(f"E3T {i+1} {' '.join(str(v+1) for v in verts)}\n")
                else:
                    verts = elem[:4]
                    f.write(f"E4Q {i+1} {' '.join(str(v+1) for v in verts)}\n")
            for i, pt in enumerate(self.points):
                f.write(f"ND {i+1} {pt[0]:.10f} {pt[1]:.10f} {pt[2]:.10f}\n")
            for seg in segs:
                ids = [int(n) + 1 for n in seg["nodes"]]
                if not ids:
                    continue
                ids[-1] = -ids[-1]
                for j in range(0, len(ids), 10):
                    f.write("NS " + " ".join(str(v) for v in ids[j:j + 10]) + "\n")

    def _write_2dm(self, filename: str) -> None:
        """Alias of :meth:`write_to_2dm` (kept for backward compatibility)."""
        self.write_to_2dm(filename)

    @classmethod
    def read_from_2dm(cls, filename: Path, compute_layers: bool = True, compute_adjacencies: Opt[bool] = None,
                      *, strict: bool = True, _stacklevel: int = 2) -> "CHILmesh":
        """
        Read mesh from SMS 2dm format.

        Parameters:
            filename: Path to the 2dm file.
            compute_layers: If False, skip layerization for fast init.
            compute_adjacencies: See :meth:`read_from_fort14`. (#192)
            strict: If True (default), an ``E3T`` or ``E4Q`` card with fewer
                than 3 or 4 node ids, a node id that is not an integer on an
                element card, or a numeric but non-integer token on an ``NS``
                card raises ``ValueError`` naming the line. Integer-valued
                forms (``3.0``, ``1e0``) are accepted. If False, the old
                lossy read is kept (short cards pad, ``1.9`` reads 1) and one
                :class:`~chilmesh.fort14_io.LenientParseWarning` names the
                first defect. (#364)

        Node ids need not run 1..N. Elements and ``NS`` strings are remapped
        through the ids in file order; when the ids are not 1..N the file ids
        are kept in ``source_node_ids`` / ``source_element_ids``.

        Raises:
            ValueError: duplicate node id, an element or nodestring that
                references an unknown node id, or (``strict=True``) a short
                element card or a non-integer node id.

        Returns:
            A CHILmesh instance. ``NS`` nodestring cards fill
            ``boundary_segments`` (kind ``"nodestring"``, 0-based node ids,
            order kept). Other SMS cards are ignored.
        """
        filename = Path(filename)
        nodes = {}
        elems = []
        elem_ids: list = []
        strings: list = []
        cur_ns: list = []
        has_mixed = False
        has_tri = False
        has_quad = False

        notes = None if strict else []

        def _card_ids(parts, n, ln):
            # Node ids of an E3T/E4Q card (#364). Strict: arity and integer checks.
            ids = parts[2:2 + n]
            lead = f"2dm line {ln}: "
            if len(ids) != n:
                msg = f"{lead}{parts[0]} element {parts[1]} needs {n} node ids, found {len(ids)}"
                if notes is None:
                    raise ValueError(msg)
                notes.append(msg)
            try:
                return [_int_token(x, "node id", notes, ctx=f"element {parts[1]} has ", lead=lead)
                        for x in ids]
            except ValueError as e:
                if notes is None:
                    raise ValueError(f"{lead}{e}") from None
                raise

        with open(filename, encoding='utf-8') as f:
            for ln, line in enumerate(f, 1):
                parts = line.split()
                if not parts:
                    continue
                if parts[0] == 'E3T':
                    # E3T: elem_id n1 n2 n3 material_id
                    # Take only vertex indices (parts[2:5]), skip material_id
                    vertices = _card_ids(parts, 3, ln)
                    elems.append(vertices)
                    elem_ids.append(int(parts[1]))
                    has_tri = True
                elif parts[0] == 'E4Q':
                    # E4Q: elem_id n1 n2 n3 n4 material_id
                    # Take only vertex indices (parts[2:6]), skip material_id
                    vertices = _card_ids(parts, 4, ln)
                    elems.append(vertices)
                    elem_ids.append(int(parts[1]))
                    has_quad = True
                elif parts[0] == 'ND':
                    nid = int(parts[1])
                    if nid in nodes:
                        raise _MeshIdError(f"2dm duplicate node id {nid}")
                    nodes[nid] = [float(x) for x in parts[2:]]
                elif parts[0] == 'NS':
                    # NS: up to 10 node ids per card; a negative id ends the string.
                    for tok in parts[1:]:
                        try:
                            float(tok)
                        except ValueError:
                            break  # a name or comment after the node ids
                        try:
                            v = _int_token(tok, "node id", notes, ctx="nodestring has ",
                                           lead=f"2dm line {ln}: ")
                        except ValueError as e:
                            if notes is not None:
                                break  # old behaviour: nan ends the card
                            raise ValueError(f"2dm line {ln}: {e}") from None
                        if v < 0:
                            cur_ns.append(-v)
                            strings.append(cur_ns)
                            cur_ns = []
                            break  # the rest (e.g. a string id) is not node ids (#373)
                        else:
                            cur_ns.append(v)
                # all other cards (BEG, GM, BCP, MAT, ...) are ignored
        if cur_ns:
            strings.append(cur_ns)

        if not nodes:
            raise ValueError("No nodes found in 2dm file")

        # Check if mixed-element mesh
        has_mixed = has_tri and has_quad

        # Ids need not run 1..N: map each id to its file-order index.
        node_ids = list(nodes.keys())
        n_nodes = len(node_ids)
        order, node_src, pos = _plan_ids(node_ids, "2dm")
        pts = np.zeros((n_nodes, 3))
        for k, coords in enumerate(nodes.values()):
            pts[k] = coords if len(coords) == 3 else coords + [0.0]
        if order is not None:
            pts = pts[order]
        for k, elem in enumerate(elems):
            elems[k] = [_lookup_id(pos, n_nodes, v, f"element {elem_ids[k]}", "2dm")
                        for v in elem]
        strings = [[_lookup_id(pos, n_nodes, v, "nodestring", "2dm") for v in ns]
                   for ns in strings]
        elem_order, elem_src, _ = _plan_ids(elem_ids, "2dm", "element")
        if elem_order is not None:
            elems = [elems[j] for j in elem_order]

        # Handle padding for mixed-element meshes
        if has_mixed:
            # Pad triangles to 4 columns by repeating first vertex
            padded_elems = []
            for elem in elems:
                if len(elem) == 3:
                    padded_elems.append([elem[0], elem[1], elem[2], elem[0]])
                else:
                    padded_elems.append(elem)
            conn = np.array(padded_elems, dtype=int)
        else:
            conn = np.array(elems, dtype=int)
        mesh = cls(connectivity=_OwnTable(conn), points=pts,
                   grid_name=filename.stem, compute_layers=compute_layers,
                   compute_adjacencies=compute_adjacencies)
        mesh.boundary_segments = [
            {"kind": "nodestring", "ibtype": None, "nodes": np.array(ns, dtype=int)}
            for ns in strings
        ]
        _set_source_ids(mesh, node_src, elem_src)
        _warn_lenient("2dm", notes, _stacklevel)
        return mesh

    @classmethod
    def read_from_fort14(
        cls,
        filename: Path,
        compute_layers: bool = True,
        compute_adjacencies: Opt[bool] = None,
        *,
        _progress=None,
        report: bool = False,
        strict: bool = True,
        _stacklevel: int = 2,
    ) -> "CHILmesh":
        """
        Read mesh from ADCIRC fort.14 format.

        Parameters:
            filename: Path to the fort.14 file.
            compute_layers: If False, skip layerization for fast init.
            compute_adjacencies: Whether to build adjacency dicts. ``None``
                (default) tracks ``compute_layers``; set True with
                ``compute_layers=False`` for a fast adjacency-only load, or
                False with ``compute_layers=False`` for a bare conn+pts mesh.
                Forced True when ``compute_layers=True``. (#192)
            report: If True, also set ``mesh.last_fort14_report`` to a
                :class:`~chilmesh.fort14_io.Fort14Report` listing missing,
                defaulted and dropped fields per block, ``IBTYPEE`` first.
                The return value is unchanged. Default False sets nothing.
                The report covers reads only: it says what this reader
                missed, defaulted or dropped, and nothing about what a
                write would emit. (#311)
            strict: If True (default), an element row that lists fewer node
                ids than it declares, or a node id that is not an integer,
                raises :class:`~chilmesh.fort14_io.Fort14ParseError` naming
                the line and element. Integer-valued float forms (``3.0``,
                ``1e0``) are accepted, tokens after the declared node count
                are ignored, and the arity is not limited to 3 or 4. If
                False, the old lossy read is kept (a short row is padded,
                ``1.9`` reads 1) and one
                :class:`~chilmesh.fort14_io.LenientParseWarning` names the
                first defect; a clean file warns nothing. A fractional IBTYPE
                or IBTYPEE token reads as ``None`` with a ``UserWarning`` when
                strict, and truncates when not. (#364)

        Returns:
            A CHILmesh instance with boundary_segments populated from
            NOPE (open) and NBOU (flow) boundary records.

        Node ids need not run 1..N. Elements and boundary node lists are
        remapped through the ids in file order; when the ids are not 1..N the
        file ids are kept in ``source_node_ids`` / ``source_element_ids``.
        Elements whose ids are 1..N in another order keep the file order, with
        the ids in ``source_element_ids``; nodes are put in id order.

        Raises:
            ValueError: duplicate node id, or an element or boundary that
                references an unknown node id.
            Fort14ParseError: a file that ends inside the node or element
                table, a node row without a depth beside rows that have one,
                a negative count, or a node row where a boundary segment
                header must stand; (``strict=True``) a short element row, a
                non-integer node id, or a boundary row that is not a number. A
                subclass of ``ValueError``.

        Warns:
            UserWarning: barrier heights, coefficients and back nodes are not
                kept (:func:`~chilmesh.fort14_io.read_fort14_raw` reads them);
                no node row has a depth, and 0.0 is used; the NETA or NVEL
                total differs from the node rows.
            TruncatedBoundaryWarning: (``strict=False``) the boundary block ends
                before all the segments and nodes it declares. The default
                raises Fort14ParseError.
        """
        filename = Path(filename)
        notes = None if strict else []
        with closing(TextLines.from_file(filename)) as lines:
            mesh = cls._from_fort14_lines(
                lines, compute_layers, compute_adjacencies, _progress=_progress, notes=notes,
                _warn_path=filename, _stacklevel=_stacklevel + 1)
            _warn_lenient("fort.14", notes, _stacklevel)
            if report:
                from .fort14_io import _build_report, read_fort14_raw
                try:
                    raw = read_fort14_raw(filename, strict=strict, _stacklevel=None)
                    mesh.last_fort14_report = _build_report(lines, raw, mesh_level=True)
                except Exception as e:  # the report must never fail a load that succeeded
                    from .fort14_io import Fort14Report, Fort14ReportEntry
                    mesh.last_fort14_report = Fort14Report([Fort14ReportEntry(
                        "file", "parse", "dropped", 1, [],
                        f"report failed: {type(e).__name__}: {e}")])
        return mesh

    @classmethod
    def _from_fort14_lines(
        cls,
        lines: list,
        compute_layers: bool = True,
        compute_adjacencies: Opt[bool] = None,
        *,
        _progress=None,
        notes: Opt[list] = None,
        _warn_path=None,
        _stacklevel: int = 3,
    ) -> "CHILmesh":
        """Build a mesh from the lines of a fort.14 file (private).

        ``notes=None`` is the strict read (#364). A list selects the lenient
        read and collects the defects it tolerates. With ``_warn_path`` set, a
        boundary block that ends early warns once, naming that path (#364).
        """
        path = "fort.14" if _warn_path is None else _warn_path
        level = None if _warn_path is None else _stacklevel
        if len(lines) < 2:
            raise Fort14ParseError(f"{path}: too short to be a fort.14 file")
        i = 0
        grid_name = lines[i].strip(); i += 1
        parts = lines[i].split(); i += 1
        try:
            n_elems, n_verts = int(parts[0]), int(parts[1])
        except (IndexError, ValueError):
            raise Fort14ParseError(f"{path}: line 2: expected the element and node counts, "
                                   f"found {' '.join(parts)!r}") from None
        _check_table(lines, i, n_verts, "node", path)
        _check_table(lines, i + n_verts, n_elems, "element", path)

        with _track("Reading fort.14", "record", n_verts + n_elems,
                    past="Read", _progress=_progress) as _t:
            node_ids: list = []
            elem_ids: list = []
            fast = _fast_fort14_points(lines, i, n_verts)
            bare = []
            if fast is not None:  # ids are 1..N in order, and all rows have a depth or none has
                if len(lines[i].split()) < 4:
                    bare = range(i + 1, i + 1 + n_verts)
                (pts, i), node_src, pos = fast, None, None
            else:
                pts, i = _read_fort14_points(lines, i, n_verts, node_ids, bare)
                node_ids = np.fromiter(map(int, node_ids), np.int64, len(node_ids))
                order, node_src, pos = _plan_ids(node_ids, "fort.14")
                if order is not None:
                    pts = pts[order]
            _check_depths(bare, n_verts, path, notes, level)
            _t.tick(n_verts)
            fast = _fast_fort14_connectivity(lines, i, n_elems, n_verts, None) if pos is None else None
            if fast is not None:
                (conn, i), elem_src = fast, None
            else:
                conn, i = _read_fort14_connectivity(lines, i, n_elems, n_verts, pos, elem_ids, notes)
                elem_order, elem_src, _ = _plan_ids(elem_ids, "fort.14", "element")
                if elem_order is not None:
                    conn = conn[elem_order]
            _t.tick(n_elems)

        mesh = cls(
            connectivity=_OwnTable(conn),
            points=pts,
            grid_name=grid_name,
            compute_layers=False,
            compute_adjacencies=False,
            build_spatial_indices=False,  # deferred once below (#340)
        )

        _check_boundary_block(lines, i, path, level, lenient=notes is not None)

        # --- parse boundary segments (#129) ---
        lost: list = []
        boundary_segments, boundaries_present = _read_fort14_boundary_segments(
            lines, i, (pos, n_verts), notes, _warn_path, _stacklevel, lost)
        if lost and level is not None:
            warnings.warn(
                f"{path}: the heights, coefficients and back nodes of {len(lost)} barrier or periodic segment(s) "
                f"(ibtype {', '.join(map(str, sorted(set(lost))))}) are not kept; "
                "read_fort14_raw reads them", UserWarning, stacklevel=level)

        mesh.boundary_segments = boundary_segments
        mesh.boundaries_present = boundaries_present
        _set_source_ids(mesh, node_src, elem_src)

        # Default compute_adjacencies follows compute_layers (mirrors __init__).
        if compute_adjacencies is None:
            compute_adjacencies = compute_layers
        if compute_layers:
            compute_adjacencies = True

        # Now run adjacencies + layerization with segments in place.
        if compute_layers:
            mesh._build_adjacencies()
            mesh._peel(_progress=_progress)
        elif compute_adjacencies:
            mesh._build_adjacencies()
        mesh._defer_spatial_indices()

        return mesh


_FORT14_BARRIERS = _IBTYPE_1SIDED_BARRIER | _IBTYPE_2SIDED_BARRIER
_FORT14_PAIRED = _FORT14_BARRIERS | {94}  # and periodic boundaries: more than the node id in a row

# Default id map for direct helper calls: dense ids, no upper bound.
_NO_NMAP = (None, 1 << 62)


class _MeshIdError(ValueError):
    """A node id in a mesh file is duplicated, unknown or out of range.

    Raised by the fort.14 and 2dm readers; never swallowed by the boundary
    reader. Messages name the file format (``fort.14`` or ``2dm``).
    """


def _sorted_unique(a: np.ndarray) -> np.ndarray:
    """``np.unique`` as int; a plain sort is faster on the short arrays of a peel."""
    a = np.sort(a, axis=None).astype(int, copy=False)
    return a[np.concatenate([[True], a[1:] != a[:-1]])] if len(a) else a


def _plan_ids(ids, fmt: str, kind: str = "node") -> tuple:
    """Classify file ids; return ``(order, source_ids, pos)``.

    * ids exactly ``1..N`` in order: ``(None, None, None)``.
    * node ids a permutation of ``1..N``: ``order`` sorts rows so row ``id-1``
      is the row with that id; no ``source_ids``, ``pos`` is None (ids are dense).
    * element ids a permutation of ``1..N``: no ``order``, the rows keep the
      file order; ``source_ids`` are the ids in that order.
    * truly sparse ids: rows in sorted-id order, ``source_ids`` the sorted ids,
      ``pos`` an ``{id: index}`` dict.

    A duplicate node id raises :class:`_MeshIdError`; repeated element ids keep
    file order with no ``source_ids``.
    """
    ids = np.asarray(ids, dtype=np.int64)
    n = len(ids)
    ref = np.arange(1, n + 1)
    if np.array_equal(ids, ref):
        return None, None, None
    order = np.argsort(ids, kind="stable")
    srt = ids[order]
    dup = np.flatnonzero(srt[1:] == srt[:-1])
    if len(dup):
        if kind == "element":
            return None, None, None  # repeated element ids: keep file order
        raise _MeshIdError(f"{fmt} duplicate {kind} id {int(srt[dup[0]])}")
    if np.array_equal(srt, ref):
        return (None, ids, None) if kind == "element" else (order, None, None)
    return order, srt, {int(v): k for k, v in enumerate(srt)}


def _lookup_id(pos, n: int, nid: int, what: str, fmt: str) -> int:
    """Index of file node id ``nid``: via ``pos`` if sparse, else ``nid - 1``."""
    if pos is None:
        if 1 <= nid <= n:
            return nid - 1
    elif nid in pos:
        return pos[nid]
    raise _MeshIdError(f"{fmt} {what} references unknown node id {nid}")


def _set_source_ids(mesh, node_src, elem_src) -> None:
    """Record on ``mesh`` the file ids, row by row, that are not ``1..N`` in order."""
    if node_src is not None:
        mesh.source_node_ids = np.asarray(node_src, dtype=np.int64)
    if elem_src is not None:
        mesh.source_element_ids = np.asarray(elem_src, dtype=np.int64)


def _fast_fort14_points(lines, i: int, n_verts: int):
    """Bulk node parse for ids ``1..N`` in order; None to fall back."""
    def pick(rows):
        if rows.shape[1] == 3:  # no depth
            return np.column_stack([rows[:, 1:], np.zeros(len(rows))])
        return rows[:, 1:4] if rows.shape[1] > 3 else None

    pts = number_rows(lines, i, n_verts, np.float64, pick)
    return None if pts is None else (pts, i + n_verts)


def _fast_fort14_connectivity(lines, i: int, n_elems: int, n_verts: int, ids_out):
    """Bulk element parse for a dense, single-size file; None to fall back."""
    def pick(rows):
        k = rows.shape[1] - 2
        if k not in (3, 4) or not (rows[:, 1] == k).all():
            return None
        conn = rows[:, 2:]
        if conn.min() < 1 or conn.max() > n_verts:
            return None  # let the loop raise the exact message
        return conn - 1

    conn = number_rows(lines, i, n_elems, np.int64, pick)
    if conn is None:
        return None
    if ids_out is not None:
        ids_out.extend(range(1, n_elems + 1))
    return conn.astype(int, copy=False), i + n_elems


def _read_fort14_points(lines: list, i: int, n_verts: int, ids_out: Opt[list] = None,
                        bare: Opt[list] = None) -> tuple:
    """Parse ``n_verts`` node rows starting at line ``i``.

    If ``ids_out`` is a list, the file node ids are appended to it in file order.
    If ``bare`` is a list, the 1-based line numbers of rows without a depth are.

    Returns
    -------
    tuple
        ``(points, next_line_index)`` with ``points`` of shape ``(n_verts, 3)``.
        Rows are positional; node ids are reported through ``ids_out``.
    """
    pts = np.zeros((n_verts, 3))
    try:
        for j, row in enumerate(each_row(lines, i, n_verts)):
            p = row.split(); i += 1
            pts[j] = [float(p[1]), float(p[2]), float(p[3]) if len(p) > 3 else 0.0]
            if len(p) < 4 and bare is not None:
                bare.append(i)
            if ids_out is not None:
                ids_out.append(p[0])  # raw token; converted in one C-level pass
    except (IndexError, ValueError) as e:
        why = "too few values" if isinstance(e, IndexError) else e
        raise Fort14ParseError(f"fort.14 line {i}: bad node row: {why}") from None
    return pts, i


def _read_fort14_connectivity(lines: list, i: int, n_elems: int, n_verts: int,
                              pos: Opt[dict] = None, ids_out: Opt[list] = None,
                              notes: Opt[list] = None) -> tuple:
    """Parse ``n_elems`` element rows starting at line ``i``.

    Triangles are padded to 4 columns (``[v0, v1, v2, v0]``) only when the
    file mixes triangles and quads.

    Parameters
    ----------
    lines : list
        Text lines of the fort.14 file.
    i : int
        Starting line index.
    n_elems : int
        Number of elements to parse.
    n_verts : int
        Total number of vertices; used to validate node ids when ``pos`` is None.
    pos : dict, optional
        Node id -> 0-based index map built from the file's node rows. When
        given, element node ids are looked up in it (ids need not run 1..N).
    ids_out : list, optional
        Receives the element ids in file order.
    notes : list, optional
        ``None`` (default) is the strict read (#364). A list selects the
        lenient read: a short row is padded and a fractional id truncated as
        before, and each defect is appended to ``notes``.

    Returns
    -------
    tuple
        ``(connectivity, next_line_index)`` with 0-based vertex ids.

    Raises
    ------
    Fort14ParseError
        Strict read only: a row lists fewer node ids than it declares, or a
        node id is not an integer. Integer-valued floats (``3.0``) pass.
    ValueError
        If any element references an unknown node id (with ``pos``: an id not
        in the file; without it: an id < 1 or > n_verts).
    """
    if pos is None:
        fast = _fast_fort14_connectivity(lines, i, n_elems, n_verts, ids_out)
        if fast is not None:
            return fast
    elem_verts = []
    elem_ids: list = []
    has_tri = False
    has_quad = False
    for row in each_row(lines, i, n_elems):
        p = row.split(); i += 1
        try:
            elem_id = int(p[0])
            n_verts_elem = int(p[1])
        except (IndexError, ValueError) as e:
            why = "too few values" if isinstance(e, IndexError) else e
            raise Fort14ParseError(f"fort.14 line {i}: bad element row: {why}") from None
        slc = p[2:2 + n_verts_elem]
        if len(slc) != n_verts_elem:  # i is now the 1-based line number of this row
            msg = (f"fort.14 line {i}: element {elem_id} declares {n_verts_elem} nodes, "
                   f"found {len(slc)}")
            if notes is None:
                raise Fort14ParseError(msg)
            notes.append(msg)
        try:
            node_ids_1based = [int(x) for x in slc]
        except ValueError:  # e.g. "3.0"
            try:
                node_ids_1based = [
                    _int_token(x, "node id", notes, ctx=f"element {elem_id} has ",
                               lead=f"fort.14 line {i}: ")
                    for x in slc]
            except ValueError as e:
                if notes is None:
                    raise Fort14ParseError(f"fort.14 line {i}: {e}") from None
                raise
        elem_ids.append(elem_id)
        if pos is not None:
            node_ids_1based = [_lookup_id(pos, n_verts, nid, f"element {elem_id}", "fort.14")
                               for nid in node_ids_1based]
        elem_verts.append(node_ids_1based)
        if n_verts_elem == 3:
            has_tri = True
        elif n_verts_elem == 4:
            has_quad = True
    if ids_out is not None:
        ids_out.extend(elem_ids)

    if has_tri and has_quad:
        # Mixed mesh: pad triangles to 4 cols by repeating first vertex.
        conn = np.array(
            [v if len(v) == 4 else [v[0], v[1], v[2], v[0]] for v in elem_verts],
            dtype=int,
        )
    else:
        conn = np.array(elem_verts, dtype=int)
    if pos is None:
        # Dense ids: vectorised range check on the 1-based ids, then shift.
        bad = (conn < 1) | (conn > n_verts)
        if bad.any():
            j = int(np.flatnonzero(bad.any(axis=1))[0])
            bad_ids = [nid for nid in elem_verts[j] if nid < 1 or nid > n_verts]
            raise _MeshIdError(
                f"fort.14 element {elem_ids[j]} references node id(s) {sorted(set(bad_ids))}; "
                f"valid ids are 1..{n_verts}"
            )
        conn -= 1
    return conn, i


def _fast_fort14_node_list(lines, i: int, n_seg: int, pos: Opt[dict], n_verts: int) -> Opt[list]:
    """Boundary node rows without comments, all ids known; None to fall back."""
    if not isinstance(lines, TextLines) or not 0 < n_seg <= len(lines) - i:
        return None
    text = lines.text(i, n_seg)
    if "!" in text:
        return None
    try:
        ids = [int(row.split(None, 1)[0]) for row in text.removesuffix("\n").split("\n")]
        if pos is not None:
            return [pos[nid] for nid in ids]
    except (ValueError, IndexError, KeyError):
        return None  # let the loop raise the exact message
    return [nid - 1 for nid in ids] if min(ids) >= 1 and max(ids) <= n_verts else None


def _read_fort14_node_list(lines: list, i: int, n_seg: int, nmap: tuple = _NO_NMAP) -> tuple:
    """Read ``n_seg`` boundary node rows; returns ``(0-based nodes, next index)``.

    ``nmap`` is ``(pos, n_verts)``: ``pos`` maps sparse node ids to indices
    (None when ids run 1..N). An id outside the file raises ``_MeshIdError``.
    """
    pos, n_verts = nmap
    nodes = _fast_fort14_node_list(lines, i, n_seg, pos, n_verts)
    if nodes is not None:
        return nodes, i + n_seg
    nodes = []
    for _ in range(n_seg):
        nid, _toks = _boundary_int(lines, i, "boundary node id")
        nodes.append(_lookup_id(pos, n_verts, nid, "boundary", "fort.14"))
        i += 1
    return nodes, i


_SJ_MIN = 1e-6


def _quad_corners_ok(px, py) -> bool:
    """True when every corner of the CCW quad has a positive scaled Jacobian.

    Corner ``k`` passes when ``cross(p[k+1]-p[k], p[k-1]-p[k]) >
    _SJ_MIN * |u| * |w|``. Catches reflex ("dart") quads that two positive
    diagonal triangles miss. (#306)
    """
    for k in range(4):
        ux = px[(k + 1) % 4] - px[k]; uy = py[(k + 1) % 4] - py[k]
        wx = px[k - 1] - px[k]; wy = py[k - 1] - py[k]
        if ux * wy - uy * wx <= _SJ_MIN * (((ux * ux + uy * uy) * (wx * wx + wy * wy)) ** 0.5):
            return False
    return True


def _read_fort14_open_segments(lines: list, i: int, segments: list, state: dict,
                               nmap: tuple = _NO_NMAP, notes: Opt[list] = None) -> int:
    """Parse the NOPE block, appending to ``segments``; returns the next index.

    Sets ``state["present"]`` once the NOPE/NBOU header has been seen so the
    caller can report it even if a later row is malformed.
    """
    nope, _ = _boundary_int(lines, i, "NOPE count"); i += 1
    _boundary_int(lines, i, "NOPE total-node count"); i += 1  # not used
    state["present"] = True  # NOPE/NBOU block physically present (#259)
    for _ in range(nope):
        n_seg, hdr = _boundary_int(lines, i, "segment node count"); i += 1
        ibtype = _fort14_lead_int(hdr, 1, notes)  # IBTYPEE (#309, #334)
        nodes, i = _read_fort14_node_list(lines, i, n_seg, nmap)
        segments.append({"kind": "open", "ibtype": ibtype, "nodes": np.array(nodes, dtype=int)})
    return i


def _read_fort14_flow_segments(lines: list, i: int, segments: list, nmap: tuple = _NO_NMAP,
                               notes: Opt[list] = None, lost: Opt[list] = None) -> int:
    """Parse the NBOU block, appending to ``segments``; returns the next index.

    ``lost`` (a list) receives the ibtype of each barrier or periodic segment whose rows
    hold more than the node id.
    """
    nbou, _ = _boundary_int(lines, i, "NBOU count"); i += 1
    _boundary_int(lines, i, "NBOU total-node count"); i += 1  # not used
    for _ in range(nbou):
        n_seg, hdr = _boundary_int(lines, i, "segment node count"); i += 1
        ibtype = _fort14_lead_int(hdr, 1, notes)
        first = i
        nodes, i = _read_fort14_node_list(lines, i, n_seg, nmap)
        if (lost is not None and ibtype in _FORT14_PAIRED
                and any(len(_boundary_tokens(lines[k])) > 1 for k in range(first, i))):
            lost.append(ibtype)
        segments.append({"kind": "flow", "ibtype": ibtype, "nodes": np.array(nodes, dtype=int)})
    return i


def _read_fort14_boundary_segments(lines: list, i: int, nmap: tuple = _NO_NMAP,
                                   notes: Opt[list] = None, path=None,
                                   stacklevel: int = 1, lost: Opt[list] = None) -> tuple:
    """Parse the NOPE/NBOU block into boundary-segment dicts.

    A missing block leaves the list empty without a warning, because legacy
    meshes have none. A block that ends early keeps the segments read so far;
    ``_check_boundary_block`` reports it. A row that is not a number raises
    ``Fort14ParseError`` with the line number. With ``notes`` (``strict=False``)
    it warns, and the segments before it are kept (#346). ``stacklevel`` counts
    from the caller of this helper.

    Returns
    -------
    tuple
        ``(boundary_segments, boundaries_present)``.
    """
    segments: list = []
    state = {"present": False}
    try:
        i = _read_fort14_open_segments(lines, i, segments, state, nmap, notes)
        _read_fort14_flow_segments(lines, i, segments, nmap, notes, lost)
    except IndexError:
        pass  # file ended: no block (legacy mesh), or a truncated one
    except _MeshIdError:
        raise  # duplicate/unknown node id is a hard error, not a skipped block
    except ValueError as e:
        n_open = sum(s["kind"] == "open" for s in segments)
        where = f"{path}: " if path is not None else ""
        if notes is None:
            raise Fort14ParseError(f"{where}malformed boundary block: {e}") from e
        warnings.warn(
            f"{where}Malformed boundary section in fort.14 file: {e}. Kept the "
            f"{len(segments)} segments before it ({n_open} open, "
            f"{len(segments) - n_open} flow); the rest of the section is skipped.",
            UserWarning, stacklevel=stacklevel + 1
        )
    return segments, state["present"]


def _fort14_loss_findings(segs) -> list:
    """List the segments a fort.14 write cannot keep, as ``(category, index, ibtype)``.

    ``category`` is ``"barrier"`` (flow segment with a barrier ibtype: back
    nodes, heights and coefficients not written) or ``"nodestring"`` (dropped).
    """
    found = []
    for k, s in enumerate(segs):
        if s["kind"] == "flow" and s.get("ibtype") in _FORT14_BARRIERS:
            found.append(("barrier", k, s["ibtype"]))
        elif s["kind"] == "nodestring":
            found.append(("nodestring", k, None))
    return found


def _fort14_loss_summary(findings, label: str) -> str:
    """One message for all findings of a write; ``label`` names the entry point."""
    dropped = [k for c, k, _ in findings if c == "nodestring"]
    trunc = [(k, t) for c, k, t in findings if c == "barrier"]
    parts = []
    if dropped:
        parts.append(f"{len(dropped)} nodestring segments dropped "
                     f"(indices {', '.join(map(str, dropped))})")
    if trunc:
        parts.append(f"{len(trunc)} barrier segments truncated "
                     f"({', '.join(f'ibtype {t} at {k}' for k, t in trunc)})")
    return (f"{label}: {', '.join(parts)}; use fort14_io.read_fort14_raw/"
            "write_fort14_raw to keep barrier columns")


def _fort14_check_strict(mesh, label: str) -> None:
    """Raise ``ValueError`` before any file work if a write would lose data."""
    found = _fort14_loss_findings(getattr(mesh, 'boundary_segments', None) or [])
    if found:
        raise ValueError(_fort14_loss_summary(found, label))


def _fort14_warn_loss(findings, label: str, stacklevel: int) -> None:
    """Warn once for ``findings``; ``stacklevel`` counts from the caller of this helper."""
    if findings:
        warnings.warn(_fort14_loss_summary(findings, label), UserWarning,
                      stacklevel=stacklevel + 1)


def _write_fort14_boundaries(f, mesh) -> list:
    """Write the NOPE/NBOU block to the open file ``f``; return the loss findings.

    Always emitted — a canonical fort.14 carries the trailing block even with
    zero open/flow segments (written 0/0/0/0). (#216)

    Barrier flow segments lose their back nodes, heights and coefficients, and
    ``nodestring`` segments are dropped. The writer does not warn: it returns
    the findings (see :func:`_fort14_loss_findings`) and the public entry point
    warns once per write.
    """
    segs = getattr(mesh, 'boundary_segments', None) or []
    findings = _fort14_loss_findings(segs)
    open_segs = [s for s in segs if s["kind"] == "open"]
    flow_segs = [s for s in segs if s["kind"] == "flow"]

    # NOPE open boundaries
    total_open_nodes = sum(len(s["nodes"]) for s in open_segs)
    f.write(f"{len(open_segs)}\n")
    f.write(f"{total_open_nodes}\n")
    for seg in open_segs:
        f.write(f"{len(seg['nodes'])}")
        if seg.get("ibtype") is not None:
            f.write(f" {seg['ibtype']}")
        f.write("\n")
        for node in seg["nodes"]:
            f.write(f"{node + 1}\n")

    # NBOU flow boundaries
    total_flow_nodes = sum(len(s["nodes"]) for s in flow_segs)
    f.write(f"{len(flow_segs)}\n")
    f.write(f"{total_flow_nodes}\n")
    for seg in flow_segs:
        f.write(f"{len(seg['nodes'])}")
        if seg["ibtype"] is not None:
            f.write(f" {seg['ibtype']}")
        f.write("\n")
        for node in seg["nodes"]:
            f.write(f"{node + 1}\n")
    return findings


# Rows per progress tick in fort.14 read/write (tick per chunk, never per row).
_PROGRESS_CHUNK = 20000


def _fort14_write_report(mesh):
    """Field report for a fort.14 write of ``mesh`` (#311).

    Lists what the file will not carry or carries by default. ``index`` holds
    positions in ``mesh.boundary_segments``. ``IBTYPEE`` comes first, as in
    the read report.
    """
    from .fort14_io import Fort14Report, Fort14ReportEntry as Entry

    segs = getattr(mesh, 'boundary_segments', None) or []
    ibt: list = []
    rest: list = []

    def where(kind, missing_ibtype=True):
        return [k for k, s in enumerate(segs)
                if s["kind"] == kind and (not missing_ibtype or s.get("ibtype") is None)]

    miss = where("open")
    if miss:
        ibt.append(Entry("open_boundaries", "IBTYPEE", "missing", len(miss), miss,
                         "segment has no IBTYPEE; the header is written without one"))
    if not mesh.grid_name:
        rest.append(Entry("header", "AGRID", "defaulted", 1, [],
                          'mesh has no grid_name; "CHILmesh" written'))
    for block, field, attr, n in (("nodes", "node_id", "source_node_ids", "NP"),
                                  ("elements", "element_id", "source_element_ids", "NE")):
        src = getattr(mesh, attr, None)
        if src is not None:
            rest.append(Entry(block, field, "dropped", len(src), [],
                              f"file ids in {attr} are not written; ids are 1..{n}"))
    if not where("open", False) and not where("flow", False):
        rest.append(Entry("boundaries", "NOPE/NBOU", "defaulted", 1, [],
                          "no open or flow segments; written as 0/0/0/0"))
    miss = where("flow")
    if miss:
        rest.append(Entry("flow_boundaries", "IBTYPE", "missing", len(miss), miss,
                          "segment has no IBTYPE; the header is written without one"))
    found = _fort14_loss_findings(segs)
    barrier = [k for c, k, _ in found if c == "barrier"]
    if barrier:
        rest.append(Entry("flow_boundaries", "node_extra_columns", "dropped", len(barrier),
                          barrier, "barrier back nodes, heights and coefficients are not "
                          "written; use fort14_io.write_fort14_raw to keep them"))
    strings = [k for c, k, _ in found if c == "nodestring"]
    if strings:
        rest.append(Entry("boundaries", "nodestring", "dropped", len(strings), strings,
                          "fort.14 has no nodestring block; the segment is not written"))
    return Fort14Report(ibt + rest)


def write_fort14(mesh, filename: str, *, strict: bool = False, report: bool = False,
                 _progress=None, _stacklevel: int = 2) -> bool:
    """
    Write a CHILmesh to ADCIRC fort.14 format.

    Parameters:
        mesh: CHILmesh object to save.
        filename: Output file path.
        strict: If True, raise ``ValueError`` (before writing) instead of
            warning when a barrier flow segment or a nodestring segment would
            lose data.
        report: If True, set ``mesh.last_fort14_write_report`` to a
            :class:`~chilmesh.fort14_io.Fort14Report` after a successful
            write. It lists a missing IBTYPEE or IBTYPE, a defaulted grid
            name or boundary block, and dropped file ids, barrier columns and
            nodestring segments; ``index`` holds positions in
            ``mesh.boundary_segments``. The report does not replace the
            ``UserWarning``. Default False: the attribute is not touched and
            the file is byte-identical. (#311)

    Returns:
        ``True`` on success. (#216)

    Raises:
        ValueError: a coordinate or depth is NaN or infinite. No file is written.

    Notes:
        Node, element, and boundary records (NOPE/NBOU) are written. The
        trailing NOPE/NBOU boundary block is **always** emitted — a canonical
        ADCIRC fort.14 carries it even when the mesh has zero boundary
        segments (written as ``0``/``0``/``0``/``0``). Open and plain flow
        segments on ``mesh.boundary_segments`` keep their node lists and
        ibtype. The write is not lossless for barrier flow segments (ibtype 3,
        13, 23, 4, 24, 64, 5, 25): the back nodes, heights and coefficients
        are not written. ``nodestring`` segments are dropped. Both emit a
        ``UserWarning`` (``ValueError`` with ``strict=True``). Use
        ``fort14_io.read_fort14_raw`` / ``write_fort14_raw`` to keep them.
        (#216)

    Example:
        >>> write_fort14(mesh, "output.14")
        True
    """
    if strict:
        _fort14_check_strict(mesh, "fort.14 write")
    live_connectivity(mesh.connectivity_list, "fort.14 write", _stacklevel)
    check_finite(mesh.points, "fort.14 write")
    with open(filename, 'w', encoding='utf-8', newline='\n') as f:
        findings = _write_fort14_stream(mesh, f, _progress=_progress)
    if report:
        mesh.last_fort14_write_report = _fort14_write_report(mesh)
    _fort14_warn_loss(findings, "fort.14 write", _stacklevel)
    return True


def _fort14_fast_points(block) -> bool:
    """True when a point block can take the bulk ``%`` path (float, n x 3)."""
    return (isinstance(block, np.ndarray) and block.dtype.kind == "f"
            and block.ndim == 2 and block.shape[1] == 3)


def _fort14_fast_conn(block) -> bool:
    """True when a connectivity block can take the bulk path.

    Integer dtype only: float connectivity prints ``4.0`` in the per-row path
    and ``%d`` would print ``4``. Columns must be 3 or 4.
    """
    return (isinstance(block, np.ndarray) and block.dtype.kind == "i"
            and block.ndim == 2 and block.shape[1] in (3, 4))


def _fort14_elem_text(block, start: int) -> str:
    """Element lines for one connectivity block (integer, 3 or 4 columns)."""
    k = len(block)
    if k == 0:
        return ""
    ids = np.arange(start + 1, start + k + 1, dtype=np.int64)
    v = block.astype(np.int64) + 1
    # A triangle repeats a vertex in slot 4: the first, or the last before the adjacencies are built.
    tri = None if block.shape[1] == 3 else (block[:, 3] == block[:, 0]) | (block[:, 3] == block[:, 2])
    if tri is None or bool(tri.all()):
        arr = np.column_stack([ids, np.full(k, 3, dtype=np.int64), v[:, :3]])
        return ("%d %d %d %d %d\n" * k) % tuple(arr.ravel().tolist())
    if not tri.any():
        arr = np.column_stack([ids, np.full(k, 4, dtype=np.int64), v])
        return ("%d %d %d %d %d %d\n" * k) % tuple(arr.ravel().tolist())
    arr = np.column_stack([ids, np.where(tri, 3, 4), v]).tolist()
    fmts = []
    args: list = []
    for row, t in zip(arr, tri.tolist()):
        if t:
            fmts.append("%d %d %d %d %d\n")
            args.extend(row[:5])
        else:
            fmts.append("%d %d %d %d %d %d\n")
            args.extend(row)
    return "".join(fmts) % tuple(args)


def _write_fort14_stream(mesh, f, *, _progress=None) -> list:
    """Write fort.14 text for ``mesh`` to the open text stream ``f`` (private).

    Returns the loss findings of the boundary block; the caller warns.
    """
    chunk = _PROGRESS_CHUNK
    conn = live_connectivity(mesh.connectivity_list)
    with _track("Writing fort.14", "record", mesh.n_verts + len(conn),
                past="Wrote", _progress=_progress) as _t:
        name = mesh.grid_name or "CHILmesh"
        f.write(f"{name}\n")
        f.write(f"{len(conn)} {mesh.n_verts}\n")
        for s in range(0, mesh.n_verts, chunk):
            block = mesh.points[s:s + chunk]
            if _fort14_fast_points(block):
                k = len(block)
                ids = np.arange(s + 1, s + k + 1, dtype=np.int64)
                flat = np.empty((k, 4), dtype=object)
                flat[:, 0] = ids
                flat[:, 1:] = block
                f.write(("%d %.10f %.10f %.10f\n" * k) % tuple(flat.ravel().tolist()))
            else:
                for i, pt in enumerate(block, start=s):
                    f.write(f"{i+1} {pt[0]:.10f} {pt[1]:.10f} {pt[2]:.10f}\n")
            _t.tick(len(block))
        for s in range(0, len(conn), chunk):
            block = conn[s:s + chunk]
            if _fort14_fast_conn(block):
                f.write(_fort14_elem_text(block, s))
            else:
                for i, elem in enumerate(block, start=s):
                    if elem.size == 3 or (elem.size == 4 and elem[3] == elem[0]):
                        verts = elem[:3]
                        f.write(f"{i+1} 3 {' '.join(str(v+1) for v in verts)}\n")
                    else:
                        verts = elem[:4]
                        f.write(f"{i+1} 4 {' '.join(str(v+1) for v in verts)}\n")
            _t.tick(len(block))

        return _write_fort14_boundaries(f, mesh)


def _check_fort14(filename) -> bool:
    """Quick structural-validity check for a fort.14 file.

    Returns True if the file parses correctly (node count, element count,
    and grid name header all match), False otherwise.
    """
    try:
        CHILmesh.read_from_fort14(Path(filename), compute_layers=False)
        return True
    except Exception as e:
        print(f"Error reading fort14 file {filename}: {e}")
        return False
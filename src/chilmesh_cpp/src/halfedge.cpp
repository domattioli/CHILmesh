#include "halfedge.hpp"
#include "edges.hpp"
#include <algorithm>
#include <cmath>
#include <cassert>

namespace chilmesh {

void HalfEdgeMesh::build(const double* pts, int n_pts,
                          const int32_t* conn, int n_el, int vpe) {
    n_verts = n_pts;
    n_elems = n_el;
    max_vpe = vpe;

    px.assign(pts, pts + n_pts);
    py.assign(pts + n_pts, pts + 2 * n_pts);  // caller packs x0..xN y0..yN
    // Actually caller passes interleaved [n,2] — adjust in bindings

    connectivity.assign(conn, conn + static_cast<size_t>(n_el) * vpe);

    // Allocate half-edges: each elem edge = 1 half-edge
    // Each element with k real vertices has k half-edges
    // triangles in quad mesh have 3 real edges, quads have 4

    // Count real verts per elem
    std::vector<int32_t> vpe_arr(n_el);
    for (int e = 0; e < n_el; ++e) {
        const int32_t* row = conn + e * vpe;
        int k = vpe;
        // -1 padding means triangle
        while (k > 3 && row[k-1] == -1) --k;
        vpe_arr[e] = k;
    }

    // Total half-edges
    int n_he = 0;
    std::vector<int32_t> face_he_start(n_el);
    for (int e = 0; e < n_el; ++e) {
        face_he_start[e] = n_he;
        n_he += vpe_arr[e];
    }
    half_edges.resize(n_he);
    face_he = face_he_start;

    // Fill in vert, face, next, prev for each face loop
    for (int e = 0; e < n_el; ++e) {
        const int32_t* row = conn + e * vpe;
        int k = vpe_arr[e];
        int base = face_he_start[e];
        for (int i = 0; i < k; ++i) {
            HalfEdge& he = half_edges[base + i];
            he.vert = row[i];
            he.face = e;
            he.next = base + (i + 1) % k;
            he.prev = base + (i + k - 1) % k;
            he.twin = -1;  // to be filled
        }
    }

    // Half-edges grouped by origin vertex, ascending within a vertex
    vert_he_ptr.assign(static_cast<size_t>(n_verts) + 1, 0);
    for (int h = 0; h < n_he; ++h) ++vert_he_ptr[half_edges[h].vert + 1];
    for (int v = 0; v < n_verts; ++v) vert_he_ptr[v + 1] += vert_he_ptr[v];
    vert_he_idx.resize(n_he);
    {
        std::vector<int32_t> at(vert_he_ptr.begin(), vert_he_ptr.end() - 1);
        for (int h = 0; h < n_he; ++h) vert_he_idx[at[half_edges[h].vert]++] = h;
    }

    // Twins are the first two half-edges on an undirected edge, whatever their
    // directions: next to the date line, two elements can run the same way along
    // an edge, because their longitudes do not show which way each one turns.
    std::vector<int32_t> closed(connectivity);  // a padded triangle ends on its first vertex
    for (int e = 0; e < n_el; ++e)
        if (vpe_arr[e] < vpe) closed[static_cast<size_t>(e) * vpe + 3] = closed[static_cast<size_t>(e) * vpe];
    EdgeRows rows;
    std::vector<int32_t> slot_edge(closed.size());
    edge_he.assign(static_cast<size_t>(number_edges(closed.data(), n_el, vpe, n_pts, slot_edge.data(), rows)), -1);
    he_edge.resize(n_he);
    for (int e = 0; e < n_el; ++e) {
        for (int i = 0; i < vpe_arr[e]; ++i) {
            const int32_t h = face_he_start[e] + i, id = slot_edge[static_cast<size_t>(e) * vpe + i];
            he_edge[h] = id;
            if (edge_he[id] == -1) {
                edge_he[id] = h;
            } else if (half_edges[edge_he[id]].twin == -1) {
                half_edges[h].twin = edge_he[id];
                half_edges[edge_he[id]].twin = h;
            }
        }
    }

    // Build vert_he: first HE with vert[h] == v
    vert_he.assign(n_verts, -1);
    for (int h = 0; h < n_he; ++h) {
        int32_t v = half_edges[h].vert;
        if (vert_he[v] == -1) vert_he[v] = h;
    }
}

void HalfEdgeMesh::build_adjacency() {
    n_edges = static_cast<int32_t>(edge_he.size());

    // edge2vert: [n_edges, 2], from the first half-edge of each edge
    edge2vert.resize(edge_he.size() * 2);
    for (size_t id = 0; id < edge_he.size(); ++id) {
        const HalfEdge& he = half_edges[edge_he[id]];
        const int32_t a = he.vert, b = half_edges[he.next].vert;
        edge2vert[id * 2] = std::min(a, b);
        edge2vert[id * 2 + 1] = std::max(a, b);
    }

    // elem2edge: [n_elems, max_vpe]
    elem2edge.assign(static_cast<size_t>(n_elems) * max_vpe, -1);
    for (int e = 0; e < n_elems; ++e) {
        int base_he = face_he[e];
        int k = max_vpe;
        const size_t row = static_cast<size_t>(e) * max_vpe;
        while (k > 3 && connectivity[row + k - 1] == -1) --k;
        for (int i = 0; i < k; ++i) elem2edge[row + i] = he_edge[base_he + i];
    }

    // Edges grouped by vertex, ascending within a vertex
    vert_edge_ptr.assign(static_cast<size_t>(n_verts) + 1, 0);
    for (int32_t v : edge2vert) ++vert_edge_ptr[v + 1];
    for (int v = 0; v < n_verts; ++v) vert_edge_ptr[v + 1] += vert_edge_ptr[v];
    vert_edge_idx.resize(edge2vert.size());
    std::vector<int32_t> at(vert_edge_ptr.begin(), vert_edge_ptr.end() - 1);
    for (size_t k = 0; k < edge2vert.size(); ++k)
        vert_edge_idx[at[edge2vert[k]]++] = static_cast<int32_t>(k / 2);

    adjacency_built = true;
}

void HalfEdgeMesh::skeletonize() {
    if (!adjacency_built) build_adjacency();

    // Number of real vertices of an element (-1 padding means triangle)
    auto n_sides = [&](int e) {
        int k = max_vpe;
        while (k > 3 && connectivity[static_cast<size_t>(e) * max_vpe + k - 1] == -1) --k;
        return k;
    };
    auto vert_of = [&](int e, int i) { return connectivity[static_cast<size_t>(e) * max_vpe + i]; };
    auto edge_of = [&](int e, int i) { return elem2edge[static_cast<size_t>(e) * max_vpe + i]; };

    // Active elements on each edge; -1 when consumed or absent
    std::vector<int32_t> edge2elem(static_cast<size_t>(n_edges) * 2, -1);
    for (int e = 0; e < n_elems; ++e) {
        for (int i = 0, k = n_sides(e); i < k; ++i) {
            size_t at = static_cast<size_t>(edge_of(e, i)) * 2;
            if (edge2elem[at] == -1) edge2elem[at] = e;
            else edge2elem[at + 1] = e;
        }
    }
    auto on_boundary = [&](int32_t eid) {
        size_t at = static_cast<size_t>(eid) * 2;
        return edge2elem[at] == -1 || edge2elem[at + 1] == -1;
    };

    // Each layer visits only the elements at its frontier, so the cost of the
    // whole peel follows the mesh size, not layers x mesh size.
    std::vector<char> active(n_elems, 1), queued(n_elems, 0);
    std::vector<char> is_ov(n_verts, 0), vert_seen(n_verts, 0), edge_seen(n_edges, 0);
    std::vector<int32_t> front;
    for (int e = 0; e < n_elems; ++e) {
        for (int i = 0, k = n_sides(e); i < k; ++i) {
            if (on_boundary(edge_of(e, i))) { front.push_back(e); break; }
        }
    }

    layers.clear();
    while (!front.empty()) {  // a part without a boundary has no layers, as in Python
        LayerData ld;
        ld.OE.swap(front);  // OE: active elements with an edge on the frontier
        for (int32_t e : ld.OE) active[e] = 0;

        // bEdgeIDs: the frontier edges. OV: their vertices.
        for (int32_t e : ld.OE) {
            for (int i = 0, k = n_sides(e); i < k; ++i) {
                int32_t eid = edge_of(e, i);
                if (edge_seen[eid] || !on_boundary(eid)) continue;
                edge_seen[eid] = 1;
                ld.bEdgeIDs.push_back(eid);
                for (int s = 0; s < 2; ++s) {
                    int32_t v = edge2vert[static_cast<size_t>(eid) * 2 + s];
                    if (!is_ov[v]) { is_ov[v] = 1; ld.OV.push_back(v); }
                }
            }
        }

        // IE: other active elements that share an OV vertex (Python parity)
        for (int32_t v : ld.OV) {
            for (int32_t q = vert_he_ptr[v]; q < vert_he_ptr[v + 1]; ++q) {
                int32_t e = half_edges[vert_he_idx[q]].face;
                if (active[e]) { active[e] = 0; ld.IE.push_back(e); }
            }
        }

        // IV: vertices of (OE and IE) that are not in OV
        for (const auto* part : {&ld.OE, &ld.IE}) {
            for (int32_t e : *part) {
                for (int i = 0, k = n_sides(e); i < k; ++i) {
                    int32_t v = vert_of(e, i);
                    if (!is_ov[v] && !vert_seen[v]) { vert_seen[v] = 1; ld.IV.push_back(v); }
                }
            }
        }
        for (int32_t v : ld.OV) is_ov[v] = 0;
        for (int32_t v : ld.IV) vert_seen[v] = 0;

        // Consume OE and IE. Their active neighbours form the next frontier.
        for (const auto* part : {&ld.OE, &ld.IE}) {
            for (int32_t e : *part) {
                for (int i = 0, k = n_sides(e); i < k; ++i) {
                    size_t at = static_cast<size_t>(edge_of(e, i)) * 2;
                    int32_t nb = edge2elem[at] == e ? edge2elem[at + 1] : edge2elem[at];
                    if (nb < 0 || !active[nb]) continue;
                    edge2elem[at] = edge2elem[at + 1] = -1;  // now on the frontier
                    if (!queued[nb]) { queued[nb] = 1; front.push_back(nb); }
                }
            }
        }

        for (auto* part : {&ld.OE, &ld.IE, &ld.OV, &ld.IV, &ld.bEdgeIDs, &front})
            std::sort(part->begin(), part->end());
        layers.push_back(std::move(ld));
    }
}

std::vector<double> HalfEdgeMesh::signed_areas() const {
    std::vector<double> areas(n_elems, 0.0);
    for (int e = 0; e < n_elems; ++e) {
        int k = max_vpe;
        const int32_t* row = connectivity.data() + e * max_vpe;
        while (k > 3 && row[k-1] == -1) --k;
        // Shoelace formula for polygon
        double area = 0.0;
        for (int i = 0; i < k; ++i) {
            int32_t v0 = row[i];
            int32_t v1 = row[(i + 1) % k];
            area += px[v0] * py[v1] - px[v1] * py[v0];
        }
        areas[e] = area * 0.5;
    }
    return areas;
}

} // namespace chilmesh

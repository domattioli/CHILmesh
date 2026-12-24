#include "tables.hpp"
#include "edges.hpp"
#include <algorithm>
#include <cstdint>
#include <limits>
#include <vector>

namespace py = pybind11;

namespace chilmesh {
namespace {

constexpr int64_t LIMIT = std::numeric_limits<int32_t>::max();

template <class T>
using CArray = py::array_t<T, py::array::c_style>;

template <class T>
CArray<T> make1(int64_t n) { return CArray<T>(static_cast<py::ssize_t>(n)); }

CArray<int64_t> make2(int64_t n, int64_t m) {
    return CArray<int64_t>(std::vector<py::ssize_t>{static_cast<py::ssize_t>(n), static_cast<py::ssize_t>(m)});
}

// One bit per item: small enough to stay in the cache.
class Bits {
public:
    explicit Bits(int64_t n) : w_(static_cast<size_t>(n / 64 + 1), 0) {}
    bool get(int64_t i) const { return (w_[static_cast<size_t>(i >> 6)] >> (i & 63)) & 1u; }
    void set(int64_t i) { w_[static_cast<size_t>(i >> 6)] |= uint64_t(1) << (i & 63); }
    void clear(int64_t i) { w_[static_cast<size_t>(i >> 6)] &= ~(uint64_t(1) << (i & 63)); }
    // Sets the bit; true when it was not set before.
    bool add(int64_t i) { if (get(i)) return false; set(i); return true; }
private:
    std::vector<uint64_t> w_;
};

// Ascending sort of ids in [0, limit); tmp is scratch space.
void sort_ids(std::vector<int32_t>& a, std::vector<int32_t>& tmp, int64_t limit) {
    if (a.size() < 4096) { std::sort(a.begin(), a.end()); return; }
    constexpr int BITS = 11, N = 1 << BITS;
    tmp.resize(a.size());
    for (int shift = 0; (limit >> shift) > 0; shift += BITS) {
        size_t at[N + 1] = {0};
        for (int32_t v : a) ++at[((v >> shift) & (N - 1)) + 1];
        for (int i = 0; i < N; ++i) at[i + 1] += at[i];
        for (int32_t v : a) tmp[at[(v >> shift) & (N - 1)]++] = v;
        a.swap(tmp);
    }
}

template <class T>
py::object edge_tables(const CArray<T>& conn_arr, int64_t n_verts) {
    if (conn_arr.ndim() != 2 || n_verts < 0 || n_verts >= LIMIT) return py::none();
    const int64_t n = conn_arr.shape(0), k = conn_arr.shape(1), n_slots = n * k;
    const T* conn = conn_arr.data();
    if (n_slots >= LIMIT) return py::none();
    for (int64_t s = 0; s < n_slots; ++s)
        if (static_cast<int64_t>(conn[s]) >= n_verts) return py::none();

    auto elem2edge = make2(n, k);
    int64_t* e2e = elem2edge.mutable_data();
    EdgeRows rows;
    const int64_t n_edges = number_edges(conn, n, k, n_verts, e2e, rows);

    // Edge2Vert, and Edge2Elem: the first element of an edge, then the last other one.
    auto edge2vert = make2(n_edges, 2), edge2elem = make2(n_edges, 2);
    int64_t *e2v = edge2vert.mutable_data(), *owner = edge2elem.mutable_data();
    int64_t next = 0;
    for (int64_t e = 0; e < n; ++e) {
        for (int64_t i = 0; i < k; ++i) {
            const int64_t s = e * k + i, id = e2e[s];
            if (s + AHEAD < n_slots && e2e[s + AHEAD] >= 0) CHIL_PREFETCH(&owner[2 * e2e[s + AHEAD]]);
            if (id < 0) continue;
            if (id == next) {
                element_side(conn + e * k, k, i, e2v[2 * id], e2v[2 * id + 1]);
                owner[2 * id] = e; owner[2 * id + 1] = -1;
                ++next;
            } else if (owner[2 * id] != e) {
                owner[2 * id + 1] = e;
            }
        }
    }

    // EdgeMap: rows of (higher end, edge id) under the lower end, ids ascending.
    auto map_ptr = make1<int32_t>(n_verts + 1), map_hi = make1<int32_t>(n_edges), map_id = make1<int32_t>(n_edges);
    int32_t *mp = map_ptr.mutable_data(), *mh = map_hi.mutable_data(), *mi = map_id.mutable_data();
    int32_t at = 0;
    for (int64_t v = 0; v < n_verts; ++v) {
        mp[v] = at;
        for (int32_t q = rows.span[v].begin; q < rows.span[v].end; ++q, ++at) {
            mh[at] = rows.entries[q].hi;
            mi[at] = rows.entries[q].id;
        }
    }
    mp[n_verts] = at;
    rows = EdgeRows();  // free it before the vertex tables

    // Vert2Edge: the edges with the vertex as lower end, then those with it as higher
    // end. vp[v + 1] first counts the second part of row v, then holds the place of its
    // next entry, and so ends as the end of the row.
    auto v2e_ptr = make1<int32_t>(n_verts + 1);
    auto v2e_ids = make1<int32_t>(2 * static_cast<int64_t>(n_edges));
    int32_t *vp = v2e_ptr.mutable_data(), *ve = v2e_ids.mutable_data();
    std::fill(vp, vp + n_verts + 1, 0);
    for (int64_t j = 0; j < n_edges; ++j) {
        if (j + AHEAD < n_edges) CHIL_PREFETCH(&vp[e2v[2 * (j + AHEAD) + 1] + 1]);
        ++vp[e2v[2 * j + 1] + 1];
    }
    at = 0;
    for (int64_t v = 0; v < n_verts; ++v) {
        const int32_t as_higher = vp[v + 1];
        for (int32_t q = mp[v]; q < mp[v + 1]; ++q) ve[at++] = mi[q];
        vp[v + 1] = at;
        at += as_higher;
    }
    for (int64_t j = 0; j < n_edges; ++j) {
        if (j + 2 * AHEAD < n_edges) CHIL_PREFETCH(&vp[e2v[2 * (j + 2 * AHEAD) + 1] + 1]);
        if (j + AHEAD < n_edges) CHIL_PREFETCH(ve + vp[e2v[2 * (j + AHEAD) + 1] + 1]);
        ve[vp[e2v[2 * j + 1] + 1]++] = static_cast<int32_t>(j);
    }

    // Vert2Elem: one entry per slot, in slot order. Same use of the offsets.
    auto v2m_ptr = make1<int32_t>(n_verts + 1);
    int32_t* mptr = v2m_ptr.mutable_data();
    std::fill(mptr, mptr + n_verts + 1, 0);
    for (int64_t s = 0; s < n_slots; ++s) {
        if (s + AHEAD < n_slots && conn[s + AHEAD] >= 0) CHIL_PREFETCH(&mptr[conn[s + AHEAD] + 1]);
        if (conn[s] >= 0) ++mptr[conn[s] + 1];
    }
    at = 0;
    for (int64_t v = 0; v < n_verts; ++v) { const int32_t c = mptr[v + 1]; mptr[v + 1] = at; at += c; }
    auto v2m_ids = make1<int32_t>(at);
    int32_t* vm = v2m_ids.mutable_data();
    for (int64_t e = 0; e < n; ++e) {
        for (int64_t s = e * k; s < (e + 1) * k; ++s) {
            if (s + 2 * AHEAD < n_slots && conn[s + 2 * AHEAD] >= 0) CHIL_PREFETCH(&mptr[conn[s + 2 * AHEAD] + 1]);
            if (s + AHEAD < n_slots && conn[s + AHEAD] >= 0) CHIL_PREFETCH(vm + mptr[conn[s + AHEAD] + 1]);
            if (conn[s] >= 0) vm[mptr[conn[s] + 1]++] = static_cast<int32_t>(e);
        }
    }

    py::dict out;
    out["Edge2Vert"] = edge2vert;
    out["Elem2Edge"] = elem2edge;
    out["Edge2Elem"] = edge2elem;
    out["EdgeMap"] = py::make_tuple(map_ptr, map_hi, map_id);
    out["Vert2Edge"] = py::make_tuple(v2e_ptr, v2e_ids);
    out["Vert2Elem"] = py::make_tuple(v2m_ptr, v2m_ids);
    return out;
}

template <class T>
bool all_below(const CArray<T>& a, int64_t limit) {
    bool ok = true;
    for (py::ssize_t i = 0; i < a.size(); ++i) ok &= static_cast<int64_t>(a.data()[i]) < limit;
    return ok;
}

template <class T>
py::object peel_tables(const CArray<T>& conn_arr, const CArray<int64_t>& edge2vert, const CArray<int64_t>& elem2edge,
                       const CArray<int64_t>& edge2elem, const CArray<int32_t>& vert_ptr, const CArray<int32_t>& vert_edges) {
    if (conn_arr.ndim() != 2 || edge2vert.ndim() != 2 || elem2edge.ndim() != 2 || edge2elem.ndim() != 2
        || vert_ptr.ndim() != 1 || vert_edges.ndim() != 1 || vert_ptr.size() < 1) return py::none();
    const int64_t n = conn_arr.shape(0), k = conn_arr.shape(1), n_edges = edge2vert.shape(0);
    const int64_t n_verts = vert_ptr.size() - 1;
    // Callers can replace these tables, so check every id before using one as an index.
    bool ok = n_verts < LIMIT && n < LIMIT && n_edges < LIMIT
        && edge2vert.shape(1) == 2 && edge2elem.shape(1) == 2 && edge2elem.shape(0) == n_edges
        && elem2edge.shape(0) == n && elem2edge.shape(1) == k
        && all_below(conn_arr, n_verts) && all_below(edge2vert, n_verts)
        && all_below(edge2elem, n) && all_below(elem2edge, n_edges) && all_below(vert_edges, n_edges);
    const T* conn = conn_arr.data();
    const int64_t *e2v = edge2vert.data(), *e2e = elem2edge.data(), *owner = edge2elem.data();
    const int32_t *vp = vert_ptr.data(), *ve = vert_edges.data();
    ok = ok && vp[0] == 0 && vp[n_verts] == vert_edges.size();
    for (int64_t v = 0; ok && v < n_verts; ++v) ok = vp[v] <= vp[v + 1];
    for (int64_t q = 0; ok && q < vert_edges.size(); ++q) ok = ve[q] >= 0;
    if (!ok) return py::none();

    Bits elem_done(n), vert_done(n_verts), vert_mark(n_verts);
    std::vector<int32_t> front, near, oe, ie, ov, iv, tmp;

    // Consume the active elements next to the given edges.
    auto take = [&](const std::vector<int32_t>& edges, std::vector<int32_t>& out) {
        const int64_t m = static_cast<int64_t>(edges.size());
        for (int64_t j = 0; j < m; ++j) {
            if (j + AHEAD < m) CHIL_PREFETCH(&owner[2 * static_cast<int64_t>(edges[j + AHEAD])]);
            for (int s = 0; s < 2; ++s) {
                const int64_t e = owner[2 * static_cast<int64_t>(edges[j]) + s];
                if (e >= 0 && elem_done.add(e)) out.push_back(static_cast<int32_t>(e));
            }
        }
    };

    bool any_elem = false;
    for (int64_t j = 0; j < n_edges; ++j) {
        any_elem |= owner[2 * j] >= 0 || owner[2 * j + 1] >= 0;
        if (owner[2 * j + 1] == -1) front.push_back(static_cast<int32_t>(j));
    }
    if (!any_elem) front.clear();

    const char* names[] = {"OE", "IE", "OV", "IV", "bEdgeIDs"};
    py::list result[5];
    // Each layer visits only the rows next to its frontier, so the cost of the
    // whole peel follows the mesh size, not layers x mesh size.
    while (!front.empty()) {
        for (auto* part : {&near, &oe, &ie, &ov, &iv}) part->clear();
        // OV: vertices of the frontier edges that no earlier layer took. OE: the elements there.
        const int64_t m = static_cast<int64_t>(front.size());
        for (int64_t j = 0; j < m; ++j) {
            if (j + AHEAD < m) CHIL_PREFETCH(&e2v[2 * static_cast<int64_t>(front[j + AHEAD])]);
            for (int s = 0; s < 2; ++s) {
                const int64_t v = e2v[2 * static_cast<int64_t>(front[j]) + s];
                if (v >= 0 && vert_done.add(v)) ov.push_back(static_cast<int32_t>(v));
            }
        }
        take(front, oe);

        // IE: other active elements on any edge that ends in an OV vertex.
        const int64_t n_ov = static_cast<int64_t>(ov.size());
        for (int64_t j = 0; j < n_ov; ++j) {
            if (j + 2 * AHEAD < n_ov) CHIL_PREFETCH(&vp[ov[j + 2 * AHEAD]]);
            if (j + AHEAD < n_ov) CHIL_PREFETCH(ve + vp[ov[j + AHEAD]]);
            vert_mark.set(ov[j]);
            near.insert(near.end(), ve + vp[ov[j]], ve + vp[ov[j] + 1]);
        }
        take(near, ie);

        // IV: the other vertices of these elements. near: the edges of these elements.
        near.clear();
        for (const auto* part : {&oe, &ie}) {
            const int64_t n_part = static_cast<int64_t>(part->size());
            for (int64_t j = 0; j < n_part; ++j) {
                if (j + AHEAD < n_part) {
                    CHIL_PREFETCH(&conn[(*part)[j + AHEAD] * k]);
                    CHIL_PREFETCH(&e2e[(*part)[j + AHEAD] * k]);
                }
                for (int64_t s = (*part)[j] * k; s < ((*part)[j] + int64_t(1)) * k; ++s) {
                    if (conn[s] >= 0 && vert_mark.add(conn[s])) iv.push_back(static_cast<int32_t>(conn[s]));
                    if (e2e[s] >= 0) near.push_back(static_cast<int32_t>(e2e[s]));
                }
            }
        }
        for (const auto* part : {&ov, &iv}) for (int32_t v : *part) vert_mark.clear(v);

        sort_ids(oe, tmp, n); sort_ids(ie, tmp, n);
        sort_ids(ov, tmp, n_verts); sort_ids(iv, tmp, n_verts);
        const std::vector<int32_t>* parts[] = {&oe, &ie, &ov, &iv, &front};
        for (int p = 0; p < 5; ++p) {
            auto arr = make1<int64_t>(static_cast<int64_t>(parts[p]->size()));
            std::copy(parts[p]->begin(), parts[p]->end(), arr.mutable_data());
            result[p].append(arr);
        }

        // Next frontier: edges of these elements that have one active element left.
        front.clear();
        const int64_t n_near = static_cast<int64_t>(near.size());
        for (int64_t j = 0; j < n_near; ++j) {
            if (j + AHEAD < n_near) CHIL_PREFETCH(&owner[2 * static_cast<int64_t>(near[j + AHEAD])]);
            const int64_t a = owner[2 * static_cast<int64_t>(near[j])], b = owner[2 * static_cast<int64_t>(near[j]) + 1];
            if ((a >= 0 && !elem_done.get(a)) != (b >= 0 && !elem_done.get(b))) front.push_back(near[j]);
        }
        sort_ids(front, tmp, n_edges);
        front.erase(std::unique(front.begin(), front.end()), front.end());
    }

    py::dict layers;
    for (int p = 0; p < 5; ++p) layers[names[p]] = result[p];
    return layers;
}

template <class T>
void bind_for(py::module_& m) {
    m.def("edge_tables", &edge_tables<T>, py::arg("connectivity").noconvert(), py::arg("n_verts"),
          "Edge and vertex tables of an element table. None when an id is not below n_verts.");
    m.def("peel_tables", &peel_tables<T>, py::arg("connectivity").noconvert(), py::arg("edge2vert"),
          py::arg("elem2edge"), py::arg("edge2elem"), py::arg("vert_ptr"), py::arg("vert_edges"),
          "Peel layers from the edge tables, as lists of sorted int64 arrays. None when an id is out of range.");
}

}  // namespace

void bind_tables(py::module_& m) {
    bind_for<int64_t>(m);
    bind_for<int32_t>(m);
}

}  // namespace chilmesh

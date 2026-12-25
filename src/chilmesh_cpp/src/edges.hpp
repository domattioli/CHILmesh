#pragma once
#include <algorithm>
#include <cstdint>
#include <memory>
#include <unordered_map>
#include <vector>

// Vertex and element numbers of real meshes are often in no useful order, so
// most lookups miss the cache. The loops know their next rows early and ask for
// them AHEAD steps before they need them.
#if defined(__GNUC__) || defined(__clang__)
#define CHIL_PREFETCH(p) __builtin_prefetch(p)
#else
#define CHIL_PREFETCH(p) ((void)(p))
#endif

namespace chilmesh {

constexpr int64_t AHEAD = 24;

// Sorted ends of the side from slot i of an element row to the next slot. A slot
// with a negative id, or two equal ids, is not a side: returns false.
template <class T>
inline bool element_side(const T* row, int64_t k, int64_t i, int64_t& lo, int64_t& hi) {
    const int64_t a = row[i], b = row[i + 1 == k ? 0 : i + 1];
    if (a < 0 || b < 0 || a == b) return false;
    lo = std::min(a, b);
    hi = std::max(a, b);
    return true;
}

// The edges of each vertex, listed under their lower end with ids ascending:
// vertex v has entries[span[v].begin .. span[v].end).
struct EdgeRows {
    struct Span { int32_t begin, end; };
    struct Entry { int32_t hi, id; };
    std::vector<Span> span;
    std::unique_ptr<Entry[]> entries;
};

// Numbers the undirected edges in the order in which the element sides first meet
// them, and writes the edge id of each slot (-1 for no side) to elem2edge. Direction
// and the number of elements on an edge do not matter. Every id must be below n_verts,
// and n * k must fit in int32. Returns the number of edges.
template <class T, class Id>
int64_t number_edges(const T* conn, int64_t n, int64_t k, int64_t n_verts, Id* elem2edge, EdgeRows& rows) {
    constexpr int32_t SCAN_MAX = 32;  // longest edge list that is searched entry by entry
    const int64_t ahead = AHEAD / k + 1;  // in elements
    int64_t lo = 0, hi = 0;

    // A row has room for one entry per side.
    rows.span.assign(static_cast<size_t>(n_verts), EdgeRows::Span{0, 0});
    auto* span = rows.span.data();
    for (int64_t e = 0; e < n; ++e) {
        const T* row = conn + e * k;
        for (int64_t i = 0; i < k; ++i) {
            if (e + ahead < n && row[ahead * k + i] >= 0) CHIL_PREFETCH(&span[row[ahead * k + i]]);
            if (element_side(row, k, i, lo, hi)) ++span[lo].end;
        }
    }
    int32_t total = 0;
    for (auto& r : rows.span) { const int32_t c = r.end; r.begin = r.end = total; total += c; }
    rows.entries.reset(new EdgeRows::Entry[static_cast<size_t>(total) + 1]);
    auto* entries = rows.entries.get();

    std::unordered_map<int64_t, int32_t> extra;  // edges past SCAN_MAX of a vertex
    int32_t n_edges = 0;
    for (int64_t e = 0; e < n; ++e) {
        const T* row = conn + e * k;
        for (int64_t i = 0; i < k; ++i) {
            if (e + 2 * ahead < n && row[2 * ahead * k + i] >= 0) CHIL_PREFETCH(&span[row[2 * ahead * k + i]]);
            if (e + ahead < n && element_side(row + ahead * k, k, i, lo, hi)) CHIL_PREFETCH(&entries[span[lo].begin]);
            if (!element_side(row, k, i, lo, hi)) { elem2edge[e * k + i] = -1; continue; }
            auto& r = span[lo];
            int32_t id = -1;
            const int32_t stop = std::min(r.end, r.begin + SCAN_MAX);
            for (int32_t q = r.begin; q < stop; ++q)
                if (entries[q].hi == hi) { id = entries[q].id; break; }
            if (id < 0 && r.end - r.begin >= SCAN_MAX) {
                const auto found = extra.emplace(lo * n_verts + hi, n_edges);
                if (!found.second) id = found.first->second;
            }
            if (id < 0) { id = n_edges++; entries[r.end++] = EdgeRows::Entry{static_cast<int32_t>(hi), id}; }
            elem2edge[e * k + i] = id;
        }
    }
    return n_edges;
}

}  // namespace chilmesh

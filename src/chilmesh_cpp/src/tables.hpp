#pragma once
#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>

namespace chilmesh {

// Adds edge_tables and peel_tables to the module: the adjacency tables and the
// layer peel of chilmesh.CHILmesh, with the same rules, order and dtypes as its
// NumPy code. They take any element table, not only an oriented manifold.
void bind_tables(pybind11::module_& m);

}  // namespace chilmesh

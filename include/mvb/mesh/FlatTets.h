#pragma once
// FLAT TETRAHEDRA BETWEEN FACING SURFACES (ABT #4076). Where two turns lie side by side, a node of one surface often lies in
// the plane of a triangle of the other, and the tetrahedraliser joins the two into a tet with no height. Its edges are all on
// the surfaces, so no swap reaches it. The few tets about it are taken out instead, and the hole is filled from one new node
// inside it. The hole stays in one region and keeps every node, every held edge and its volume, so no surface changes.
#include <array>
#include <cstddef>
#include <vector>

namespace mvb::mesh {

struct TetMesh {
    std::vector<std::array<double, 3>> nodes;
    std::vector<std::array<std::size_t, 4>> tets;    // node indices, positively oriented
    std::vector<int> region;                         // of each tet: a face between two regions is never crossed
    std::vector<std::array<std::size_t, 2>> held;    // edges inside a region that must stay (a face's edges stay anyway)
};

struct FlatTetRefill {
    std::size_t flat = 0;                                // tets below the bound that were given
    std::size_t refilled = 0;                            // holes refilled, one new node each (appended to TetMesh::nodes)
    std::size_t left = 0;                                // flat tets about which no hole gives only better ones
    double worst = 1.0;                                  // gamma of the worst tet made
    std::vector<std::size_t> removed;                    // indices into the tets given, ascending
    std::vector<std::array<std::size_t, 4>> added;
    std::vector<int> addedRegion;
};

// Signed: positive where (b - a) . ((c - a) x (d - a)) is. The orientation of a flat tet is read from this and not from its
// gamma, which rounds to exactly 0 for four nodes on one circle.
double tet_volume(const std::array<double, 3>& a, const std::array<double, 3>& b, const std::array<double, 3>& c, const std::array<double, 3>& d);

// gamma = 3 x inscribed / circumscribed radius, signed like the volume: 1 for the regular tetrahedron.
double tet_gamma(const std::array<double, 3>& a, const std::array<double, 3>& b, const std::array<double, 3>& c, const std::array<double, 3>& d);

// Refills the hole about every tet below `bound`: every tet made is at or above it. The search for a hole stops once its worst
// tet reaches `wanted`, and never takes out more than `most` tets for one flat one.
FlatTetRefill refill_flat_tets(TetMesh& mesh, double bound, double wanted, std::size_t most);

}  // namespace mvb::mesh

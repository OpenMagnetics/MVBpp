// The refill of flat tetrahedra (mvb/mesh/FlatTets.h, ABT #4076).
#include "mvb/mesh/FlatTets.h"
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <algorithm>
#include <cmath>
#include <map>

using namespace mvb::mesh;

namespace {
double volumeOf(const TetMesh& m) {
    double sum = 0.0;
    for (const auto& t : m.tets) sum += tet_volume(m.nodes[t[0]], m.nodes[t[1]], m.nodes[t[2]], m.nodes[t[3]]);
    return sum;
}
double worstOf(const TetMesh& m) {
    double g = 1.0;
    for (const auto& t : m.tets) g = std::min(g, tet_gamma(m.nodes[t[0]], m.nodes[t[1]], m.nodes[t[2]], m.nodes[t[3]]));
    return g;
}
// The faces that belong to one tet only, by their sorted nodes.
std::vector<std::array<std::size_t, 3>> skinOf(const TetMesh& m) {
    std::map<std::array<std::size_t, 3>, int> count;
    for (const auto& t : m.tets)
        for (int skip = 0; skip < 4; ++skip) {
            std::array<std::size_t, 3> f{};
            for (int k = 0, j = 0; k < 4; ++k) if (k != skip) f[static_cast<std::size_t>(j++)] = t[static_cast<std::size_t>(k)];
            std::sort(f.begin(), f.end());
            ++count[f];
        }
    std::vector<std::array<std::size_t, 3>> out;
    for (const auto& [f, n] : count) if (n == 1) out.push_back(f);
    return out;
}
// A square of side 1 whose two diagonals are both in the mesh, 1 nm apart: the flat tet between them, two tets above
// (to a node 1 up) and two below.
TetMesh squareWithBothDiagonals() {
    TetMesh m;
    const double h = 1e-9;
    m.nodes = {{0, 0, h}, {1, 0, 0}, {1, 1, h}, {0, 1, 0}, {0.5, 0.5, 1}, {0.5, 0.5, -1}};
    m.tets = {{0, 1, 2, 3}, {0, 1, 2, 4}, {0, 2, 3, 4}, {0, 1, 3, 5}, {1, 2, 3, 5}};
    for (auto& t : m.tets)
        if (tet_volume(m.nodes[t[0]], m.nodes[t[1]], m.nodes[t[2]], m.nodes[t[3]]) < 0) std::swap(t[2], t[3]);
    m.region.assign(m.tets.size(), 1);
    return m;
}
}  // namespace

TEST_CASE("A flat tet's hole is refilled from one node and its skin stays", "[flat-tets][mesh]") {
    TetMesh m = squareWithBothDiagonals();
    const auto skin = skinOf(m);
    const double volume = volumeOf(m);
    REQUIRE(worstOf(m) < 1e-6);
    const FlatTetRefill r = refill_flat_tets(m, 0.01, 0.1, 72);
    CHECK(r.flat == 1);
    CHECK(r.refilled == 1);
    CHECK(r.left == 0);
    CHECK(m.nodes.size() == 7);
    CHECK(r.removed.size() == 5);
    CHECK(r.added.size() == 8);
    CHECK(m.tets.size() == 8);
    CHECK(worstOf(m) >= 0.1);
    CHECK(r.worst == Catch::Approx(worstOf(m)));
    CHECK(volumeOf(m) == Catch::Approx(volume).epsilon(1e-12));
    CHECK(skinOf(m) == skin);
}

TEST_CASE("A flat tet between two other regions is left as it is", "[flat-tets][mesh]") {
    TetMesh m = squareWithBothDiagonals();
    m.region = {1, 2, 2, 3, 3};
    const auto tets = m.tets;
    const FlatTetRefill r = refill_flat_tets(m, 0.01, 0.1, 72);
    CHECK(r.flat == 1);
    CHECK(r.refilled == 0);
    CHECK(r.left == 1);
    CHECK(m.tets == tets);
    CHECK(m.nodes.size() == 6);
}

TEST_CASE("A held edge is never taken out", "[flat-tets][mesh]") {
    const auto has = [](const TetMesh& m, std::size_t a, std::size_t b) {
        return std::any_of(m.tets.begin(), m.tets.end(), [&](const auto& t) {
            return std::find(t.begin(), t.end(), a) != t.end() && std::find(t.begin(), t.end(), b) != t.end();
        });
    };
    SECTION("one diagonal: the hole opens on the other side of it") {
        TetMesh m = squareWithBothDiagonals();
        m.held = {{2, 0}};   // given in either order
        const FlatTetRefill r = refill_flat_tets(m, 0.01, 0.1, 72);
        CHECK(r.refilled == 1);
        CHECK(has(m, 0, 2));
        CHECK_FALSE(has(m, 1, 3));
        CHECK(worstOf(m) >= 0.01);
    }
    SECTION("both: nothing is left to open") {
        TetMesh m = squareWithBothDiagonals();
        m.held = {{2, 0}, {1, 3}};
        const auto tets = m.tets;
        const FlatTetRefill r = refill_flat_tets(m, 0.01, 0.1, 72);
        CHECK(r.refilled == 0);
        CHECK(r.left == 1);
        CHECK(m.tets == tets);
    }
}

TEST_CASE("A refill asked for with bounds that make no sense throws", "[flat-tets][mesh]") {
    TetMesh m = squareWithBothDiagonals();
    CHECK_THROWS_AS(refill_flat_tets(m, 0.0, 0.1, 72), std::invalid_argument);
    CHECK_THROWS_AS(refill_flat_tets(m, 0.2, 0.1, 72), std::invalid_argument);
    m.region.pop_back();
    CHECK_THROWS_AS(refill_flat_tets(m, 0.01, 0.1, 72), std::invalid_argument);
}

#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRep_Builder.hxx>
#include <TopoDS_Compound.hxx>
#include <gp_Pln.hxx>
#include <algorithm>
#include "mvb/Refusal.h"
#include "mvb/SectionBuilder.h"
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "mvb/MagneticBuilder.h"
#include "mvb/Symmetry.h"
#include "mvb/Utils.h"
#include "MAS.hpp"
#include <nlohmann/json.hpp>
#include <BRepGProp.hxx>
#include <GProp_GProps.hxx>
#include <fstream>
#include <string>
#include <unordered_map>

using Catch::Matchers::WithinRel;
using json = nlohmann::json;

#ifndef MAS_EXAMPLES_DIR
#define MAS_EXAMPLES_DIR "."
#endif

// ── helpers ──────────────────────────────────────────────────────────────────

static double total_volume(const std::vector<mvb::NamedShape>& shapes) {
    double v = 0.0;
    for (const auto& ns : shapes) {
        if (ns.shape.IsNull()) continue;
        GProp_GProps props;
        BRepGProp::VolumeProperties(ns.shape, props);
        v += props.Mass();
    }
    return v;
}

static MAS::Magnetic load_mas_example(const std::string& filename) {
    std::string path = std::string(MAS_EXAMPLES_DIR) + "/" + filename;
    std::ifstream f(path);
    if (!f.is_open()) throw std::runtime_error("Cannot open " + path);
    json j;
    f >> j;
    mvb::patch_dimension_nominals(j);
    return j.at("magnetic").get<MAS::Magnetic>();
}

// Per-fixture cache of the full (sym=0, includeBobbin=true) assembly.
// Boolean ops on ETD34 take ~7s per buildAllNamed call; the 8 tests in this
// file together do 9 ETD34 builds and 2 PQ3230 builds. Caching the full
// build collapses that to one build per fixture; cut variants are then
// produced cheaply via apply_symmetry(cached_full, N).
//
// Test execution is single-threaded under Catch2's default runner, so a
// plain unordered_map needs no synchronisation. The shapes are immutable
// after construction — callers must not mutate the returned vector.
static const std::vector<mvb::NamedShape>&
full_assembly(const std::string& filename) {
    static std::unordered_map<std::string, std::vector<mvb::NamedShape>> cache;
    auto it = cache.find(filename);
    if (it != cache.end()) return it->second;
    mvb::MagneticBuilder builder;
    auto shapes = builder.buildAllNamed(load_mas_example(filename),
                                        /*includeBobbin=*/true,
                                        /*symmetryPlanes=*/0);
    auto [ins, _] = cache.emplace(filename, std::move(shapes));
    return ins->second;
}

// analyze_symmetry is a pure function of the assembly; for the ETD34
// fixture it costs ~12s in boolean Common ops because every winding turn
// straddles all three symmetry planes (an inductor wraps the central
// column). Four of the eight tests in this file need the analyze result
// for the same fixture, so we memoize per filename.
static const mvb::SymmetryResult& cached_symmetry(const std::string& filename) {
    static std::unordered_map<std::string, mvb::SymmetryResult> cache;
    auto it = cache.find(filename);
    if (it != cache.end()) return it->second;
    auto res = mvb::analyze_symmetry(full_assembly(filename));
    auto [ins, _] = cache.emplace(filename, std::move(res));
    return ins->second;
}

// Cut result per (fixture, nPlanes). apply_symmetry runs analyze + per-plane
// cuts; both are deterministic for a given assembly.
static const std::vector<mvb::NamedShape>&
cached_cut(const std::string& filename, int nPlanes) {
    static std::unordered_map<std::string, std::vector<mvb::NamedShape>> cache;
    std::string key = filename + "#" + std::to_string(nPlanes);
    auto it = cache.find(key);
    if (it != cache.end()) return it->second;
    auto shapes = mvb::apply_symmetry(full_assembly(filename), nPlanes);
    auto [ins, _] = cache.emplace(std::move(key), std::move(shapes));
    return ins->second;
}

// ── symmetry detection ────────────────────────────────────────────────────────

TEST_CASE("ETD34 inductor has at least two symmetry planes", "[symmetry]") {
    const auto& shapes = full_assembly("01_simple_inductor_etd34_n87.json");
    REQUIRE_FALSE(shapes.empty());

    const auto& result = cached_symmetry("01_simple_inductor_etd34_n87.json");
    INFO("Valid planes found: " << result.valid_planes.size());
    CHECK(result.valid_planes.size() >= 2);
}

// ── volume ratios via symmetryPlanes parameter ────────────────────────────────

TEST_CASE("ETD34: symmetryPlanes=1 gives half total volume", "[symmetry]") {
    const auto& full = full_assembly("01_simple_inductor_etd34_n87.json");
    double V_full = total_volume(full);
    REQUIRE(V_full > 0.0);

    double V_half = total_volume(cached_cut("01_simple_inductor_etd34_n87.json", 1));
    REQUIRE(V_half > 0.0);

    CHECK_THAT(V_half / V_full, WithinRel(0.5, 0.01));
}

TEST_CASE("ETD34: symmetryPlanes=2 gives quarter total volume", "[symmetry]") {
    const auto& full = full_assembly("01_simple_inductor_etd34_n87.json");
    double V_full = total_volume(full);
    REQUIRE(V_full > 0.0);

    double V_quarter = total_volume(cached_cut("01_simple_inductor_etd34_n87.json", 2));
    REQUIRE(V_quarter > 0.0);

    CHECK_THAT(V_quarter / V_full, WithinRel(0.25, 0.01));
}

TEST_CASE("PQ3230 inductor: symmetryPlanes=1 gives half volume", "[symmetry]") {
    const auto& full = full_assembly("03_buck_inductor_pq3230_n95.json");
    double V_full = total_volume(full);
    REQUIRE(V_full > 0.0);

    double V_half = total_volume(cached_cut("03_buck_inductor_pq3230_n95.json", 1));
    REQUIRE(V_half > 0.0);

    CHECK_THAT(V_half / V_full, WithinRel(0.5, 0.01));
}

TEST_CASE("Cut shapes are all non-null and non-zero volume", "[symmetry]") {
    const auto& shapes = cached_cut("01_simple_inductor_etd34_n87.json", 1);
    REQUIRE_FALSE(shapes.empty());
    for (const auto& ns : shapes) {
        CHECK_FALSE(ns.shape.IsNull());
        GProp_GProps props;
        BRepGProp::VolumeProperties(ns.shape, props);
        CHECK(props.Mass() > 0.0);
    }
}

TEST_CASE("symmetryPlanes=0 returns full assembly", "[symmetry]") {
    const auto& shapes = full_assembly("01_simple_inductor_etd34_n87.json");
    // At minimum: 2 core halves + 1 bobbin
    CHECK(shapes.size() >= 3);
}

// ── direct API: cut_to_region ─────────────────────────────────────────────────

TEST_CASE("Explicit cut_to_region gives half volume", "[symmetry]") {
    const auto& full = full_assembly("01_simple_inductor_etd34_n87.json");
    double V_full = total_volume(full);
    REQUIRE(V_full > 0.0);

    const auto& sym = cached_symmetry("01_simple_inductor_etd34_n87.json");
    REQUIRE_FALSE(sym.valid_planes.empty());

    auto bbox = mvb::aggregate_bbox(full);
    std::vector<std::pair<mvb::SymmetryPlane, mvb::SymmetryHalf>> cuts = {
        {sym.valid_planes[0], mvb::SymmetryHalf::Positive}
    };
    auto cut = mvb::cut_to_region(full, cuts, bbox);
    double V_cut = total_volume(cut);

    CHECK_THAT(V_cut / V_full, WithinRel(0.5, 0.01));
}

TEST_CASE("Explicit cut_to_region two planes gives quarter volume", "[symmetry]") {
    const auto& full = full_assembly("01_simple_inductor_etd34_n87.json");
    double V_full = total_volume(full);
    REQUIRE(V_full > 0.0);

    const auto& sym = cached_symmetry("01_simple_inductor_etd34_n87.json");
    REQUIRE(sym.valid_planes.size() >= 2);

    auto bbox = mvb::aggregate_bbox(full);
    std::vector<std::pair<mvb::SymmetryPlane, mvb::SymmetryHalf>> cuts = {
        {sym.valid_planes[0], mvb::SymmetryHalf::Positive},
        {sym.valid_planes[1], mvb::SymmetryHalf::Positive},
    };
    auto cut = mvb::cut_to_region(full, cuts, bbox);
    double V_cut = total_volume(cut);

    CHECK_THAT(V_cut / V_full, WithinRel(0.25, 0.01));
}

// ABT #3820: what a cut may be made of, on bars whose symmetry is plain to see.
namespace {
mvb::NamedShape bar(double x0, double x1, const std::string& name, const std::string& winding) {
    mvb::NamedShape ns(BRepPrimAPI_MakeBox(gp_Pnt(x0, -1e-3, -1e-3), gp_Pnt(x1, 1e-3, 1e-3)).Solid(), name, mvb::Role::Turn);
    ns.winding = winding;
    ns.materialName = "copper";
    return ns;
}
bool has_plane(const mvb::SymmetryResult& r, mvb::SymmetryPlane p) {
    return std::find(r.valid_planes.begin(), r.valid_planes.end(), p) != r.valid_planes.end();
}
}  // namespace

TEST_CASE("A plane between two windings of equal volume is no symmetry plane (ABT #3820)", "[symmetry][abt3820]") {
    const std::vector<mvb::NamedShape> one = {bar(-5e-3, -2e-3, "a", "Primary"), bar(2e-3, 5e-3, "b", "Primary")};
    const std::vector<mvb::NamedShape> two = {bar(-5e-3, -2e-3, "a", "Primary"), bar(2e-3, 5e-3, "b", "Secondary")};
    const std::vector<mvb::NamedShape> shifted = {bar(-5e-3, -2e-3, "a", "Primary"), bar(3e-3, 6e-3, "b", "Primary")};
    CHECK(mvb::analyze_symmetry(one).valid_planes.size() == 3u);
    for (const auto& parts : {two, shifted}) {
        const auto r = mvb::analyze_symmetry(parts);
        CHECK_FALSE(has_plane(r, mvb::SymmetryPlane::YZ));
        CHECK(r.valid_planes.size() == 2u);   // each bar is its own mirror image about XY and XZ
    }
}

TEST_CASE("A cut asks for no more symmetry planes than the part has, and keeps what a part carries (ABT #3820)",
          "[symmetry][abt3820]") {
    const std::vector<mvb::NamedShape> parts = {bar(-5e-3, -2e-3, "a", "Primary"), bar(2e-3, 5e-3, "b", "Secondary")};
    const auto quarter = mvb::apply_symmetry(parts, 2);
    REQUIRE(quarter.size() == 2u);
    CHECK_THAT(total_volume(quarter) / total_volume(parts), WithinRel(0.25, 1e-6));
    CHECK(quarter.at(0).winding == "Primary");
    CHECK(quarter.at(1).winding == "Secondary");
    CHECK(quarter.at(0).materialName == "copper");
    try {
        mvb::apply_symmetry(parts, 3);
        FAIL("an eighth of a part with two symmetry planes was delivered");
    } catch (const mvb::Refusal& refusal) {
        CHECK(refusal.reason() == mvb::RefusalReason::FewerSymmetryPlanesThanAsked);
    }
}

TEST_CASE("A section keeps every open sheet it cuts (ABT #3834)", "[symmetry][abt3834]") {
    // Two sheets that cross the plane: each sections to an open line, which has no area to be told apart by.
    BRep_Builder builder;
    TopoDS_Compound sheets;
    builder.MakeCompound(sheets);
    for (double x : {-3e-3, 3e-3})
        builder.Add(sheets, BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(x, 0, 0), gp_Dir(1, 0, 0)), -1e-3, 1e-3, -1e-3, 1e-3).Face());
    CHECK(mvb::SectionBuilder::cut2DFaces({mvb::NamedShape(sheets, "sheets", mvb::Role::Insulation)}, mvb::SectionPlane::XY).size() == 2u);
}

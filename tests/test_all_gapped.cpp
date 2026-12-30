// Mirrors MVB Python's gapping tests in test_builder.py:
//   - test_all_subtractive_gapped_cores_generated
//   - test_all_subtractive_distributed_gapped_cores_generated
//   - test_all_additive_gapped_cores_generated
//
// For each shape in MAS/data/core_shapes.ndjson (excluding ui/ut/pqi/t and the plain drums), build a core of the
// type MKF assigns the shape's family, with the requested gapping sized from the shape's own winding column, let
// MKF compute geometricalDescription/machining, then build the core via MagneticBuilder and verify a positive
// volume. (ABT #1444: the sweeps used to call every shape a two-piece set and ask every column for 0.5, 1 and
// 2 mm of gap.)
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepBndLib.hxx>
#include <Bnd_Box.hxx>
#include <gp_Pnt.hxx>
#include <numbers>
#include "mvb/MillimetreFrame.h"
#include "mvb/shapes/ShapeBuilder.h"
#include "mvb/shapes/ShapeDrumSemishielded.h"
#include "mvb/MagneticBuilder.h"
#include "mvb/Utils.h"
#include "MAS.hpp"
#include "constructive_models/Magnetic.h"
#include "constructive_models/Core.h"
#include "support/Exceptions.h"
#include "support/Utils.h"
#include <nlohmann/json.hpp>
#include <Standard_Failure.hxx>
#include <BRepGProp.hxx>
#include <GProp_GProps.hxx>
#include <fstream>
#include <set>
#include <string>
#include <vector>
#include <nlohmann/json.hpp>

using json = nlohmann::json;

#ifndef MAS_DATA_DIR
#define MAS_DATA_DIR "."
#endif

// Families whose gaps are STRUCTURAL, not user-specified, so a user gapping template is invalid
// for them by definition -- not a build failure.
//
// ABT #1191: this list no longer carries "drumRing", and it deliberately never gained
// "drumSemiShielded". Alf's rationale: a semi-shielded drum (DRS) is a drum core with
// ferromagnetic plastic cast around it, so it CANNOT be gapped by construction -- there are no
// mating surfaces to grind -- and MKF's refusal (ABT #362) is correct, not a defect. The same
// holds for drumRing (ABT #366), whose two annular clearances are derived from A/K/D/F. A skip
// keyed on the FAMILY NAME is the wrong instrument for that: it goes stale the moment MKF changes
// its mind, and it swallows every OTHER way a shape of that family can fail. So the refusal is
// recognised below by the exception MKF throws -- its type and the identity of its message -- and
// this list is reserved for families this test never even attempts.
//
// "drum" (Alf, 2026-11-28: "Take drums out of the gapping sweeps"): a drum is an open shape, with no mating faces
// to grind or to space apart. It stays covered ungapped by the all-shapes test.
static const std::set<std::string> EXCLUDED = {"ui", "ut", "pqi", "t", "drum"};

// ABT #1191: is this MKF's deliberate "this family cannot carry user gapping at all" refusal?
//
// Matched on the exception's TYPE (GapException, so an OCCT failure or any std::exception can
// never be mistaken for one) plus the identity of the refusal message emitted by
// Core::process_gap. The single-argument GapException constructor stamps every one of these with
// ErrorCode::GAP_INVALID_DIMENSIONS, the same code a genuinely malformed gap gets, so the code
// alone cannot separate them -- the message is the only identity MKF offers today. Anything else,
// including a NotImplementedException from the very same block (drumRing with asymmetric
// flanges), is a real failure and is reported as one.
static bool is_construction_gap_refusal(const OpenMagnetics::GapException& e) {
    static const std::vector<std::string> refusals = {
        "Semi-shielded drums cannot be gapped",       // ABT #362, family drumSemiShielded
        "drumRing cores cannot carry user gapping",   // ABT #366, family drumRing
        "Molded cores cannot be gapped",              // ABT #357, family molded
        "Toroids cannot be gapped",                   // family t (also in EXCLUDED)
    };
    for (const auto& refusal : refusals)
        if (e.message().rfind(refusal, 0) == 0) return true;
    return false;
}

namespace {

double total_volume(const std::vector<mvb::NamedShape>& pieces) {
    double total = 0.0;
    for (const auto& ns : pieces) {
        if (ns.shape.IsNull()) continue;
        GProp_GProps p;
        BRepGProp::VolumeProperties(ns.shape, p);
        total += p.Mass();
    }
    return total;
}

struct GappingResult {
    bool ok = false;
    bool refusedByConstruction = false;  // ABT #1191: MKF says this family cannot be gapped
    int n_pieces = 0;
    double volume = 0.0;
    std::string error;
};

// Build just the core with the given gapping spec — bypasses the coil to
// match MVB Python's PyMKF.calculate_core_data flow (which is core-only).
// The core type MKF says the shape's family is (a two-piece set, a piece and a plate, ...): a type that contradicts
// the family is refused by MKF (ABT #2372), so the sweep states the right one instead of "two-piece set" for all.
json core_type_of(const json& shape) {
    MAS::CoreShapeFamily family{};
    MAS::from_json(shape.at("family"), family);
    json type;
    MAS::to_json(type, OpenMagnetics::core_type_for_shape_family(family));
    return type;
}

bool is_two_piece_set(const json& shape) {
    MAS::CoreShapeFamily family{};
    MAS::from_json(shape.at("family"), family);
    return OpenMagnetics::core_type_for_shape_family(family) == MAS::CoreType::TWO_PIECE_SET;
}

// The height of the shape's winding column, as MKF processes the ungapped core.
double column_height_of(const json& shape, int numberStacks) {
    json coreJson;
    coreJson["functionalDescription"] = {
        {"name", "dummy"}, {"type", core_type_of(shape)}, {"material", "N97"}, {"shape", shape},
        {"gapping", json::array()}, {"numberStacks", numberStacks},
    };
    OpenMagnetics::Core core(coreJson);
    const auto columns = core.get_columns();
    if (columns.empty()) throw std::runtime_error("the core has no column");
    return columns.front().get_height();
}

// A gapping template gives a subtractive gap as a FRACTION of the winding column's height ("columnFraction"), so
// every shape is asked for gaps that fit it (Alf, 2026-11-28: "Size the gaps from each column"). Fixed lengths of
// 0.5, 1 and 2 mm overlapped or overran the column of every small core (RM 4/8: 4.5 mm), which MKF rightly
// refuses. A gap given as a "length" (residual, additive) is kept as it is.
json gapping_for(const json& gappingTemplate, double columnHeight, bool twoPieceSet) {
    json gapping = json::array();
    for (const auto& gap : gappingTemplate) {
        // A subtractive gap of length zero is a two-piece set's ungapped halves mating; MKF refuses it on any other
        // core ("give the gap its ground length, or remove it"), so it is left out there.
        if (!twoPieceSet && gap.at("type") == "subtractive" && gap.contains("length") && gap.at("length").get<double>() == 0.0)
            continue;
        json sized = {{"type", gap.at("type")}};
        sized["length"] = gap.contains("columnFraction") ? gap.at("columnFraction").get<double>() * columnHeight
                                                         : gap.at("length").get<double>();
        gapping.push_back(sized);
    }
    return gapping;
}

GappingResult build_with_gapping(const json& shape, const json& gappingTemplate,
                                  int numberStacks = 1) {
    GappingResult r;
    json coreJson;
    try {
        coreJson["functionalDescription"] = {
            {"name", "dummy"},
            {"type", core_type_of(shape)},
            {"material", "N97"},
            {"shape", shape},
            {"gapping", gapping_for(gappingTemplate, column_height_of(shape, numberStacks), is_two_piece_set(shape))},
            {"numberStacks", numberStacks},
        };
    } catch (const OpenMagnetics::GapException& e) {
        r.error = e.what();
        r.refusedByConstruction = is_construction_gap_refusal(e);
        return r;
    } catch (const std::exception& e) {
        r.error = std::string("ungapped core: ") + e.what();
        return r;
    }

    try {
        // Constructing OpenMagnetics::Core triggers gap processing and
        // populates geometricalDescription with the per-column machining.
        OpenMagnetics::Core core(coreJson);
        // If geometricalDescription is empty (e.g., open-circuit families
        // where MKF couldn't compute a gap layout), build the core without
        // gapping — this matches MVB Python's behaviour of just rendering
        // the un-gapped solid in such cases.
        if (!core.get_geometrical_description() ||
            core.get_geometrical_description()->empty()) {
            json noGap = coreJson;
            noGap["functionalDescription"]["gapping"] = json::array();
            core = OpenMagnetics::Core(noGap);
        }
        mvb::MagneticBuilder builder;
        auto pieces = builder.buildCoreNamed(core);
        r.n_pieces = static_cast<int>(pieces.size());
        r.volume = total_volume(pieces);
        r.ok = (r.n_pieces > 0 && r.volume > 0.0);
        if (!r.ok) r.error = "n_pieces=" + std::to_string(r.n_pieces) +
                              " vol=" + std::to_string(r.volume);
    } catch (const Standard_Failure& e) {
        r.error = std::string("OCCT: ") + e.GetMessageString();
    } catch (const OpenMagnetics::GapException& e) {
        // ABT #1191: before the generic handler, so a by-construction refusal is separated from
        // every other gap fault by MKF's own exception rather than by this test's shape list.
        r.error = e.what();
        r.refusedByConstruction = is_construction_gap_refusal(e);
    } catch (const std::exception& e) {
        r.error = e.what();
    } catch (...) {
        r.error = "unknown exception";
    }
    return r;
}

void run_gap_test(const std::string& label, const json& gappingTemplate,
                   int numberStacks = 1) {
    std::ifstream f(std::string(MAS_DATA_DIR) + "/core_shapes.ndjson");
    REQUIRE(f.is_open());

    int total = 0, skipped = 0;
    std::vector<std::string> failures;

    std::string line;
    while (std::getline(f, line)) {
        if (line.empty()) continue;
        json shape = json::parse(line, nullptr, false);
        if (shape.is_discarded()) continue;
        std::string family = shape.value("family", "");
        std::string name = shape.value("name", "?");
        if (EXCLUDED.count(family)) { ++skipped; continue; }

        mvb::patch_dimension_nominals(shape);

        // Apply the gapping template — MKF computes per-column coordinates
        // during enrichment, so we just hand it the lengths/types.
        auto result = build_with_gapping(shape, gappingTemplate, numberStacks);
        if (!result.ok && result.refusedByConstruction) { ++skipped; continue; }  // ABT #1191
        if (!result.ok) failures.push_back(name + ": " + result.error);
        ++total;
    }

    std::cerr << "[" << label << "] total=" << total << " skipped=" << skipped
              << " failed=" << failures.size() << "\n";
    for (const auto& f : failures) std::cerr << "  FAIL: " << f << "\n";

    REQUIRE(total > 400);  // ~461 shapes after excluding T/UI/UT/PQI
    REQUIRE(failures.empty());
}

} // namespace

TEST_CASE("All shapes build with subtractive gapping",
          "[shapes][gapping][subtractive]") {
    json gapping = json::array({
        // 1 mm and 2 mm on the median column of the swept shapes (20.1 mm), kept as proportions
        {{"columnFraction", 0.05}, {"type", "subtractive"}},
        {{"columnFraction", 0.10}, {"type", "subtractive"}},
        {{"length", 0.0},          {"type", "subtractive"}},
    });
    run_gap_test("subtractive_gapping", gapping, 3);
}

TEST_CASE("All shapes build with subtractive distributed gapping",
          "[shapes][gapping][distributed]") {
    json gapping = json::array({
        // 1 mm, 0.5 mm and 2 mm on the median column of the swept shapes (20.1 mm), kept as proportions
        {{"columnFraction", 0.05},  {"type", "subtractive"}},
        {{"columnFraction", 0.025}, {"type", "subtractive"}},
        {{"columnFraction", 0.10},  {"type", "subtractive"}},
        {{"length", 0.00005}, {"type", "residual"}},
        {{"length", 0.00005}, {"type", "residual"}},
    });
    run_gap_test("subtractive_distributed_gapping", gapping, 1);
}

TEST_CASE("All shapes build with additive gapping",
          "[shapes][gapping][additive]") {
    json gapping = json::array({
        {{"length", 0.0001}, {"type", "additive"}},
        {{"length", 0.0001}, {"type", "additive"}},
        {{"length", 0.0001}, {"type", "additive"}},
    });
    run_gap_test("additive_gapping", gapping, 1);
}

// EVERY SUBTRACTIVE GAP MUST CUT. Found 2026-09-05 on the AlfFEM 3D pipeline with 00_debug
// (PQ 20/16, one turn, three 5 um residual gaps retyped to subtractive so the FEM sees them):
// ShapeP::applyMachining -- which PQ, RM and PM inherit -- returned the piece untouched for any
// side-column machining ("no outer column to cut"), and MagneticBuilder accepted a cut that
// removed nothing. The core reached the mesher gapped on the centre post only and the 3D
// inductance read +82% against MKF; the fault was chased through the mesher and the solver
// before the geometry was checked. This test builds the same core and asks the only question
// that matters: did each machining remove material?
//   - centre gap alone must remove ~ (column area) x gap
//   - all three must remove strictly more than the centre alone
// and MagneticBuilder now throws on a cut that removes nothing, so a regression fails loudly
// either way.
TEST_CASE("PQ 20/16: a subtractive gap on each leg is machined, not just the centre post",
          "[shapes][gapping][sidegap][abt-alffem-00debug]") {
    std::ifstream f(std::string(MAS_DATA_DIR) + "/core_shapes.ndjson");
    REQUIRE(f.is_open());
    json pq;
    std::string line;
    while (std::getline(f, line)) {
        if (line.empty()) continue;
        json shape = json::parse(line, nullptr, false);
        if (!shape.is_discarded() && shape.value("name", "") == "PQ 20/16") { pq = shape; break; }
    }
    REQUIRE(!pq.is_null());
    mvb::patch_dimension_nominals(pq);

    const double gap = 5e-6;
    // The gap layout MKF itself emits for an all-legs ground core: one per column, with
    // coordinates (00_debug's gapping, retyped).
    json all = json::array({
        {{"length", gap}, {"type", "subtractive"}, {"coordinates", {0.0, 0.0, 0.0}}, {"shape", "round"},
         {"area", 6.0821e-05}, {"sectionDimensions", {0.0088, 0.0088}},
         {"distanceClosestNormalSurface", 0.0051475}, {"distanceClosestParallelSurface", 0.0046}},
        {{"length", gap}, {"type", "subtractive"}, {"coordinates", {0.010122107, 0.0, 0.0}}, {"shape", "irregular"},
         {"area", 3.1419e-05}, {"sectionDimensions", {0.002244214, 0.014}},
         {"distanceClosestNormalSurface", 0.0051475}, {"distanceClosestParallelSurface", 0.0046}},
        {{"length", gap}, {"type", "subtractive"}, {"coordinates", {-0.010122107, 0.0, 0.0}}, {"shape", "irregular"},
         {"area", 3.1419e-05}, {"sectionDimensions", {0.002244214, 0.014}},
         {"distanceClosestNormalSurface", 0.0051475}, {"distanceClosestParallelSurface", 0.0046}},
    });
    json centreOnly = json::array({all[0]});
    json none = json::array();

    auto vNone = build_with_gapping(pq, none);
    auto vCentre = build_with_gapping(pq, centreOnly);
    auto vAll = build_with_gapping(pq, all);
    INFO("ungapped: " << vNone.error << " centre: " << vCentre.error << " all: " << vAll.error);
    REQUIRE(vNone.ok); REQUIRE(vCentre.ok); REQUIRE(vAll.ok);

    const double removedCentre = vNone.volume - vCentre.volume;   // both halves
    const double removedAll = vNone.volume - vAll.volume;
    INFO("removed by the centre gap: " << removedCentre * 1e9 << " mm3, by all three: " << removedAll * 1e9 << " mm3");
    // centre column: F = 8.8 mm round -> 60.8 mm2 x 5 um (2.5 um per half, two halves) ~ 0.30 mm3;
    // the 12-segment polygon column is a little smaller than the circle.
    CHECK(removedCentre > 0.25e-9);
    CHECK(removedCentre < 0.35e-9);
    // the two legs add ~ 2 x 31.4 mm2 x 5 um ~ 0.31 mm3 -- at least half of that must be there
    CHECK(removedAll - removedCentre > 0.15e-9);
}

// ABT #1720. A POT core is round: its MAS shape has no C (P 59/36 carries A,B,D,E,F,G,H,M,r1), and
// the side-gap knife used to be sized max(A, C)/2, so every pot core with side gaps threw
// "applyMachining: P-family side gap needs dimensions A, C and E". AlfFEM retypes MKF's 5 um residual
// gaps -- centre + one per side of the skirt -- to subtractive whenever there is no functional gap,
// so this blocked every ungapped pot core (the #2433 thermal reference: P 59/36, P 41/25). Same
// question as the PQ case above: does each gap remove material? The gap layout is the one MKF emits
// for P 59/36 (main.P59-1layer-Mix8, residual retyped).
TEST_CASE("P 59/36: the side gaps of a round pot core are machined (no dimension C)",
          "[shapes][gapping][sidegap][abt1720]") {
    std::ifstream f(std::string(MAS_DATA_DIR) + "/core_shapes.ndjson");
    REQUIRE(f.is_open());
    json pot;
    std::string line;
    while (std::getline(f, line)) {
        if (line.empty()) continue;
        json shape = json::parse(line, nullptr, false);
        if (!shape.is_discarded() && shape.value("name", "") == "P 59/36") { pot = shape; break; }
    }
    REQUIRE(!pot.is_null());
    REQUIRE(!pot["dimensions"].contains("C"));   // the premise: a pot core has no C
    mvb::patch_dimension_nominals(pot);

    const double gap = 5e-6;
    json all = json::array({
        {{"length", gap}, {"type", "subtractive"}, {"coordinates", {0.0, 0.0, 0.0}}, {"shape", "round"},
         {"sectionDimensions", {0.0255, 0.0255}}},
        {{"length", gap}, {"type", "subtractive"}, {"coordinates", {0.027075, 0.0, 0.0}}, {"shape", "irregular"},
         {"sectionDimensions", {0.00515, 0.07702932}}},
        {{"length", gap}, {"type", "subtractive"}, {"coordinates", {-0.027075, 0.0, 0.0}}, {"shape", "irregular"},
         {"sectionDimensions", {0.00515, 0.07702932}}},
    });
    json centreOnly = json::array({all[0]});
    json centreAndOneSide = json::array({all[0], all[1]});

    auto vNone = build_with_gapping(pot, json::array());
    auto vCentre = build_with_gapping(pot, centreOnly);
    auto vOneSide = build_with_gapping(pot, centreAndOneSide);
    auto vAll = build_with_gapping(pot, all);
    INFO("ungapped: " << vNone.error << " centre: " << vCentre.error << " one side: " << vOneSide.error
         << " all: " << vAll.error);
    REQUIRE(vNone.ok); REQUIRE(vCentre.ok); REQUIRE(vOneSide.ok); REQUIRE(vAll.ok);

    const double removedCentre = vNone.volume - vCentre.volume;
    const double removedOneSide = vCentre.volume - vOneSide.volume;
    const double removedOtherSide = vOneSide.volume - vAll.volume;
    INFO("removed: centre " << removedCentre * 1e9 << " mm3, first side " << removedOneSide * 1e9
         << " mm3, second side " << removedOtherSide * 1e9 << " mm3");
    // centre post F = 25.5 mm round: 510.7 mm2 x 5 um ~ 2.55 mm3 (the polygon post is a little smaller)
    CHECK(removedCentre > 2.2e-9);
    CHECK(removedCentre < 2.7e-9);
    // each side: half of the skirt outside the window, r in [E/2, A/2] = [24.5, 29.65] mm less the
    // slots -- MKF's own section says ~397 mm2 -> ~2 mm3. At least half of that must be cut, per side,
    // so a knife that misses one side (or both) fails here.
    CHECK(removedOneSide > 1.0e-9);
    CHECK(removedOtherSide > 1.0e-9);
}

// ---------------------------------------------------------------------------------------------
// ABT #1184. "This cut removed nothing" answers two different questions, and only one of them is
// a defect. Both are pinned here, so neither half of the distinction can be lost again.
namespace {

// A core of the named shape with one subtractive gap, taken through MKF so the machining that
// comes back is the real thing rather than something hand-written.
OpenMagnetics::Core one_gap_core(const std::string& shapeName, double gapLength) {
    std::ifstream f(std::string(MAS_DATA_DIR) + "/core_shapes.ndjson");
    REQUIRE(f.is_open());
    std::string line;
    json shape;
    while (std::getline(f, line)) {
        if (line.empty()) continue;
        json candidate = json::parse(line, nullptr, false);
        if (candidate.is_discarded()) continue;
        if (candidate.value("name", "") == shapeName) { shape = candidate; break; }
    }
    REQUIRE(!shape.is_null());
    mvb::patch_dimension_nominals(shape);
    json coreJson;
    coreJson["functionalDescription"] = {
        {"name", "dummy"}, {"type", "two-piece set"}, {"material", "N97"}, {"shape", shape},
        {"gapping", json::array({ json{{"length", gapLength}, {"type", "subtractive"}} })},
        {"numberStacks", 1},
    };
    return OpenMagnetics::Core(coreJson);
}

} // namespace

TEST_CASE("A gap tool that misses the column is an error", "[shapes][gapping][machining]") {
    auto core = one_gap_core("E 42/21/20", 0.001);
    auto geometry = core.get_geometrical_description().value();

    mvb::MagneticBuilder builder;
    REQUIRE(builder.buildCoreNamed(core).size() == 2);   // as MKF places it, the gap is cut

    // The same gap with its tool moved 50 mm along the column axis, far outside the piece.
    // Nothing is removed because nothing is there, and that silently-ungapped core is what this
    // guard exists to catch: a FEM run on it reports the gapless inductance with no sign
    // anything is wrong.
    int toolsMoved = 0;
    for (auto& piece : geometry) {
        if (!piece.get_machining()) continue;
        auto machining = *piece.get_machining();
        for (auto& operation : machining) {
            auto coordinates = operation.get_coordinates();
            coordinates[1] = (coordinates[1] >= 0 ? 0.05 : -0.05);
            operation.set_coordinates(coordinates);
            ++toolsMoved;
        }
        piece.set_machining(machining);
    }
    REQUIRE(toolsMoved > 0);

    auto missed = core;
    missed.set_geometrical_description(geometry);
    REQUIRE_THROWS_WITH(builder.buildCoreNamed(missed),
                        Catch::Matchers::ContainsSubstring("core machining removed nothing"));
}

TEST_CASE("A gap already cut by an overlapping neighbour is not a missing gap",
          "[shapes][gapping][machining]") {
    auto core = one_gap_core("E 42/21/20", 0.001);
    mvb::MagneticBuilder builder;
    const double singleCutVolume = total_volume(builder.buildCoreNamed(core));
    REQUIRE(singleCutVolume > 0.0);

    // Two cuts in the same place. The second finds the material gone -- yet the gap it asks for
    // is there, ground by the first. MKF produces exactly this whenever a distributed gapping's
    // gaps are longer than the columnHeight / (numberGaps + 1) spacing it lays them out on,
    // which is why 102 catalogue shapes used to fail the distributed case above.
    auto geometry = core.get_geometrical_description().value();
    int piecesDuplicated = 0;
    for (auto& piece : geometry) {
        if (!piece.get_machining()) continue;
        auto machining = *piece.get_machining();
        machining.push_back(machining.front());
        piece.set_machining(machining);
        ++piecesDuplicated;
    }
    REQUIRE(piecesDuplicated > 0);

    auto overlapping = core;
    overlapping.set_geometrical_description(geometry);
    auto pieces = builder.buildCoreNamed(overlapping);
    REQUIRE(pieces.size() == 2);
    // cutting the same slab twice leaves exactly the geometry cutting it once does
    CHECK(total_volume(pieces) == Catch::Approx(singleCutVolume));
}

// ABT #3818: what stands in a gap's slab after it is cut, against the post's own section. EPX's oblong post (F wide, K + F/2
// deep) kept ferrite at both ends of its gap, and a gap MKF places in the wall behind the post was cut in the post instead.
TEST_CASE("An EP or EPX gap takes the whole post, or the whole outer wall, and nothing else (ABT #3818)", "[gapping][abt3818]") {
    const std::string name = GENERATE("EP 13", "EPX 7");
    CAPTURE(name);
    const auto shape = OpenMagnetics::find_core_shape_by_name(name);
    const auto dims = mvb::flatten_dimensions(*shape.get_dimensions());
    const double f = dims.at("F");
    double post = std::numbers::pi * f * f / 4.0;
    if (shape.get_family() == MAS::CoreShapeFamily::EPX) post += f * (dims.at("K") - f / 2.0);
    const auto builder = mvb::shapes::createShapeBuilder(shape.get_family(), "", 0);
    const TopoDS_Shape piece = builder->buildPiece(shape);
    const double gap = 0.2e-3;
    // The piece hangs from its parting plane, y = 0. Half the gap's height, clear of both its faces.
    const TopoDS_Shape slab = BRepPrimAPI_MakeBox(gp_Pnt(-0.1, -0.75 * gap, -0.1), gp_Pnt(0.1, -0.25 * gap, 0.1)).Shape();
    const auto ferriteIn = [&](const TopoDS_Shape& cut) {
        GProp_GProps props;
        BRepGProp::VolumeProperties(mvb::mm::common(cut, slab), props);
        return props.Mass() / (gap / 2.0);
    };
    const double whole = ferriteIn(piece);
    REQUIRE(whole > 1.5 * post);   // there is a wall beside the post
    MAS::Machining machining;
    machining.set_length(gap);
    machining.set_coordinates({0.0, -gap / 2.0, 0.0});
    CHECK(ferriteIn(builder->applyMachining(piece, machining, dims)) == Catch::Approx(whole - post).epsilon(1e-6));
    machining.set_coordinates({0.0, -gap / 2.0, -dims.at("E") / 2.0 - 0.5e-3});
    CHECK(ferriteIn(builder->applyMachining(piece, machining, dims)) == Catch::Approx(post).epsilon(1e-6));
}

TEST_CASE("A semishielded drum's shell stands at the height of its drum (ABT #3819)", "[gapping][abt3819]") {
    const auto shape = OpenMagnetics::find_core_shape_by_name("DR 8x3.9x3.75 + shell 8x8x4.2");
    const auto dims = mvb::flatten_dimensions(*shape.get_dimensions());
    const TopoDS_Shape drum = mvb::shapes::createShapeBuilder(shape.get_family(), "", 0)->buildPiece(shape);
    const auto middle = [](const TopoDS_Shape& s, double& height) {
        Bnd_Box box;
        BRepBndLib::AddOptimal(s, box, false, false);
        double x0, y0, z0, x1, y1, z1;
        box.Get(x0, y0, z0, x1, y1, z1);
        height = y1 - y0;
        return (y0 + y1) / 2.0;
    };
    double drumHeight = 0.0, shellHeight = 0.0;
    const double drumMiddle = middle(drum, drumHeight);
    CHECK(middle(mvb::shapes::buildSemishieldedShell(dims, drum, 0), shellHeight) == Catch::Approx(drumMiddle).margin(1e-6));
    CHECK(drumHeight == Catch::Approx(dims.at("B")).margin(1e-6));
    CHECK(shellHeight == Catch::Approx(dims.at("L")).margin(1e-6));
}

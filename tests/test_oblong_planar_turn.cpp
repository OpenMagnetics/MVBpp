// 3D regression test for concentric turns on an OBLONG (racetrack) column,
// as used by planar/rectangular foil windings (e.g. planar EL cores).
//
// Guards three bugs fixed in build_concentric_oblong_turn:
//   1. Bends were revolved about the Z axis, sweeping the arc up in the X-Y
//      plane (a vertical "fountain") instead of in the X-Z plane (the flat
//      plane of the turn). A correct turn is THIN in Y (≈ wire height), not
//      tall by ~the turn radius.
//   2. Straight segments were based at z = 0 and extended +Z for the whole
//      length, leaving them shifted by +straight_half (not centred in Z).
//   3. Rectangular/planar wire was approximated as a ROUND tube of radius
//      min(width,height)/2 instead of a true rectangular foil cross-section.

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "mvb/MagneticBuilder.h"
#include "mvb/NamedShape.h"
#include "mvb/Utils.h"
#include "MAS.hpp"
#include "constructive_models/Bobbin.h"
#include "constructive_models/Coil.h"
#include "constructive_models/Core.h"
#include "constructive_models/Magnetic.h"
#include "support/Settings.h"

#include <nlohmann/json.hpp>
#include <BRepAlgoAPI_Common.hxx>
#include <BRepClass3d_SolidClassifier.hxx>
#include <gp_Pnt.hxx>

#include <BRepBndLib.hxx>
#include <Bnd_Box.hxx>
#include <GProp_GProps.hxx>
#include <BRepGProp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS_Shape.hxx>

#include <vector>
#include <cmath>
#include <numbers>
#include <fstream>
#include <optional>
#include <string>

using Catch::Matchers::WithinAbs;

namespace {

// Oblong column: half-width (X) and half-depth (Z); the straight legs run
// along Z for 2*(half_depth - half_width). These mirror a planar EL bobbin.
constexpr double HALF_COL_WIDTH = 0.00196;    // m
constexpr double HALF_COL_DEPTH = 0.004505;   // m
constexpr double STRAIGHT_HALF  = HALF_COL_DEPTH - HALF_COL_WIDTH;  // 0.002545 m

constexpr double RADIAL_POS = 0.00258;   // turn radial position (m)
constexpr double HEIGHT_POS = 0.0004;    // turn height in Y (m)

MAS::DimensionWithTolerance nominal_dim(double v) {
    MAS::DimensionWithTolerance d;
    d.set_nominal(v);
    return d;
}

MAS::MagneticCore make_oblong_core() {
    MAS::CoreShape shape;
    shape.set_family(MAS::CoreShapeFamily::PLANAR_EL);
    shape.set_type(MAS::FunctionalDescriptionType::STANDARD);
    MAS::CoreFunctionalDescription fd;
    fd.set_material(MAS::CoreMaterialDataOrNameUnion{std::string("3F4")});
    fd.set_type(MAS::CoreType::TWO_PIECE_SET);   // not toroidal
    fd.set_number_stacks(int64_t(1));
    fd.set_shape(shape);
    MAS::MagneticCore core;
    core.set_functional_description(fd);
    return core;
}

MAS::Wire make_planar_wire(double width, double height, const std::string& name) {
    MAS::Wire wire;
    wire.set_type(MAS::WireType::PLANAR);
    wire.set_conducting_width(nominal_dim(width));
    wire.set_conducting_height(nominal_dim(height));
    wire.set_outer_width(nominal_dim(width));
    wire.set_outer_height(nominal_dim(height));
    wire.set_name(std::optional<std::string>(name));
    return wire;
}

MAS::Wire make_round_wire(double diameter, const std::string& name) {
    MAS::Wire wire;
    wire.set_type(MAS::WireType::ROUND);
    wire.set_conducting_diameter(nominal_dim(diameter));
    wire.set_outer_diameter(nominal_dim(diameter));
    wire.set_name(std::optional<std::string>(name));
    return wire;
}

MAS::Magnetic make_magnetic(const MAS::Wire& wire) {
    MAS::CoreBobbinProcessedDescription bobbinPd;
    bobbinPd.set_column_width(HALF_COL_WIDTH);
    bobbinPd.set_column_depth(HALF_COL_DEPTH);
    bobbinPd.set_column_thickness(0.0);
    bobbinPd.set_wall_thickness(0.0);
    bobbinPd.set_column_shape(MAS::ColumnShape::OBLONG);

    MAS::Bobbin bobbin;
    bobbin.set_processed_description(
        std::optional<MAS::CoreBobbinProcessedDescription>(bobbinPd));

    MAS::Turn turn;
    turn.set_name("Primary parallel 0 turn 0");
    turn.set_winding("Primary");
    turn.set_coordinates({RADIAL_POS, HEIGHT_POS});
    turn.set_rotation(std::optional<double>(0.0));

    MAS::CoilFunctionalDescription coilFunc;
    coilFunc.set_name("Primary");
    coilFunc.set_number_turns(1);
    coilFunc.set_number_parallels(1);
    coilFunc.set_isolation_side(MAS::IsolationSide::PRIMARY);
    coilFunc.set_wire(MAS::WireDataOrNameUnion(wire));

    MAS::Coil coil;
    coil.set_bobbin(MAS::BobbinDataOrNameUnion(bobbin));
    coil.set_turns_description(std::optional<std::vector<MAS::Turn>>(std::vector<MAS::Turn>{turn}));
    coil.set_functional_description(std::vector<MAS::CoilFunctionalDescription>{coilFunc});

    MAS::Magnetic magnetic;
    magnetic.set_core(make_oblong_core());
    magnetic.set_coil(coil);
    return magnetic;
}

}  // namespace

TEST_CASE("Oblong planar turn: flat racetrack in X-Z, not a vertical fountain",
          "[3d][oblong][planar][turn]") {
    const double wireWidth  = 0.000562;
    const double wireHeight = 0.00010439;
    auto magnetic = make_magnetic(make_planar_wire(wireWidth, wireHeight, "Planar 104um"));

    mvb::MagneticBuilder builder;
    auto turns = builder.buildTurnsNamed(magnetic.get_coil().value(), magnetic.get_core().value(),
                                         /*wirePolygonSegments=*/0);
    REQUIRE(turns.size() == 1);
    REQUIRE(!turns[0].shape.IsNull());

    GProp_GProps props;
    BRepGProp::VolumeProperties(turns[0].shape, props);
    REQUIRE(props.Mass() > 0.0);

    Bnd_Box bb;
    BRepBndLib::Add(turns[0].shape, bb);
    double xmin, ymin, zmin, xmax, ymax, zmax;
    bb.Get(xmin, ymin, zmin, xmax, ymax, zmax);

    const double dX = xmax - xmin;
    const double dY = ymax - ymin;
    const double dZ = zmax - zmin;
    INFO("turn bbox (mm): dX=" << dX*1000 << " dY=" << dY*1000 << " dZ=" << dZ*1000);

    // (1) FLAT: vertical extent is just the foil thickness, NOT ~the turn
    // diameter. The fountain bug made dY ≈ 2*RADIAL_POS (~5 mm).
    REQUIRE_THAT(dY, WithinAbs(wireHeight, 5e-6));
    REQUIRE(dY < RADIAL_POS);            // emphatically not a fountain

    // The loop lies in X-Z and is longer along Z (the oblong long axis) than X.
    REQUIRE(dZ > dX);
    REQUIRE(dX > 2.0 * RADIAL_POS);      // spans both ±X legs

    // (2) CENTRED IN Z: the racetrack is symmetric about z = 0 (the straights
    // span [-straight_half, +straight_half], bends bulge equally each end).
    REQUIRE_THAT(zmin + zmax, WithinAbs(0.0, 1e-4));

    // Vertically centred on the turn's height coordinate.
    REQUIRE_THAT(0.5 * (ymin + ymax), WithinAbs(HEIGHT_POS, 1e-5));
}

TEST_CASE("Oblong planar turn: straight legs are rectangular foil, centred in Z",
          "[3d][oblong][planar][turn]") {
    const double wireWidth  = 0.000562;
    const double wireHeight = 0.00010439;
    auto magnetic = make_magnetic(make_planar_wire(wireWidth, wireHeight, "Planar 104um"));

    mvb::MagneticBuilder builder;
    auto turns = builder.buildTurnsNamed(magnetic.get_coil().value(), magnetic.get_core().value(),
                                         /*wirePolygonSegments=*/0);
    REQUIRE(turns.size() == 1);

    // The straight legs are the sub-solids that cross z = 0 (the bends sit at
    // one Z end each). Each straight must be a true rectangular foil:
    //   radial width  = wire_width   (NOT min(w,h) → would be the round tube)
    //   stack height  = wire_height
    //   z-span        = [-straight_half, +straight_half]   (centred)
    int straightCount = 0;
    for (TopExp_Explorer exp(turns[0].shape, TopAbs_SOLID); exp.More(); exp.Next()) {
        Bnd_Box bb;
        BRepBndLib::Add(exp.Current(), bb);
        double x0, y0, z0, x1, y1, z1;
        bb.Get(x0, y0, z0, x1, y1, z1);
        if (z0 < 0.0 && z1 > 0.0) {       // crosses z = 0 → a straight leg
            ++straightCount;
            INFO("straight leg bbox (mm): x[" << x0*1000 << "," << x1*1000
                 << "] y[" << y0*1000 << "," << y1*1000
                 << "] z[" << z0*1000 << "," << z1*1000 << "]");
            REQUIRE_THAT(x1 - x0, WithinAbs(wireWidth, 2e-5));   // rectangular foil width
            REQUIRE_THAT(y1 - y0, WithinAbs(wireHeight, 2e-5));  // foil thickness
            REQUIRE_THAT(z0, WithinAbs(-STRAIGHT_HALF, 1e-5));   // centred in Z
            REQUIRE_THAT(z1, WithinAbs(+STRAIGHT_HALF, 1e-5));
        }
    }
    REQUIRE(straightCount == 2);   // +X and -X legs
}

TEST_CASE("Oblong round wire turn: round cross-section preserved",
          "[3d][oblong][round][turn]") {
    const double diameter = 0.0004;
    auto magnetic = make_magnetic(make_round_wire(diameter, "Round 0.40"));

    mvb::MagneticBuilder builder;
    auto turns = builder.buildTurnsNamed(magnetic.get_coil().value(), magnetic.get_core().value(),
                                         /*wirePolygonSegments=*/0);
    REQUIRE(turns.size() == 1);
    REQUIRE(!turns[0].shape.IsNull());

    // Round wire still flows through the cylinder/torus path: a straight leg's
    // cross-section is a circle (radial width ≈ stack height ≈ diameter).
    for (TopExp_Explorer exp(turns[0].shape, TopAbs_SOLID); exp.More(); exp.Next()) {
        Bnd_Box bb;
        BRepBndLib::Add(exp.Current(), bb);
        double x0, y0, z0, x1, y1, z1;
        bb.Get(x0, y0, z0, x1, y1, z1);
        if (z0 < 0.0 && z1 > 0.0) {       // a straight leg
            REQUIRE_THAT(x1 - x0, WithinAbs(diameter, 5e-5));
            REQUIRE_THAT(y1 - y0, WithinAbs(diameter, 5e-5));
            REQUIRE_THAT(x1 - x0, WithinAbs(y1 - y0, 1e-5));  // round → square bbox
        }
    }
}

// ---------------------------------------------------------------------------------------------
// ABT #1729. The FR4 board of a planar coil must stop at the core: its cut-out is the column face
// plus the board-to-column clearance the data states, never inside the ferrite. The cut-out used
// to be the group's inner edge minus an invented 250 um, so a group wound 0.1 mm from the column
// (the 16-parallel E 64/10/50 planar fixture) put the board edge 0.15 mm inside the 5.1 mm column
// face, and the 2D fragment handed that sliver to the board: every AlfFEM planar mesh had a
// recessed column.
//
//   ./mvb_tests "[fr4]"
namespace {

nlohmann::json planar_core_shape(const std::string& shapeName) {
    std::ifstream f(std::string(MAS_DATA_DIR) + "/core_shapes.ndjson");
    REQUIRE(f.is_open());
    std::string line;
    while (std::getline(f, line)) {
        if (line.empty()) continue;
        auto candidate = nlohmann::json::parse(line, nullptr, false);
        if (candidate.is_discarded()) continue;
        if (candidate.value("name", "") == shapeName) {
            mvb::patch_dimension_nominals(candidate);
            return candidate;
        }
    }
    FAIL("core shape '" << shapeName << "' is not in MAS core_shapes.ndjson");
    return {};
}

// A two-layer planar winding on `shapeName`, wound by MKF itself at `coreToLayerDistance`.
// `pcb` (optional) rides on the printed group the way MAS-RFC 0012 carries it.
OpenMagnetics::Magnetic planar_magnetic(const std::string& shapeName, double coreToLayerDistance,
                                        const std::optional<MAS::Pcb>& pcb) {
    nlohmann::json coreJson;
    coreJson["functionalDescription"] = {
        {"name", "dummy"}, {"type", "two-piece set"}, {"material", "3C95"},
        {"shape", planar_core_shape(shapeName)}, {"gapping", nlohmann::json::array()},
        {"numberStacks", 1},
    };
    OpenMagnetics::Core core(coreJson);
    auto bobbin = OpenMagnetics::Bobbin::create_quick_bobbin(core, /*nullDimensions=*/true);

    OpenMagnetics::Wire wire;
    wire.set_nominal_value_conducting_width(0.0005);
    wire.set_nominal_value_conducting_height(0.00007);
    wire.set_number_conductors(1);
    wire.set_material("copper");
    wire.set_type(MAS::WireType::PLANAR);

    OpenMagnetics::Winding winding;
    winding.set_number_turns(4);
    winding.set_number_parallels(1);
    winding.set_name("Primary");
    winding.set_isolation_side(MAS::IsolationSide::PRIMARY);
    winding.set_wire(wire);

    OpenMagnetics::Coil coil;
    coil.get_mutable_functional_description().push_back(winding);
    coil.set_bobbin(bobbin);
    if (pcb) {
        MAS::Group group;
        group.set_name("Board");
        group.set_type(MAS::WiringTechnology::PRINTED);
        group.set_sections_orientation(MAS::WindingOrientation::CONTIGUOUS);
        group.set_partial_windings({});
        group.set_dimensions({0.001, 0.001});   // rebuilt by the wind; the pcb survives it
        group.set_coordinates({0.001, 0.0});
        group.set_pcb(*pcb);
        coil.set_groups_description(std::vector<MAS::Group>{group});
    }
    REQUIRE(coil.wind_planar({0, 0}, std::nullopt, {}, {}, coreToLayerDistance));

    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);
    return magnetic;
}

MAS::Pcb pcb_with(double coreToTrack, std::optional<double> coreCutoutClearance) {
    MAS::Pcb pcb;
    MAS::PcbVias vias;
    MAS::DimensionWithTolerance d; d.set_nominal(0.0004);
    MAS::DimensionWithTolerance dr; dr.set_nominal(0.0003);
    vias.set_diameter(d); vias.set_drill_diameter(dr);
    pcb.set_vias(vias);
    MAS::PcbDesignRules rules;
    rules.set_track_to_track(0.0001); rules.set_core_to_track(coreToTrack);
    rules.set_via_to_via(0.0003); rules.set_via_to_track(0.0003);
    pcb.set_design_rules(rules);
    MAS::PcbOutline outline;
    outline.set_width(0.08); outline.set_depth(0.06);
    if (coreCutoutClearance) outline.set_core_cutout_clearance(*coreCutoutClearance);
    pcb.set_outline(outline);
    return pcb;
}

bool inside(const TopoDS_Shape& shape, const gp_Pnt& p) {
    for (TopExp_Explorer ex(shape, TopAbs_SOLID); ex.More(); ex.Next()) {
        BRepClass3d_SolidClassifier cls(ex.Current(), p, 1e-9);
        if (cls.State() == TopAbs_IN) return true;
    }
    return false;
}

// Builds the part, then checks (1) the board shares no volume with any core piece and (2) the
// board's cut-out edge sits exactly at column face + `clearance` on the section plane z = 0.
void check_board_clears_core(const OpenMagnetics::Magnetic& magnetic, double clearance) {
    mvb::MagneticBuilder builder;
    auto all = builder.buildAllNamed(magnetic, /*includeBobbin=*/false);
    const TopoDS_Shape* board = nullptr;
    std::vector<const TopoDS_Shape*> cores;
    for (const auto& ns : all) {
        if (ns.role == mvb::Role::FR4) board = &ns.shape;
        if (ns.role == mvb::Role::Core) cores.push_back(&ns.shape);
    }
    REQUIRE(board != nullptr);
    REQUIRE(!cores.empty());

    for (const auto* core : cores) {
        BRepAlgoAPI_Common common(*board, *core);
        REQUIRE(common.IsDone());
        GProp_GProps gp;
        BRepGProp::VolumeProperties(common.Shape(), gp);
        INFO("board/core overlap " << gp.Mass() * 1e9 << " mm^3");
        CHECK(gp.Mass() < 1e-15);   // 1e-6 mm^3: no shared volume, only shared faces at most
    }

    const auto corePd = magnetic.get_core().get_processed_description().value();
    const double columnFace = corePd.get_columns()[0].get_width() / 2.0;
    const auto group = magnetic.get_coil().get_groups_description().value().front();
    const double boardY = group.get_coordinates()[1];
    const double edge = columnFace + clearance;
    INFO("column face " << columnFace * 1e3 << " mm, expected cut-out edge " << edge * 1e3 << " mm");
    CHECK_FALSE(inside(*board, gp_Pnt(edge - 20e-6, boardY, 0.0)));
    CHECK(inside(*board, gp_Pnt(edge + 20e-6, boardY, 0.0)));
}

}  // namespace

TEST_CASE("A planar board without a pcb is cut out at the group's own inset from the column",
          "[fr4][planar]") {
    // 0.1 mm: the inset the 16-parallel E 64/10/50 AlfFEM fixture was wound with.
    const double coreToLayerDistance = 0.0001;
    for (const std::string shape : {"E 64/10/50", "ER 32/6/25", "ER 64/13/51", "PQ 32/20",
                                    "EQ 25/6", "EFD 25/13/9", "RM 10"}) {
        DYNAMIC_SECTION(shape) {
            check_board_clears_core(planar_magnetic(shape, coreToLayerDistance, std::nullopt),
                                    coreToLayerDistance);
        }
    }
}

TEST_CASE("A planar board with a pcb is cut out at its coreCutoutClearance, else at coreToTrack",
          "[fr4][planar]") {
    const double coreToLayerDistance = 0.00025;
    SECTION("coreToTrack") {
        check_board_clears_core(planar_magnetic("E 64/10/50", coreToLayerDistance,
                                                pcb_with(0.0001, std::nullopt)), 0.0001);
    }
    // MKF lays a pcb-carrying group out at coreToTrack, so a stated cut-out can only be at or
    // inside it. The section used coreToTrack 0.1 mm with a cut-out of 0.2 mm, which since that
    // MKF rule leaves the copper hanging off the board; Alf (2026-11-26) approved splitting it
    // into a pcb whose cut-out fits and the refusal of the one that does not.
    SECTION("coreCutoutClearance") {
        check_board_clears_core(planar_magnetic("ER 32/6/25", coreToLayerDistance,
                                                pcb_with(0.0003, 0.0002)), 0.0002);
    }
    SECTION("a coreCutoutClearance wider than coreToTrack is refused") {
        auto magnetic = planar_magnetic("ER 32/6/25", coreToLayerDistance, pcb_with(0.0001, 0.0002));
        mvb::MagneticBuilder builder;
        CHECK_THROWS_AS(builder.buildAllNamed(magnetic, /*includeBobbin=*/false), std::runtime_error);
    }
    SECTION("a clearance past the copper is refused") {
        auto magnetic = planar_magnetic("E 64/10/50", coreToLayerDistance, pcb_with(0.0001, 0.0004));
        mvb::MagneticBuilder builder;
        CHECK_THROWS_WITH(builder.buildAllNamed(magnetic, /*includeBobbin=*/false),
                          Catch::Matchers::ContainsSubstring("copper would hang off the board"));
    }
}

// ABT #2547: a rectangular wire's section has its MAS edgeRadius corners (an IEC 60317 wire is
// rounded with about half its thickness, its conductingArea W t - (4 - pi) r^2). The idealised
// turns drew a sharp W x t rectangle, so a 2-D section of them (AlfFEM's winding-loss reference)
// carried 4-10 % too much copper and square ends where the skin current crowds.
namespace {

MAS::Wire make_rectangular_wire(double width, double height, std::optional<double> edgeRadius, const std::string& name,
                                double coatingPerSide = 0.0) {
    MAS::Wire wire;
    wire.set_type(MAS::WireType::RECTANGULAR);
    wire.set_conducting_width(nominal_dim(width));
    wire.set_conducting_height(nominal_dim(height));
    wire.set_outer_width(nominal_dim(width + 2 * coatingPerSide));
    wire.set_outer_height(nominal_dim(height + 2 * coatingPerSide));
    if (edgeRadius) {
        wire.set_edge_radius(nominal_dim(*edgeRadius));
    }
    wire.set_name(std::optional<std::string>(name));
    return wire;
}

MAS::Magnetic make_magnetic_on_column(const MAS::Wire& wire, MAS::ColumnShape shape) {
    auto magnetic = make_magnetic(wire);
    auto coil = magnetic.get_coil().value();
    auto bobbin = std::get<MAS::Bobbin>(coil.get_bobbin());
    auto processed = bobbin.get_processed_description().value();
    processed.set_column_shape(shape);
    if (shape != MAS::ColumnShape::OBLONG) {
        processed.set_column_depth(HALF_COL_WIDTH);
    }
    bobbin.set_processed_description(processed);
    coil.set_bobbin(MAS::BobbinDataOrNameUnion(bobbin));
    magnetic.set_coil(coil);
    return magnetic;
}

double turn_volume(const MAS::Magnetic& magnetic, bool paintCoating = false) {
    mvb::MagneticBuilder builder;
    auto turns = builder.buildTurnsNamed(magnetic.get_coil().value(), magnetic.get_core().value(), /*wirePolygonSegments=*/0, paintCoating);
    REQUIRE(turns.size() == 1);
    REQUIRE(!turns[0].shape.IsNull());
    GProp_GProps props;
    BRepGProp::VolumeProperties(turns[0].shape, props);
    return props.Mass();
}

}  // namespace

TEST_CASE("Rectangular wire turns carry the wire's rounded edges", "[3d][turn][rectangular][edge-radius]") {
    const double width = 0.0010;
    const double thickness = 0.0004;
    for (const double radius : {0.0001, 0.0002}) {  // rounded corners; a stadium (t / 2)
        for (const auto shape : {MAS::ColumnShape::ROUND, MAS::ColumnShape::RECTANGULAR, MAS::ColumnShape::OBLONG}) {
            DYNAMIC_SECTION("radius " << radius * 1e3 << " mm, column " << static_cast<int>(shape)) {
                // The same turn with and without the edges: the path is the same, so the volumes are
                // in the ratio of the sections (Pappus for the bends, the profile being symmetric).
                const double rounded = turn_volume(make_magnetic_on_column(make_rectangular_wire(width, thickness, radius, "rounded"), shape));
                const double sharp = turn_volume(make_magnetic_on_column(make_rectangular_wire(width, thickness, std::nullopt, "sharp"), shape));
                const double sectionRatio = (width * thickness - (4 - std::numbers::pi) * radius * radius) / (width * thickness);
                INFO("rounded " << rounded << " m^3, sharp " << sharp << " m^3, section ratio " << sectionRatio);
                CHECK_THAT(rounded / sharp, WithinAbs(sectionRatio, 1e-6));
            }
        }
    }
}

TEST_CASE("A coated rectangular wire's outline is rounded by its edge radius plus the coating", "[3d][turn][rectangular][edge-radius]") {
    // paintCoating draws the coated envelope: the copper's outline offset by the coating on every
    // side, so its corners are r + c round (W' t' - (4 - pi) (r + c)^2, W' = W + 2c, t' = t + 2c).
    const double width = 0.0010, thickness = 0.0004, radius = 0.0001, coating = 0.00004;
    const double rounded = turn_volume(make_magnetic_on_column(make_rectangular_wire(width, thickness, radius, "rounded", coating), MAS::ColumnShape::ROUND), true);
    const double sharp = turn_volume(make_magnetic_on_column(make_rectangular_wire(width, thickness, std::nullopt, "sharp", coating), MAS::ColumnShape::ROUND), true);
    const double outerWidth = width + 2 * coating, outerThickness = thickness + 2 * coating;
    const double sectionRatio = (outerWidth * outerThickness - (4 - std::numbers::pi) * (radius + coating) * (radius + coating)) / (outerWidth * outerThickness);
    INFO("rounded " << rounded << " m^3, sharp " << sharp << " m^3, section ratio " << sectionRatio);
    CHECK_THAT(rounded / sharp, WithinAbs(sectionRatio, 1e-6));
}

TEST_CASE("A rectangular wire's edge radius above half its thickness throws", "[3d][turn][rectangular][edge-radius]") {
    auto magnetic = make_magnetic_on_column(make_rectangular_wire(0.0010, 0.0004, 0.00021, "too round"), MAS::ColumnShape::ROUND);
    mvb::MagneticBuilder builder;
    CHECK_THROWS_AS(builder.buildTurnsNamed(magnetic.get_coil().value(), magnetic.get_core().value(), 0), std::invalid_argument);
    CHECK_THROWS_WITH(builder.buildTurnsNamed(magnetic.get_coil().value(), magnetic.get_core().value(), 0),
                      Catch::Matchers::ContainsSubstring("too round"));  // it names the wire
}

TEST_CASE("A rectangular wire whose outer thickness is under its conducting one throws", "[3d][turn][rectangular][edge-radius]") {
    auto wire = make_rectangular_wire(0.0010, 0.0004, 0.0001, "inside out");
    wire.set_outer_height(nominal_dim(0.00039));
    auto magnetic = make_magnetic_on_column(wire, MAS::ColumnShape::ROUND);
    mvb::MagneticBuilder builder;
    CHECK_THROWS_AS(builder.buildTurnsNamed(magnetic.get_coil().value(), magnetic.get_core().value(), 0, /*paintCoating=*/true), std::invalid_argument);
}

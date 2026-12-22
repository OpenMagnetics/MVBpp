// Closed turns: a per-turn ring is a planar loft INSCRIBED in its circle, so mid-sector its inner face sits
// turn_radius * (1 - cos(pi / N)) nearer the axis. With the fixed 12 sectors that is 46 um on smd_drum_5848's
// 1.363 mm first layer, and every one of its eight first-layer rings entered the 1.200 mm column (0.0174 mm^3 each
// at 48/128 faceting; the mesher refused it: "a segment and a facet intersect", 2026-12-21). A faceted build gives the ring the
// core's sector count, so ring and column bulge by the same angle and keep the clearance MKF placed.
//
//   ./mvb_tests "[closed-ring]"

#include <catch2/catch_test_macros.hpp>

#include "constructive_models/Magnetic.h"
#include "mvb/MagneticBuilder.h"
#include "mvb/NamedShape.h"
#include "mvb/Utils.h"

#include <BRepAlgoAPI_Common.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepGProp.hxx>
#include <GProp_GProps.hxx>
#include <gp_Trsf.hxx>

#include <nlohmann/json.hpp>

#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#ifndef MAS_COMPLETE_DIR
#define MAS_COMPLETE_DIR MAS_EXAMPLES_DIR "/complete"
#endif

TEST_CASE("Closed-turn rings facet in lockstep with the core and stay out of it", "[closed-ring][lockstep]") {
    const std::filesystem::path path = std::filesystem::path(MAS_COMPLETE_DIR) / "smd_drum_5848.json";
    REQUIRE(std::filesystem::exists(path));
    std::ifstream in(path);
    nlohmann::json mas; in >> mas;
    const auto enriched = mvb::magnetic_autocomplete_safe(mas.at("magnetic"));   // per-turn (closed) layout
    mvb::MagneticBuilder builder;
    // The FEM mesher's faceting: 48-sided wire section, 128-sided core.
    const auto all = builder.buildAllNamed(enriched, /*includeBobbin=*/false, /*symmetryPlanes=*/0,
                                           /*wirePolygonSegments=*/48, /*corePolygonSegments=*/128);
    gp_Trsf mm; mm.SetScale(gp_Pnt(0, 0, 0), 1000.0);   // booleans in mm, well above OCCT's 1e-7 floor
    auto inMm = [&](const TopoDS_Shape& s) { return BRepBuilderAPI_Transform(s, mm).Shape(); };
    std::vector<TopoDS_Shape> cores, turns;
    for (const auto& ns : all) {
        if (ns.role == mvb::Role::Core) cores.push_back(inMm(ns.shape));
        else if (ns.role == mvb::Role::Turn) turns.push_back(inMm(ns.shape));
    }
    REQUIRE(!cores.empty());
    REQUIRE(turns.size() == 15);
    for (std::size_t t = 0; t < turns.size(); ++t)
        for (const auto& core : cores) {
            BRepAlgoAPI_Common common(turns[t], core);
            REQUIRE(common.IsDone());
            GProp_GProps g; BRepGProp::VolumeProperties(common.Shape(), g);
            INFO("turn " << t << " shares " << g.Mass() << " mm^3 with the core");
            CHECK(g.Mass() < 1e-6);   // 12-sector rings: 0.0174 mm^3 each on the first layer
        }
}

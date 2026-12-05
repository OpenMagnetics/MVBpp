// DEBUG MODE ALWAYS DRAWS (mvb/DebugFloor.h; Alf, 2026-12-01). When the real winding cannot be laid out (MKF) or drawn
// (MVB++), the debug drawing shows MKF's ideal layout and reports the refusal as a typed finding; the product drawing
// refuses exactly as before.
//
//   ./mvb_tests "[debugfloor]"

#include <catch2/catch_test_macros.hpp>

#include "constructive_models/Magnetic.h"
#include "mvb/ConductorBuilder.h"
#include "mvb/DebugFloor.h"
#include "mvb/Finding.h"
#include "mvb/MagneticBuilder.h"
#include "mvb/NamedShape.h"
#include "mvb/Refusal.h"
#include "mvb/Utils.h"

#include <Standard_Failure.hxx>
#include <nlohmann/json.hpp>

#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

#ifndef MAS_COMPLETE_DIR
#define MAS_COMPLETE_DIR MAS_EXAMPLES_DIR "/complete"
#endif

namespace {

using json = nlohmann::json;

json magnetic_of(const std::string& fixture) {
    // Where the other suites look for a complete fixture: the build's patched copies, then the repository's.
    std::ifstream f(std::string(MAS_COMPLETE_DIR) + "/" + fixture);
    if (!f.good()) f = std::ifstream("tests/mas_complete_fixtures/" + fixture);
    REQUIRE(f.good());
    json j = json::parse(f);
    mvb::patch_dimension_nominals(j);
    return j.contains("magnetic") ? j.at("magnetic") : j;
}

// 49 turns of flattened litz on a T 50/30/15: they fill the four rings in MKF's ideal wind and do not fit once two
// slots per ring are given to the leads, so MKF's real-winding wind makes nothing (ABT #2596, MkfProducedNoTurns).
const json& unwindable() {
    static const json m = magnetic_of("abt2511_t50_flattened_litz.json");
    return m;
}

// A design whose real winding draws.
const json& buck() {
    static const json m = magnetic_of("buck_inductor_complete.json");
    return m;
}

std::vector<mvb::NamedShape> build(const OpenMagnetics::Magnetic& magnetic, bool realWinding) {
    mvb::MagneticBuilder builder;
    return builder.buildAllNamed(magnetic, /*includeBobbin=*/false, /*symmetryPlanes=*/0,
                                 mvb::DEFAULT_WIRE_POLYGON_SEGMENTS, mvb::DEFAULT_CORE_POLYGON_SEGMENTS,
                                 /*paintCoating=*/false, /*emitCoatingShells=*/false, /*includeInsulation=*/false,
                                 /*coreCoatingThickness=*/0.0, realWinding, /*femReady=*/false,
                                 /*skipGeometryChecks=*/true);
}

}  // namespace

TEST_CASE("Debug floor: a winding MKF cannot lay out is drawn as its ideal layout, with the refusal as a typed finding",
          "[debugfloor][realwinding]") {
    std::vector<bool> asked;
    std::vector<mvb::NamedShape> drawn;
    mvb::FindingLog log;
    const auto floor = mvb::drawRealWindingOrDebugFloor(unwindable(), /*debugDrawing=*/true,
        [&](const OpenMagnetics::Magnetic& enriched, bool realWinding) {
            asked.push_back(realWinding);
            drawn = build(enriched, realWinding);
        });
    REQUIRE(floor.has_value());
    CHECK(floor->stage == mvb::RealWindingStage::MkfLayout);
    REQUIRE(floor->reason.has_value());
    CHECK(*floor->reason == mvb::RefusalReason::MkfProducedNoTurns);
    CHECK_FALSE(floor->message.empty());
    // the same thing as a finding in the log around the drawing: its kind, and the refusal's reason as a value
    REQUIRE(log.count(mvb::FindingKind::DebugIdealLayoutDrawn) == 1);
    for (const auto& f : log.findings()) {
        if (f.kind != mvb::FindingKind::DebugIdealLayoutDrawn) continue;
        REQUIRE(f.refusal.has_value());
        CHECK(*f.refusal == mvb::RefusalReason::MkfProducedNoTurns);
        CHECK(f.message == floor->message);
    }
    // the real winding was never laid out, so it was never drawn: one call, for the ideal layout
    CHECK(asked == std::vector<bool>{false});
    // the picture holds the core and every one of the 49 turns as a shape of its own
    size_t turns = 0;
    for (const auto& shape : drawn)
        if (shape.name.find("turn") != std::string::npos || shape.name.find("Turn") != std::string::npos) ++turns;
    CHECK(turns == 49);
    CHECK(drawn.size() > turns);
}

TEST_CASE("Debug floor: the product drawing of the same design still refuses", "[debugfloor][realwinding]") {
    bool called = false, refused = false;
    try {
        mvb::drawRealWindingOrDebugFloor(unwindable(), /*debugDrawing=*/false,
                                         [&](const OpenMagnetics::Magnetic&, bool) { called = true; });
    } catch (const mvb::Refusal& refusal) {
        refused = true;
        CHECK(refusal.reason() == mvb::RefusalReason::MkfProducedNoTurns);
    }
    CHECK(refused);
    CHECK_FALSE(called);
}

TEST_CASE("Debug floor: a winding MKF laid out that cannot be drawn falls to the ideal layout", "[debugfloor][realwinding]") {
    // The drawing step is stood in for by a function that refuses the real winding, so the test does not depend on
    // which designs MVB++ cannot draw today.
    SECTION("a typed refusal keeps its reason") {
        std::vector<bool> asked;
        const auto floor = mvb::drawRealWindingOrDebugFloor(buck(), true, [&](const OpenMagnetics::Magnetic&, bool realWinding) {
            asked.push_back(realWinding);
            if (realWinding) throw mvb::Refusal(mvb::RefusalReason::ConductorCollision, "two conductors share volume");
        });
        REQUIRE(floor.has_value());
        CHECK(floor->stage == mvb::RealWindingStage::Drawing);
        REQUIRE(floor->reason.has_value());
        CHECK(*floor->reason == mvb::RefusalReason::ConductorCollision);
        CHECK(asked == std::vector<bool>{true, false});
    }
    SECTION("an untyped failure is reported without a reason") {
        const auto floor = mvb::drawRealWindingOrDebugFloor(buck(), true, [&](const OpenMagnetics::Magnetic&, bool realWinding) {
            if (realWinding) throw std::runtime_error("a sweep did not close");
        });
        REQUIRE(floor.has_value());
        CHECK(floor->stage == mvb::RealWindingStage::Drawing);
        CHECK_FALSE(floor->reason.has_value());
        CHECK_FALSE(floor->message.empty());
    }
    SECTION("an OpenCASCADE failure is one too") {
        const auto floor = mvb::drawRealWindingOrDebugFloor(buck(), true, [&](const OpenMagnetics::Magnetic&, bool realWinding) {
            if (realWinding) throw Standard_Failure("BRepOffsetAPI_MakePipeShell: not done");
        });
        REQUIRE(floor.has_value());
        CHECK(floor->stage == mvb::RealWindingStage::Drawing);
        CHECK_FALSE(floor->reason.has_value());
        CHECK_FALSE(floor->message.empty());
    }
    SECTION("the product drawing throws the refusal unchanged") {
        bool refused = false;
        try {
            mvb::drawRealWindingOrDebugFloor(buck(), false, [&](const OpenMagnetics::Magnetic&, bool) {
                throw mvb::Refusal(mvb::RefusalReason::ConductorCollision, "two conductors share volume");
            });
        } catch (const mvb::Refusal& refusal) {
            refused = true;
            CHECK(refusal.reason() == mvb::RefusalReason::ConductorCollision);
        }
        CHECK(refused);
    }
    SECTION("a refusal of the ideal layout itself is thrown: there is nothing further down") {
        CHECK_THROWS_AS(mvb::drawRealWindingOrDebugFloor(buck(), true, [&](const OpenMagnetics::Magnetic&, bool) {
            throw std::runtime_error("nothing draws");
        }), std::runtime_error);
    }
}

TEST_CASE("Debug floor: a real winding that draws is drawn once and reports nothing", "[debugfloor][realwinding]") {
    std::vector<bool> asked;
    std::vector<mvb::NamedShape> drawn;
    const auto floor = mvb::drawRealWindingOrDebugFloor(buck(), true, [&](const OpenMagnetics::Magnetic& enriched, bool realWinding) {
        asked.push_back(realWinding);
        drawn = build(enriched, realWinding);
    });
    CHECK_FALSE(floor.has_value());
    CHECK(asked == std::vector<bool>{true});
    CHECK_FALSE(drawn.empty());
}

// MagneticBuilder::buildAllNamed(MAS::Magnetic) winds the magnetic itself and goes through the same function. It takes
// a functional design only (one that already carries MKF's geometry is refused before anything is wound), and no
// functional design in the repository is refused by MKF's real-winding wind while its ideal wind draws, so what is
// pinned here is that the entry still draws the real winding in debug mode and that a pre-wound input is refused in
// both modes; the fall to the ideal layout is the function's own, tested above.
TEST_CASE("Debug floor: MagneticBuilder's own real-winding entry goes through it", "[debugfloor][realwinding]") {
    std::ifstream f(std::string(MAS_EXAMPLES_DIR) + "/15_gan_inductor_e138_3f4.json");
    REQUIRE(f.good());
    json j = json::parse(f);
    mvb::patch_dimension_nominals(j);
    auto buildFromMas = [](const json& magneticJson, bool debugDrawing) {
        const MAS::Magnetic magnetic = mvb::magnetic_from_json(magneticJson);
        mvb::MagneticBuilder builder;
        return builder.buildAllNamed(magnetic, /*includeBobbin=*/false, /*symmetryPlanes=*/0,
                                     mvb::DEFAULT_WIRE_POLYGON_SEGMENTS, mvb::DEFAULT_CORE_POLYGON_SEGMENTS,
                                     /*paintCoating=*/false, /*emitCoatingShells=*/false, /*includeInsulation=*/false,
                                     /*coreCoatingThickness=*/0.0, /*useRealWindingGeometry=*/true, /*femReady=*/false,
                                     /*skipGeometryChecks=*/debugDrawing);
    };
    const json functional = j.contains("magnetic") ? j.at("magnetic") : j;
    const auto debug = buildFromMas(functional, true);
    const auto product = buildFromMas(functional, false);
    CHECK_FALSE(debug.empty());
    CHECK(debug.size() == product.size());   // the real winding in both: one body per conductor, not one per turn
    CHECK_THROWS(buildFromMas(unwindable(), true));    // carries stored geometry: not this entry's input
    CHECK_THROWS(buildFromMas(unwindable(), false));
}

TEST_CASE("Debug floor: each stage has one fixed name", "[debugfloor]") {
    CHECK(mvb::to_string(mvb::RealWindingStage::MkfLayout) == "MkfLayout");
    CHECK(mvb::to_string(mvb::RealWindingStage::Drawing) == "Drawing");
}

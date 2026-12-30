// The enamel gate's verdict is handed back to the caller of buildAllNamed, so a consumer can
// rely on the proof (AlfFEM skips welding a winding's parallels only when the gate CERTIFIED that
// no two conductors share volume). A wrong Certified would silently skip a weld that is needed,
// so every non-proof outcome is pinned here:
//   - a certified build reports Certified;
//   - the same build with the checks disabled reports Skipped;
//   - the same out-variable reused for a certified then a skipped build reads Skipped (no stale
//     proof survives into the next build);
//   - a build that throws, or never reaches the gate, leaves NotRun.
//
//   ./mvb_tests "[gateverdict]"

#include <catch2/catch_test_macros.hpp>

#include "constructive_models/Magnetic.h"
#include "mvb/ConductorBuilder.h"
#include "mvb/MagneticBuilder.h"
#include "mvb/NamedShape.h"
#include "mvb/Refusal.h"
#include "mvb/Utils.h"

#include <nlohmann/json.hpp>

#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#ifndef MAS_COMPLETE_DIR
#define MAS_COMPLETE_DIR MAS_EXAMPLES_DIR "/complete"
#endif

namespace {

using json = nlohmann::json;
using mvb::EnamelGateVerdict;

json load_magnetic(const std::string& fixture) {
    const std::filesystem::path path = std::filesystem::path(MAS_COMPLETE_DIR) / fixture;
    REQUIRE(std::filesystem::exists(path));
    std::ifstream in(path);
    json mas; in >> mas;
    return mas.contains("magnetic") ? mas.at("magnetic") : mas;
}

std::vector<mvb::NamedShape> build(const mvb::MagneticBuilder& builder,
                                   const OpenMagnetics::Magnetic& magnetic,
                                   bool realWinding, bool skipChecks, EnamelGateVerdict* out) {
    return builder.buildAllNamed(magnetic, /*includeBobbin=*/false, /*symmetryPlanes=*/0,
                                 mvb::DEFAULT_WIRE_POLYGON_SEGMENTS,
                                 mvb::DEFAULT_CORE_POLYGON_SEGMENTS, /*paintCoating=*/false,
                                 /*emitCoatingShells=*/false, /*includeInsulation=*/false,
                                 /*coreCoatingThickness=*/0.0, realWinding, /*femReady=*/false,
                                 skipChecks, out);
}

const OpenMagnetics::Magnetic& buck() {
    static const OpenMagnetics::Magnetic m = mvb::magnetic_autocomplete_safe(
        load_magnetic("buck_inductor_complete.json"), /*useRealWindingGeometry=*/true);
    return m;
}

}  // namespace

TEST_CASE("Enamel gate verdict: a certified real-winding build reports Certified",
          "[gateverdict][realwinding]") {
    mvb::MagneticBuilder builder;
    EnamelGateVerdict v = EnamelGateVerdict::NotRun;
    const auto all = build(builder, buck(), /*realWinding=*/true, /*skipChecks=*/false, &v);
    REQUIRE_FALSE(all.empty());
    CHECK(v == EnamelGateVerdict::Certified);
}

TEST_CASE("Enamel gate verdict: the same build with checks disabled reports Skipped",
          "[gateverdict][realwinding]") {
    mvb::MagneticBuilder builder;
    EnamelGateVerdict v = EnamelGateVerdict::NotRun;
    build(builder, buck(), /*realWinding=*/true, /*skipChecks=*/true, &v);
    CHECK(v == EnamelGateVerdict::Skipped);
}

TEST_CASE("Enamel gate verdict: no stale Certified survives into the next build",
          "[gateverdict][realwinding]") {
    mvb::MagneticBuilder builder;
    EnamelGateVerdict v = EnamelGateVerdict::NotRun;
    build(builder, buck(), /*realWinding=*/true, /*skipChecks=*/false, &v);
    REQUIRE(v == EnamelGateVerdict::Certified);
    build(builder, buck(), /*realWinding=*/true, /*skipChecks=*/true, &v);
    CHECK(v == EnamelGateVerdict::Skipped);
}

TEST_CASE("Enamel gate verdict: a per-turn build runs no gate and reports NotRun",
          "[gateverdict]") {
    mvb::MagneticBuilder builder;
    const auto perTurn = mvb::magnetic_autocomplete_safe(load_magnetic("buck_inductor_complete.json"));
    EnamelGateVerdict v = EnamelGateVerdict::Certified;   // as a previous build left it
    build(builder, perTurn, /*realWinding=*/false, /*skipChecks=*/false, &v);
    CHECK(v == EnamelGateVerdict::NotRun);
}

TEST_CASE("Enamel gate verdict: a build that throws leaves NotRun, not a previous Certified",
          "[gateverdict]") {
    mvb::MagneticBuilder builder;
    EnamelGateVerdict v = EnamelGateVerdict::Certified;   // as a previous build left it
    MAS::Magnetic noCoil;                                 // no core, no coil: refused on entry
    CHECK_THROWS(builder.buildAllNamed(noCoil, false, 0, mvb::DEFAULT_WIRE_POLYGON_SEGMENTS,
                                       mvb::DEFAULT_CORE_POLYGON_SEGMENTS, false, false, false,
                                       0.0, /*useRealWindingGeometry=*/true, false, false, &v));
    CHECK(v == EnamelGateVerdict::NotRun);
}

// ABT #2100. A wire is judged against itself wherever a whole stretch of wire lies between the two pieces: until
// 2026-11 every pair of neighbouring turn ordinals was skipped, so a turn pressed into the next one passed as Certified.
// A 0.5 mm wire (coated 0.534 mm) run as a 10 x 5 mm rectangle: out along x (turn 0), up, back along x and down again
// (turn 1), stopping `gap` short of where it started. The down leg and the first leg are 25 mm of wire apart.
TEST_CASE("Enamel gate: a wire is judged against its own neighbouring turn", "[gateverdict][abt2100]") {
    const double copperRadius = 0.25e-3, coatedRadius = 0.267e-3;
    auto piece = [](const gp_Pnt& a, const gp_Pnt& b, size_t turn, const char* label) {
        mvb::Primitive p;
        p.kind = mvb::Primitive::SEG;
        p.seg = mvb::Seg{a, b};
        p.turnOrdinal = turn;
        p.label = label;
        return p;
    };
    auto rectangle = [&](double gap) {
        return std::vector<mvb::Primitive>{
            piece(gp_Pnt(0, 0, 0), gp_Pnt(10e-3, 0, 0), 0, "first leg"),
            piece(gp_Pnt(10e-3, 0, 0), gp_Pnt(10e-3, 5e-3, 0), 0, "up"),
            piece(gp_Pnt(10e-3, 5e-3, 0), gp_Pnt(0, 5e-3, 0), 1, "back"),
            piece(gp_Pnt(0, 5e-3, 0), gp_Pnt(0, gap, 0), 1, "down leg"),
        };
    };
    // 1 mm between centrelines: almost two wire diameters, clear.
    CHECK(mvb::enamelGateOnOneWire(rectangle(1e-3), copperRadius, coatedRadius) == EnamelGateVerdict::Certified);
    // 0.4 mm between centrelines: 134 um inside the 0.534 mm coated envelope (and 100 um of copper in copper).
    bool refused = false;
    try {
        mvb::enamelGateOnOneWire(rectangle(0.4e-3), copperRadius, coatedRadius);
    } catch (const mvb::Refusal& refusal) {
        refused = true;
        CHECK(refusal.reason() == mvb::RefusalReason::ConductorCollision);
    }
    CHECK(refused);
}

// ABT #2694. current_transformer_complete (toroid T 25.3/14.8/10, Secondary of 100 turns of 0.5 mm wire): MKF's rim
// crossings advance in a sawtooth, so a ring's face chords are a ramp of spans, and the "over-long chord keeps its own
// tangent" rule (ABT #1183, a cut at twice the ring's median span) fell inside the ramp: the chord of transition 86
// was bent to the shared tilt and the chord of transition 87 was not, and they closed to 0.510 mm where the coated
// wire is 0.534 mm. With the gate judging neighbouring turns (ABT #2100) that is a refusal; with the over-long chord's
// exemption decided by its measured clearance the design is certified.
TEST_CASE("Enamel gate: the current transformer's consecutive toroid chords clear each other",
          "[gateverdict][realwinding][toroid][abt2694]") {
    const OpenMagnetics::Magnetic m = mvb::magnetic_autocomplete_safe(
        load_magnetic("current_transformer_complete.json"), /*useRealWindingGeometry=*/true);
    mvb::MagneticBuilder builder;
    EnamelGateVerdict v = EnamelGateVerdict::NotRun;
    const auto all = build(builder, m, /*realWinding=*/true, /*skipChecks=*/false, &v);
    REQUIRE_FALSE(all.empty());
    CHECK(v == EnamelGateVerdict::Certified);
}

// ABT #2694. realwinding_toroid_3in (T 40/24/16, 60 turns of 2 mm wire, coated 2.074 mm): the winding turns round at
// turn 20, and the ring-change wrap comes over the rim 5.83 deg past turn 20's crossing: 2.140 mm between the two
// vertical runs, clear. Turn 20's rim corner cannot keep its own tangent (it leans into turn 21's tube on the other
// side, 2.114 mm away), so it was drawn radially inward, and radially inward two neighbouring runs converge: the
// corners met 2.034 mm apart, 40 um into the enamel, because the corner rule held a corner off its neighbours' tubes
// only. Held off the ring-change wrap's top run as well, the corner settles between the two and the design is
// certified.
TEST_CASE("Enamel gate: a toroid wrap's rim corner clears the ring-change wrap beside it",
          "[gateverdict][realwinding][toroid][abt2694]") {
    const std::filesystem::path path = "tests/realwinding_fixtures/realwinding_toroid_3in.json";
    REQUIRE(std::filesystem::exists(path));
    std::ifstream in(path);
    json mas; in >> mas;
    const OpenMagnetics::Magnetic m = mvb::magnetic_autocomplete_safe(
        mas.contains("magnetic") ? mas.at("magnetic") : mas, /*useRealWindingGeometry=*/true);
    mvb::MagneticBuilder builder;
    EnamelGateVerdict v = EnamelGateVerdict::NotRun;
    const auto all = build(builder, m, /*realWinding=*/true, /*skipChecks=*/false, &v);
    REQUIRE_FALSE(all.empty());
    CHECK(v == EnamelGateVerdict::Certified);
}

// ABT #2695 (Alf, 2026-11-30: "any check is only run with tests, never when we generate a 3D for AlfFEM or the web").
// A builder told to run no judging pass draws the same design and reports NotRun: nothing was judged, so nothing is
// certified. With the gate alone (the AlfFEM export) and with every pass (the tests) the verdict is the gate's.
TEST_CASE("Enamel gate verdict: a build with the checks off runs no gate and reports NotRun", "[gateverdict][realwinding][abt2695]") {
    auto verdictWith = [](mvb::Checks checks) {
        mvb::MagneticBuilder builder;
        builder.setChecks(checks);
        EnamelGateVerdict v = EnamelGateVerdict::Certified;   // as a previous build left it
        const auto all = build(builder, buck(), /*realWinding=*/true, /*skipChecks=*/false, &v);
        REQUIRE_FALSE(all.empty());
        return v;
    };
    CHECK(verdictWith(mvb::Checks::Off) == EnamelGateVerdict::NotRun);
    CHECK(verdictWith(mvb::Checks::EnamelGateOnly) == EnamelGateVerdict::Certified);
    CHECK(verdictWith(mvb::Checks::All) == EnamelGateVerdict::Certified);
}

// The debug drawing lists what collides, so it judges whatever the builder was told: its verdict is Skipped, never NotRun.
TEST_CASE("Enamel gate verdict: the debug drawing runs the passes even with the checks off", "[gateverdict][realwinding][abt2695]") {
    mvb::MagneticBuilder builder;
    builder.setChecks(mvb::Checks::Off);
    EnamelGateVerdict v = EnamelGateVerdict::NotRun;
    build(builder, buck(), /*realWinding=*/true, /*skipChecks=*/true, &v);
    CHECK(v == EnamelGateVerdict::Skipped);
}

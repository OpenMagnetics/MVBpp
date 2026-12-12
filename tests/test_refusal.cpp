// A refusal carries its reason (mvb::RefusalReason), so nobody has to read its message to know what it is.
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <BRepGProp.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <GProp_GProps.hxx>
#include <TopoDS_Shape.hxx>
#include <gp_Pnt.hxx>
#include "constructive_models/Magnetic.h"
#include "mvb/Refusal.h"
#include "mvb/Utils.h"
#include <nlohmann/json.hpp>
#include <fstream>
#include <string>

using json = nlohmann::json;

#ifndef MAS_COMPLETE_DIR
#define MAS_COMPLETE_DIR MAS_EXAMPLES_DIR "/complete"
#endif

TEST_CASE("Every refusal reason has one fixed name, and the name gives the reason back", "[refusal]") {
    size_t seen = 0;
    for (const auto& [reason, name] : mvb::detail::kRefusalReasonNames) {
        INFO(name);
        CHECK(mvb::to_string(reason) == name);
        const auto back = mvb::refusalReasonFromString(name);
        REQUIRE(back.has_value());
        CHECK(*back == reason);
        ++seen;
    }
    CHECK(seen == 13);
    CHECK_FALSE(mvb::refusalReasonFromString("").has_value());
    CHECK_FALSE(mvb::refusalReasonFromString("planar real winding").has_value());
}

TEST_CASE("A planar construction asked for real winding is refused as PlanarRealWindingUnsupported", "[refusal]") {
    std::ifstream f(std::string(MAS_EXAMPLES_DIR) + "/09_planar_xfmr_er2510_3c94.json");
    REQUIRE(f.good());
    json j = json::parse(f);
    mvb::patch_dimension_nominals(j);
    const json magnetic = j.contains("magnetic") ? j.at("magnetic") : j;
    bool refused = false;
    try {
        mvb::magnetic_autocomplete_safe(magnetic, /*useRealWindingGeometry=*/true);
    } catch (const mvb::Refusal& e) {
        refused = true;
        CHECK(e.reason() == mvb::RefusalReason::PlanarRealWindingUnsupported);
        CHECK_FALSE(std::string(e.what()).empty());
    }
    CHECK(refused);
}

// ABT #2596. A coil MKF cannot wind at all once the connection corridors are reserved comes back with no turns and
// no blocking. It used to be refused as "turns inside the connection corridors" (MkfAppliedNoConnectionBlocking),
// said of a coil that has no turns; the reason is that MKF wound nothing. The fixture: 49 turns of flattened litz
// that fill a T 50/30/15's four rings in the ideal wind, and do not fit with two slots per ring given to the leads.
TEST_CASE("A real-winding wind MKF could not make at all is refused as MkfProducedNoTurns", "[refusal][abt2596]") {
    // Where the other suites look for a complete fixture: the build's patched copies, then the repository's.
    std::ifstream f(std::string(MAS_COMPLETE_DIR) + "/abt2511_t50_flattened_litz.json");
    if (!f.good()) f = std::ifstream("tests/mas_complete_fixtures/abt2511_t50_flattened_litz.json");
    REQUIRE(f.good());
    json j = json::parse(f);
    mvb::patch_dimension_nominals(j);
    const json magnetic = j.contains("magnetic") ? j.at("magnetic") : j;
    bool refused = false;
    try {
        mvb::magnetic_autocomplete_safe(magnetic, /*useRealWindingGeometry=*/true);
    } catch (const mvb::Refusal& e) {
        refused = true;
        CHECK(e.reason() == mvb::RefusalReason::MkfProducedNoTurns);
        CHECK_FALSE(std::string(e.what()).empty());
    }
    CHECK(refused);
    // The ideal wind of the same record is not refused: the design is drawable, only not as a real winding.
    CHECK_NOTHROW(mvb::magnetic_autocomplete_safe(magnetic, /*useRealWindingGeometry=*/false));
}

// ABT #2236. A bobbin cut the kernel does not deliver used to hand back the UNCUT solid without a word, so the bobbin
// overlapped the pin or shunt that pierces it. What pierces a bobbin never takes half of it: a cut that leaves less
// than half is a collapsed cut, and it is thrown.
TEST_CASE("A bobbin cut that collapses is thrown, not replaced by the uncut bobbin", "[refusal][abt2236]") {
    const double mm = 1e-3;
    const TopoDS_Shape bobbin = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), 10 * mm, 10 * mm, 10 * mm).Shape();
    // a pin through it: the cut is delivered, and the pin's volume is gone from the bobbin
    const TopoDS_Shape pin = BRepPrimAPI_MakeBox(gp_Pnt(4 * mm, -1 * mm, 4 * mm), 2 * mm, 12 * mm, 2 * mm).Shape();
    const TopoDS_Shape cut = mvb::cut_bobbin(bobbin, {pin});
    GProp_GProps props;
    BRepGProp::VolumeProperties(cut, props);
    CHECK(props.Mass() == Catch::Approx(960e-9).epsilon(1e-9));   // 1000 mm3 less the 2 x 2 x 10 mm3 inside it
    // a "piercing" part that takes 70 % of the solid: not a pierce, and not handed back uncut
    const TopoDS_Shape slab = BRepPrimAPI_MakeBox(gp_Pnt(-1 * mm, -1 * mm, -1 * mm), 12 * mm, 12 * mm, 8 * mm).Shape();
    CHECK_THROWS_AS(mvb::cut_bobbin(bobbin, {slab}), mvb::BobbinCutFailure);
}

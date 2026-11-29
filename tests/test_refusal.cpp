// A refusal carries its reason (mvb::RefusalReason), so nobody has to read its message to know what it is.
#include <catch2/catch_test_macros.hpp>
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
    CHECK(seen == 10);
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

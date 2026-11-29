// Designs that draw clean draw without a FINDING (Alf, 2026-11-29: "fix the three designs with findings").
//
// A FINDING is MVB++ saying, in the log, that something about the part is not as planned. Three corpus designs carried
// findings that were false, each from a model that did not measure what is drawn:
//  - 18_stacked_inductor_e7033_n27: a flat-wire lead's straight meets its own corner arc tangentially; the junction's
//    turn was read off the arc's first sampling chord (5.0 degrees for a true 0.05), held to MKF's bend against an
//    arc's "leg" of zero, and reported four times as a corner drawn sharp.
//  - flyback_transformer_complete and isolated_buckboost_transformer_complete: the lead fan's own model of two leads.
//    Its lead has sharp corners, and the rule that keeps a lead in its lane's plane knew only a round one, so the
//    model leaned 3.5 um out of the lane and found a neighbour "1.7 nm inside" that the drawn copper touches at
//    exactly one wire. And its row-start lead (MKF starts the turn on the lead's row) was attached at the turn's
//    station and dipped by the pitch, 0.43 mm above the row on a slant nobody draws, "0.15 mm from its own return".
#include <catch2/catch_test_macros.hpp>
#include "constructive_models/Magnetic.h"
#include "mvb/MagneticBuilder.h"
#include "mvb/TerminalFillet.h"
#include "mvb/Utils.h"
#include "mvb/WireAssembler.h"
#include <nlohmann/json.hpp>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <numbers>
#include <sstream>
#include <string>
#include <unistd.h>
#include <vector>

using json = nlohmann::json;

#ifndef MAS_COMPLETE_DIR
#define MAS_COMPLETE_DIR MAS_EXAMPLES_DIR "/complete"
#endif

namespace {

// Everything the process writes to stderr while `work` runs (std::cerr, std::clog and fprintf alike). The streams are
// taken by their buffers as well as by the descriptor: a Catch2 reporter that keeps the test's output (junit) has
// already moved std::cerr off descriptor 2, and a capture of the descriptor alone would then read an empty log.
struct StreamCapture {
    std::ostream& stream;
    std::ostringstream text;
    std::streambuf* saved;
    explicit StreamCapture(std::ostream& s) : stream(s), saved(s.rdbuf(text.rdbuf())) {}
    ~StreamCapture() { stream.rdbuf(saved); }
};

template <class Work>
std::string stderrOf(Work&& work) {
    std::cerr.flush();
    std::clog.flush();
    std::fflush(stderr);
    char path[] = "/tmp/mvb_findings_XXXXXX";
    const int file = ::mkstemp(path);
    REQUIRE(file >= 0);
    const int saved = ::dup(2);
    REQUIRE(saved >= 0);
    REQUIRE(::dup2(file, 2) >= 0);
    // after the last assertion: Catch2 re-installs its own buffers around each one
    StreamCapture cerrText(std::cerr), clogText(std::clog);
    try {
        work();
    } catch (...) {
        std::fflush(stderr);
        ::dup2(saved, 2);
        ::close(saved);
        ::close(file);
        ::unlink(path);
        throw;
    }
    std::fflush(stderr);
    ::dup2(saved, 2);
    ::close(saved);
    ::close(file);
    std::ifstream in(path);
    std::stringstream text;
    text << in.rdbuf();
    ::unlink(path);
    return cerrText.text.str() + clogText.text.str() + text.str();
}

json loadExample(const std::string& name) {
    std::ifstream f(std::string(MAS_EXAMPLES_DIR) + "/" + name);
    if (!f.good()) f = std::ifstream(std::string(MAS_COMPLETE_DIR) + "/" + name);
    REQUIRE(f.good());
    json j = json::parse(f);
    mvb::patch_dimension_nominals(j);
    return j.contains("magnetic") ? j.at("magnetic") : j;
}

}  // namespace

TEST_CASE("Three corpus designs that draw clean draw without a finding", "[findings][slow]") {
    for (const std::string name : {"18_stacked_inductor_e7033_n27.json", "flyback_transformer_complete.json",
                                   "isolated_buckboost_transformer_complete.json"}) {
        INFO(name);
        const json magnetic = loadExample(name);
        size_t conductors = 0;
        const std::string log = stderrOf([&] {
            auto enriched = mvb::magnetic_autocomplete_safe(magnetic, /*useRealWindingGeometry=*/true);
            mvb::MagneticBuilder builder;
            const auto all = builder.buildAllNamed(enriched, /*includeBobbin=*/true, /*symmetryPlanes=*/0,
                                                   mvb::DEFAULT_WIRE_POLYGON_SEGMENTS, mvb::DEFAULT_CORE_POLYGON_SEGMENTS,
                                                   /*paintCoating=*/false, /*emitCoatingShells=*/false,
                                                   /*includeInsulation=*/false, /*coreCoatingThickness=*/0.0,
                                                   /*useRealWindingGeometry=*/true);
            for (const auto& ns : all) conductors += ns.name.find(" parallel ") != std::string::npos && !ns.shape.IsNull();
        });
        CHECK(conductors > 0);
        // the gate ran and certified: the log is the judged drawing's, not a display drawing's
        CHECK(log.find("enamel rule: CERTIFIED") != std::string::npos);
        size_t findings = 0;
        for (size_t at = log.find("FINDING"); at != std::string::npos; at = log.find("FINDING", at + 1)) ++findings;
        INFO(log.substr(log.find("FINDING") == std::string::npos ? 0 : log.find("FINDING"), 600));
        CHECK(findings == 0);
    }
}

// The lane-plane rule on a lead whose far corner is still sharp, with the complete flyback's numbers (Secondary
// parallel 2's entrance: lane x = -2.231 mm, a vertical leg from the row up to the turn, MKF's bend = the wire radius).
TEST_CASE("A terminal bend keeps a lead in its lane's plane when the lead's far corner is sharp", "[findings][cornerfit]") {
    const double deg = std::numbers::pi / 180.0;
    mvb::Primitive stub;
    stub.kind = mvb::Primitive::SPIRAL;
    stub.label = "wrap (terminal stub)";
    stub.spiral.cx = 0.0;
    stub.spiral.cz = -0.000639;
    stub.spiral.r0 = stub.spiral.r1 = 0.00866075;
    stub.spiral.az0 = 104.927639170 * deg;
    stub.spiral.az1 = 450.0 * deg;
    stub.spiral.y0 = -0.006776741932;
    stub.spiral.y1 = -0.001955042;
    // P(az) = (cx + r cos az, y, cz - r sin az): the attach is the stub's start
    const gp_Pnt attach(stub.spiral.r0 * std::cos(stub.spiral.az0), stub.spiral.y0,
                        stub.spiral.cz - stub.spiral.r0 * std::sin(stub.spiral.az0));
    const double lane = attach.X(), row = -0.0092532155;
    REQUIRE(std::abs(lane + 0.002231) < 1e-9);

    auto straight = [](const gp_Pnt& a, const gp_Pnt& b, const char* label) {
        mvb::Primitive p;
        p.kind = mvb::Primitive::SEG;
        p.seg = {a, b};
        p.isLead = true;
        p.label = label;
        return p;
    };
    const gp_Pnt corner(lane, row, attach.Z()), tip(lane, row, -0.016139536045);
    // travel order of an entrance: the run in from the tip, the leg up to the attach, the turn
    std::vector<mvb::Primitive> chain{straight(tip, corner, "entrance lead seg 1"), straight(corner, attach, "entrance lead seg 0"), stub};

    const double wireRadius = 0.00055775;
    REQUIRE(mvb::filletTerminalCorners(chain, /*minBend=*/wireRadius, wireRadius, "Secondary (lane plane)") == 1);
    size_t legs = 0, arcs = 0;
    for (const auto& p : chain) {
        arcs += p.kind == mvb::Primitive::ARC3;
        if (p.kind != mvb::Primitive::SEG || p.label != "entrance lead seg 0") continue;
        ++legs;
        // the leg still starts at its corner and leans only within the plane x = lane (it leaned 3.47 um out of it)
        CHECK(p.seg.a.Distance(corner) < 1e-12);
        CHECK(std::abs(p.seg.b.X() - lane) < 1e-12);
        CHECK(std::abs(p.seg.b.Z() - attach.Z()) > 1e-6);   // and it does lean: the bend is not on the old vertical
    }
    CHECK(legs == 1);
    CHECK(arcs == 1);
}

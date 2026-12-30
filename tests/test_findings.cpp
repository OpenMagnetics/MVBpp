// FINDINGS ARE VALUES (mvb/Finding.h; ABT #2646, #2638). A finding used to exist only as a line on stderr, and the tests
// and the corpus comparison counted the word. Here: every kind has a fixed name, mvb::finding(...) records what it
// prints in every log alive, and a real emission site (a terminal corner with no room for MKF's bend) arrives in the
// log with its kind and its conductor.
#include <catch2/catch_test_macros.hpp>

#include "mvb/DebugFloor.h"
#include "mvb/EnamelGateVerdict.h"
#include "mvb/Finding.h"
#include "mvb/TerminalFillet.h"
#include "mvb/Utils.h"
#include "mvb/WireAssembler.h"
#include "constructive_models/Magnetic.h"

#include <nlohmann/json.hpp>

#include <cmath>
#include <fstream>
#include <functional>
#include <numbers>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

TEST_CASE("Every finding kind has one fixed name, and the name gives the kind back", "[findings]") {
    REQUIRE(mvb::kFindingKindCount == 24);
    std::set<std::string> names;
    for (std::size_t i = 0; i < mvb::kFindingKindCount; ++i) {
        const mvb::FindingKind kind = mvb::findingKindAt(i);
        const std::string name(mvb::to_string(kind));
        INFO(name);
        CHECK(static_cast<std::size_t>(kind) == i);   // the table is in declaration order, with no kind left out
        CHECK_FALSE(name.empty());
        CHECK(names.insert(name).second);
        const auto back = mvb::findingKindFromString(name);
        REQUIRE(back.has_value());
        CHECK(*back == kind);
        // the debug-drawing kinds are the ones named so
        CHECK(mvb::isDebugDrawingFinding(kind) == (name.rfind("Debug", 0) == 0));
    }
    CHECK_FALSE(mvb::findingKindFromString("").has_value());
    CHECK_FALSE(mvb::findingKindFromString("FINDING").has_value());
    CHECK_FALSE(mvb::findingKindFromString("sharp corner").has_value());
}

TEST_CASE("Every enamel gate verdict has one fixed name, and the name gives the verdict back", "[findings][gateverdict]") {
    using mvb::EnamelGateVerdict;
    for (const auto verdict : {EnamelGateVerdict::NotRun, EnamelGateVerdict::Certified, EnamelGateVerdict::SampledOnly,
                               EnamelGateVerdict::ReportedAllowed, EnamelGateVerdict::Skipped}) {
        const auto back = mvb::enamelGateVerdictFromString(mvb::to_string(verdict));
        REQUIRE(back.has_value());
        CHECK(*back == verdict);
    }
    CHECK(mvb::to_string(EnamelGateVerdict::Certified) == "Certified");
    CHECK_FALSE(mvb::enamelGateVerdictFromString("CERTIFIED").has_value());
}

TEST_CASE("A finding is recorded in every log alive, with its kind, its conductor, its words and its refusal reason",
          "[findings]") {
    mvb::finding(mvb::FindingKind::LeadStepSlanted, "nobody") << "reported with no log alive: printed, kept nowhere";

    mvb::FindingLog outer;
    CHECK(outer.empty());
    CHECK(outer.summary() == "none");
    {
        mvb::FindingLog inner;
        mvb::finding(mvb::FindingKind::SharpCornerBendDoesNotFit, "Primary parallel 0")
            << "corner " << 2 << " cannot hold MKF's bend of " << 0.5 << " mm; it is drawn sharp\n";
        REQUIRE(inner.size() == 1);
        CHECK(inner.findings()[0].kind == mvb::FindingKind::SharpCornerBendDoesNotFit);
        CHECK(inner.findings()[0].who == "Primary parallel 0");
        // the words as written, without the line end the site put after them
        CHECK(inner.findings()[0].message == "corner 2 cannot hold MKF's bend of 0.5 mm; it is drawn sharp");
        CHECK_FALSE(inner.findings()[0].refusal.has_value());
        CHECK(outer.size() == 1);
    }
    // the inner log is gone: the next finding reaches the outer one alone
    mvb::finding(mvb::FindingKind::DebugCollisionDrawn, {}, "ConductorBuilder", "debug drawing, not a part",
                 mvb::RefusalReason::ConductorCollision)
        << "two conductors share volume";
    mvb::finding(mvb::FindingKind::SharpCornerBendDoesNotFit, "Secondary parallel 1") << "another corner";
    REQUIRE(outer.size() == 3);
    CHECK(outer.findings()[1].kind == mvb::FindingKind::DebugCollisionDrawn);
    CHECK(outer.findings()[1].who.empty());
    REQUIRE(outer.findings()[1].refusal.has_value());
    CHECK(*outer.findings()[1].refusal == mvb::RefusalReason::ConductorCollision);
    CHECK(outer.count(mvb::FindingKind::SharpCornerBendDoesNotFit) == 2);
    CHECK(outer.count(mvb::FindingKind::DebugCollisionDrawn) == 1);
    CHECK(outer.count(mvb::FindingKind::LeadStepSlanted) == 0);   // the one reported before the log existed
    CHECK(outer.summary() == "SharpCornerBendDoesNotFit x2, DebugCollisionDrawn x1");
}

TEST_CASE("A log holds the enamel gate's verdict of every build made while it was alive", "[findings][gateverdict]") {
    using mvb::EnamelGateVerdict;
    mvb::FindingLog log;
    CHECK(log.gateVerdict() == EnamelGateVerdict::NotRun);   // no build finished: never a pass
    mvb::recordEnamelGateVerdict(EnamelGateVerdict::Certified);
    mvb::recordEnamelGateVerdict(EnamelGateVerdict::Certified);
    CHECK(log.gateVerdict() == EnamelGateVerdict::Certified);
    {
        mvb::FindingLog inner;
        mvb::recordEnamelGateVerdict(EnamelGateVerdict::Skipped);
        mvb::recordEnamelGateVerdict(EnamelGateVerdict::Certified);
        CHECK(inner.gateVerdict() == EnamelGateVerdict::Skipped);   // one build not certified: the drawing is not
    }
    CHECK(log.gateVerdicts().size() == 4);
    CHECK(log.gateVerdict() == EnamelGateVerdict::Skipped);
}

// A real emission site. The complete flyback's Secondary parallel 2 entrance (the chain of test_no_findings' lane-plane
// test: a vertical leg of 2.48 mm from the row up to the turn): at MKF's bend, the wire radius, the corner is bent; at
// a bend of 20 mm the leg has no room for the tangent, the corner stays sharp, and that is a finding of kind
// SharpCornerBendDoesNotFit about that conductor.
TEST_CASE("A terminal corner with no room for its bend is reported as SharpCornerBendDoesNotFit", "[findings][cornerfit]") {
    const double deg = std::numbers::pi / 180.0;
    const auto chainOf = [&] {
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
        const gp_Pnt attach(stub.spiral.r0 * std::cos(stub.spiral.az0), stub.spiral.y0,
                            stub.spiral.cz - stub.spiral.r0 * std::sin(stub.spiral.az0));
        const double lane = attach.X(), row = -0.0092532155;
        auto straight = [](const gp_Pnt& a, const gp_Pnt& b, const char* label) {
            mvb::Primitive p;
            p.kind = mvb::Primitive::SEG;
            p.seg = {a, b};
            p.isLead = true;
            p.label = label;
            return p;
        };
        const gp_Pnt corner(lane, row, attach.Z()), tip(lane, row, -0.016139536045);
        return std::vector<mvb::Primitive>{straight(tip, corner, "entrance lead seg 1"),
                                           straight(corner, attach, "entrance lead seg 0"), stub};
    };
    const double wireRadius = 0.00055775;
    {
        mvb::FindingLog log;
        auto chain = chainOf();
        REQUIRE(mvb::filletTerminalCorners(chain, /*minBend=*/wireRadius, wireRadius, "Secondary (findings, fits)") == 1);
        CHECK(log.empty());
    }
    {
        mvb::FindingLog log;
        auto chain = chainOf();
        CHECK(mvb::filletTerminalCorners(chain, /*minBend=*/0.020, wireRadius, "Secondary (findings, no room)") == 0);
        REQUIRE(log.size() == 1);
        CHECK(log.findings()[0].kind == mvb::FindingKind::SharpCornerBendDoesNotFit);
        CHECK(log.findings()[0].who == "Secondary (findings, no room)");
        CHECK_FALSE(log.findings()[0].message.empty());
        CHECK_FALSE(mvb::isDebugDrawingFinding(log.findings()[0].kind));
    }
}

// A real emission site outside the conductor builder (ABT #2764). MKF's real-winding layout of this P4 sweep design
// (RM 14LP, 9 turns of 1.94 mm round wire, as MKF's adviser made it) leaves its winding window. The drawing goes on so
// that the overflow is seen, and says so as a finding that carries the reason the mesh export refuses the design with.
TEST_CASE("A real-winding layout that leaves its window is reported as RealWindingLayoutOutsideWindow", "[findings][abt2764]") {
    std::ifstream f("tests/realwinding_fixtures/sweep_inductor_rm14lp_round_outside_window.json");
    REQUIRE(f);
    const auto mas = nlohmann::json::parse(f);
    {
        mvb::FindingLog log;
        (void)mvb::magnetic_autocomplete_safe(mas.at("magnetic"), /*useRealWindingGeometry=*/true);
        REQUIRE(log.count(mvb::FindingKind::RealWindingLayoutOutsideWindow) == 1);
        for (const mvb::Finding& found : log.findings()) {
            if (found.kind != mvb::FindingKind::RealWindingLayoutOutsideWindow) continue;
            CHECK(found.who.empty());   // about the drawing, not about one conductor
            CHECK_FALSE(found.message.empty());
            REQUIRE(found.refusal.has_value());
            CHECK(*found.refusal == mvb::RefusalReason::RealWindingOutsideWindow);
        }
        CHECK_FALSE(mvb::isDebugDrawingFinding(mvb::FindingKind::RealWindingLayoutOutsideWindow));
    }
    {
        // the ideal layout of the same design is not a real winding: nothing to report
        mvb::FindingLog log;
        (void)mvb::magnetic_autocomplete_safe(mas.at("magnetic"), /*useRealWindingGeometry=*/false);
        CHECK(log.count(mvb::FindingKind::RealWindingLayoutOutsideWindow) == 0);
    }
}

// ABT #2646 (Alf, 2026-12-08: "One typed refusal"). 20 of the 69 adviser sweep designs leave their winding window when
// wound for real; each was refused with whatever failed first on copper that has no room (a corner that does not
// clear, an enamel overlap, a lead MKF's judge rejects, an untyped exception). A layout outside its window is still
// drawn where it can be (ABT #864); where its drawing fails, the refusal's reason is RealWindingOutsideWindow, whatever
// stopped the drawing, and a layout that fits keeps the reason its drawing failed with. The drawing here is a function
// that fails on purpose: the rule is about the reason, not about one design's geometry. Same fixtures as above and as
// the mesh export's test. The layout that fits is the EER 48 sweep design wound U instead of Z (Alf, 2026-12-16): wound
// Z, MKF's ride check (ABT #2893) finds its turns lifted over the return meeting the outer leg, so it no longer fits.
TEST_CASE("A layout outside its window whose drawing fails is refused as RealWindingOutsideWindow", "[findings][refusal][abt2646]") {
    auto load = [](const char* path) {
        std::ifstream f(path);
        REQUIRE(f);
        return nlohmann::json::parse(f).at("magnetic");
    };
    const auto outside = load("tests/realwinding_fixtures/sweep_inductor_rm14lp_round_outside_window.json");
    const auto fits = load("tests/realwinding_fixtures/sweep_inductor_eer48_round_u_winding.json");
    auto reasonOf = [](const nlohmann::json& magnetic, const std::function<void()>& fail) -> std::optional<mvb::RefusalReason> {
        mvb::FindingLog log;
        try {
            mvb::drawRealWindingOrDebugFloor(magnetic, /*debugDrawing=*/false, [&](const OpenMagnetics::Magnetic&, bool) { fail(); });
        } catch (const mvb::Refusal& refusal) {
            CHECK_FALSE(std::string(refusal.what()).empty());
            return refusal.reason();
        } catch (const std::exception&) {
            return std::nullopt;
        }
        FAIL("the drawing did not fail");
        return std::nullopt;
    };
    auto typed = [] { throw mvb::Refusal(mvb::RefusalReason::ConductorCollision, "a collision"); };
    auto untyped = [] { throw std::runtime_error("an untyped failure"); };
    // outside its window: one reason, whatever stopped the drawing
    CHECK(reasonOf(outside, typed) == mvb::RefusalReason::RealWindingOutsideWindow);
    CHECK(reasonOf(outside, untyped) == mvb::RefusalReason::RealWindingOutsideWindow);
    // inside its window: the drawing's own reason, or none
    CHECK(reasonOf(fits, typed) == mvb::RefusalReason::ConductorCollision);
    CHECK_FALSE(reasonOf(fits, untyped).has_value());
    // and a layout outside its window that CAN be drawn is drawn (ABT #864)
    {
        mvb::FindingLog log;
        bool drawn = false;
        REQUIRE_NOTHROW(mvb::drawRealWindingOrDebugFloor(outside, /*debugDrawing=*/false,
                                                         [&](const OpenMagnetics::Magnetic&, bool) { drawn = true; }));
        CHECK(drawn);
        CHECK(log.count(mvb::FindingKind::RealWindingLayoutOutsideWindow) == 1);
    }
}

// ABT #3807: a bend was let take a leg up to the VERTEX of the sharp corner at its other end, whose mitre reaches
// wireRadius tan(turn / 2) back along that leg: the straight beyond the sharp corner ran into the bend (0.02-0.04 mm3).
TEST_CASE("A bend leaves the sharp corner beside it the room its mitre takes (ABT #3807)", "[cornerfit][abt3807]") {
    const double r = 0.5e-3, bend = 0.55e-3;
    const auto straight = [](const gp_Pnt& a, const gp_Pnt& b, const std::string& label, bool dragback) {
        mvb::Primitive p;
        p.kind = mvb::Primitive::SEG;
        p.seg = {a, b};
        p.label = label;
        p.isConnection = dragback;
        p.isLead = !dragback;
        return p;
    };
    SECTION("inside a return: the first leg holds no bend, the second only one without a mitre beside it") {
        const auto run = [&](double second) {
            const gp_Pnt a(0, 0, 0), b(0.8 * bend, 0, 0), c(0.8 * bend, 0, second), d(0.8 * bend, 6e-3, second);
            return std::vector<mvb::Primitive>{straight(a, b, "x (dragback) seg 0", true), straight(b, c, "x (dragback) seg 1", true),
                                               straight(c, d, "x (dragback) seg 2", true)};
        };
        auto crowded = run(1.2 * bend);
        CHECK(mvb::filletDragbackInteriorCorners(crowded, bend, r, "crowded") == 0);
        auto roomy = run(bend + r);   // exactly the bend and the mitre
        CHECK(mvb::filletDragbackInteriorCorners(roomy, bend, r, "roomy") == 1);
    }
    SECTION("at a terminal: a lead's leg between its turn and a sharp corner") {
        const auto chain = [&](double leg) {
            const double degree = std::numbers::pi / 180.0;
            mvb::Primitive s;
            s.kind = mvb::Primitive::SPIRAL;
            s.label = "wrap (terminal stub)";
            auto& q = s.spiral;
            q.cz = -0.000639;
            q.r0 = q.r1 = 0.00866075;
            q.az0 = 104.927639170 * degree;
            q.az1 = 300.0 * degree;
            q.y0 = -0.006776741932;
            q.y1 = -0.0035;
            const gp_Pnt a(q.r0 * std::cos(q.az0), q.y0, q.cz - q.r0 * std::sin(q.az0)), c(a.X(), a.Y() - leg, a.Z()), t(a.X(), c.Y(), -0.0161);
            return std::vector<mvb::Primitive>{straight(t, c, "entrance lead seg 1", false), straight(c, a, "entrance lead seg 0", false), s};
        };
        auto crowded = chain(0.70e-3);
        CHECK(mvb::filletTerminalCorners(crowded, bend, r, "crowded") == 0);
        auto roomy = chain(2.4765e-3);
        CHECK(mvb::filletTerminalCorners(roomy, bend, r, "roomy") == 1);
    }
}

// A leg MKF made exactly one tangent long holds its bend (ABT #2527).
//
// MKF plans a layer change (dragback) with radial legs exactly one bend long, on coordinates it ships rounded to 1 nm.
// The corner test compared the bend's tangent length with the leg's length to 8 ulps of the larger (3.3e-19 m on a
// 0.1835 mm leg), which is less than the round-off of a length taken between two such coordinates: on
// realwinding_interleaved_full_section_e16 four of the Secondary's corners missed it by 3.5e-19 and 7.0e-19 m and were
// drawn sharp (bisection mitre) where MKF had planned them round.
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <Precision.hxx>
#include <gp_Ax2.hxx>
#include <catch2/catch_test_macros.hpp>
#include "mvb/TerminalFillet.h"
#include "mvb/WireAssembler.h"
#include <gp_Pnt.hxx>
#include <cmath>
#include <numbers>
#include <string>
#include <vector>

namespace {

mvb::Primitive dragbackStraight(const gp_Pnt& a, const gp_Pnt& b, int index) {
    mvb::Primitive p;
    p.kind = mvb::Primitive::SEG;
    p.seg = {a, b};
    p.isConnection = true;
    p.label = "wrap 'turn 17_ending' -> 'turn 18' (dragback) seg " + std::to_string(index);
    return p;
}

// An L: a leg `first` long along +z (the axis the fixture's coordinates are largest on), a right-angle corner at
// `corner`, a leg `second` long along +x.
std::vector<mvb::Primitive> dragbackL(const gp_Pnt& corner, double first, double second) {
    const gp_Pnt start(corner.X(), corner.Y(), corner.Z() - first);
    const gp_Pnt end(corner.X() + second, corner.Y(), corner.Z());
    return {dragbackStraight(start, corner, 0), dragbackStraight(corner, end, 1)};
}

// A Z: a long leg along +x, a step `step` long along +z, a long leg along +x. Both corners need the step.
std::vector<mvb::Primitive> dragbackZ(const gp_Pnt& corner, double step, double run) {
    const gp_Pnt start(corner.X() - run, corner.Y(), corner.Z());
    const gp_Pnt stepEnd(corner.X(), corner.Y(), corner.Z() + step);
    const gp_Pnt end(corner.X() + run, corner.Y(), corner.Z() + step);
    return {dragbackStraight(start, corner, 0), dragbackStraight(corner, stepEnd, 1), dragbackStraight(stepEnd, end, 2)};
}

size_t arcs(const std::vector<mvb::Primitive>& prims) {
    size_t n = 0;
    for (const auto& p : prims) n += p.kind == mvb::Primitive::ARC3;
    return n;
}

}  // namespace

TEST_CASE("A dragback leg exactly one tangent long holds MKF's bend", "[realwinding][cornerfit][abt2527]") {
    const double bend = 0.0001835, wireRadius = 0.00017;   // the fixture's Secondary: MKF's bend on a 0.34 mm copper
    const double run = 0.00474745203;
    // The corner walks the nanometre grid around where the fixture has it. A leg's length is taken between two
    // coordinates, so it is one bend (or two) long only to the round-off of that difference.
    size_t oneBendLegs = 0, twoBendSteps = 0;
    for (int i = 0; i < 200; ++i) {
        const gp_Pnt corner(0.000367, -0.00238404353 + i * 1e-9, -0.0135595 + i * 3e-9);
        INFO("corner at z = " << corner.Z() << " m");
        {
            auto prims = dragbackL(corner, bend, run);
            CHECK(mvb::filletDragbackInteriorCorners(prims, bend, wireRadius, "Secondary parallel 0") == 1);
            oneBendLegs += arcs(prims) == 1;
        }
        {
            auto prims = dragbackZ(corner, 2 * bend, run);
            CHECK(mvb::filletDragbackInteriorCorners(prims, bend, wireRadius, "Secondary parallel 0") == 2);
            twoBendSteps += arcs(prims) == 2;
        }
    }
    CHECK(oneBendLegs == 200);
    CHECK(twoBendSteps == 200);

    SECTION("a leg a nanometre short of the tangent does not") {
        auto prims = dragbackL(gp_Pnt(0.000367, -0.00238404353, -0.0135595), bend - 1e-9, run);
        CHECK(mvb::filletDragbackInteriorCorners(prims, bend, wireRadius, "Secondary parallel 0") == 0);
        CHECK(arcs(prims) == 0);
        CHECK(prims.size() == 2);
    }
}

// A LEVEL TURN'S BEND ONTO ITS RETURN HANDS OVER TANGENT (ABT #4076). The turn runs level round the column to its return's
// lane; the return steps out by two bends and turns along the column. The end fillet on the turn's circle and the step's
// corner share one radius and meet with nothing between them. The fillet was solved to 1e-14 m, which on the 0.27 mm left of
// the step tilted the corner's bend by 7e-12 rad: over the 1e-12 rad within which two pieces are one tangent wire, so the
// weld took the joint for a kink, and OCCT's general fuse of the two bends crashed on 06_llc. The numbers are 06_llc's.
TEST_CASE("The bend of a level turn onto its return is tangent to the return's next bend", "[realwinding][cornerfit][abt4076]") {
    const double r = 0.008677, bend = 0.000267, wireRadius = 0.00025, y = 0.0035985635;
    size_t met = 0;
    for (int i = 0; i < 60; ++i) {
        const double lane = -(0.0004 + i * 5e-6);   // where the return's lane crosses the face
        const double az = std::numbers::pi / 2.0 + std::asin(-lane / std::hypot(r, 0.0));
        mvb::Primitive turn;
        turn.kind = mvb::Primitive::ARC3;
        turn.arc.c = gp_Pnt(0.0, y, 0.0);
        turn.arc.axis = gp_XYZ(0.0, 1.0, 0.0);
        turn.arc.sweep = 1.0;
        turn.arc.v0 = gp_XYZ(r * std::cos(az - 1.0), 0.0, -r * std::sin(az - 1.0));
        turn.label = "wrap 'turn 3' -> 'turn 3_ending'";
        const gp_Pnt foot(r * std::cos(az), y, -r * std::sin(az));
        const gp_XYZ out(std::cos(az), 0.0, -std::sin(az));
        const gp_Pnt lip(foot.XYZ() + out * (2.0 * bend));
        std::vector<mvb::Primitive> prims{turn, dragbackStraight(foot, lip, 0),
                                          dragbackStraight(lip, gp_Pnt(lip.X(), lip.Y() - 0.006, lip.Z()), 1)};
        INFO("lane at x = " << lane << " m");
        REQUIRE(mvb::filletDragbackEnds(prims, bend, wireRadius, "Primary parallel 1", nullptr, nullptr, nullptr, false) == 1);
        REQUIRE(mvb::filletDragbackInteriorCorners(prims, bend, wireRadius, "Primary parallel 1") == 1);
        for (size_t k = 0; k + 1 < prims.size(); ++k) {
            INFO("'" << prims[k].label << "' | '" << prims[k + 1].label << "'");
            CHECK(mvb::junctionAngle(prims[k], prims[k + 1], wireRadius) <= 1e-12);
            met += prims[k].kind == mvb::Primitive::ARC3 && prims[k + 1].kind == mvb::Primitive::ARC3 &&
                   prims[k + 1].label.find("(dragback)") != std::string::npos;
        }
    }
    CHECK(met == 60);   // the premise: the two bends do meet, every time
}

// A JOINT WHOSE TWO CAPS ARE ONE DISC NEEDS NO BOOLEAN (ABT #4076). The abutment gate reports an overlap from kAbutOverlapFloor up.
// A cap that lies off the junction plane or tilted encloses a known volume with its neighbour's, so up to half the floor per piece
// the gate has nothing to find. The limits stood at 0.1 nm and 1e-9 rad and the climbing bends over returns, 0.3 nm and 3e-6 rad
// off, went to the booleans: 06_llc drew 4.6 times slower than with the displaced half turn.
TEST_CASE("A piece's cap spares its joint the booleans exactly as far as they could find nothing", "[cornerfit][abt4076]") {
    for (const double r : {50e-6, 250e-6, 1e-3, 3e-3}) {
        const gp_Pnt j(1e-3, -2e-3, 3e-3);
        const gp_Dir n(0.0, 0.6, 0.8);
        const auto accepted = [&](double off, double tilt, double aside = 0.0, double radius = 1.0) {
            const gp_Ax2 at(j, n);
            const gp_Dir along(n.XYZ() * std::cos(tilt) + at.XDirection().XYZ() * std::sin(tilt));
            const gp_Pnt foot(j.XYZ() + n.XYZ() * off + at.YDirection().XYZ() * aside);
            double area = 0.0, plane = 0.0;
            return mvb::capDiscAt(BRepPrimAPI_MakeCylinder(gp_Ax2(foot, along), radius * r, 10.0 * r).Shape(), j, n, r, &area, &plane);
        };
        // what the piece can share with one that ends exactly on the plane: a slab, and the wedge over half the disc
        const auto slab = [&](double off) { return std::numbers::pi * r * r * off; };
        const auto wedge = [&](double tilt) { return 2.0 / 3.0 * r * r * r * std::tan(tilt); };
        const double off = 0.25 * mvb::kAbutOverlapFloor / (std::numbers::pi * r * r);
        const double tilt = 0.25 * mvb::kAbutOverlapFloor * 1.5 / (r * r * r);
        INFO("wire radius " << r * 1e3 << " mm: " << off * 1e9 << " nm, " << tilt << " rad");
        CHECK(accepted(0.0, 0.0));
        CHECK(accepted(0.9 * off, 0.0));
        CHECK(accepted(0.0, 0.9 * tilt));
        CHECK(accepted(0.0, 0.0, 0.9 * Precision::Confusion()));   // aside in the plane: nothing to share
        CHECK_FALSE(accepted(1.1 * off, 0.0));
        CHECK_FALSE(accepted(0.0, 1.1 * tilt));
        CHECK_FALSE(accepted(0.0, 0.0, 1.1 * Precision::Confusion()));
        CHECK_FALSE(accepted(0.0, 0.0, 0.0, 0.99));   // not the whole section
        CHECK(2.0 * (slab(off) + wedge(tilt)) <= mvb::kAbutOverlapFloor * 1.01);   // two such caps, both causes at their most
    }
}

// ABT #3794: the clearance of wires whose section is not a circle, against answers known without it.
#include "mvb/SectionClearance.h"
#include "mvb/WireAssembler.h"

#include <BRepAlgoAPI_Common.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepGProp.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <GProp_GProps.hxx>
#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <numbers>
#include <random>

using mvb::SectionClearance;
using mvb::SectionWire;
using mvb::TubePiece;

namespace {

constexpr double kResolution = 0.5e-9;   // half of the 1 nm grid MKF writes coordinates on
constexpr size_t kAllowed = 1000000;

TubePiece straight(const gp_Pnt& a, const gp_Pnt& b, const gp_XYZ& up = gp_XYZ(0, 1, 0)) {
    TubePiece p;
    p.prim.kind = mvb::Primitive::SEG;
    p.prim.seg = mvb::Seg{a, b};
    p.prim.label = "straight";
    p.oriented = true;
    p.axialStart = p.axialEnd = up;
    return p;
}

// `turns` turns of radius r climbing `pitch` a turn from y0.
TubePiece helix(double r, double y0, double pitch, double turns, bool upright) {
    TubePiece p;
    p.prim.kind = mvb::Primitive::SPIRAL;
    p.prim.spiral.r0 = p.prim.spiral.r1 = r;
    p.prim.spiral.y0 = y0;
    p.prim.spiral.y1 = y0 + pitch * turns;
    p.prim.spiral.az1 = 2.0 * std::numbers::pi * turns;
    p.prim.label = "helix";
    p.oriented = true;
    p.upright = upright;
    return p;
}

SectionWire flat(std::vector<TubePiece> pieces, double width, double height, double corner = 0.0) {
    SectionWire w;
    w.pieces = std::move(pieces);
    w.width = width;
    w.height = height;
    w.cornerRadius = corner;
    return w;
}

SectionClearance between(const SectionWire& a, const SectionWire& b) { return mvb::sectionClearance(a, b, kResolution, kAllowed).verdict; }

}  // namespace

// Turns of 5 x 0.3 mm wire stacked on edge: they touch when the pitch is the height, whatever the turn's radius.
TEST_CASE("Section clearance: a flat helix against itself is clear at a pitch of its height and overlaps below it", "[section_clearance][abt3794]") {
    const double width = 5e-3, height = 0.3e-3;
    const auto verdict = [&](double pitch) {
        return mvb::sectionClearanceToItself(flat({helix(10e-3, 0.0, pitch, 4.0, true)}, width, height), 8e-3, kResolution, kAllowed).verdict;
    };
    CHECK(verdict(height + 1e-6) == SectionClearance::Clear);
    CHECK(verdict(height) == SectionClearance::Clear);
    CHECK(verdict(height - 10e-9) == SectionClearance::Overlap);
    CHECK(verdict(height - 1e-6) == SectionClearance::Overlap);
}

// One layer wound on another: they touch when their radii differ by the wire's width.
TEST_CASE("Section clearance: two flat layers are clear at a width's distance and overlap below it", "[section_clearance][abt3794]") {
    const double width = 0.4e-3, height = 6e-3;
    const auto verdict = [&](double apart) {
        return between(flat({helix(8e-3, 0.0, 0.0, 0.9, true)}, width, height), flat({helix(8e-3 + apart, 1e-3, 0.0, 0.9, true)}, width, height));
    };
    CHECK(verdict(width + 0.1e-6) == SectionClearance::Clear);
    CHECK(verdict(width - 0.1e-6) == SectionClearance::Overlap);
}

// The reach that was wrong: two 5 x 0.3 mm bars edge to edge meet at half a width each, far past half their joint diagonal.
TEST_CASE("Section clearance: bars that meet edge to edge, and a round lead past a bar's end", "[section_clearance][abt3794]") {
    const SectionWire bar = flat({straight(gp_Pnt(0, 0, 0), gp_Pnt(20e-3, 0, 0))}, 5e-3, 0.3e-3);
    const auto edge = [&](double z) { return between(bar, flat({straight(gp_Pnt(0, 0, z), gp_Pnt(20e-3, 0, z))}, 5e-3, 0.3e-3)); };
    CHECK(edge(5.001e-3) == SectionClearance::Clear);
    CHECK(edge(4.999e-3) == SectionClearance::Overlap);
    const auto lead = [&](double x) {
        SectionWire round;
        round.round = true;
        round.radius = 0.5e-3;
        TubePiece p = straight(gp_Pnt(x, -5e-3, 0), gp_Pnt(x, 5e-3, 0));
        round.pieces = {p};
        return between(bar, round);
    };
    CHECK(lead(20.501e-3) == SectionClearance::Clear);
    CHECK(lead(20.499e-3) == SectionClearance::Overlap);
}

// A sharp corner runs on to its mitre: the outer corner of an L lies half a width past the vertex both ways.
TEST_CASE("Section clearance: the mitred corner of a flat wire is copper", "[section_clearance][abt3794]") {
    const SectionWire ell = flat({straight(gp_Pnt(0, 0, 0), gp_Pnt(20e-3, 0, 0)), straight(gp_Pnt(20e-3, 0, 0), gp_Pnt(20e-3, 0, 20e-3))}, 4e-3, 1e-3);
    const auto post = [&](double x, double z) {
        SectionWire round;
        round.round = true;
        round.radius = 0.1e-3;
        round.pieces = {straight(gp_Pnt(x, -5e-3, z), gp_Pnt(x, 5e-3, z))};
        return between(ell, round);
    };
    CHECK(post(21.9e-3, -1.9e-3) == SectionClearance::Overlap);
    CHECK(post(22.2e-3, -1.9e-3) == SectionClearance::Clear);
}

// Two strands that touch all the way round, face on face, on every kind of climb: contact is clear, and cheap to prove.
TEST_CASE("Section clearance: strands in full contact are proven clear at little work", "[section_clearance][abt3794]") {
    const double width = 3.1e-3, height = 0.6e-3;
    for (const double rate : {0.0, 2.0, -1.0}) {   // easing out, easing in, and an even climb
        auto strand = [&](double y0) {
            TubePiece p = helix(8.275e-3, y0, 1.7e-3, 0.9, true);
            if (rate >= 0.0) {
                p.prim.spiral.levelOut = true;
                p.prim.spiral.easeEndRate = rate;
            }
            return flat({p}, width, height);
        };
        INFO("ease end rate " << rate);
        const auto touching = mvb::sectionClearance(strand(0.0), strand(height), kResolution, kAllowed);
        INFO(touching.comparisons << " comparisons");
        CHECK(touching.verdict == SectionClearance::Clear);
        CHECK(touching.comparisons < 200000);
        CHECK(between(strand(0.0), strand(height - 5e-9)) == SectionClearance::Overlap);
        // An overlap at the limit itself is decided too, one way or the other.
        for (const double depth : {0.4e-9, 0.5e-9, 0.6e-9, 1.0e-9})
            CHECK(between(strand(0.0), strand(height - depth)) != SectionClearance::Undecided);
    }
}

// Against the CAD kernel: random bars at random attitudes, where the common volume says who is right.
TEST_CASE("Section clearance: random bars agree with the kernel's common volume", "[section_clearance][abt3794]") {
    std::mt19937 rng(3794);
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    const double width = 5.0, height = 0.8;   // mm here: the kernel's own scale
    const auto direction = [&] {
        gp_XYZ d;
        do d = gp_XYZ(u(rng), u(rng), u(rng)); while (d.Modulus() < 0.2);
        return d / d.Modulus();
    };
    int overlapping = 0, clear = 0;
    for (int n = 0; n < 200; ++n) {
        SectionWire wires[2];
        TopoDS_Shape solids[2];
        for (int k = 0; k < 2; ++k) {
            const gp_XYZ centre(3.0 * u(rng), 3.0 * u(rng), 3.0 * u(rng)), along = direction();
            gp_XYZ up;
            do up = direction(); while (std::abs(up.Dot(along)) > 0.9);
            const gp_Pnt a(centre - along * 4.0), b(centre + along * 4.0);
            wires[k] = flat({straight(a, b, up)}, width, height);
            solids[k] = BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(mvb::rectProfileWire(a, gp_Dir(along), gp_Dir(up), width, height, 0.0)).Face(),
                                              gp_Vec(a, b)).Shape();
        }
        BRepAlgoAPI_Common common(solids[0], solids[1]);
        REQUIRE(common.IsDone());
        GProp_GProps props;
        BRepGProp::VolumeProperties(common.Shape(), props);
        const SectionClearance verdict = mvb::sectionClearance(wires[0], wires[1], 1e-6, kAllowed).verdict;
        const bool shares = std::abs(props.Mass()) > 1e-9;
        INFO("pair " << n << " common volume " << props.Mass());
        CHECK(verdict == (shares ? SectionClearance::Overlap : SectionClearance::Clear));
        ++(shares ? overlapping : clear);
    }
    CHECK(overlapping > 40);
    CHECK(clear > 40);
}

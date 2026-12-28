#pragma once
// ABT #685 (Alf, 2026-08-16) — THE CENTRELINE VOCABULARY AND THE ONE ASSEMBLER.
//
// Alf's standing rule for real-winding Coil geometry: the six approved chunk primitives
// (Turn, Turn-with-bump, U connection, Z connection, inter-section connection, Terminal)
// are the ONLY producers of geometry, and they reach OCCT through exactly ONE assembler —
// this one. No other translation unit may build a solid. A seventh primitive, or a second
// way of turning a centreline into copper, needs Alf's explicit approval first.
//
// The split is: a chunk emits a CENTRELINE (a chain of exact analytic pieces — straight,
// arc, spiral), and assembleWire turns that chain into copper, joining consecutive pieces
// with one of the two approved corner constructions. Everything OCCT knows about wire lives
// below this line; everything the winder knows about lives above it.
#include <gp_Pnt.hxx>
#include <gp_Dir.hxx>
#include <gp_XYZ.hxx>
#include <gp_XY.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Wire.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Edge.hxx>
#include <algorithm>
#include <cmath>
#include <numbers>
#include <string>
#include <utility>
#include <vector>

namespace mvb {

constexpr double kPi = std::numbers::pi;
constexpr double kTwoPi = 2.0 * std::numbers::pi;
// Curved primitives are collision-checked as sampled polylines; the sampling step is
// chosen so each chord sags inward by at most this fraction of the wire radius. This is
// a DISCRETIZATION-DENSITY parameter of the measurement (like polygonSegments), not a
// clearance policy.
constexpr double kMaxSagFraction = 0.02;
// ABT #2274 (Alf, 2026-11-13: "use round corners everywhere!"; "I never want to hear about the 1.05 again, it is a
// magic number hardcoded"): no corner radius is chosen here. Every round corner is drawn at the radius MKF exports for
// it (a route's plannedBendRadius / dragbackBendRadius, a turn's charged bend radius, ConnectionLayout::wireBendRadius
// for the corners no route carries), where its tangent fits the space the corner has; otherwise it is SHARP (bisection
// mitre) and reported. A radius not above the wire's own sweeps a horn torus and is sharp for that reason.
// FACETED MODE ONLY (segments > 0): an arc bent tighter than this many wire radii is revolved
// on the EXACT round profile, not the polygon (ABT #1111, 2026-09-06; Alf's call: "do option
// 1"). A 12-gon revolved about an axis 1.05 r away puts its innermost facet ~0.08 r from the
// axis; on a short remainder arc (the terminal fillet's 5-degree third piece) that strip is
// under 2 um long and BOPAlgo reports too-small edges and self-intersections -- real
// micro-geometry, faulty at any scale (single_switch Reset Winding solid 4), unlike the
// parametrisation defect the exporter now fixes. The torus of the same arc has no strip. 1.5
// covers every corner fillet and toroid window corner (1.05-1.15 r); the bump-riser biarcs sit
// at 9-140 r and stay faceted.
constexpr double kFacetTightArcExactRatio = 1.5;
// The measurement's own error bound: a sampled polyline lies within this sag of the true
// curve, so a measured polyline-polyline distance can under-read the true centreline
// distance by at most the two prims' sag bounds. Derived from the sampling rule actually
// applied in samplePrim/curveSampleCount -- never a policy constant.
inline double samplingSag(double wireRadius) {
    return std::max(1e-6, kMaxSagFraction * wireRadius);
}

// Azimuth convention (OCCT right-handed rotation about +Y, the column axis), generalised
// to a vertical axis through the horizontal point (cx, cz):
//   pos(r, y, az) = (cx + r cos az, y, cz - r sin az)
inline gp_Pnt azPointC(double cx, double cz, double r, double y, double az) {
    return gp_Pnt(cx + r * std::cos(az), y, cz - r * std::sin(az));
}

// Rodrigues rotation of v about the unit axis by ang.
inline gp_XYZ rotateXYZ(const gp_XYZ& v, const gp_XYZ& axisUnit, double ang) {
    return v * std::cos(ang) + axisUnit.Crossed(v) * std::sin(ang) +
           axisUnit * (axisUnit.Dot(v) * (1.0 - std::cos(ang)));
}

// ---------------------------------------------------------------------------------------
// Path model.
//   SEG    — straight segment (leads, racetrack faces, toroidal tubes and chords).
//   ARC3   — exact circular arc about an arbitrary axis: P(t) = c + rot(axis, t)·v0 for
//            t in [0, sweep] (racetrack corners, oblong caps, toroidal elbows).
//   SPIRAL — spiral about a VERTICAL axis through (cx, cz): azimuth linear in the
//            parameter, radius/height linear (round-column wraps) or cosine-blended
//            (blend=true, oblong cap ramps) so the end tangents are purely azimuthal.
//   BLEND  — S-curve between two points whose tangent is parallel to a common direction
//            at BOTH ends (the rectangular-column transition ramp): the lateral offset
//            follows a cosine blend, so the chain stays tangent-continuous through the
//            crossings while passing EXACTLY through them. (A straight ramp leaves
//            ~15-degree kinks at its junctions; OCCT's pipe-shell corner transitions
//            flare unboundedly on such kinks — observed: 9 mm spikes.)
struct Seg {
    gp_Pnt a, b;
};
struct Arc3 {
    gp_Pnt c;            // arc centre
    gp_XYZ axis{0, 1, 0};  // unit rotation axis (right-handed sweep)
    gp_XYZ v0{0, 0, 0};    // centre -> start vector, |v0| = bend radius
    double sweep = 0;
    // ABT #1528: revolve this arc exactly round in faceted mode although its bend is not tight,
    // because it is tangent-chained to an arc that is (a fillet run must be one kind throughout:
    // a faceted arc cannot turn round, and the polygon/circle step it left would not weld).
    bool exactRound = false;
};
struct Spiral {
    double cx = 0, cz = 0;   // vertical axis position
    double r0 = 0, y0 = 0, az0 = 0;
    double r1 = 0, y1 = 0, az1 = 0;
    bool blend = false;      // cosine-blend r/y (end tangents purely azimuthal)
    // ABT #1403: a CLIMB EASING INTO LEVEL. The height's slope falls LINEARLY from the climb's own
    // slope at the start to zero at the end: y = y0 + (y1 - y0) (2t - t^2), so dy/daz is
    // 2 (y1 - y0) / (az1 - az0) at t = 0 and 0 at t = 1. The radius stays linear and must be
    // CONSTANT (the piece lives on the wrap's own cylinder; a conical ease has no construction
    // here and is refused where it would be made). This is what joins a helix to the level run
    // past its station tangentially, where a plain junction left a C0 kink of the pitch angle.
    bool levelOut = false;
    // ABT #2450: the slope a levelOut piece ARRIVES with, in units of its mean slope (y1 - y0) / (az1 - az0): 0 is
    // the climb easing into level above. Any other value is the same quadratic between two helices of different
    // pitch: y = y0 + (y1 - y0) (a t + (1 - a) t^2) with a = 2 - easeEndRate, so the slope runs linearly from a to
    // easeEndRate times the mean. Read only where levelOut is set.
    double easeEndRate = 0.0;
    // ABT #1528: a climb easing FOLDED INTO the level run after it (assembleWire does this when
    // the easing is shorter than one facet chord, whose facets would be micron strips). For
    // t in [0, easeIn] the height's slope falls linearly from 2 (y1 - y0) / easeIn to zero --
    // exactly the levelOut profile, compressed -- and for t in [easeIn, 1] the piece is level at
    // y1. 0 means no easing. Constant radius only, like levelOut.
    double easeIn = 0.0;
    // ABT #2645: THE SAME FOLDED EASING INTO A RUN THAT GOES ON RISING. The share of (y1 - y0) the piece gains at a
    // constant slope over its whole length; the rest is gained by the easing above. So the height is
    // y0 + (y1 - y0) (easeTail t + (1 - easeTail) f(t)) with f the easeIn profile: for t in [0, easeIn] the slope falls
    // linearly to the tail's slope, and from there the piece is a helix of that slope. 0 is the level run above. Read
    // only where easeIn is set.
    double easeTail = 0.0;
};

// THE SPIRAL'S PROFILE, ONE DEFINITION (ABT #1403). Every consumer that evaluates a SPIRAL reads
// its radius and height fractions (and their parameter derivatives) from here, so a new profile
// cannot be drawn one way and certified or sampled another. t is the primitive parameter in
// [0, 1]; azimuth is always linear in t.
inline double spiralRadiusFrac(const Spiral& sp, double t) {
    return sp.blend ? 0.5 * (1.0 - std::cos(std::numbers::pi * t)) : t;
}
inline double spiralRadiusFracRate(const Spiral& sp, double t) {
    return sp.blend ? 0.5 * std::numbers::pi * std::sin(std::numbers::pi * t) : 1.0;
}
inline double spiralHeightFrac(const Spiral& sp, double t) {
    if (sp.blend) return 0.5 * (1.0 - std::cos(std::numbers::pi * t));
    if (sp.levelOut) { const double a = 2.0 - sp.easeEndRate; return t * (a + (1.0 - a) * t); }
    if (sp.easeIn > 0.0) {
        const double e = sp.easeIn;
        const double f = t < e ? (2.0 / e) * (t - t * t / (2.0 * e)) : 1.0;
        return sp.easeTail == 0.0 ? f : sp.easeTail * t + (1.0 - sp.easeTail) * f;
    }
    return t;
}
inline double spiralHeightFracRate(const Spiral& sp, double t) {
    if (sp.blend) return 0.5 * std::numbers::pi * std::sin(std::numbers::pi * t);
    if (sp.levelOut) { const double a = 2.0 - sp.easeEndRate; return a + 2.0 * (1.0 - a) * t; }
    if (sp.easeIn > 0.0) {
        const double f1 = t < sp.easeIn ? (2.0 / sp.easeIn) * (1.0 - t / sp.easeIn) : 0.0;
        return sp.easeTail == 0.0 ? f1 : sp.easeTail + (1.0 - sp.easeTail) * f1;
    }
    return 1.0;
}
inline double spiralHeightFracCurvature(const Spiral& sp, double t) {
    if (sp.blend) return 0.5 * std::numbers::pi * std::numbers::pi * std::cos(std::numbers::pi * t);
    if (sp.levelOut) return 2.0 * (sp.easeEndRate - 1.0);
    if (sp.easeIn > 0.0) return (1.0 - sp.easeTail) * (t < sp.easeIn ? -2.0 / (sp.easeIn * sp.easeIn) : 0.0);
    return 0.0;
}
struct Blend {
    gp_Pnt a, b;
    gp_XYZ u{1, 0, 0};       // unit tangent direction at both ends
};
struct Primitive {
    enum Kind { SEG, ARC3, SPIRAL, BLEND } kind = SEG;
    Seg seg{};
    Arc3 arc{};
    Spiral spiral{};
    Blend blendc{};
    std::string label;
    // Electrical turn ordinal this primitive belongs to (entrance lead = first turn's,
    // exit lead = last turn's). A continuous wire legitimately contacts itself only
    // between CONSECUTIVE turns; the gate exempts same-conductor pairs with
    // |ordinal diff| <= 1 and checks everything farther apart.
    size_t turnOrdinal = 0;
    // Lead primitives are the replayed MKF connection routes. Emission splits runs at
    // lead<->wrap boundaries: those junctions are the only 90-degree corners of the path
    // (wrap chains are tangent-continuous), and OCCT's pipe-shell mitre flares unboundedly
    // across them, while lead chains sweep robustly as exact cylinders + sphere elbows.
    bool isLead = false;
    // A lead straight whose corners wait for its terminal fillet (appendFilletedPolyline found no measured claim
    // for that fillet, e.g. a rect column, where the fan does not run): filletDeferredLeadCorners bends them once the
    // terminal fillet has taken its share of the attach leg.
    bool deferredCorners = false;
    // A dragback's end straight on a radial step that is ALL BEND (it rises no more than its two quarter bends are
    // deep, ABT #2474): the radius its two bends share -- the end fillet on the wrap's circle and the step's own
    // corner -- so that they meet with no straight between them. filletHelixCorners solves it and draws the fillet;
    // filletInteriorCornersOf draws the corner at the leg's end / start. Empty: MKF's radius, and the straight is
    // whatever the two bends leave.
    std::optional<double> endBendRadius;
    std::optional<double> startBendRadius;
    // An inter-layer link (MKF's blue ConnectionReservedSpace box): the straight radial
    // step that carries the wire from one concentric layer out to the next. Like a lead it
    // meets its neighbouring wraps at 90-degree corners, so it is isolated into its own run
    // and swept piecewise (cylinder + sphere elbows) rather than through the pipe-shell.
    bool isConnection = false;
    // A piece of a turn laid on MKF's outline over the returns beneath it (ABT #4076): straights and bends that run on into
    // one another all round the turn. Its facets run on through those joints too (see the stagger rule in the assembler).
    bool overReturns = false;
    // Which TERMINAL a lead primitive belongs to: 0 = entrance, 1 = exit, -1 = not a terminal
    // lead (turn copper, connections, concentric leads that do not tag themselves). The
    // collision gate exempts same-conductor pairs of adjacent turn ordinals (they touch by
    // construction); the two terminals of a one- or two-turn conductor share those ordinals
    // yet are NOT each other's continuation, so a tagged pair of different terminals is gated.
    int terminal = -1;
    // ABT #1215 — MEASUREMENT TAG ONLY, read by nothing that builds geometry. True on the arcs
    // filletTerminalCorners inserts where a concentric wrap's terminal stub meets its lead. They
    // are copied from the stub (so they carry isLead = false and must keep it: isLead changes how
    // a run is split and emitted), yet they exist only because the lead leaves the wrap there, so
    // the terminal-lead length measurement counts them as lead copper.
    bool terminalFillet = false;
    // ABT #2645 (Alf, 2026-12-08, "Along the whole riser"): the straight of a FLAT wire's lead that stands along the
    // column between the bend that takes it off its turn and the bend that lays it onto its radial run. The turn
    // carries the section with its width radial; the run carries it with its width along the lane; a bend keeps the
    // dimension along its own axis, so the bar turns from the one to the other about its own centreline, uniformly
    // over this straight's whole length. A SEG only; the arcs either side are the two bends.
    bool flatRiser = false;
};

// The horizontal reach of the bend that takes a flat wire off its turn onto the column axis (ABT #2645): a planar arc
// of `bendRadius` in the turn's tangent plane, from the direction the lead leaves the turn in to the riser's direction
// along the column. `leaveDotRiser` is the cosine of the angle between those two unit directions (the turn's climb:
// 0 on a level turn). The arc ends bendRadius * (1 - leaveDotRiser) along the turn's horizontal tangent from where
// it starts. One definition, read by the fan that chooses the attach azimuth and by the lead that is drawn there.
inline double flatRiserBendReach(double bendRadius, double leaveDotRiser) {
    return bendRadius * (1.0 - leaveDotRiser);
}

// HOW A REAL-WINDING CONDUCTOR'S PIECES ARE WELDED. The conformal assembly is one solid per
// centreline piece, abutting exactly; welding fuses them into the body that is shipped.
//   Off  -- no weld at all: every conductor ships as its abutting pieces (no junction fuse, no
//           closing one-body fuse). Fastest; a viewer is happy with it, a mesher is not.
//   Auto -- weld a junction only where its bridge actually overlaps (the junction angle opens a
//           wedge), then close the conductor into one body. The default.
//   All  -- weld EVERY bridged junction, tangent ones included (meshability over build speed:
//           01_etd34 at segments 16 builds in 665 s instead of 29 s, but meshes 32/32).
// A rectangular-wire conductor built per primitive and fused is that construction, not a weld,
// and is the same in every mode.
enum class WeldMode { Off, Auto, All };
// The build default when nothing asks for a mode: All when the environment sets MVB_WELD_ALL
// (the step tools and the mesh recipe's geometry.weld_all), else Auto.
WeldMode weldModeFromEnv();
// The collision debug drawing (--skip-collision-check): a mitred corner that does not abut is reported as a FINDING
// and the copper kept as built, instead of refusing the build. Thread-local; off by default.
void setAbutmentFinding(bool on);
// A display drawing (the wire at its outer diameter, a picture of the winding): while set on this thread, the
// assembler does not judge whether its mitred corners abut (ABT #2489).
void setDisplayDrawing(bool on);
// "off" | "auto" | "all"; anything else throws std::invalid_argument naming it.
WeldMode parseWeldMode(const std::string& name);
const char* weldModeName(WeldMode mode);

// THE TWO APPROVED CORNER CONSTRUCTIONS (Alf, ABT #685: "any corner can be made in two
// ways: round corner, or bisection mitre"). Nothing else may join two centreline pieces.
enum class CornerStyle {
    // Both sides are grown past the joint and sliced on the ANGLE-BISECTOR plane, so they
    // share one identical face — the default, and the only construction that is the same
    // for every parallel regardless of how long its legs are.
    BisectionMitre,
    // An exact tangent fillet arc replaces the joint. Needs a leg longer than the wire
    // radius (a fillet AT the wire radius sweeps a horn torus, which is not a valid solid),
    // so it is only available where the geometry has room for it.
    Round,
};

// ---- the centreline -> copper assembler --------------------------------------------------
// Builds one solid per centreline piece, abutting exactly: tangent junctions meet on flush
// perpendicular discs, corner junctions are grown and sliced per `corners`. No boolean fuse,
// no overlap: coincidence is exact by construction, which is the input class OCCT's boolean
// spec and gmsh's fragment actually support.
// `primIndexPerSolid`, when given, receives one entry per SOLID of the returned compound: the
// index into `centreline` of the piece that solid was built from. That is the only correct way to
// name the parts -- a solid count can exceed the primitive count (a mitre trim may fragment a
// piece), so neither an index nor a centroid match is reliable.
// `skipWeld` (ABT #1265): emit the pieces UNWELDED, as the weld-lens fallback already does.
// For a cutting tool -- the coated-envelope build that carves the bobbin's lead slots -- the
// weld is pure waste: overlapping pieces cut exactly the same volume, and that build was
// costing as much as the product one (measured on 01_etd34 at --segments 4: two identical
// conformal assemblies, 126 s total).
// The ruled prism between two cap polygons (vertex i of `start` joined to vertex i of `end`),
// the solid every faceted straight is. Lofted in the MILLIMETRE frame and returned in metres at
// the model's own confusion -- see the definition for why a metre-frame loft is not (ABT #1266).
// Returns a null shape, with the reason in *why, when OCC cannot build a valid solid.
TopoDS_Shape loftRuledPrism(const std::vector<gp_Pnt>& start, const std::vector<gp_Pnt>& end,
                            std::string* why = nullptr);

// m^3, a cube of 10 um: the least overlap of two joined pieces the abutment gate reports.
constexpr double kAbutOverlapFloor = 1e-15;
// Whether piece `s` ends at `j`, square to `n`, in the whole round section of radius `r`, so nearly that two such pieces cannot
// share a volume the abutment gate would report: that joint needs no boolean. `areaOut`: m^2 found; `planeOffOut`: m, -1 for none.
bool capDiscAt(const TopoDS_Shape& s, const gp_Pnt& j, const gp_Dir& n, double r, double* areaOut, double* planeOffOut);

// `conductorName` names the conductor in the manifold gate's error (ABT #1403): every finished
// (welded) conductor is checked ONCE, at the end, for every non-degenerate edge being used by
// exactly two faces, and a failure THROWS naming the conductor and the centreline piece the
// offending solid was built from. skipWeld (a cutting tool, never shipped copper) is not checked.
// Self-intersection (BOPAlgo) is not checked in the draw -- the [stepvalidity] tests assert it.
TopoDS_Shape assembleWire(const std::vector<const Primitive*>& centreline, double wireRadius,
                          int polygonSegments, CornerStyle corners = CornerStyle::BisectionMitre,
                          std::vector<size_t>* primIndexPerSolid = nullptr,
                          bool skipWeld = false, const std::string& conductorName = {},
                          WeldMode weld = weldModeFromEnv());

// THE JUNCTION VERDICT (ABT #685 / #1403), the one rule assembleWire applies at every junction
// between consecutive centreline pieces, exposed so a test can read it off a path without
// building copper.
//   Tangent: the pieces meet at an angle <= kTangentJunctionAngle -- their caps coincide;
//   Mitre:   a real corner, grown and sliced on the angle-bisector plane;
//   Bridge:  a near-tangent joint left un-mitred and welded (the wedge sits below the model's
//            resolution on a pipe end). ABT #1403: a Bridge between a SPIRAL and an ARC3 at a
//            nonzero angle is REFUSED by assembleWire (it throws) -- welding two caps crossing at
//            that angle is what left the isolated buck-boost a non-manifold sliver.
enum class JunctionVerdict { Tangent, Mitre, Bridge };
constexpr double kTangentJunctionAngle = 1e-9;   // radians
JunctionVerdict junctionVerdict(double angle, int kindBefore, int kindAfter, double wireRadius);
// The direction change between the end of `before` and the start of `after`, radians.
double junctionAngle(const Primitive& before, const Primitive& after, double wireRadius);

// The manifold gate on its own (see assembleWire): throws std::runtime_error naming `conductor`
// (and, where known, the piece label per solid) when any solid of `shape` has a non-degenerate
// edge not used by exactly two faces. Returns the number of solids checked.
size_t requireManifoldCopper(const TopoDS_Shape& shape, const std::string& conductor,
                             const std::vector<std::string>& pieceLabelPerSolid = {});

// Sampling / geometry queries on a centreline piece, shared by the chunk builders and the
// collision gate. Pure measurement — they build no copper.
int curveSampleCount(double radius, double azSpan, double wireRadius);
// A SPIRAL is not an arc: its radius (and height) run while its azimuth turns, so the
// azimuthal rule above under-samples it. See the definition for the derivation.
int spiralSampleCount(const Spiral& sp, double wireRadius);
std::vector<gp_Pnt> samplePrim(const Primitive& p, double wireRadius);
std::pair<gp_Pnt, gp_Pnt> primEndpoints(const Primitive& p);
// EXACT centreline arc length of one piece, metres (ABT #1215). SEG: chord; ARC3: the radius
// perpendicular to the axis times |sweep|; linear SPIRAL: the closed form of
// integral sqrt(dr^2 + dy^2 + (r(t) daz)^2) dt. A BLENDED spiral and a BLEND have no closed form
// (their length is an elliptic integral) and THROW — no quadrature estimate is returned.
double primLength(const Primitive& p);
gp_Dir primFwdStart(const Primitive& p, double r);
gp_Dir primFwdEnd(const Primitive& p, double r);

// Profile wires/faces and the single-piece edge, used by the assembler and (until they are
// retired) by the legacy sweep paths in ConductorBuilder.
TopoDS_Wire wireProfileWire(const gp_Pnt& center, const gp_Dir& normal, double radius, int segments);
TopoDS_Face wireProfile(const gp_Pnt& center, const gp_Dir& normal, double radius, int segments);
TopoDS_Wire wireProfileWireSplit(const gp_Pnt& center, const gp_Dir& normal, double radius, int segments);
// The area of that section: the rectangle less the (4 - pi) r^2 its four rounded corners leave out.
inline double rectSectionArea(double width, double height, double cornerRadius) {
    return width * height - (4.0 - std::numbers::pi) * cornerRadius * cornerRadius;
}
// Which two corners of a rounded section stay sharp: those on one side of its width, the side towards a bend axis
// that the section's side lies on. The width runs along tangent x axial (rectProfileWire).
enum class SharpSide { None, MinusWidth, PlusWidth };
// cornerRadius > 0 rounds the corners (compressed litz; a rectangular wire's MAS edgeRadius); 0 is the sharp rectangle.
// A bend whose axis the section's inner side lies ON cannot take a rounded edge there: an edge that leaves the axis
// tangentially revolves into a horn, which is no solid (the reason a round wire cannot bend at its own radius). Such a
// corner piece's section keeps its two axis-side corners sharp (`sharp`) -- the inner edge turns about the axis as a
// sharp wire's does -- and its two outer ones rounded (ABT #2547).
TopoDS_Wire rectProfileWire(const gp_Pnt& center, const gp_Dir& tangent, const gp_Dir& axialAxis,
                            double width, double height, double cornerRadius, SharpSide sharp = SharpSide::None);
// Growth (overA/overB, in arc length) is folded into the pcurve for spirals that support it --
// see primEdgeGrowsAnalytically. Everything else ignores it and is grown by the caller.
TopoDS_Edge primEdge(const Primitive& pr, double wireRadius, double overA = 0.0,
                     double overB = 0.0);
bool primEdgeGrowsAnalytically(const Primitive& pr);

// The narrowest face of a flat wire's own section over the sharp section's narrowest (its thinner side): rounded
// edges leave side flats of width - 2r and height - 2r and corner faces a quarter circle long. 1 for a sharp section.
double rectNarrowestFaceRatio(double width, double height, double cornerRadius);

// Post-checks on assembled copper.
// narrowestFaceRatio (rectNarrowestFaceRatio) scales the sheet floor to the section the wire really has: a flat
// wire whose edge radius is almost half its thickness keeps a side flat a few hundredths of a millimetre wide down
// its whole length, which is the wire and not a leftover of the union (ABT #2547).
bool hasDegenerateSheetFace(const TopoDS_Shape& shape, double wireRadius, double narrowestFaceRatio = 1.0);
TopoDS_Shape pruneDegenerateSolids(const TopoDS_Shape& shape, double wireRadius);

// True when `piece` (of volume `pieceVolume`) is proven to lie inside `host`: its box within the host's, every vertex in
// or on the host, and a cut leaving under a hundredth of it outside. The assembler absorbs a piece into the copper before
// it only on this proof; a refused or failed measure is "not inside".
bool pieceLiesInside(const TopoDS_Shape& piece, double pieceVolume, const TopoDS_Shape& host);

} // namespace mvb

// Real-winding geometry ([realwinding]): ONE continuous conductor per (winding, parallel)
// replacing the per-turn closed loops, with every MKF turn position honoured exactly.
#include <algorithm>
#include <regex>
#include <iterator>
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <filesystem>
#include <set>
#include <optional>
#include <functional>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "mvb/Finding.h"
#include "mvb/ConductorBuilder.h"
#include "mvb/Refusal.h"
#include "mvb/MagneticBuilder.h"
#include "mvb/TurnBuilder.h"
#include "mvb/Utils.h"
#include "mvb/StepExporter.h"
#include "constructive_models/Magnetic.h"
#include "json.hpp"
#include "support/Settings.h"
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepAlgoAPI_Common.hxx>
#include <BRepClass3d_SolidClassifier.hxx>
#include <BRepPrimAPI_MakeTorus.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRep_Builder.hxx>
#include <TopoDS_Solid.hxx>
#include <TopoDS_Shell.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <TopoDS_Vertex.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <Bnd_Box.hxx>
#include <BRepTools.hxx>
#include <BRepBndLib.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <gp_Cylinder.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <GeomAbs_SurfaceType.hxx>
#include <GeomAbs_CurveType.hxx>
#include <TopExp.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopoDS_Edge.hxx>
#include <gp_Ax2.hxx>
#include <gp_Circ.hxx>
#include <gp_Torus.hxx>
#include "mvb/WireAssembler.h"
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include "mvb/PortPlane.h"
#include "mvb/NamedShape.h"
#include <gp_Dir.hxx>
#include <BRepGProp.hxx>
#include <GProp_GProps.hxx>
#include <BOPAlgo_CheckerSI.hxx>
#include <BOPAlgo_ArgumentAnalyzer.hxx>
#include <BRep_Tool.hxx>
#include <Precision.hxx>
#include <Geom_Surface.hxx>
#include <GeomAPI_ExtremaCurveCurve.hxx>
#include <Geom_Line.hxx>
#include <TopTools_ListOfShape.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <gp_Pnt.hxx>
#include <cmath>
#include <array>
#include <cstdlib>
#include <limits>
#include <map>
#include <string>
#include <memory>
#include <fstream>
#include <sstream>
#include <numbers>
#include <BRepPrimAPI_MakeRevol.hxx>
#include <BRepMesh_IncrementalMesh.hxx>
#include <variant>

using json = nlohmann::json;

namespace {
// The ride over a Z return a test asks MKF for (ABT #4076): the displaced half turn or the local bump. Put back at its end.
struct RideSetting {
    const RideShape was = OpenMagnetics::Settings::GetInstance().get_coil_ride_shape();
    explicit RideSetting(RideShape ride) { OpenMagnetics::Settings::GetInstance().set_coil_ride_shape(ride); }
    ~RideSetting() { OpenMagnetics::Settings::GetInstance().set_coil_ride_shape(was); }
    RideSetting(const RideSetting&) = delete;
    RideSetting& operator=(const RideSetting&) = delete;
};
// How far past the connection plane a point of a wrap laid along MKF's outline stands, as an angle: its share of the lap.
double pastThePlaneAlong(const OpenMagnetics::RideOutline& outline, double x) {
    const double lap = outline.length();
    return 2.0 * std::numbers::pi * std::remainder(outline.at_x(0.0).along - outline.at_x(x).along, lap) / lap;
}

// Every artifact a test writes goes to <repo>/output, never the working directory: run from the
// build tree or the repo root, the STEPs land in one place and the project root stays clean
// (Alf, 2026-08-14: "can you clean the root of the project and just put all generated files in
// output?"). The path is derived from THIS source file, so it does not depend on the CWD.
std::string outputPath(const std::string& name) {
    const auto dir = std::filesystem::path{__FILE__}.parent_path().parent_path() / "output";
    std::error_code ec;
    std::filesystem::create_directories(dir, ec);
    return (dir / name).string();
}

json loadFixture(const std::string& name) {
    std::ifstream f("testData/" + name);
    if (!f.good()) f = std::ifstream("tests/realwinding_fixtures/" + name);
    if (!f.good()) f = std::ifstream("tests/mas_complete_fixtures/" + name);
    REQUIRE(f.good());
    json j = json::parse(f);
    return j.contains("magnetic") ? j.at("magnetic") : j;
}

// A FEM conductor must be ONE connected solid. Counting solids is the check that was
// missing: a compound of DISCONNECTED per-turn bodies has the right name and a perfectly
// good volume, so name/volume assertions passed while the geometry was unusable — the
// winding could not be meshed at all ("1D mesh seems not to be forming a closed loop",
// ABT #332, root cause: the junction fuse ran at a 1e-7 fuzzy value and left invalid
// seams, so the builder silently fell back to a compound).
int solidCount(const TopoDS_Shape& s) {
    int n = 0;
    for (TopExp_Explorer e(s, TopAbs_SOLID); e.More(); e.Next()) ++n;
    return n;
}

// CONNECTED components among a shape's solids: two solids connect when they touch or
// overlap (BRepExtrema distance ~ 0). This -- not solidCount == 1 -- is the actual FEM
// requirement: the meshing fragment welds touching/overlapping same-region solids into one
// conformal region, so a compound whose pieces all touch meshes as ONE winding. Demanding a
// single BREP solid was retired 2026-08: the whole-spine single-body sweep that produced it
// folds onto itself at junctions (measured: 3.7 um between adjacent patches at ETD34's
// wrap->lead fillet; 4.7 um at every e138 racetrack corner), which NO element size can
// discretise, while welded/touching exact pieces mesh cleanly (ETD34: 3.66M tets, READY).
// A DISCONNECTED conductor is still rejected -- that was the original point of the check.
int connectedSolidComponents(const TopoDS_Shape& s) {
    std::vector<TopoDS_Shape> solids;
    for (TopExp_Explorer e(s, TopAbs_SOLID); e.More(); e.Next()) solids.push_back(e.Current());
    if (solids.size() <= 1) return (int)solids.size();
    std::vector<int> parent(solids.size());
    for (size_t i = 0; i < parent.size(); ++i) parent[i] = (int)i;
    std::function<int(int)> find = [&](int a) { while (parent[a] != a) a = parent[a] = parent[parent[a]]; return a; };
    // Bounding-box prefilter: all-pairs BRepExtrema on a ~150-solid conformal compound is ~11k
    // exact distance queries (~1 h); boxes farther apart than the touch tolerance can never touch.
    std::vector<Bnd_Box> boxes(solids.size());
    for (size_t i = 0; i < solids.size(); ++i) BRepBndLib::Add(solids[i], boxes[i]);
    for (size_t i = 0; i < solids.size(); ++i)
        for (size_t j = i + 1; j < solids.size(); ++j) {
            if (find((int)i) == find((int)j)) continue;
            if (boxes[i].Distance(boxes[j]) > 1e-6) continue;
            BRepExtrema_DistShapeShape d(solids[i], solids[j]);
            if (d.IsDone() && d.Value() < 1e-6) parent[find((int)i)] = find((int)j);
        }
    std::set<int> roots;
    for (size_t i = 0; i < solids.size(); ++i) roots.insert(find((int)i));
    return (int)roots.size();
}

bool pointStrictlyInsideShape(const TopoDS_Shape& shape, const gp_Pnt& p);

// The femReady round-wire conductor contract: a CONFORMAL mitre compound. One connected chain,
// every solid individually valid (BRepCheck), and consecutive solids abut WITHOUT volumetric
// overlap (their contact is coincident faces, which the meshing fragment welds conformally).
// Interpenetration is checked by CLASSIFYING A GRID over the junction region (the bbox
// intersection), NOT with BRepAlgoAPI_Common: OCC booleans on abutting BSpline pipe solids are
// the documented pathological input class this architecture exists to avoid, and Common ground
// for >10 min PER PAIR in 2d-extrema root-finding on the toroid's hole-threading pipes
// (measured via gdb backtrace). A point strictly inside BOTH neighbours = real overlap; the
// historical per-run compound overlaps (~0.5-1 mm^3 per joint) light up dozens of grid points.
void requireConformalConductor(const TopoDS_Shape& shape) {
    std::vector<TopoDS_Shape> solids;
    for (TopExp_Explorer e(shape, TopAbs_SOLID); e.More(); e.Next()) solids.push_back(e.Current());
    REQUIRE(!solids.empty());
    REQUIRE(connectedSolidComponents(shape) == 1);
    for (const auto& s : solids) REQUIRE(BRepCheck_Analyzer(s).IsValid());
    int stride = std::max<int>(1, static_cast<int>(solids.size()) / 15);
    for (size_t i = 0; i + 1 < solids.size(); i += static_cast<size_t>(stride)) {
        Bnd_Box ba, bb;
        BRepBndLib::Add(solids[i], ba);
        BRepBndLib::Add(solids[i + 1], bb);
        double ax0, ay0, az0, ax1, ay1, az1, bx0, by0, bz0, bx1, by1, bz1;
        ba.Get(ax0, ay0, az0, ax1, ay1, az1);
        bb.Get(bx0, by0, bz0, bx1, by1, bz1);
        const double x0 = std::max(ax0, bx0), x1 = std::min(ax1, bx1);
        const double y0 = std::max(ay0, by0), y1 = std::min(ay1, by1);
        const double z0 = std::max(az0, bz0), z1 = std::min(az1, bz1);
        if (x0 >= x1 || y0 >= y1 || z0 >= z1) continue;   // disjoint boxes: nothing to probe
        constexpr int N = 6;
        int inBoth = 0;
        gp_Pnt firstHit;
        for (int gx = 0; gx < N; ++gx)
            for (int gy = 0; gy < N; ++gy)
                for (int gz = 0; gz < N; ++gz) {
                    const gp_Pnt p(x0 + (x1 - x0) * (gx + 0.5) / N,
                                   y0 + (y1 - y0) * (gy + 0.5) / N,
                                   z0 + (z1 - z0) * (gz + 0.5) / N);
                    if (pointStrictlyInsideShape(solids[i], p) && pointStrictlyInsideShape(solids[i + 1], p)) {
                        if (inBoth == 0) firstHit = p;
                        ++inBoth;
                    }
                }
        GProp_GProps gpa, gpb;
        BRepGProp::VolumeProperties(solids[i], gpa);
        BRepGProp::VolumeProperties(solids[i + 1], gpb);
        if (inBoth > 0) {   // offline forensics (CWD): the exact solids the probe flagged
            BRepTools::Write(solids[i], ("mitre_overlap_A_" + std::to_string(i) + ".brep").c_str());
            BRepTools::Write(solids[i + 1], ("mitre_overlap_B_" + std::to_string(i + 1) + ".brep").c_str());
        }
        INFO("mitre neighbours [" << i << "," << (i + 1) << "]: " << inBoth
             << " junction-grid points inside BOTH solids (first at ("
             << firstHit.X() << "," << firstHit.Y() << "," << firstHit.Z() << ")); A centroid=("
             << gpa.CentreOfMass().X() << "," << gpa.CentreOfMass().Y() << ","
             << gpa.CentreOfMass().Z() << ") vol=" << gpa.Mass() << "; B centroid=("
             << gpb.CentreOfMass().X() << "," << gpb.CentreOfMass().Y() << ","
             << gpb.CentreOfMass().Z() << ") vol=" << gpb.Mass());
        REQUIRE(inBoth == 0);
    }
}

double shapeVolume(const TopoDS_Shape& s) {
    GProp_GProps props;
    BRepGProp::VolumeProperties(s, props);
    return props.Mass();
}

double commonVolume(const TopoDS_Shape& a, const TopoDS_Shape& b) {
    BRepAlgoAPI_Common common(a, b);
    // A boolean that cannot run is NOT evidence of zero overlap: returning -1 here made
    // every 'overlap <= tol' assertion pass vacuously whenever OCC choked on the operands
    // (exact-quadric cylinder pairs do exactly that). Return a loud sentinel that fails
    // any sane tolerance instead.
    if (!common.IsDone()) return 1e9;
    return shapeVolume(common.Shape());
}


bool pointInsideShape(const TopoDS_Shape& shape, const gp_Pnt& p, double tol = 1e-9) {
    for (TopExp_Explorer exp(shape, TopAbs_SOLID); exp.More(); exp.Next()) {
        BRepClass3d_SolidClassifier cls(TopoDS::Solid(exp.Current()), p, tol);
        if (cls.State() == TopAbs_IN || cls.State() == TopAbs_ON) return true;
    }
    return false;
}

// STRICT interior (TopAbs_IN only): the conformal junction probe must NOT count TopAbs_ON --
// points on the coincident abutment faces of a tangent mitre junction classify ON for BOTH
// neighbours (that contact IS the conformal design), and counting them read as interpenetration
// (16/216 false hits on the 12-turn toroid; a 24^3 strict-IN census of the same pair found 0).
bool pointStrictlyInsideShape(const TopoDS_Shape& shape, const gp_Pnt& p) {
    for (TopExp_Explorer exp(shape, TopAbs_SOLID); exp.More(); exp.Next()) {
        BRepClass3d_SolidClassifier cls(TopoDS::Solid(exp.Current()), p, 1e-9);
        if (cls.State() == TopAbs_IN) return true;
    }
    return false;
}

// Exact OCCT self-intersection check on the emitted body. Consecutive-wrap CONTACT is by
// design (a spring); only genuine face-face interference counts. When the conductor is a
// fused/swept single solid, any residual self-intersection is a modelling defect.
bool hasSelfIntersections(const TopoDS_Shape& s) {
    BOPAlgo_CheckerSI checker;
    TopTools_ListOfShape args;
    args.Append(s);
    checker.SetArguments(args);
    checker.Perform();
    return checker.HasErrors();
}

// Facet-wedge bound: the cores are polygon-faceted (n-gon) approximations whose flats dip
// inside the true round window bore by sag = r*(1-cos(pi/n)); a lead legitimately ending
// at the true window border can therefore interpenetrate a facet by up to a wedge of
// volume ~ pi*wireRadius^2 * sag, at each of the two lead ends.
double coreFacetWedgeBound(double wireRadius, double borderRadius, int coreSegments) {
    double sag = borderRadius * (1.0 - std::cos(std::numbers::pi / coreSegments));
    return 2.0 * std::numbers::pi * wireRadius * wireRadius * sag;
}

// All-pairs boolean interference among named bodies (skipping the bobbin, which is
// deliberately cut to yield). Tolerance covers polygon-facet slivers of the cores.
void requireNoPairwiseOverlap(const std::vector<mvb::NamedShape>& named, double tol) {
    // Decompose every body into its solids once (with bboxes) and run booleans only on solid
    // pairs whose boxes actually come near: Common on whole CONFORMAL COMPOUNDS (~150 solids
    // since the femReady mitre default) took tens of minutes per pair and timed out the suite;
    // near-pair pruning keeps the check exact while touching only real contacts.
    struct Body {
        std::vector<TopoDS_Shape> solids;
        std::vector<Bnd_Box> boxes;
    };
    std::vector<Body> bodies(named.size());
    for (size_t i = 0; i < named.size(); ++i)
        for (TopExp_Explorer e(named[i].shape, TopAbs_SOLID); e.More(); e.Next()) {
            Bnd_Box bb;
            BRepBndLib::Add(e.Current(), bb);
            bodies[i].solids.push_back(e.Current());
            bodies[i].boxes.push_back(bb);
        }
    for (size_t i = 0; i < named.size(); ++i) {
        if (named[i].name.find("Bobbin") != std::string::npos) continue;
        for (size_t j = i + 1; j < named.size(); ++j) {
            if (named[j].name.find("Bobbin") != std::string::npos) continue;
            double v = 0.0;
            std::string verify;
            for (size_t a = 0; a < bodies[i].solids.size(); ++a)
                for (size_t b = 0; b < bodies[j].solids.size(); ++b) {
                    if (bodies[i].boxes[a].Distance(bodies[j].boxes[b]) > 1e-9) continue;
                    double vv = commonVolume(bodies[i].solids[a], bodies[j].solids[b]);
                    // Second opinion WITHOUT booleans: classify the common region's centroid in
                    // both bodies. OCC booleans on quadric pairs have been caught returning
                    // "empty" for genuinely overlapping solids (and fabricating the reverse), so
                    // an interference verdict must not rest on one algorithm.
                    if (vv > tol && vv < 1e8) {
                        BRepAlgoAPI_Common common(bodies[i].solids[a], bodies[j].solids[b]);
                        if (common.IsDone()) {
                            GProp_GProps gp_;
                            BRepGProp::VolumeProperties(common.Shape(), gp_);
                            const gp_Pnt c = gp_.CentreOfMass();
                            const bool inA = pointInsideShape(bodies[i].solids[a], c);
                            const bool inB = pointInsideShape(bodies[j].solids[b], c);
                            verify += std::string(" [") + std::to_string(a) + "," +
                                      std::to_string(b) + " centroid-in-A=" + (inA ? "yes" : "no") +
                                      " centroid-in-B=" + (inB ? "yes" : "no") + "]";
                            if (!(inA && inB)) vv = 0.0;   // boolean fabricated the overlap
                        }
                    }
                    v += vv;
                }
            INFO("pairwise overlap '" << named[i].name << "' vs '" << named[j].name
                                      << "' = " << v << verify);
            REQUIRE(v <= tol);
        }
    }
}

} // namespace

// REGRESSION (ABT #332): E 13/7/4 with 0.4 mm round wire — the EXACT geometry that failed.
// Verified to be a real guard: it FAILS at the old MVB_FUSE_FUZZY=1e-7 and passes at the 1e-6
// default. (A coarser E 32/16/9 fixture fuses fine even at 1e-7, so it would not have caught this.)
// A RECT-COLUMN core with round wire takes the analytic
// per-primitive path, whose junction fuse must weld into ONE solid. At the old 1e-7 fuzzy
// value the union left invalid seams, BRepCheck rejected it, and the builder SILENTLY
// returned a compound of disconnected per-turn solids — geometry that names and volumes
// alone cannot distinguish from the real thing, and that gmsh cannot mesh at all.
// ABT #615 / Alf (custom_magnetic 37, 2026-08-21): AN INTER-SECTION CONNECTION MUST HAVE A WAY
// OUT OF ITS OWN SECTION.
//
// E 16/6/5, Primary 22t x 2p interleaved. Primary section 0 is the FULL window height (6.5 mm)
// and its single layer is completely full: parallel 0 holds y = -3.094..-0.163 mm and parallel 1
// holds +0.163..+3.094, 20 turns at a 0.326 mm pitch. Parallel 0's last turn therefore sits in
// the MIDDLE of the stack, at the boundary with its sibling.
//
// MKF then routes that turn to the next section on an inter-section BAND at a window edge, choosing
// the edge with `exitTurn.y >= windowCentre`. At -0.163 that reads "below centre" and sends the band
// to the BOTTOM, so the wire must descend 1.58 mm back through its own turns 4..8 -- and by ABT
// #615's own rule a continuation reserves nothing in its own section, so nothing is blocked out of
// its way. The 3D gate refuses it as a hard bare-copper collision, correctly.
//
// There is no good edge: down crosses parallel 0's turns, up crosses parallel 1's. The section is
// full, so both are copper. The defect is that the layout does not pay for the escape at all --
// MKF reports the wind as fitting, then hands over a route that cannot be drawn. Fixing the edge
// choice alone is NOT enough (measured: it moves the failure to parallel 1); either the band must
// sit at the exit turn's own row, or a full section owing an inter-section exit must be one turn
// over capacity and refused.
//
// This test pins the CONTRACT: a design MKF accepts must be buildable. It was written failing
// ([!shouldfail]) and flipped on 2026-08-22 when the design first built CERTIFIED CLEAR (0 nm,
// every pair proven). What it took, in order (ABT #849): MKF's N-filar law (placement f5cb139f +
// distribution 1f897b5c) so every layer holds all parallels side by side and the exit turn is at
// the layer's end, not mid-stack; whole-winding parallel-order continuity (c318b004, kept through
// the L-shape revert 90c253bf); and on the MVB++ side the band chain riding one OD off the
// destination face (b16b2ff), the chain ending where the next wrap begins (no 180-degree fold at
// the crossing), and EXIT LANES -- parallels leave side by side on the +X face, the last wrap
// ending at its lane, the stub one OD off the face (Alf: 'as parallels they should be going out
// side by side'). Any regression in that chain shows here as the gate's own refusal.
TEST_CASE("Real winding: an interleaved N-filar design builds CERTIFIED CLEAR (cm37)",
          "[realwinding][connectivity][abt615][abt849]") {
    auto magneticJson = loadFixture("realwinding_interleaved_full_section_e16.json");
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);

    mvb::MagneticBuilder builder;
    // EXACTLY the CLI's path and config (mvbpp_step_generator --real), because that is where the
    // defect shows: buildAllNamed with polygonSegments=0 builds this design without complaint,
    // so a test written against it would have reported the bug fixed while the tool still refused.
    mvb::DrawConfig cfg{"step", /*includeBobbin=*/true, /*scale=*/1.0, /*symmetryPlanes=*/0};
    cfg.useRealWindingGeometry = true;
    cfg.paintCoating = false;   // copper: an outer-diameter drawing is display only, never judged
    // The gate is the assertion: it throws on any bare-copper overlap, so a clean build IS the
    // contract. Nothing is relaxed here -- see ABT #839, the gate is never weakened to pass.
    REQUIRE_NOTHROW(builder.drawMagnetic(enriched, outputPath(""), cfg));
}

// A LAYER LINK IS PROVEN AGAINST ITS OWN CONDUCTOR TOO (ABT #2645, 2026-12-05). An adviser design MKF winds with real
// winding on: EC 70 gapped, 8 turns of Round 4.5 AWG heavy build (copper 4.897 mm) in two layers, the second layer one
// turn spread over the whole window, falling 31 mm in its revolution. The link between the layers is smoothed roundest
// first, and its transition was proven against the OTHER conductors only: with one conductor on the column nothing was
// proven, the roundest of 36 transitions was taken (68.5 deg from each wrap), it followed the second layer's fall while
// half way up the layer step and passed 4.30 mm from the turn below, and the build refused the design
// (ConductorCollision). Proven against its own turns as well, the link takes 26.4 deg from each wrap at a radius of
// 7.3 mm (MKF's bend: 2.49 mm) and the design builds with its enamel gate certified. The fixture is the adviser's
// design, unchanged (approved as a fixture by Alf, 2026-12-06).
TEST_CASE("Real winding: a lone conductor's layer link clears its own turns (EC 70, two layers of 4.5 AWG)",
          "[realwinding][layerlink][abt2645]") {
    auto magneticJson = loadFixture("realwinding_ec70_lone_conductor_link.json");
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
    mvb::MagneticBuilder builder;
    mvb::DrawConfig cfg{"step", /*includeBobbin=*/true, /*scale=*/1.0, /*symmetryPlanes=*/0};   // the CLI's own path
    cfg.useRealWindingGeometry = true;
    cfg.paintCoating = false;   // copper: the drawing the gate judges
    mvb::FindingLog log;
    REQUIRE_NOTHROW(builder.drawMagnetic(enriched, outputPath(""), cfg));
    CHECK(log.gateVerdict() == mvb::EnamelGateVerdict::Certified);
    CHECK(log.findings().empty());
}

// ABT #2645 (P5 batch 3, the adviser sweep). An ETD transformer, two litz parallels per winding, the Primary in two
// layers: the first wrap of its second layer started 1.107 um under its helix (see [landinghelix]: its height was read
// at the return's lane, 0.385 degrees before the point it starts at), and the Primary's entrance lead passes under that
// wrap on a level row MKF gives 0.3 um of room: 776 nm of enamel overlap, certified, the drawing refused. The fixture
// is the adviser's design, unchanged (approved as a fixture by Alf, 2026-12-07).
TEST_CASE("Real winding: an entrance lead clears the first wrap of the layer above it (ETD, two litz parallels)",
          "[realwinding][landinghelix][abt2645]") {
    auto magneticJson = loadFixture("sweep_transformer_etd_litz_landing_helix.json");
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
    mvb::MagneticBuilder builder;
    mvb::DrawConfig cfg{"step", /*includeBobbin=*/true, /*scale=*/1.0, /*symmetryPlanes=*/0};   // the CLI's own path
    cfg.useRealWindingGeometry = true;
    cfg.paintCoating = false;   // copper: the drawing the gate judges
    mvb::FindingLog log;
    REQUIRE_NOTHROW(builder.drawMagnetic(enriched, outputPath(""), cfg));
    CHECK(log.gateVerdict() == mvb::EnamelGateVerdict::Certified);
    CHECK(log.findings().empty());
}

// MKF'S LANES THROUGH A POT CORE'S SLOT ARE NOT AN AZIMUTH FAN (ABT #2904, #2896). The adviser sweep's P 36/22
// transformer, litz, two parallels per winding: MKF plans its four terminal lanes into the slot in the pot core's wall,
// x = -1.309 .. +1.681 mm across the face, planes of constant x. The vertical-fan test read those lanes as azimuths at
// the leads' attach radius (9.4 - 10.8 mm), 17.23 deg, against the slot's 15 deg free arc of radial rays out to the
// core, and refused the design; at the core the outermost lane is 3.9 deg. With every slot MKF's, the fan's width is a
// finding (LeadFanWiderThanCoreOpening) and the exact gates decide: the design draws, its enamel gate certified. The
// fixture is the adviser's design, unchanged (approved as a fixture by Alf, 2026-12-18).
TEST_CASE("Real winding: MKF's lanes through a pot core's slot are drawn, not refused as a fan (P 36/22, litz)",
          "[realwinding][fanwidth][abt2896]") {
    // Both rides over the Primary's returns (ABT #4076; Alf, 2026-12-26): the displaced half turn and the local bump.
    const auto ride = GENERATE(RideShape::HALF_TURN, RideShape::LOCAL_BUMP);
    CAPTURE(ride == RideShape::LOCAL_BUMP);
    const RideSetting setting(ride);
    auto magneticJson = loadFixture("sweep_transformer_p3622_litz_slot_lanes.json");
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
    mvb::MagneticBuilder builder;
    mvb::DrawConfig cfg{"step", /*includeBobbin=*/true, /*scale=*/1.0, /*symmetryPlanes=*/0};   // the CLI's own path
    cfg.useRealWindingGeometry = true;
    cfg.paintCoating = false;   // copper: the drawing the gate judges
    mvb::FindingLog log;
    REQUIRE_NOTHROW(builder.drawMagnetic(enriched, outputPath(""), cfg));
    CHECK(log.gateVerdict() == mvb::EnamelGateVerdict::Certified);
    CHECK(log.count(mvb::FindingKind::LeadFanWiderThanCoreOpening) > 0);
    // On the displaced half turn the Secondary's exit lead turns 0.217 deg at its corner 1: a bend of MKF's 0.606 mm on the 0.588 mm copper would
    // have a 66 nm inner side, below what the weld can tell apart, and drawn round it left the conductor two bodies in
    // the FEM build. It is drawn sharp (1 nm off the bend) with the finding every other bend under that floor has. On the local bump the
    // lead leaves the turn elsewhere and has no such corner.
    CHECK((log.count(mvb::FindingKind::SharpCornerBendNotBuildable) > 0) == (ride == RideShape::HALF_TURN));
}

// AN EDGE RUN MKF LAYS NO LANE FOR IS A LINK, NOT A RETURN (ABT #3536). The adviser sweep's RM 12 transformer, litz: MKF
// takes the Secondary from turn 1 to turn 2 in ONE RADIAL STEP at one row (8.72 -> 10.92 mm on the connection face), an
// edge run it deliberately lays no lane for (Coil::links_stepping_without_lane: ConnectionRoute::laneAzimuth empty). MVB++
// read every edge run as a return that lays a lane and refused the design for lack of one. Drawn as a layer link, the
// design draws with its enamel gate certified. The fixture is the adviser's design, unchanged (approved as a fixture by
// Alf, 2026-12-20).
TEST_CASE("Real winding: an edge run MKF lays no lane for is drawn as a link (RM 12, litz)",
          "[realwinding][onestep][abt3536]") {
    auto magneticJson = loadFixture("sweep_transformer_rm12_litz_one_radial_step.json");
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
    mvb::MagneticBuilder builder;
    mvb::DrawConfig cfg{"step", /*includeBobbin=*/true, /*scale=*/1.0, /*symmetryPlanes=*/0};   // the CLI's own path
    cfg.useRealWindingGeometry = true;
    cfg.paintCoating = false;   // copper: the drawing the gate judges
    mvb::FindingLog log;
    REQUIRE_NOTHROW(builder.drawMagnetic(enriched, outputPath(""), cfg));
    CHECK(log.gateVerdict() == mvb::EnamelGateVerdict::Certified);
}

// ABT #3735. A flat lead of the winding's own wire leaves an RS set's slab opening by its turn's axial height, not by the
// wire's wide side. An RS 42/29 inductor of 4 turns of edge-wound 7.10 x 1.40 mm wire with a 9.5 mm bottom margin (the
// adviser sweep's RS rectangular inductor made buildable; approved by Alf 21 Dec 2026, the same file as MKF's [abt3735]):
// its leads leave on rows 8.11 and 1.39 mm of the 0 to 10.21 mm opening. Before MKF measured the lead by its turn, both
// leads were refused as standing in the core's wall.
TEST_CASE("Real winding: an RS set's flat leads leave its opening by their turns' height (RS 42/29, edge-wound)",
          "[realwinding][rsflat][abt3735]") {
    auto magneticJson = loadFixture("realwinding_rs4229_rect_edgewound_4t.json");
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
    mvb::MagneticBuilder builder;
    mvb::DrawConfig cfg{"step", /*includeBobbin=*/true, /*scale=*/1.0, /*symmetryPlanes=*/0};   // the CLI's own path
    cfg.useRealWindingGeometry = true;
    cfg.paintCoating = false;   // copper: the drawing the gate judges
    mvb::FindingLog log;
    REQUIRE_NOTHROW(builder.drawMagnetic(enriched, outputPath(""), cfg));
    CHECK(log.gateVerdict() == mvb::EnamelGateVerdict::Certified);
}

// ABT #2645. The solids the mesh export builds: one welded body per conductor, the wire a 12-sided section. On 06_llc,
// once a return's landing wrap starts on its helix (the fix above), the weld of Primary parallel 1 fused a wrap's bend
// off its layer with its return's first bend -- two revolves of a 12-gon, 24 cones, radius 0.27 mm -- in metres, and
// OCCT's cone/cone intersector overran its stack there: signal 11, the mesh export killed (found by the mesh pass of
// the designs the fix moves; main, 1 um away in the landing height, did not hit it). The general fuse of a weld now
// runs on millimetre copies. Without that this case does not fail an assertion: it kills the test binary.
TEST_CASE("Real winding: the faceted welded solids of 06_llc build (a weld's general fuse runs in millimetres)",
          "[realwinding][femfaceted][abt2645]") {
    std::ifstream f(std::string(MAS_EXAMPLES_DIR) + "/06_llc_xfmr_eq4128_3c97.json");
    REQUIRE(f.good());
    json j = json::parse(f);
    auto magneticJson = j.contains("magnetic") ? j.at("magnetic") : j;
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
    mvb::MagneticBuilder builder;
    mvb::DrawConfig cfg{"step", /*includeBobbin=*/true, /*scale=*/1.0, /*symmetryPlanes=*/0};
    cfg.useRealWindingGeometry = true;
    cfg.paintCoating = false;
    cfg.femReady = true;            // one welded body per conductor
    cfg.wirePolygonSegments = 12;   // the mesh export's section
    cfg.corePolygonSegments = 12;
    mvb::FindingLog log;
    REQUIRE_NOTHROW(builder.drawMagnetic(enriched, outputPath(""), cfg));
    CHECK(log.gateVerdict() == mvb::EnamelGateVerdict::Certified);
    CHECK(log.findings().empty());
}

// ABT #2645 (P5 batch 3, the adviser sweep). An EP 20 transformer whose Secondary ends with one turn alone on its
// layer: that turn crosses the window in one revolution (8.97 mm on a 7.42 mm radius, 10.9 degrees) and rides over the
// Primary's returns. Where a wrap steps onto and off a ride its riser is an S of two arcs tangent to the wrap, of
// radius raise / (4 sin(slope)): 5 mm on an ordinary wrap, 0.348 mm here, under the wire's own radius, and the kernel
// sweeps no tube round it ("the ARC3 piece could not be swept", the drawing refused). Such a riser is now the straight
// it stands for, parallel to z, with a sharp corner at each end, and says so: four risers on each of the Secondary's
// two parallels. The fixture is the adviser's design, unchanged (approved as a fixture by Alf, 2026-12-07).
TEST_CASE("Real winding: a riser whose S bend is narrower than the wire is drawn straight, and reported (EP 20, steep last turn)",
          "[realwinding][steepriser][abt2645]") {
    auto magneticJson = loadFixture("sweep_transformer_ep_round_steep_riser.json");
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
    mvb::MagneticBuilder builder;
    mvb::DrawConfig cfg{"step", /*includeBobbin=*/true, /*scale=*/1.0, /*symmetryPlanes=*/0};   // the CLI's own path
    cfg.useRealWindingGeometry = true;
    cfg.paintCoating = false;   // copper: the drawing the gate judges
    mvb::FindingLog log;
    REQUIRE_NOTHROW(builder.drawMagnetic(enriched, outputPath(""), cfg));
    CHECK(log.gateVerdict() == mvb::EnamelGateVerdict::Certified);
    size_t risers = 0, others = 0;
    for (const auto& found : log.findings())
        (found.kind == mvb::FindingKind::SharpCornerBendNotBuildable ? risers : others) += 1;
    CHECK(risers == 8);
    CHECK(others == 0);
}

// ABT #2646 (found in P5 batch 3, the adviser sweep). A PQ 27/15 transformer the adviser laid out with real winding off.
// With real winding on MKF cannot lay it out: a Secondary layer holds more stations than its room inside the window
// and has no free edge to grow from, and MKF says so with ErrorCode::COIL_WINDING_ERROR. That used to reach the caller
// as a bare exception: the report had no refusal reason, so "MKF could not wind it" could not be told from a drawing
// failure. It is a refusal with a reason now. The reason is asserted, never the words. The fixture is the adviser's
// design, unchanged (approved as a fixture by Alf, 2026-12-07).
TEST_CASE("Real winding: MKF's refusal to lay out a winding is a typed refusal, MkfCouldNotWind (PQ 27/15)",
          "[realwinding][refusal][abt2646]") {
    auto magneticJson = loadFixture("sweep_transformer_pq_round_mkf_could_not_wind.json");
    bool refused = false;
    try {
        (void)mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
    } catch (const mvb::Refusal& refusal) {
        refused = true;
        CHECK(refusal.reason() == mvb::RefusalReason::MkfCouldNotWind);
        CHECK_FALSE(std::string(refusal.what()).empty());
    }
    CHECK(refused);
    // Without real winding the same design is laid out: the refusal is MKF's verdict on the real winding, not on the data.
    REQUIRE_NOTHROW(mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/false));
}

// ABT #2645 (P5 batch 3, the adviser sweep). An EER 28/14/11 transformer whose
// Primary is two litz parallels wound side by side, tightly packed (2.46 um of spread between pairs). At the end of a
// layer the upper parallel's return lies on the connection plane and the lower one's 3.8 degrees past it. Travelling
// those degrees level (the rule since ABT #1366), the lower parallel met the upper one's last turn, which climbs
// 2.61 um per degree right under it: 4.0 um of enamel overlap, certified, the drawing refused. MKF now has the lower
// wire rise on its way to its lane as far as that turn forces it and MVB++ draws that (see [climbtolane]; Alf,
// 2026-12-08, "Rise only as forced"). The fixture is the adviser's design, unchanged (approved as a fixture by Alf,
// 2026-12-07).
TEST_CASE("Real winding: side-by-side parallels clear each other where they leave a tightly packed layer (EER 28, two litz parallels)",
          "[realwinding][climbtolane][abt2645]") {
    auto magneticJson = loadFixture("sweep_transformer_eer_litz_climb_to_lane.json");
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
    mvb::MagneticBuilder builder;
    mvb::DrawConfig cfg{"step", /*includeBobbin=*/true, /*scale=*/1.0, /*symmetryPlanes=*/0};   // the CLI's own path
    cfg.useRealWindingGeometry = true;
    cfg.paintCoating = false;   // copper: the drawing the gate judges
    mvb::FindingLog log;
    REQUIRE_NOTHROW(builder.drawMagnetic(enriched, outputPath(""), cfg));
    CHECK(log.gateVerdict() == mvb::EnamelGateVerdict::Certified);
    CHECK(log.findings().empty());
}

// ABT #2904 (Alf, 2026-12-08, "Exits over entrances"). The P 59/36 inductor of the adviser sweep, two litz parallels of
// 2.116 mm: its four terminal leads, side by side, were 8.46 mm of copper against the 8.0 mm slot in the pot core's
// wall, and were drawn through the wall (refused: copper inside the core). MKF now plans the lanes against the slot
// the core states: one exit goes over one entrance, three lanes, 6.35 mm, centred on the slot. The drawing follows
// MKF's lanes as it always did; what is proven here is that the part is drawn and certified, with every check on
// (the copper against the core among them). The fixture is the adviser's design, unchanged (approved as a fixture by
// Alf, 2026-12-09); MKF plans the same file in its own test.
TEST_CASE("Real winding: a pot core's terminal leads leave through its wall slot (P 59/36, two litz parallels)",
          "[realwinding][potslot][abt2904]") {
    auto magneticJson = loadFixture("sweep_inductor_p_litz_wall_slot.json");
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
    mvb::MagneticBuilder builder;
    mvb::DrawConfig cfg{"step", /*includeBobbin=*/true, /*scale=*/1.0, /*symmetryPlanes=*/0};   // the CLI's own path
    cfg.useRealWindingGeometry = true;
    cfg.paintCoating = false;   // copper: the drawing the gate judges
    mvb::FindingLog log;
    REQUIRE_NOTHROW(builder.drawMagnetic(enriched, outputPath(""), cfg));
    CHECK(log.gateVerdict() == mvb::EnamelGateVerdict::Certified);
    CHECK(log.findings().empty());
}

// ABT #2904 (Alf, 2026-12-09: "Route it up into the window"; 2026-12-10: "Finish the riser"). An RS set is a slab on a
// closed pot round: its only opening for the terminal leads is where the slab's flats cut the wall, above the mating
// plane. The drawing aimed the leads by probing the core at fixed heights, found the cup closed at every azimuth and
// could not draw any RS winding whose leads start in the lower half. MKF now brings such a lead up into the opening
// (ConnectionRoute::openingRiserX: along its row to a riser column that is free at its lane, up it to the opening's
// first row, out on that row); the drawing takes that lead from MKF's waypoints and aims at the opening on the rows
// the leads really leave on. Proven here on the two designs Alf approved as fixtures on 2026-12-10 (one layer of two
// parallels; a Primary under a Secondary, no return): each is drawn and certified with no finding, and no conductor
// shares volume with either core half. MKF plans the same two files in its own test.
TEST_CASE("Real winding: an RS set's low terminal leads rise beside the winding and leave through the slab's opening (RS 30/19)",
          "[realwinding][rsriser][abt2904]") {
    for (const std::string file : {"realwinding_rs3019_round_2p_riser.json", "realwinding_rs3019_round_2w_riser.json"}) {
        CAPTURE(file);
        auto magneticJson = loadFixture(file);
        auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
        mvb::MagneticBuilder builder;
        mvb::DrawConfig cfg{"step", /*includeBobbin=*/true, /*scale=*/1.0, /*symmetryPlanes=*/0};   // the CLI's own path
        cfg.useRealWindingGeometry = true;
        cfg.paintCoating = false;   // copper: the drawing the gate judges
        mvb::FindingLog log;
        REQUIRE_NOTHROW(builder.drawMagnetic(enriched, outputPath(""), cfg));
        CHECK(log.gateVerdict() == mvb::EnamelGateVerdict::Certified);
        CHECK(log.findings().empty());
        // The copper against the core, measured: the drawing itself never refuses on it.
        const auto named = builder.buildAllNamed(enriched, /*includeBobbin=*/true, /*symmetryPlanes=*/0,
                                                 mvb::DEFAULT_WIRE_POLYGON_SEGMENTS, mvb::DEFAULT_CORE_POLYGON_SEGMENTS,
                                                 /*paintCoating=*/false, /*emitCoatingShells=*/false,
                                                 /*includeInsulation=*/false, /*coreCoatingThickness=*/0.0,
                                                 /*useRealWindingGeometry=*/true, /*femReady=*/false);
        gp_Trsf toMm;
        toMm.SetScale(gp_Pnt(0, 0, 0), 1000.0);
        std::vector<std::pair<std::string, TopoDS_Shape>> corePieces, conductors;
        for (const auto& ns : named) {
            if (ns.role == mvb::Role::Core)
                corePieces.emplace_back(ns.name, BRepBuilderAPI_Transform(ns.shape, toMm).Shape());
            else if (ns.role == mvb::Role::Turn)
                conductors.emplace_back(ns.name, BRepBuilderAPI_Transform(ns.shape, toMm).Shape());
        }
        CHECK(corePieces.size() == 2);    // the slab and the round half
        CHECK(conductors.size() == 2);    // two parallels, or a Primary and a Secondary
        for (const auto& [conductorName, conductor] : conductors)
            for (const auto& [coreName, corePiece] : corePieces) {
                INFO("'" << conductorName << "' against '" << coreName << "'");
                double shared = 0.0;
                for (TopExp_Explorer ex(conductor, TopAbs_SOLID); ex.More(); ex.Next()) {
                    Bnd_Box pieceBox, coreBox;
                    BRepBndLib::Add(ex.Current(), pieceBox);
                    BRepBndLib::Add(corePiece, coreBox);
                    if (pieceBox.IsOut(coreBox)) continue;
                    shared += commonVolume(ex.Current(), corePiece);
                }
                CHECK(shared <= 1e-6);   // mm^3, the measure the assembler applies to copper
            }
    }
}

// ABT #2645 (Alf, 2026-12-07: a leg along the column is oriented like the radial runs beside it; 2026-12-08: the quarter
// twist goes "along the whole riser"). On a round column MKF takes the inner Secondary's exit of these two interleaved
// flat-wire transformers along the column first and then out (an L-route): the wire leaves its turn through a bend,
// rises on MKF's lane while it twists a quarter turn, bends onto MKF's row and runs out. That lead had no drawing and
// the designs were refused (NoTerminalLeadRoute; this test asserted that refusal until the riser was drawn). The
// builder itself throws when the riser does not stand on MKF's lane or its top section is not the run's, so a drawing
// that comes back is that riser. The Primary's two sections are joined in a U at the top: the link runs straight out on its
// row with a round corner at each turn, nothing rides over it, and no copper enters the core (ABT #3594, Alf, 2026-12-13:
// "why are you producing a bump??"; the outer Secondary used to ride 2.4 to 2.7 mm into the core's leg). Every conductor
// is one valid body. The fixtures are the sweep's transformer_EC_RECTANGULAR.json and transformer_PM_RECTANGULAR.json,
// unchanged (approved by Alf as this test's designs on 2026-12-07 and again on 2026-12-12).
TEST_CASE("Real winding: a flat wire's lead that MKF takes along the column first is drawn with its riser, and every conductor welds into one body (EC 70, PM 62/49)",
          "[realwinding][flatriser][abt2645]") {
    for (const std::string file : {"sweep_transformer_ec_rectangular_lead_corner.json", "sweep_transformer_pm_rectangular_flat_riser.json"}) {
        CAPTURE(file);
        auto magneticJson = loadFixture(file);
        auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
        mvb::MagneticBuilder builder;
        mvb::DrawConfig cfg{"step", /*includeBobbin=*/true, /*scale=*/1.0, /*symmetryPlanes=*/0};   // the CLI's own path
        cfg.useRealWindingGeometry = true;
        cfg.paintCoating = false;   // copper: the drawing the gate judges
        mvb::FindingLog log;
        REQUIRE_NOTHROW(builder.drawMagnetic(enriched, outputPath(""), cfg));
        CHECK(log.gateVerdict() == mvb::EnamelGateVerdict::Certified);
        for (const auto& found : log.findings()) {
            INFO(found.message);
            CHECK(found.kind == mvb::FindingKind::SharpCornerBendBelowWireRadius);
        }
        const auto named = builder.buildAllNamed(enriched, /*includeBobbin=*/true, /*symmetryPlanes=*/0,
                                                 mvb::DEFAULT_WIRE_POLYGON_SEGMENTS, mvb::DEFAULT_CORE_POLYGON_SEGMENTS,
                                                 /*paintCoating=*/false, /*emitCoatingShells=*/false,
                                                 /*includeInsulation=*/false, /*coreCoatingThickness=*/0.0,
                                                 /*useRealWindingGeometry=*/true, /*femReady=*/false);
        size_t conductors = 0;
        for (const auto& ns : named) {
            if (ns.role != mvb::Role::Turn) continue;
            ++conductors;
            INFO("'" << ns.name << "'");
            int solids = 0;
            for (TopExp_Explorer ex(ns.shape, TopAbs_SOLID); ex.More(); ex.Next()) ++solids;
            CHECK(solids == 1);   // one welded body
            CHECK(BRepCheck_Analyzer(ns.shape).IsValid());
        }
        CHECK(conductors == 3);   // the Primary and the Secondary's two parallels
        gp_Trsf toMm;
        toMm.SetScale(gp_Pnt(0, 0, 0), 1000.0);
        size_t corePieces = 0;
        for (const auto& core : named) {
            if (core.role != mvb::Role::Core) continue;
            ++corePieces;
            const TopoDS_Shape coreMm = BRepBuilderAPI_Transform(core.shape, toMm).Shape();
            for (const auto& ns : named)
                if (ns.role == mvb::Role::Turn) {
                    INFO("'" << ns.name << "' against '" << core.name << "'");
                    CHECK(commonVolume(BRepBuilderAPI_Transform(ns.shape, toMm).Shape(), coreMm) <= 1e-6);   // mm^3
                }
        }
        CHECK(corePieces == 2);
    }
}

// A bend whose drawn arc does not clear the other copper is left sharp, and only that bend (Alf: "only round corner if
// you can do it in the alloted space, NEVER more!"). On the adviser sweep's DS 42/29 litz inductor (two parallels wound
// together) the second parallel's wrap over a return meets its return stub at a bend whose arc, at MKF's radius, comes
// into the first parallel's wrap beside it. The re-search that proves each bend used to give up on the whole conductor
// there and the drawing was refused; now that corner alone stays the sharp corner MKF judged, the other bends are
// drawn, and the corner is reported as SharpCornerBendDoesNotClear. The design does not fit its window (1.1 mm past its
// outer side), which is reported as before and is not what this test is about. The fixture is the sweep's
// inductor_DS_LITZ.json, unchanged (approved by Alf as this test's design on 2026-12-11).
TEST_CASE("Real winding: a bend whose arc does not clear the copper beside it stays sharp and is reported, the rest is drawn (DS 42/29 litz)",
          "[realwinding][sharpcorner]") {
    auto magneticJson = loadFixture("sweep_inductor_ds_litz_sharp_corner.json");
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
    mvb::MagneticBuilder builder;
    mvb::DrawConfig cfg{"step", /*includeBobbin=*/true, /*scale=*/1.0, /*symmetryPlanes=*/0};   // the CLI's own path
    cfg.useRealWindingGeometry = true;
    cfg.paintCoating = false;   // copper: the drawing the gate judges
    mvb::FindingLog log;
    REQUIRE_NOTHROW(builder.drawMagnetic(enriched, outputPath(""), cfg));
    CHECK(log.gateVerdict() == mvb::EnamelGateVerdict::Certified);
    CHECK(log.count(mvb::FindingKind::SharpCornerBendDoesNotClear) > 0);
    for (const auto& found : log.findings()) {
        INFO(found.message);
        CHECK((found.kind == mvb::FindingKind::SharpCornerBendDoesNotClear ||
               found.kind == mvb::FindingKind::RealWindingLayoutOutsideWindow));
    }
}

// ABT #2489 (the web's 3D viewer, which draws the wire at its outer diameter): on this E 16/12/5 design the Primary's
// first turn rejoins its climb through a slope change of 0.61 degrees, rounded at MKF's wire bend radius. A wire drawn at
// its outer diameter cannot be swept round that bend, so the display drawing draws it as the corner of its tangent
// straights; its pieces must not share copper there. (1.0.5 refused the drawing over two 2 um straights whose corner did
// not abut; 1.0.6 left the kink unrounded and butted, 0.00039 mm^3 shared.) The fixture is the `magnetic` of WebFrontend
// tests/fixtures/e16_contiguous_two_windings.json, unchanged.
TEST_CASE("Real winding drawn at the outer diameter: no two consecutive pieces share copper at a slight row kink (e16 contiguous, ABT #2489)",
          "[realwinding][abt2489]") {
    auto magneticJson = loadFixture("abt2489_e16_contiguous_two_windings.json");
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
    mvb::MagneticBuilder builder;
    mvb::DrawConfig cfg{"step", /*includeBobbin=*/true, /*scale=*/1.0, /*symmetryPlanes=*/0};
    cfg.useRealWindingGeometry = true;
    cfg.paintCoating = false;   // the copper, judged by the gate: its row bend stays round
    REQUIRE_NOTHROW(builder.drawMagnetic(enriched, outputPath(""), cfg));
    // The display drawing is not judged by the assembler (ABT #2489, 2026-11-24), so it is measured here: no two
    // consecutive pieces of the Primary share a volume, by the measure the assembler applies to copper (1e-6 mm^3).
    const auto named = builder.buildAllNamed(enriched, /*includeBobbin=*/true, /*symmetryPlanes=*/0,
                                             mvb::DEFAULT_WIRE_POLYGON_SEGMENTS, mvb::DEFAULT_CORE_POLYGON_SEGMENTS,
                                             /*paintCoating=*/true, /*emitCoatingShells=*/false,
                                             /*includeInsulation=*/false, /*coreCoatingThickness=*/0.0,
                                             /*useRealWindingGeometry=*/true, /*femReady=*/false);
    gp_Trsf toMm;
    toMm.SetScale(gp_Pnt(0, 0, 0), 1000.0);
    int pairs = 0;
    for (const auto& ns : named) {
        if (ns.name != "Primary parallel 0") continue;
        std::vector<TopoDS_Shape> pieces;
        for (TopExp_Explorer ex(ns.shape, TopAbs_SOLID); ex.More(); ex.Next())
            pieces.push_back(BRepBuilderAPI_Transform(ex.Current(), toMm).Shape());
        REQUIRE(pieces.size() == ns.partNames.size());
        for (size_t k = 0; k + 1 < pieces.size(); ++k, ++pairs) {
            INFO("'" << ns.partNames[k] << "' -> '" << ns.partNames[k + 1] << "'");
            CHECK(commonVolume(pieces[k], pieces[k + 1]) <= 1e-6);
        }
    }
    CHECK(pairs > 10);
}

TEST_CASE("Real winding: rect-column conductor fuses into ONE connected solid",
          "[realwinding][connectivity]") {
    auto magneticJson = loadFixture("realwinding_e138_rectcolumn.json");  // E 13/7/4, 6 turns, 0.4 mm round
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);

    mvb::MagneticBuilder builder;
    auto named = builder.buildAllNamed(enriched, /*includeBobbin=*/false, /*symmetryPlanes=*/0,
                                       mvb::DEFAULT_WIRE_POLYGON_SEGMENTS,
                                       mvb::DEFAULT_CORE_POLYGON_SEGMENTS,
                                       /*paintCoating=*/false, /*emitCoatingShells=*/false,
                                       /*includeInsulation=*/false, /*coreCoatingThickness=*/0.0,
                                       /*useRealWindingGeometry=*/true, /*femReady=*/true);

    int conductors = 0;
    for (const auto& ns : named) {
        // conductors are "<winding> parallel <k>"; terminal leads are
        // "<winding> parallel <k> terminal <n>" and are not solids — skip them.
        if (ns.name.find("parallel") == std::string::npos) continue;
        if (ns.name.find("terminal") != std::string::npos) continue;
        ++conductors;
        INFO("conductor: " << ns.name << "  solids=" << solidCount(ns.shape));
        REQUIRE(!ns.shape.IsNull());
        REQUIRE(shapeVolume(ns.shape) > 0.0);
        // ONE CONNECTED conductor (see connectedSolidComponents): welded/touching exact
        // pieces are FEM-equivalent to one solid; only DISCONNECTION is a failure.
        REQUIRE(connectedSolidComponents(ns.shape) == 1);
    }
    REQUIRE(conductors > 0);
}

// The web case Alf hit on 2026-08-13 (E 16/8/8, 19 turns of litz 31x0.1, 3 stacks, U winding
// order and ~2.92 mm of margin tape at the top). U alone built, margin alone built, and the two
// together died in ConductorBuilder with the entrance lead running through a turn's wrap — the
// 3D view showed a core and a bobbin with no copper at all (MKF ABT #682: the overflowing layer
// was centred on a span it did not fit and landed on the lead's own row; it now gives back the
// deeper reservation instead). Kept as a fixture because it is the combination, not either half,
// that regressed: a design carrying BOTH is the only thing that would have caught it.
// TEMP sweep: every MAS example through the real-winding builder, checked for what a mesh needs
// — every solid valid (BRepCheck), ONE connected component per conductor, and no volumetric
// interpenetration at the junctions.
TEST_CASE("Tmp mesh sweep", "[meshsweep]") {
    namespace fs = std::filesystem;
    std::vector<fs::path> files;
    for (const auto& e : fs::directory_iterator(MAS_EXAMPLES_DIR)) {
        if (e.path().extension() == ".json" && std::isdigit(e.path().filename().string()[0])) {
            files.push_back(e.path());
        }
    }
    std::sort(files.begin(), files.end());
    for (const auto& f : files) {
        std::ifstream in(f.string());
        json j = json::parse(in);
        json magneticJson = j.contains("magnetic") ? j.at("magnetic") : j;
        std::string name = f.filename().string();
        try {
            auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, true);
            mvb::MagneticBuilder builder;
            auto named = builder.buildAllNamed(enriched, false, 0,
                                               mvb::DEFAULT_WIRE_POLYGON_SEGMENTS,
                                               mvb::DEFAULT_CORE_POLYGON_SEGMENTS, true, false,
                                               false, 0.0, true, true);
            int conductors = 0, bad = 0;
            std::string why;
            for (const auto& ns : named) {
                if (ns.name.find(" parallel ") == std::string::npos) continue;
                std::vector<TopoDS_Shape> solids;
                if (!ns.shape.IsNull())
                    for (TopExp_Explorer e(ns.shape, TopAbs_SOLID); e.More(); e.Next())
                        solids.push_back(e.Current());
                if (solids.empty()) continue;   // coating shells / empty helpers, not the copper
                ++conductors;
                if (connectedSolidComponents(ns.shape) != 1) { ++bad; why += " disconnected"; }
                for (const auto& sol : solids)
                    if (!BRepCheck_Analyzer(sol).IsValid()) { ++bad; why += " invalid"; break; }
            }
            std::cout << "[mesh] " << name << " conductors=" << conductors
                      << (bad == 0 ? "  OK (valid, connected)" : ("  PROBLEM:" + why)) << std::endl;
        }
        catch (const std::exception& e) {
            std::cout << "[mesh] " << name << "  THREW: " << std::string(e.what()).substr(0, 90) << std::endl;
        }
    }
}

TEST_CASE("Real winding: U order with margin tape builds a continuous conductor",
          "[realwinding][abt682]") {
    auto magneticJson = loadFixture("realwinding_u_order_margin_e16.json");
    // The fixture is the design as the web hands it over: already wound, U on the bobbin's
    // winding window, margin on the section.
    REQUIRE(magneticJson.at("coil").at("bobbin").at("processedDescription")
                        .at("windingWindows").at(0).at("windingOrder") == "U");

    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);

    mvb::MagneticBuilder builder;
    auto named = builder.buildAllNamed(enriched, /*includeBobbin=*/true, /*symmetryPlanes=*/0,
                                       mvb::DEFAULT_WIRE_POLYGON_SEGMENTS,
                                       mvb::DEFAULT_CORE_POLYGON_SEGMENTS,
                                       /*paintCoating=*/false, /*emitCoatingShells=*/false,
                                       /*includeInsulation=*/false, /*coreCoatingThickness=*/0.0,
                                       /*useRealWindingGeometry=*/true, /*femReady=*/true);

    // The layers must connect HORIZONTALLY (MKF ABT #683): U exists so the next layer starts
    // level with the turn it connects to. Read it off the geometry MVB++ actually builds from.
    {
        auto& enrichedCoil = enriched.get_mutable_coil();
        auto enrichedTurnsOptional = enrichedCoil.get_turns_description();
        REQUIRE(enrichedTurnsOptional);
        const auto& enrichedTurns = enrichedTurnsOptional.value();
        std::vector<std::string> layerOrder;
        std::map<std::string, std::vector<double>> heightsPerLayer;
        for (const auto& turn : enrichedTurns) {
            if (!turn.get_layer()) continue;
            const std::string layerName = turn.get_layer().value();   // BY VALUE: the optional comes back by value, so .value() would dangle
            if (!heightsPerLayer.count(layerName)) layerOrder.push_back(layerName);
            heightsPerLayer[layerName].push_back(turn.get_coordinates()[1]);
        }
        REQUIRE(layerOrder.size() >= 2);
        for (size_t i = 0; i + 1 < layerOrder.size(); ++i) {
            double arrival = heightsPerLayer[layerOrder[i]].back();
            double landing = heightsPerLayer[layerOrder[i + 1]].front();
            INFO(layerOrder[i] << " leaves at " << arrival * 1000 << " mm, "
                 << layerOrder[i + 1] << " starts at " << landing * 1000 << " mm");
            CHECK(std::abs(arrival - landing) < 0.0002);
        }
    }

    const mvb::NamedShape* conductor = nullptr;
    for (const auto& ns : named) {
        if (ns.name == "Primary parallel 0") {
            REQUIRE(conductor == nullptr);
            conductor = &ns;
        }
    }
    REQUIRE(conductor != nullptr);
    REQUIRE(!conductor->shape.IsNull());
    REQUIRE(shapeVolume(conductor->shape) > 0.0);
    REQUIRE(connectedSolidComponents(conductor->shape) == 1);

    // The margin is geometry, not decoration (MKF ABT #676): no copper above the tape's inner
    // face. Read the face from the design rather than hard-coding it, so the fixture stays the
    // source of truth.
    const auto& window = magneticJson.at("coil").at("bobbin").at("processedDescription")
                                     .at("windingWindows").at(0);
    const double windowTop = window.at("coordinates").at(1).get<double>()
                           + window.at("height").get<double>() / 2;
    double margin = 0.0;
    for (const auto& section : magneticJson.at("coil").at("sectionsDescription")) {
        if (section.at("type") != "conduction" || !section.contains("margin")) continue;
        const auto& m = section.at("margin");
        margin = std::max(margin, m.is_array() ? m.at(0).get<double>()
                                               : m.at("topOrLeftWidth").get<double>());
    }
    REQUIRE(margin > 0.0);
    Bnd_Box box;
    BRepBndLib::Add(conductor->shape, box);
    double xMin, yMin, zMin, xMax, yMax, zMax;
    box.Get(xMin, yMin, zMin, xMax, yMax, zMax);
    // Bounding box is in mm; a faceting tolerance of one polygon sagitta is expected on round wire.
    INFO("copper top " << yMax << " mm against the margin's inner face "
                       << (windowTop - margin) * 1000 << " mm");
    REQUIRE(yMax <= (windowTop - margin) * 1000 + 0.05);
}

TEST_CASE("Real winding: single-parallel PQ33 becomes one continuous conductor",
          "[realwinding]") {
    auto magneticJson = loadFixture("realwinding_round_U.json");
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);

    mvb::MagneticBuilder builder;
    auto named = builder.buildAllNamed(enriched, /*includeBobbin=*/true, /*symmetryPlanes=*/0,
                                       mvb::DEFAULT_WIRE_POLYGON_SEGMENTS,
                                       mvb::DEFAULT_CORE_POLYGON_SEGMENTS,
                                       /*paintCoating=*/false, /*emitCoatingShells=*/false,
                                       /*includeInsulation=*/false, /*coreCoatingThickness=*/0.0,
                                       /*useRealWindingGeometry=*/true, /*femReady=*/true);

    // Exactly one conductor for the single (winding, parallel); no per-turn ring solids.
    const mvb::NamedShape* conductor = nullptr;
    for (const auto& ns : named) {
        INFO(ns.name);
        REQUIRE_THAT(ns.name, !Catch::Matchers::ContainsSubstring(" turn "));
        if (ns.name == "Primary parallel 0") {
            REQUIRE(conductor == nullptr);
            conductor = &ns;
        }
    }
    REQUIRE(conductor != nullptr);
    REQUIRE(!conductor->shape.IsNull());
    REQUIRE(shapeVolume(conductor->shape) > 0.0);
    // CONNECTIVITY: one connected component — a continuous conductor, not a bag of loose
    // turns. Touching/overlapping pieces count as connected (the meshing fragment welds
    // them into one conformal region); see connectedSolidComponents.
    REQUIRE(connectedSolidComponents(conductor->shape) == 1);

    // The "nothing moves" regression guard: every MKF turn station lies INSIDE the
    // conductor's copper. Helical wraps pass the exact station at their start phase, so
    // probe the full station RING (a thin torus at (r, y) around the column axis) — it
    // must intersect the copper.
    auto turnsOpt = enriched.get_coil().get_turns_description();
    REQUIRE(turnsOpt.has_value());
    REQUIRE(!turnsOpt->empty());
    // The station RING (circle at the turn's exact (r, y)) must enter the copper: its
    // minimum distance to the conductor is 0 when the wire centreline passes through the
    // station somewhere (extrema is far more robust than boolean common on compounds).
    for (const auto& turn : *turnsOpt) {
        const auto& c = turn.get_coordinates();
        REQUIRE(c.size() >= 2);
        gp_Circ stationRing(gp_Ax2(gp_Pnt(0.0, c[1], 0.0), gp_Dir(0, 1, 0)), c[0]);
        TopoDS_Edge ringEdge = BRepBuilderAPI_MakeEdge(stationRing).Edge();
        BRepExtrema_DistShapeShape dist(ringEdge, conductor->shape);
        REQUIRE(dist.IsDone());
        INFO("turn " << turn.get_name() << " station (r=" << c[0] << ", y=" << c[1]
                     << ") ring-distance=" << dist.Value());
        REQUIRE(dist.Value() <= 1e-9);
    }

    // "Absolutely no body collides with another or itself":
    // (a) all-pairs boolean interference across every emitted body (tolerance 1e-10 m^3
    //     for the cores' polygon-facet slivers — same class [battery] tolerates at 1e-7);
    // (b) exact OCCT self-intersection check when the conductor fused to a single solid.
    //     When OCCT's tangent-contact fuse defect forces the per-run compound fallback,
    //     the consecutive pieces legitimately overlap at their junctions (the wire's own
    //     crossovers) — for that case the capsule gate + station probes + (a) are the
    //     collision guarantee.
    // Tolerance: the facet-wedge bound for this fixture (wire radius 0.4795 mm, window
    // border ~13.75 mm, 16-gon cores).
    requireNoPairwiseOverlap(named, coreFacetWedgeBound(0.0004795, 0.01375, 16));
    int conductorSolids = 0;
    for (TopExp_Explorer exp(conductor->shape, TopAbs_SOLID); exp.More(); exp.Next())
        ++conductorSolids;
    if (conductorSolids == 1) {
        REQUIRE(!hasSelfIntersections(conductor->shape));
    }
}

TEST_CASE("Real winding: flag off keeps the per-turn loops unchanged", "[realwinding]") {
    auto magneticJson = loadFixture("realwinding_round_U.json");
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/false);

    mvb::MagneticBuilder builder;
    auto named = builder.buildAllNamed(enriched);

    size_t turnSolids = 0;
    bool sawConductor = false;
    for (const auto& ns : named) {
        if (ns.name.find(" turn ") != std::string::npos) ++turnSolids;
        if (ns.name == "Primary parallel 0") sawConductor = true;
    }
    REQUIRE(turnSolids == 16);   // 16 turns x 1 parallel, one closed loop each (2 layers)
    REQUIRE(!sawConductor);
}

TEST_CASE("Real winding: two parallels become two independent conductors", "[realwinding]") {
    auto magneticJson = loadFixture("round_2p_1layer.json");
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);

    mvb::MagneticBuilder builder;
    auto named = builder.buildAllNamed(enriched, true, 0,
                                       mvb::DEFAULT_WIRE_POLYGON_SEGMENTS,
                                       mvb::DEFAULT_CORE_POLYGON_SEGMENTS,
                                       /*paintCoating=*/false, false, false, 0.0,
                                       /*useRealWindingGeometry=*/true, /*femReady=*/true);

    const mvb::NamedShape* p0 = nullptr;
    const mvb::NamedShape* p1 = nullptr;
    for (const auto& ns : named) {
        if (ns.name == "Primary parallel 0") p0 = &ns;
        if (ns.name == "Primary parallel 1") p1 = &ns;
    }
    REQUIRE(p0 != nullptr);
    REQUIRE(p1 != nullptr);
    REQUIRE(shapeVolume(p0->shape) > 0.0);
    REQUIRE(shapeVolume(p1->shape) > 0.0);

    // Parallel conductors are fully independent copper bodies: zero overlap (contact only),
    // no pairwise interference anywhere, and no self-intersections when fused single.
    double v = commonVolume(p0->shape, p1->shape);
    INFO("parallel-parallel common volume = " << v);
    REQUIRE(v <= 1e-12);
    requireNoPairwiseOverlap(named, 1e-10);
    for (const mvb::NamedShape* c : {p0, p1}) {
        int solids = 0;
        for (TopExp_Explorer exp(c->shape, TopAbs_SOLID); exp.More(); exp.Next()) ++solids;
        if (solids == 1) REQUIRE(!hasSelfIntersections(c->shape));
    }
}

TEST_CASE("Real winding: multi-layer multi-parallel builds collision-free",
          "[realwinding]") {
    // HISTORY — this fixture characterized two generations of a collision, both fixed. First MKF
    // drew every parallel's terminal lead at the SAME edge row (coincident copper) until ABT
    // #229/#240 gave each parallel its own row. The build then still collided: the U layer links
    // landed LEVEL with the previous layer's last turn, so the parallels' landing revolutions
    // overlapped. The ABT #608 final form fixed that too — MKF places each non-first U layer's
    // first station below the tangential arrival (as far as the window allows) and the landing
    // wrap descends, chunk included — so the 8t x 2p multi-layer U fixture now builds valid,
    // meshable copper (verified ALL WATERTIGHT in the full battery). The gate throwing here again
    // means a REGRESSION in one of those two fixes.
    auto magneticJson = loadFixture("realwinding_round_2p.json");   // 8t x 2p -> multi-layer U
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, true);

    mvb::MagneticBuilder builder;
    auto named = builder.buildAllNamed(enriched, true, 0, mvb::DEFAULT_WIRE_POLYGON_SEGMENTS,
                                       mvb::DEFAULT_CORE_POLYGON_SEGMENTS, /*paintCoating=*/false, false, false, 0.0,
                                       /*useRealWindingGeometry=*/true);

    const mvb::NamedShape* p0 = nullptr;
    const mvb::NamedShape* p1 = nullptr;
    for (const auto& ns : named) {
        if (ns.name == "Primary parallel 0") p0 = &ns;
        if (ns.name == "Primary parallel 1") p1 = &ns;
    }
    REQUIRE(p0 != nullptr);
    REQUIRE(p1 != nullptr);
    REQUIRE(shapeVolume(p0->shape) > 0.0);
    REQUIRE(shapeVolume(p1->shape) > 0.0);
    // Same guarantee the single-layer 2p case asserts: the parallels are independent copper.
    double v = commonVolume(p0->shape, p1->shape);
    INFO("parallel-parallel common volume = " << v);
    REQUIRE(v <= 1e-12);
}

namespace {

// Test-side mirror of MagneticBuilder's bobbin resolution (getBobbinProcessed +
// patchBobbinDimensions) so probes use the same column dimensions as the builder.
MAS::CoreBobbinProcessedDescription bobbinPdOf(const OpenMagnetics::Magnetic& m) {
    auto bobbinVar = m.get_coil().get_bobbin();
    auto* b = std::get_if<OpenMagnetics::Bobbin>(&bobbinVar);
    REQUIRE(b != nullptr);
    auto pd = b->get_processed_description();
    REQUIRE(pd.has_value());
    MAS::CoreBobbinProcessedDescription bobbinPd = *pd;
    if (bobbinPd.get_column_width().value_or(0.0) <= 0.0) {
        auto corePd = m.get_core().get_processed_description();
        REQUIRE(corePd.has_value());
        REQUIRE(!corePd->get_columns().empty());
        const auto& col = corePd->get_columns()[0];
        double wall = bobbinPd.get_wall_thickness();
        if (std::isnan(wall) || wall < 0.0) wall = 0.0;
        bobbinPd.set_column_width(col.get_width() / 2.0 + wall);
        bobbinPd.set_column_depth(col.get_depth() / 2.0 + wall);
        bobbinPd.set_column_shape(col.get_shape());
    }
    return bobbinPd;
}

// A crossing must lie ON THE CENTERLINE of the copper: the crossing itself and four
// probes at ±0.99·wireRadius along the two directions perpendicular to the wire's travel
// must all be inside the solid. If the centerline missed the crossing by more than
// 0.01·wireRadius, the probe opposite the offset would fall outside the pipe. (A
// boundary-distance check is unsound here: at the conductor's free ends and at run
// junctions internal cap faces pass exactly through the crossing.)
void requireCrossingOnCenterline(const TopoDS_Shape& conductor, const gp_Pnt& crossing,
                                 double wireRadius, const gp_Dir& perpA, const gp_Dir& perpB,
                                 const std::string& what) {
    INFO(what << " at (" << crossing.X() << "," << crossing.Y() << "," << crossing.Z()
              << "), wire radius " << wireRadius);
    REQUIRE(pointInsideShape(conductor, crossing, 1e-9));
    // The emitted section is an INSCRIBED n-gon, so its flats lie at the apothem
    // r*cos(pi/n), not at r (0.981*r at the default 16 segments). Probing at 0.99*r would
    // land outside the copper along a face normal even for a perfectly centred wire, so the
    // offset is measured against the apothem -- still a tight centring bound (the probe sits
    // within ~1% of the real material boundary), just an honest one for a faceted section.
    // ABT #860: segments <= 0 is the EXACT CIRCLE -- no flats, so the apothem IS the radius.
    // Dividing pi by a zero segment count gave cos(inf) = NaN, and a NaN probe is inside
    // nothing: the moment the default became analytic this helper failed four designs while
    // the geometry was correct.
    const double sectionApothem =
        mvb::DEFAULT_WIRE_POLYGON_SEGMENTS > 0
            ? wireRadius * std::cos(std::numbers::pi / mvb::DEFAULT_WIRE_POLYGON_SEGMENTS)
            : wireRadius;
    for (const gp_Dir* d : {&perpA, &perpB}) {
        for (double sgn : {1.0, -1.0}) {
            gp_Pnt probe(crossing.XYZ() + d->XYZ() * (sgn * 0.99 * sectionApothem));
            INFO("perpendicular probe at (" << probe.X() << "," << probe.Y() << ","
                                            << probe.Z() << ")");
            REQUIRE(pointInsideShape(conductor, probe, 1e-9));
        }
    }
}

// Outer-footprint wire radius of an MKF-enriched turn (turn.dimensions = outer w/h).
double turnWireRadius(const MAS::Turn& turn) {
    auto dims = turn.get_dimensions();
    REQUIRE(dims.has_value());
    REQUIRE(dims->size() >= 2);
    return std::min((*dims)[0], (*dims)[1]) / 2.0;
}

const mvb::NamedShape* findConductor(const std::vector<mvb::NamedShape>& named,
                                     const std::string& name) {
    const mvb::NamedShape* found = nullptr;
    for (const auto& ns : named) {
        REQUIRE_THAT(ns.name, !Catch::Matchers::ContainsSubstring(" turn "));
        if (ns.name == name) {
            REQUIRE(found == nullptr);
            found = &ns;
        }
    }
    REQUIRE(found != nullptr);
    REQUIRE(!found->shape.IsNull());
    REQUIRE(shapeVolume(found->shape) > 0.0);
    return found;
}

} // namespace

TEST_CASE("Real winding: rectangular-column E core zigzag racetrack conductor",
          "[realwinding]") {
    auto magneticJson = loadFixture("realwinding_rect_U.json");
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);

    mvb::MagneticBuilder builder;
    auto named = builder.buildAllNamed(enriched, true, 0,
                                       mvb::DEFAULT_WIRE_POLYGON_SEGMENTS,
                                       mvb::DEFAULT_CORE_POLYGON_SEGMENTS,
                                       /*paintCoating: display, the probes sit at the outer radius*/true, false, false, 0.0,
                                       /*useRealWindingGeometry=*/true, /*femReady=*/true);
    const auto* conductor = findConductor(named, "Primary parallel 0");

    // Every MKF crossing must lie ON the copper. For a rectangular column the crossing
    // sits at the -Z transition-face centre: (0, y, -(x + columnDepth - columnWidth)).
    auto bobbinPd = bobbinPdOf(enriched);
    REQUIRE(bobbinPd.get_column_shape() == MAS::ColumnShape::RECTANGULAR);
    double zoff = bobbinPd.get_column_depth() - bobbinPd.get_column_width().value();
    // Where a terminal lead leaves its wrap AT a crossing with a round corner (Alf, 2026-11-01: round lead
    // corners are the default), the crossing is the corner's vertex: no round bend passes through its own
    // vertex, so there the contract is that the bend's two straights -- the wrap's and the lead's -- meet
    // exactly at the crossing (MKF's vertex, rounded). Every other crossing stays on the centreline.
    std::vector<gp_Pnt> leadVertices;
    {
        const auto paths = builder.buildRealWindingPaths(enriched);
        const mvb::ConductorBuilder::PathPolyline* path = nullptr;
        for (const auto& pl : paths)
            if (pl.name == "Primary parallel 0") path = &pl;
        REQUIRE(path != nullptr);
        auto pnt = [](const std::array<double, 3>& a) { return gp_Pnt(a[0], a[1], a[2]); };
        auto straight = [&](size_t k) { return path->prims[k].size() == 2; };
        for (size_t k = 0; k + 1 < path->prims.size(); ++k) {
            if (path->primIsLead[k] == path->primIsLead[k + 1]) continue;
            const bool leadAfter = path->primIsLead[k + 1];
            const size_t wrap = leadAfter ? k : k + 1;
            const size_t bend = leadAfter ? k + 1 : k;
            if (!straight(wrap) || straight(bend)) continue;   // a sharp junction: its vertex is on the copper
            REQUIRE((leadAfter ? bend + 1 < path->prims.size() : bend >= 1));
            const size_t run = leadAfter ? bend + 1 : bend - 1;
            REQUIRE(path->primIsLead[run]);
            REQUIRE(straight(run));
            const gp_Pnt w0 = pnt(path->prims[wrap].front()), w1 = pnt(path->prims[wrap].back());
            const gp_Pnt r0 = pnt(path->prims[run].front()), r1 = pnt(path->prims[run].back());
            GeomAPI_ExtremaCurveCurve meet(new Geom_Line(gp_Lin(w0, gp_Dir(gp_Vec(w0, w1)))),
                                           new Geom_Line(gp_Lin(r0, gp_Dir(gp_Vec(r0, r1)))));
            REQUIRE(meet.NbExtrema() > 0);
            gp_Pnt onWrap, onRun;
            meet.NearestPoints(onWrap, onRun);
            INFO("the round lead corner's straights pass " << onWrap.Distance(onRun) * 1e9 << " nm apart");
            REQUIRE(onWrap.Distance(onRun) < 1e-9);
            leadVertices.push_back(gp_Pnt((onWrap.XYZ() + onRun.XYZ()) / 2.0));
        }
    }
    auto turnsOpt = enriched.get_coil().get_turns_description();
    REQUIRE(turnsOpt.has_value());
    size_t atLeadCorners = 0;
    for (const auto& turn : *turnsOpt) {
        const auto& c = turn.get_coordinates();
        REQUIRE(c.size() >= 2);
        const gp_Pnt crossing(0.0, c[1], -(c[0] + zoff));
        const double r = turnWireRadius(turn);
        const gp_Pnt* vertex = nullptr;
        for (const auto& v : leadVertices)
            if (v.Distance(crossing) < r) vertex = &v;
        if (vertex) {
            INFO("crossing " << turn.get_name() << " is a round lead corner whose vertex stands "
                             << vertex->Distance(crossing) * 1e9 << " nm from it");
            CHECK(vertex->Distance(crossing) < 1e-9);
            ++atLeadCorners;
            continue;
        }
        requireCrossingOnCenterline(conductor->shape, crossing, r, gp_Dir(0, 1, 0), gp_Dir(0, 0, 1),
                                    "crossing " + turn.get_name());
    }
    // Non-vacuous: the entrance leaves turn 0 at its crossing, round.
    CHECK(atLeadCorners >= 1);

    // E-core window walls are planar (no facet sag): tangent contact only.
    requireNoPairwiseOverlap(named, 1e-10);
    // CONFORMAL CONTRACT (femReady round wire): the conductor is a mitre-jointed compound --
    // one CONNECTED chain of individually valid solids whose neighbours abut without volumetric
    // overlap. (The old fused-ONE-solid contract is retired: OCC booleans on winding chains are
    // the documented self-interference failure class -- ABT #490; conformal-by-construction is
    // the architecture. BOPAlgo_CheckerSI is NOT run: coincident abutting faces are the intended
    // conformal contact that gmsh's fragment+glue welds.)
    requireConformalConductor(conductor->shape);
}

TEST_CASE("Real winding: oblong-column EP core stadium conductor", "[realwinding]") {
    auto magneticJson = loadFixture("realwinding_oblong_U.json");
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);

    mvb::MagneticBuilder builder;
    auto named = builder.buildAllNamed(enriched, true, 0,
                                       mvb::DEFAULT_WIRE_POLYGON_SEGMENTS,
                                       mvb::DEFAULT_CORE_POLYGON_SEGMENTS,
                                       /*paintCoating: display, the probes sit at the outer radius*/true, false, false, 0.0,
                                       /*useRealWindingGeometry=*/true, /*femReady=*/true);
    const auto* conductor = findConductor(named, "Primary parallel 0");

    // Oblong crossing sits at the -Z cap apex: same z = -(x + D - W) mapping.
    auto bobbinPd = bobbinPdOf(enriched);
    REQUIRE(bobbinPd.get_column_shape() == MAS::ColumnShape::OBLONG);
    double zoff = std::max(0.0, bobbinPd.get_column_depth() -
                                    bobbinPd.get_column_width().value());
    auto turnsOpt = enriched.get_coil().get_turns_description();
    REQUIRE(turnsOpt.has_value());
    for (const auto& turn : *turnsOpt) {
        const auto& c = turn.get_coordinates();
        REQUIRE(c.size() >= 2);
        requireCrossingOnCenterline(conductor->shape, gp_Pnt(0.0, c[1], -(c[0] + zoff)),
                                    turnWireRadius(turn), gp_Dir(0, 1, 0), gp_Dir(0, 0, 1),
                                    "crossing " + turn.get_name());
    }

    requireNoPairwiseOverlap(named, coreFacetWedgeBound(0.00028, 0.0089, 16));
    int solids = 0;
    for (TopExp_Explorer exp(conductor->shape, TopAbs_SOLID); exp.More(); exp.Next())
        ++solids;
    if (solids == 1) REQUIRE(!hasSelfIntersections(conductor->shape));
}

TEST_CASE("Real winding: toroidal conductor threads the exact inner and outer crossings",
          "[realwinding]") {
    for (auto mounting : {MAS::OrientationEnum::VERTICAL, MAS::OrientationEnum::HORIZONTAL}) {
    OpenMagnetics::SettingsGuard<MAS::OrientationEnum> mountingGuard(
        OpenMagnetics::Settings::GetInstance(), &OpenMagnetics::Settings::get_toroid_mounting,
        &OpenMagnetics::Settings::set_toroid_mounting, mounting);
    auto magneticJson = loadFixture("realwinding_toroid.json");
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
    const auto mountFrame = mvb::MagneticBuilder::toroidMountingFrameOf(enriched);
    auto placed = [&](double cx, double cy) { return gp_Pnt(cx, 0.0, cy).Transformed(mountFrame.toExported); };
    const gp_Dir inPlaneA = gp_Dir(1, 0, 0).Transformed(mountFrame.toExported);
    const gp_Dir inPlaneB = gp_Dir(0, 0, 1).Transformed(mountFrame.toExported);

    mvb::MagneticBuilder builder;
    // Exact core (segments=0): the wall-adjacent ring's tubes touch the bore tangentially
    // along their whole length, so any polygon-faceted bore would interpenetrate them by
    // its facet sag; the exact annulus makes true tangency testable at boolean tolerance.
    auto named = builder.buildAllNamed(enriched, true, 0,
                                       mvb::DEFAULT_WIRE_POLYGON_SEGMENTS,
                                       /*corePolygonSegments=*/0,
                                       /*paintCoating: display, the probes sit at the outer radius*/true, false, false, 0.0,
                                       /*useRealWindingGeometry=*/true, /*femReady=*/true);
    const auto* conductor = findConductor(named, "Primary parallel 0");

    // ABT #1248: the assembly is placed for its mounting. A hole-plane crossing (cx, cy) is the build
    // point (cx, 0, cy) moved by the mounting's rigid motion (VERTICAL default: the MAS frame, ring in
    // XY, turned about Z so the terminals sit at the bottom; before #1248 it was always the MAS frame
    // with no turn, (cx, cy, 0)). Checked in both mountings: the inner crossing of every turn, the
    // outer (additionalCoordinates) of every wrapped turn (the last entry's outer is not wrapped).
    auto turnsOpt = enriched.get_coil().get_turns_description();
    REQUIRE(turnsOpt.has_value());
    const auto& turns = *turnsOpt;
    for (size_t i = 0; i < turns.size(); ++i) {
        const auto& c = turns[i].get_coordinates();
        REQUIRE(c.size() >= 2);
        double wr = turnWireRadius(turns[i]);
        requireCrossingOnCenterline(conductor->shape, placed(c[0], c[1]), wr,
                                    inPlaneA, inPlaneB,
                                    "turn " + turns[i].get_name() + " inner crossing");
        if (i + 1 < turns.size()) {
            auto add = turns[i].get_additional_coordinates();
            REQUIRE(add.has_value());
            REQUIRE(!add->empty());
            requireCrossingOnCenterline(conductor->shape,
                                        placed((*add)[0][0], (*add)[0][1]), wr,
                                        inPlaneA, inPlaneB,
                                        "turn " + turns[i].get_name() + " outer crossing");
        }
    }

    // Exact bore: wall contact is true tangency, zero interference within OCCT booleans.
    requireNoPairwiseOverlap(named, 1e-12);
    // CONFORMAL CONTRACT (femReady round wire): a connected mitre compound of valid solids,
    // no volumetric overlap between neighbours (see requireConformalConductor). The historical
    // single-MakePipe body is retired for femReady -- conformal-by-construction, ABT #490.
    requireConformalConductor(conductor->shape);

    // FEM terminal faces: the two free ends of the conductor are flat PLANAR discs (the
    // swept lead cylinder's end cap, no sphere), so downstream FEM can assign a current
    // BC on a planar surface. The wire is round and the whole conductor is otherwise
    // cylinders/tori/revolves/spheres, so the only planar faces are the two terminals.
    int planarFaces = 0;
    for (TopExp_Explorer exp(conductor->shape, TopAbs_FACE); exp.More(); exp.Next()) {
        BRepAdaptor_Surface sa(TopoDS::Face(exp.Current()));
        if (sa.GetType() == GeomAbs_Plane) ++planarFaces;
    }
    INFO("planar (terminal) faces on the conductor = " << planarFaces);
    REQUIRE(planarFaces >= 2);
    }
}

TEST_CASE("Real winding: toroidal RECTANGULAR wire threads the crossings", "[realwinding]") {
    // Rectangular wire on a toroid (single layer): each turn is built from per-primitive rect
    // solids (prisms + revolved poloidal elbows) oriented on the local AZIMUTHAL axis, then fused.
    // Every MKF inner/outer crossing must still lie on the copper (the section's inscribed circle
    // is min(w,h)/2 = turnWireRadius, so the 0.99*r probes stay inside whatever the orientation).
    for (auto mounting : {MAS::OrientationEnum::VERTICAL, MAS::OrientationEnum::HORIZONTAL}) {
    OpenMagnetics::SettingsGuard<MAS::OrientationEnum> mountingGuard(
        OpenMagnetics::Settings::GetInstance(), &OpenMagnetics::Settings::get_toroid_mounting,
        &OpenMagnetics::Settings::set_toroid_mounting, mounting);
    auto magneticJson = loadFixture("realwinding_toroid_rect.json");
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
    const auto mountFrame = mvb::MagneticBuilder::toroidMountingFrameOf(enriched);
    auto placed = [&](double cx, double cy) { return gp_Pnt(cx, 0.0, cy).Transformed(mountFrame.toExported); };
    const gp_Dir inPlaneA = gp_Dir(1, 0, 0).Transformed(mountFrame.toExported);
    const gp_Dir inPlaneB = gp_Dir(0, 0, 1).Transformed(mountFrame.toExported);

    mvb::MagneticBuilder builder;
    auto named = builder.buildAllNamed(enriched, true, 0,
                                       mvb::DEFAULT_WIRE_POLYGON_SEGMENTS,
                                       /*corePolygonSegments=*/0,
                                       /*paintCoating: display, the probes sit at the outer radius*/true, false, false, 0.0,
                                       /*useRealWindingGeometry=*/true, /*femReady=*/true);
    const auto* conductor = findConductor(named, "Primary parallel 0");
    REQUIRE(shapeVolume(conductor->shape) > 0.0);

    auto turnsOpt = enriched.get_coil().get_turns_description();
    REQUIRE(turnsOpt.has_value());
    const auto& turns = *turnsOpt;
    for (size_t i = 0; i < turns.size(); ++i) {
        const auto& c = turns[i].get_coordinates();
        REQUIRE(c.size() >= 2);
        double wr = turnWireRadius(turns[i]);
        requireCrossingOnCenterline(conductor->shape, placed(c[0], c[1]), wr,
                                    inPlaneA, inPlaneB,
                                    "turn " + turns[i].get_name() + " inner crossing");
        if (i + 1 < turns.size()) {
            auto add = turns[i].get_additional_coordinates();
            REQUIRE(add.has_value());
            REQUIRE(!add->empty());
            requireCrossingOnCenterline(conductor->shape,
                                        placed((*add)[0][0], (*add)[0][1]), wr,
                                        inPlaneA, inPlaneB,
                                        "turn " + turns[i].get_name() + " outer crossing");
        }
    }
    // Flat-wire-on-round-bore sagitta: a rectangular wire's FLAT inner face can't sit flush against
    // the round bore the way a round wire's tangent does -- placed tangent at its centre, its
    // corners dip into the core by ~(height/2)^2 / (2*boreRadius). That is a real, tiny (< 1e-3
    // mm^3) geometric artifact of flat wire on a curved bore, not an interference to fix, so the
    // core<->conductor tolerance here is looser than the round-wire toroid's exact-tangency 1e-12.
    requireNoPairwiseOverlap(named, 1e-9);
    }
}

// Count the solids in a named conductor body.
static int conductorSolidCount(const TopoDS_Shape& shape) {
    int n = 0;
    for (TopExp_Explorer exp(shape, TopAbs_SOLID); exp.More(); exp.Next()) ++n;
    return n;
}

TEST_CASE("Real winding: LITZ wire builds ONE continuous body", "[realwinding]") {
    // Litz flows through the round path as a bare bundle. Round column -> ONE single solid.
    auto magneticJson = loadFixture("realwinding_litz_round.json");
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
    mvb::MagneticBuilder builder;
    auto named = builder.buildAllNamed(enriched, true, 0, mvb::DEFAULT_WIRE_POLYGON_SEGMENTS,
                                       mvb::DEFAULT_CORE_POLYGON_SEGMENTS, /*paintCoating=*/false, false, false, 0.0,
                                       /*useRealWindingGeometry=*/true, /*femReady=*/true);
    const auto* conductor = findConductor(named, "Primary parallel 0");
    REQUIRE(shapeVolume(conductor->shape) > 0.0);
    REQUIRE(connectedSolidComponents(conductor->shape) == 1);    // FEM-ready CONNECTED conductor
    REQUIRE(BRepCheck_Analyzer(conductor->shape).IsValid());
}

TEST_CASE("Real winding: terminal rects are grouped by MKF's ConnectionKind, not by proximity", "[realwinding][terminal]") {
    // ABT #1336: 14_dab_xfmr_pm8770_n97's Primary parallel 1 (round wire, 0.855 mm OD; metres).
    // Both radial runs are ~15 mm long and centred on the window, so the EXIT's climb (at r 19.7 mm)
    // lies nearer the ENTRANCE run's centre than its own run's. Pairing each stub with the nearest
    // run handed it to the entrance and drew a radial jog MKF never planned.
    auto rect = [](OpenMagnetics::ConnectionKind kind, double x, double y, double w, double h) {
        OpenMagnetics::ConnectionReservedSpace s;
        s.winding = "Primary";
        s.parallel = 1;
        s.kind = kind;
        s.coordinates = {x, y};
        s.dimensions = {w, h};
        return s;
    };
    using K = OpenMagnetics::ConnectionKind;
    const auto inStub = rect(K::TERMINAL_ENTRANCE, 18.8475e-3, -20.99e-3, 0.855e-3, 0.863e-3);
    const auto inRun = rect(K::TERMINAL_ENTRANCE, 26.675e-3, -21.4223e-3, 15.655e-3, 0.855e-3);
    const auto outStub = rect(K::TERMINAL_EXIT, 19.7025e-3, -20.10e-3, 0.855e-3, 1.361e-3);
    const auto outRun = rect(K::TERMINAL_EXIT, 27.5e-3, -20.567e-3, 15.6e-3, 0.855e-3);
    // The premise: the exit stub IS nearer the entrance run.
    REQUIRE(std::hypot(outStub.coordinates[0] - inRun.coordinates[0], outStub.coordinates[1] - inRun.coordinates[1]) <
            std::hypot(outStub.coordinates[0] - outRun.coordinates[0], outStub.coordinates[1] - outRun.coordinates[1]));

    const std::vector<const OpenMagnetics::ConnectionReservedSpace*> rects{&inStub, &inRun, &outStub, &outRun};
    const auto [entrance, exit] = mvb::splitTerminalGroups(rects, "Primary parallel 1");
    CHECK(entrance == std::vector<const OpenMagnetics::ConnectionReservedSpace*>{&inStub, &inRun});
    CHECK(exit == std::vector<const OpenMagnetics::ConnectionReservedSpace*>{&outStub, &outRun});

    // A rect MKF did not tag as a terminal lead is refused, not guessed.
    const auto untagged = rect(K::U_ADJACENT, 19.7025e-3, -20.10e-3, 0.855e-3, 1.361e-3);
    CHECK_THROWS_WITH(mvb::splitTerminalGroups({&inStub, &inRun, &untagged, &outRun}, "Primary parallel 1"),
                      Catch::Matchers::ContainsSubstring("neither TERMINAL_ENTRANCE nor TERMINAL_EXIT"));
    // An exit lead with no entrance lead is refused.
    CHECK_THROWS_WITH(mvb::splitTerminalGroups({&outStub, &outRun}, "Primary parallel 1"),
                      Catch::Matchers::ContainsSubstring("exit lead but no entrance lead"));
}

TEST_CASE("Real winding: a flat strip's terminal stub shorter than the strip is wide is read as a stub", "[realwinding][terminal]") {
    // MKF's rects for a PQ 35/40 transformer's 8-turn secondary, a 5.645 x 0.4725 mm strip between litz
    // sections (w x h, metres): the climb from its section to the band above, and the radial
    // runs out of the window. Read by aspect alone the 3.77 mm climb was a run, the leads split
    // into three groups and the build was refused.
    mvb::LeadRectReading strip;
    strip.wireWidth = 5.645e-3;
    strip.wireHeight = 0.4725e-3;
    CHECK(mvb::leadRectIsAxial(5.65e-3, 3.77e-3, strip));     // short climb: a stub
    CHECK(mvb::leadRectIsAxial(5.65e-3, 17.9e-3, strip));     // long climb: a stub
    CHECK_FALSE(mvb::leadRectIsAxial(10.9e-3, 0.473e-3, strip));   // radial run
    // A sleeve thickens both the same and changes nothing.
    CHECK(mvb::leadRectIsAxial(5.65e-3 + 0.8e-3, 3.77e-3 + 0.8e-3, strip));
    CHECK_FALSE(mvb::leadRectIsAxial(10.9e-3 + 0.8e-3, 0.473e-3 + 0.8e-3, strip));
    // A rect no taller than the wire plus less than one wire thickness is no climb at all
    // (realwinding_rect_wire_rect: 5.1 x 1.26 mm for a 5.1 x 1.1 mm wire; read as a climb, MKF's
    // exit route went missing and "rectangular-column RECTANGULAR wire builds" was refused).
    mvb::LeadRectReading onEdge;
    onEdge.wireWidth = 5.1e-3;
    onEdge.wireHeight = 1.1e-3;
    CHECK_FALSE(mvb::leadRectIsAxial(5.1e-3, 1.26e-3, onEdge));
    // A round wire keeps the aspect rule: the long side is the travel.
    CHECK(mvb::leadRectIsAxial(0.5e-3, 3.0e-3));
    CHECK_FALSE(mvb::leadRectIsAxial(3.0e-3, 0.5e-3));
    // A foil: every rect is sheet-tall, the stub is the one a sheet thick (two_switch_forward).
    mvb::LeadRectReading foil;
    foil.foilRadial = 0.2e-3;
    CHECK(mvb::leadRectIsAxial(0.200e-3, 39.205e-3, foil));
    CHECK_FALSE(mvb::leadRectIsAxial(5.012e-3, 25.935e-3, foil));
}

TEST_CASE("Real winding: round-column RECTANGULAR wire is ONE body", "[realwinding]") {
    // 03_buck (PQ32, 3x0.5 mm rectangular wire) -> fixed-binormal single solid.
    auto magneticJson = loadFixture("realwinding_rect_wire_round.json");
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
    mvb::MagneticBuilder builder;
    auto named = builder.buildAllNamed(enriched, true, 0, mvb::DEFAULT_WIRE_POLYGON_SEGMENTS,
                                       mvb::DEFAULT_CORE_POLYGON_SEGMENTS, /*paintCoating=*/false, false, false, 0.0,
                                       /*useRealWindingGeometry=*/true, /*femReady=*/true);
    const auto* conductor = findConductor(named, "Primary parallel 0");
    REQUIRE(shapeVolume(conductor->shape) > 0.0);
    // ONE CONNECTED conductor: the per-run rect compound welds/touches into one component
    // (the whole-spine single body creased at the wrap->lead fillet; see 03_buck).
    REQUIRE(connectedSolidComponents(conductor->shape) == 1);
    REQUIRE(BRepCheck_Analyzer(conductor->shape).IsValid());
}

TEST_CASE("Real winding: rectangular-column RECTANGULAR wire builds", "[realwinding]") {
    // 18_stacked (E70, 5x1 mm), on the custom former whose column corner radius (9.9925 mm) is
    // the minimum its on-edge wire can be wound round under IEC 60317-0-2 (ABT #1303; the design
    // on the 0 mm 'basic' former is refused by MKF ABT #1290 before any geometry is drawn).
    // The per-turn racetrack solids: its copper turns TOUCH, so the fuse
    // would short them into a brick -- the per-turn compound is kept (correct), so it is multi-solid
    // BY DESIGN. Assert only that it builds valid positive-volume copper for every turn.
    auto magneticJson = loadFixture("realwinding_rect_wire_rect.json");
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
    mvb::MagneticBuilder builder;
    auto named = builder.buildAllNamed(enriched, true, 0, mvb::DEFAULT_WIRE_POLYGON_SEGMENTS,
                                       mvb::DEFAULT_CORE_POLYGON_SEGMENTS, /*paintCoating=*/false, false, false, 0.0,
                                       /*useRealWindingGeometry=*/true, /*femReady=*/true);
    const auto* conductor = findConductor(named, "Primary parallel 0");
    REQUIRE(shapeVolume(conductor->shape) > 0.0);
    REQUIRE(conductorSolidCount(conductor->shape) >= 1);
}

// ABT #1271. THE LEAD CORNER MUST CLOSE ONTO THE WRAP STRAIGHT IT MEETS.
// The entrance/exit lead corner arc is built FLAT (constant axial coordinate) while the wrap
// straight it joins carries the helical advance (dy/ds = 5.88e-3 on this design, 0.34 deg; it was
// 6.394e-3 on the 0 mm former the defect was first measured on).
// Each piece's cap is square to its OWN axis, so unless the coplanar-cap shear reaches this
// junction the two cap planes cross at mid-thickness and leave a re-entrant wedge: the junction's
// single 1.000 mm THICKNESS edge comes out as TWO 0.500 mm halves (twelve of them over the two
// leads), the section never closes into a 4-curve W-T-W-T ring, and AlfFEM's mapped-hex path
// correctly refuses the design (8 incomplete rings, 2 blocks of 12 faces instead of 6).
// The wedge is ~0.0043 mm^3 against a solid of tens of thousands, so a volume or
// builds-without-throwing check CANNOT see it and passes with the shear reverted -- which is why
// this asserts the junction CLOSES: no straight edge of the conductor measures half the wire
// thickness. Fixture: realwinding_rect_wire_rect.json is 18_stacked itself (E 70/33/32 x2,
// 30 turns of 5 x 1 mm rectangular wire), the design the defect was measured on, now on its
// derived custom former (ABT #1303). Revert-checked on that former: with the shear gated back
// to BOTH sides being leads, this test fails with 12 half-thickness (0.5 mm) edges at the two
// lead-corner junctions (x = +-2.6005 mm), and passes with the gate as it is.
TEST_CASE("Real winding: the lead corner closes onto the wrap straight (no half-thickness edges)",
          "[realwinding][abt1271]") {
    auto magneticJson = loadFixture("realwinding_rect_wire_rect.json");
    const double wireThickness = magneticJson.at("coil")
                                     .at("functionalDescription")[0]
                                     .at("wire")
                                     .at("conductingHeight")
                                     .at("nominal")
                                     .get<double>();
    REQUIRE(wireThickness == Catch::Approx(0.001));   // else the 0.5 mm signature below is wrong
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
    mvb::MagneticBuilder builder;
    // paintCoating=false: the CONDUCTING footprint, which is what the FEM product is drawn at
    // (ABT #1261) and what the half-thickness signature below is stated in. Drawn at the coated
    // envelope the same defect measures half of the OUTER height instead, and a 0.5 mm test would
    // look green over it.
    auto named = builder.buildAllNamed(enriched, true, 0, mvb::DEFAULT_WIRE_POLYGON_SEGMENTS,
                                       mvb::DEFAULT_CORE_POLYGON_SEGMENTS, /*paintCoating=*/false,
                                       false, false, 0.0,
                                       /*useRealWindingGeometry=*/true, /*femReady=*/true);
    const auto* conductor = findConductor(named, "Primary parallel 0");
    REQUIRE(shapeVolume(conductor->shape) > 0.0);

    TopTools_IndexedMapOfShape edges;
    TopExp::MapShapes(conductor->shape, TopAbs_EDGE, edges);
    REQUIRE(edges.Extent() > 0);
    std::ostringstream halves;
    int halfCount = 0, fullCount = 0;
    for (int i = 1; i <= edges.Extent(); ++i) {
        const TopoDS_Edge& e = TopoDS::Edge(edges(i));
        if (BRep_Tool::Degenerated(e)) continue;
        BRepAdaptor_Curve curve(e);
        if (curve.GetType() != GeomAbs_Line) continue;   // only the straight section edges
        GProp_GProps lp;
        BRepGProp::LinearProperties(e, lp);
        // Whole thickness edges must dominate -- if the conductor were drawn at some other
        // thickness (the coated envelope, say) the half-thickness signature below would be
        // measured against the wrong number and the test would pass over the defect.
        if (std::abs(lp.Mass() - wireThickness) < 2e-6) ++fullCount;
        // Half the THICKNESS, to 2 um -- the split-thickness edge the crossing caps produce.
        if (std::abs(lp.Mass() - wireThickness / 2.0) > 2e-6) continue;
        ++halfCount;
        const gp_Pnt c = lp.CentreOfMass();
        halves << "\n  " << lp.Mass() * 1e3 << " mm edge at (" << c.X() * 1e3 << ","
               << c.Y() * 1e3 << "," << c.Z() * 1e3 << ") mm";
    }
    INFO("conductor drawn with " << fullCount << " full-thickness ("
                                 << wireThickness * 1e3 << " mm) straight edges");
    REQUIRE(fullCount > 100);   // 30 turns x 4 corners: the section thickness edges are there
    INFO("half-thickness (" << wireThickness / 2.0 * 1e3 << " mm) straight edges: " << halfCount
                            << halves.str());
    REQUIRE(halfCount == 0);
}

// ABT #1266. A FACETED STRAIGHT MUST CARRY ONLY THE MODEL'S OWN CONFUSION.
// Every faceted straight is a ruled prism between two cap polygons, and every side of it is an
// exact planar trapezoid -- vertex i of the start cap joined to its own translate along the axis --
// so the loft has nothing to approximate. Lofted in METRES it nevertheless came back with
// 3.6-8.6 um edge and vertex tolerances (OCCT's approximation tolerances are absolute and
// calibrated for millimetre models). On 02_flyback --segments 12 those were the seed of the four
// ~11.85 um BOPAlgo self-intersections: grown by the booleans that met them, swallowed by the
// one-body close's 20 um sliver repair, exposed by the STEP round trip that dropped them.
//
// THE FIXTURE IS THE REAL PIECE, not a stand-in. The two caps below are 'exit lead seg 0' of
// 02_flyback_efd25_3c95's 'Primary parallel 0', read out of the one-body close's pristine operand
// dump (MVB_ONE_BODY_DUMP) on origin/main 0a7fae1-lineage code: 12 vertices each, lateral edges
// parallel to 1e-15 rad, start cap on the mitre plane of the wrap->lead corner, end cap flat at the
// lead's end. That exact piece shipped at 8.302e-6 m; lofted in metres from these vertices it
// reproduces 8.302e-6 to the last digit, lofted in millimetres it comes out at confusion.
// A synthetic axis-aligned corner (tried first) does NOT reproduce the inflation and passes with
// the fix reverted -- which is why the real vertices are used. Revert the millimetre-frame loft
// in loftRuledPrism and this fails at ~8.3 um.
TEST_CASE("Real winding: a faceted straight is lofted at the model's confusion (ABT #1266)",
          "[realwinding][abt1266]") {
    const std::vector<gp_Pnt> startCap{
        {0.00019936538827139801, 0.0082500498605331506, -0.00489224680466955},
        {0.00016469556061180299, 0.0083475996977821106, -0.0048492851906924697},
        {8.5895690489285395e-05, 0.00841474542114495, -0.0047649829844652603},
        {-1.59198605331505e-05, 0.0084334953882714003, -0.0046619288940666602},
        {-0.000113469697782113, 0.0083988255606118004, -0.0045677361797957098},
        {-0.000180615421144953, 0.0083200256904892803, -0.0045076437033741996},
        {-0.00019936538827139801, 0.0082182101394668496, -0.0044977531953304499},
        {-0.00016469556061180299, 0.0081206603022178896, -0.0045407148093075302},
        {-8.5895690489283701e-05, 0.0080535145788550398, -0.0046250170155347397},
        {1.59198605331505e-05, 0.0080347646117285999, -0.0047280711059333397},
        {0.00011346969778211201, 0.0080694344393881998, -0.0048222638202042901},
        {0.000180615421144953, 0.0081482343095107095, -0.0048823562966258003}};
    std::vector<gp_Pnt> endCap;
    for (const auto& p : startCap) endCap.emplace_back(p.X(), p.Y(), -0.0072019999999997503);

    std::string why;
    const TopoDS_Shape prism = mvb::loftRuledPrism(startCap, endCap, &why);
    INFO("loftRuledPrism: " << (prism.IsNull() ? why : std::string("built")));
    REQUIRE_FALSE(prism.IsNull());
    REQUIRE(BRepCheck_Analyzer(prism).IsValid());
    // It IS that piece: 12 sides + 2 caps, one solid.
    int faces = 0, solids = 0;
    for (TopExp_Explorer e(prism, TopAbs_FACE); e.More(); e.Next()) ++faces;
    for (TopExp_Explorer e(prism, TopAbs_SOLID); e.More(); e.Next()) ++solids;
    REQUIRE(faces == 14);
    REQUIRE(solids == 1);

    double worst = 0.0;
    for (TopExp_Explorer e(prism, TopAbs_VERTEX); e.More(); e.Next())
        worst = std::max(worst, BRep_Tool::Tolerance(TopoDS::Vertex(e.Current())));
    for (TopExp_Explorer e(prism, TopAbs_EDGE); e.More(); e.Next())
        worst = std::max(worst, BRep_Tool::Tolerance(TopoDS::Edge(e.Current())));
    INFO("loosest sub-shape tolerance " << worst << " m; Precision::Confusion() = "
                                        << Precision::Confusion() << " m (shipped: 8.302e-6 m)");
    // Confusion is the model's own resolution; the factor only absorbs its last-bit rounding.
    CHECK(worst <= Precision::Confusion() * (1.0 + 1e-9));
}

TEST_CASE("Real winding: MULTI-LAYER spread 3-winding toroidal CMC builds clean",
          "[realwinding]") {
    // A spread 3-winding toroidal CMC with TWO rings per 120-degree section
    // (realwinding_cmc_3w_2layer: 18 turns of 1.4 mm wire per winding). Multilayer
    // toroidal builds once MKF's non-physical outer crossings are corrected on the
    // builder side (MKF ABT #231): each outer ring's outer crossing is re-placed at the
    // physical radial stack (ring 0 outer + ring*OD) AND at the inner crossing's azimuth
    // — MKF staggers outer-ring outer angles out of sequence, which would cross
    // consecutive turns' top chords (and the gate exempts consecutive wraps, so it slips
    // through). Ring returns are depth-staggered under the core. The three windings must
    // be fully independent bodies with two layers each.
    auto magneticJson = loadFixture("realwinding_cmc_3w_2layer.json");
    // Fixture sanity via the CLASSIC path (the real-winding enrichment refuses this layout,
    // asserted below): 2 rings per section, else the test is vacuous.
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, false);
    {
        auto layers = enriched.get_coil().get_layers_description();
        REQUIRE(layers.has_value());
        int primaryConductionLayers = 0;
        for (const auto& L : *layers)
            if (L.get_type() == MAS::ElectricalType::CONDUCTION &&
                !L.get_partial_windings().empty() &&
                L.get_partial_windings()[0].get_winding() == "Primary")
                ++primaryConductionLayers;
        REQUIRE(primaryConductionLayers == 2);
    }

    // TWO-LAYER sections bury the inner layer's entrance: ring 2 nests one wire OD inside
    // ring 1 (crossings 1.47 mm apart at a 1.4 mm envelope -- the TURNS are legal), but every
    // straight-dressed lead path from ring 1's start crossing is then blocked by ring 2's
    // returns. A real winder lays the lead FIRST and winds layer 2 around it -- rigid MAS turn
    // geometry cannot express that (lead-space reservation is the layout's job, MKF ABT #187),
    // so the routed-lead builder must REFUSE loudly rather than emit overlapping copper.
    // FULL 2-layer build, end-to-end validated. The chain that makes it possible (all in MKF's
    // layout, per Alf's ruling that the final 3D must come out non-crossing from the winder):
    // (1) the INPUT-CONNECTION ANGULAR CORRIDOR -- rings after the first surrender the
    // connection parallels' angular slots at the section-start edge (span shrunk + shifted),
    // so no later ring places a station behind the connection; (2) per-ring capacity measured
    // at the ring's own radius (kills the ABT #563 overhang); (3) the outer-crossing sweep
    // discards candidates whose implied 3D runs would cross a connection vertical. Measured
    // layout here: ring 0 holds 10 stations from the entrance, ring 1 starts one corridor
    // later -- and the leads route with the classic 90-degree drop.
    enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);

    mvb::MagneticBuilder builder;
    // CMC spread windings stay on the fast drawing compound (femReady=false): the test only asserts
    // the three windings don't overlap EACH OTHER, which the per-run compound already satisfies.
    auto named = builder.buildAllNamed(enriched, false, 0,
                                       mvb::DEFAULT_WIRE_POLYGON_SEGMENTS,
                                       /*corePolygonSegments=*/0, /*paintCoating=*/false, false, false, 0.0,
                                       /*useRealWindingGeometry=*/true, /*femReady=*/false);
    const char* names[] = {"Primary parallel 0", "Secondary parallel 0",
                           "Tertiary parallel 0"};
    std::vector<const mvb::NamedShape*> conductors;
    for (const char* n : names) conductors.push_back(findConductor(named, n));
    for (size_t i = 0; i < conductors.size(); ++i)
        for (size_t j = i + 1; j < conductors.size(); ++j) {
            double v = commonVolume(conductors[i]->shape, conductors[j]->shape);
            INFO("winding-winding overlap '" << names[i] << "' vs '" << names[j]
                                             << "' = " << v);
            REQUIRE(v <= 1e-12);
        }
    requireNoPairwiseOverlap(named, 1e-12);
}

TEST_CASE("Real winding: single-layer spread 3-winding toroidal CMC builds clean",
          "[realwinding]") {
    auto magneticJson = loadFixture("realwinding_cmc_3w_1layer.json");
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, true);

    mvb::MagneticBuilder builder;
    // CMC spread windings stay on the fast drawing compound (femReady=false): the test only asserts
    // the three windings don't overlap EACH OTHER, which the per-run compound already satisfies.
    auto named = builder.buildAllNamed(enriched, false, 0,
                                       mvb::DEFAULT_WIRE_POLYGON_SEGMENTS,
                                       /*corePolygonSegments=*/0, /*paintCoating=*/false, false, false, 0.0,
                                       /*useRealWindingGeometry=*/true, /*femReady=*/false);

    // One continuous conductor per winding (three windings, each spread over its own
    // ~120-degree arc), all fully independent copper bodies.
    const char* names[] = {"Primary parallel 0", "Secondary parallel 0",
                           "Tertiary parallel 0"};
    std::vector<const mvb::NamedShape*> conductors;
    for (const char* n : names) conductors.push_back(findConductor(named, n));
    for (size_t i = 0; i < conductors.size(); ++i)
        for (size_t j = i + 1; j < conductors.size(); ++j) {
            double v = commonVolume(conductors[i]->shape, conductors[j]->shape);
            INFO("winding-winding overlap '" << names[i] << "' vs '" << names[j]
                                             << "' = " << v);
            REQUIRE(v <= 1e-12);
        }
    requireNoPairwiseOverlap(named, 1e-12);
}

TEST_CASE("Real winding: pre-enriched input with the flag on throws", "[realwinding]") {
    auto magneticJson = loadFixture("realwinding_round_U.json");
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, false);

    // Round-trip to a MAS::Magnetic that carries the geometricalDescription.
    json enrichedJson;
    to_json(enrichedJson, enriched);
    MAS::Magnetic masMagnetic = enrichedJson.get<MAS::Magnetic>();
    REQUIRE(masMagnetic.get_core().value().get_geometrical_description().has_value());

    mvb::MagneticBuilder builder;
    REQUIRE_THROWS_WITH(
        builder.buildAllNamed(masMagnetic, true, 0, mvb::DEFAULT_WIRE_POLYGON_SEGMENTS,
                              mvb::DEFAULT_CORE_POLYGON_SEGMENTS, /*paintCoating=*/false, false, false, 0.0,
                              /*useRealWindingGeometry=*/true),
        Catch::Matchers::ContainsSubstring("geometricalDescription"));
}

// ABT #646 — a design that could not be routed until the layout was re-wound.
//
// A real user design: E 16/8/8, N87-class 95, one winding, 12 turns of Synthesized Litz
// 31x0.100mm, 2 conduction layers. Real winding used to refuse it, because the Primary
// entrance lead and an inter-layer dragback were COINCIDENT — centreline distance 8.3e-19 m,
// i.e. exactly zero, against 0.000802 m required.
//
// The cause was upstream and not in the router: MKF's magnetic_autocomplete only wound a coil
// that had no turnsDescription, so a design arriving already wound kept a layout laid out
// WITHOUT the connection corridors. Layer 1 spanned the full 10.2 mm window with a turn sitting
// exactly on the input connection's reserved rectangle, and the router was handed turn positions
// that had never reserved a slot for the lead it then had to route. MKF 90594876 re-winds when
// real winding is asked for; layer 1 comes back one wire slot shorter at the bottom and the
// conductor routes.
//
// This asserts the ROUTE, not the refusal: a design that regresses to a collision here is a
// layout regression, and the exception text will say exactly which two runs met.
TEST_CASE("Real winding: the ABT #646 litz design routes once the layout is re-wound",
          "[realwinding][abt646]") {
    auto magneticJson = loadFixture("realwinding_e16_litz_2layer_leadcollision.json");
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
    mvb::MagneticBuilder builder;

    // Idealised loops were never affected: the defect was in the routed conductor.
    REQUIRE_NOTHROW(builder.buildAllNamed(enriched, true, 0, mvb::DEFAULT_WIRE_POLYGON_SEGMENTS,
                                          mvb::DEFAULT_CORE_POLYGON_SEGMENTS, true));

    std::vector<mvb::NamedShape> named;
    REQUIRE_NOTHROW(named = builder.buildAllNamed(enriched, true, 0, /*wireSeg=*/0,
                                                  mvb::DEFAULT_CORE_POLYGON_SEGMENTS, true, false,
                                                  false, 0.0, /*useRealWindingGeometry=*/true));
    REQUIRE_FALSE(named.empty());

    // The re-wound layer must actually be shorter than the window — that is the fix, and a
    // full-height layer would mean the corridors were not reserved even if nothing collided.
    auto enrichedCoil = enriched.get_coil();
    auto layers = enrichedCoil.get_layers_description().value();
    double windowHeight = enrichedCoil.resolve_bobbin()
                              .get_processed_description().value()
                              .get_winding_windows()[0].get_height().value();
    bool anyShortened = false;
    for (const auto& layer : layers) {
        if (layer.get_type() != MAS::ElectricalType::CONDUCTION) continue;
        if (layer.get_dimensions()[1] < windowHeight - 1e-9) anyShortened = true;
    }
    INFO("window height " << windowHeight);
    CHECK(anyShortened);
}

// The routed conductors, exported so the winding can be inspected in CAD. No collision gate is
// skipped here any more: this design routes, so the file is real geometry.
TEST_CASE("Real winding: export the ABT #646 design",
          "[realwinding][abt646][diagnostic]") {
    auto magneticJson = loadFixture("realwinding_e16_litz_2layer_leadcollision.json");
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);

    mvb::MagneticBuilder builder;
    auto all = builder.buildAllNamed(enriched, /*includeBobbin=*/true, 0, /*wireSeg=*/0,
                                     mvb::DEFAULT_CORE_POLYGON_SEGMENTS, /*paintCoating=*/false,
                                     false, false, 0.0, /*useRealWindingGeometry=*/true);
    REQUIRE_FALSE(all.empty());
    const std::string path = outputPath("abt646_e16_litz_realwinding.step");
    REQUIRE(mvb::exportSTEP(all, path));
    WARN("ABT #646 real-winding geometry written to " << path);
}

TEST_CASE("Real winding: a DRAWN toroid (no femReady) is the conformal mitre compound, no copper in copper",
          "[realwinding][toroid][drawn]") {
    // The corpus design 05_pfc_inductor_t4020_hf60 exactly as the gate takes it: the MAS example,
    // MKF autocomplete, `mvbpp_step_generator --real` (drawing, femReady=false). A drawn toroid used
    // to be routed around the conformal assembler to the legacy per-run compound: per-turn pipes
    // and per-primitive cylinders joined by wire-radius spheres, each sphere half inside both of
    // its neighbours (0.134 of its 0.268 mm^3), so `mvbpp_stepcheck --audit` found 257 copper
    // self-overlaps and 48 overlaps in this one conductor. Drawn, it must be what FEM gets: abutting
    // pieces, no point strictly inside two of them.
    std::ifstream f(std::string(MAS_EXAMPLES_DIR) + "/05_pfc_inductor_t4020_hf60.json");
    REQUIRE(f.good());
    json j = json::parse(f);
    auto enriched = mvb::magnetic_autocomplete_safe(j.contains("magnetic") ? j.at("magnetic") : j,
                                                    /*useRealWindingGeometry=*/true);
    mvb::MagneticBuilder builder;
    auto named = builder.buildAllNamed(enriched, /*includeBobbin=*/true, /*symmetryPlanes=*/0,
                                       mvb::DEFAULT_WIRE_POLYGON_SEGMENTS,
                                       mvb::DEFAULT_CORE_POLYGON_SEGMENTS, /*paintCoating=*/false,
                                       /*emitCoatingShells=*/false, /*includeInsulation=*/false,
                                       /*coreCoatingThickness=*/0.0,
                                       /*useRealWindingGeometry=*/true, /*femReady=*/false);
    const auto* conductor = findConductor(named, "Primary parallel 0");
    REQUIRE(conductor != nullptr);
    requireConformalConductor(conductor->shape);
}

TEST_CASE("Real winding: FEM dense toroid is a conformal (non-overlapping) mitre compound",
          "[realwinding]") {
    // A 60-turn toroid is too dense for the single-solid MakePipe sweep to close on its packed hole
    // spine, so femReady=true builds the CONFORMAL mitre-jointed compound instead: each primitive is
    // its own round solid, and neighbours are sliced on their shared angle-bisector plane so they
    // ABUT on a coincident elliptical face rather than interpenetrating. This is the FEM-meshable
    // (no double material) form of a winding that cannot be a single solid.
    auto magneticJson = loadFixture("realwinding_toroid_3in.json");
    // At the fixture's full 60 turns the hole packs TWO layers. Historically this was a hard
    // refusal (no lead corridor anywhere); with MKF's input-connection angular corridor the
    // second ring now starts one corridor past the entrance, the layout re-flows, and the FULL
    // 60-turn build goes through validated -- assert exactly that.
    {
        auto denseEnriched =
            mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
        mvb::MagneticBuilder denseBuilder;
        auto denseNamed =
            denseBuilder.buildAllNamed(denseEnriched, true, 0, mvb::DEFAULT_WIRE_POLYGON_SEGMENTS,
                                       0, /*paintCoating=*/false, false, false, 0.0,
                                       /*useRealWindingGeometry=*/true, /*femReady=*/true);
        const auto* denseConductor = findConductor(denseNamed, "Primary parallel 0");
        REQUIRE(denseConductor != nullptr);
        requireConformalConductor(denseConductor->shape);
    }
    // The conformal mitre-compound structure is exercised at the densest ROUTABLE packing of
    // the same core/wire: 30 turns = a full single layer (rim gap 0.3 mm).
    magneticJson["coil"]["functionalDescription"][0]["numberTurns"] = 30;
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);

    mvb::MagneticBuilder builder;
    auto named = builder.buildAllNamed(enriched, true, 0, mvb::DEFAULT_WIRE_POLYGON_SEGMENTS,
                                       /*corePolygonSegments=*/0, /*paintCoating=*/false, false, false, 0.0,
                                       /*useRealWindingGeometry=*/true, /*femReady=*/true);
    const auto* conductor = findConductor(named, "Primary parallel 0");
    REQUIRE(conductor != nullptr);

    int nSolids = solidCount(conductor->shape);
    // WAS `nSolids > 1`: MakePipe cannot close this dense toroid, so the assembler left it a
    // multi-solid conformal compound and the test pinned that. ABT #1265 then closed the
    // assembly with a glued fuse ("an object per wire to simulate in FEM"), and this conductor
    // now comes out as ONE body -- 132 pieces into 1 on the CMC, 69 on the buck. The old
    // assertion was pinning the emission strategy; what the test is FOR is that the conductor is
    // not a heap of disconnected per-turn loops (see solidCount's comment above), and one body
    // satisfies that completely. So: one body when the close succeeds, and when it does not, the
    // compound must still be conformal -- which is what the next line checks either way.
    REQUIRE(nSolids >= 1);
    // Connected + per-solid valid + neighbours abut WITHOUT interpenetration. The overlap probe
    // is the junction-grid classifier, NOT BRepAlgoAPI_Common: Common on abutting BSpline pipe
    // pairs of this toroid ground >10 min/pair in 2d-extrema root-finding or returned !IsDone
    // (both measured here) -- the exact OCC-boolean pathology the conformal build avoids.
    if (nSolids > 1) requireConformalConductor(conductor->shape);
}

TEST_CASE("Real winding: export the 8t x 2p multi-parallel design",
          "[realwinding][abt685][diagnostic]") {
    // ABT #685 before/after comparison (Alf: "can you show me one STEP from before and one from
    // after"). MVB_STEP_OUT names the file so the same binary can write both sides of a
    // rebuild; MVB_LEAD_NO_VALIDATE skips the collision gate when the point IS to look at a
    // collision.
    auto magneticJson = loadFixture("realwinding_round_2p.json");
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);

    mvb::MagneticBuilder builder;
    auto all = builder.buildAllNamed(enriched, /*includeBobbin=*/true, 0, /*wireSeg=*/0,
                                     mvb::DEFAULT_CORE_POLYGON_SEGMENTS, /*paintCoating=*/false,
                                     false, false, 0.0, /*useRealWindingGeometry=*/true);
    REQUIRE_FALSE(all.empty());
    const char* out = std::getenv("MVB_STEP_OUT");
    const std::string path = out ? out : outputPath("abt685_multiparallel.step");
    REQUIRE(mvb::exportSTEP(all, path));
    WARN("8t x 2p real-winding geometry written to " << path);
}

TEST_CASE("TMP failing-case export and overlap location", "[tmpfail]") {
    auto magneticJson = loadFixture("realwinding_round_2p.json");
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, true);
    mvb::MagneticBuilder builder;
    auto named = builder.buildAllNamed(enriched, true, 0, mvb::DEFAULT_WIRE_POLYGON_SEGMENTS,
                                       mvb::DEFAULT_CORE_POLYGON_SEGMENTS, /*paintCoating=*/false, false, false, 0.0,
                                       true);
    const mvb::NamedShape* p0 = nullptr;
    const mvb::NamedShape* p1 = nullptr;
    for (const auto& ns : named) {
        if (ns.name == "Primary parallel 0") p0 = &ns;
        if (ns.name == "Primary parallel 1") p1 = &ns;
    }
    REQUIRE(p0);
    REQUIRE(p1);
    // Solids in EXPORT ORDER — the order a STEP viewer numbers them ("Primary parallel 0",
    // then 001, 002, ...). Prim indices are not it: degenerate slivers are pruned first.
    auto solidsOf = [](const TopoDS_Shape& sh) {
        std::vector<TopoDS_Shape> out;
        for (TopExp_Explorer e(sh, TopAbs_SOLID); e.More(); e.Next()) out.push_back(e.Current());
        return out;
    };
    const auto s0 = solidsOf(p0->shape);
    const auto s1 = solidsOf(p1->shape);
    auto nameOf = [](const char* base, size_t k) {
        char buf[64];
        if (k == 0) std::snprintf(buf, sizeof buf, "%s", base);
        else std::snprintf(buf, sizeof buf, "%s%02zu", base, k);
        return std::string(buf);
    };
    std::fprintf(stderr, "[solids] Primary parallel 0: %zu solids, Primary parallel 1: %zu\n",
                 s0.size(), s1.size());
    for (size_t a = 0; a < s0.size(); ++a) {
        for (size_t b = 0; b < s1.size(); ++b) {
            Bnd_Box ba, bb;
            BRepBndLib::Add(s0[a], ba);
            BRepBndLib::Add(s1[b], bb);
            if (ba.IsOut(bb)) continue;
            BRepAlgoAPI_Common common(s0[a], s1[b]);
            if (!common.IsDone()) continue;
            const double v = shapeVolume(common.Shape());
            if (v <= 1e-15) continue;
            std::fprintf(stderr, "[hit] %-24s  vs  %-24s   common = %.4e mm3\n",
                         nameOf("Primary parallel 0", a).c_str(),
                         nameOf("Primary parallel 1", b).c_str(), v * 1e9);
        }
    }
}

// ABT #353 -- NO ROUTED COPPER IN THE FLANGE. The WE-TI 7447720470 drum is the design the ticket
// was filed on: its winding groove runs y = [-3.2488, +3.2488] mm and its flanges fill the bands
// beyond that (the bottom one out to r = 3.898 mm, the top one to r = 2.498 mm), so anything a
// router places "just below the winding" is inside ferrite. The Z end-run planner did exactly
// that -- its duck plane came from the copper ring inventory alone and sat 0.23 mm below the
// groove floor, with the wire 0.44 mm into the flange -- and it now classifies every candidate
// lane against the core solids instead (planZEndRuns). This is the design-level pin: what MVB++
// routes on this drum stays in the groove.
//
// SCOPE (Alf, 2026-08-23): copper touching the core is a filling-factor consequence of what the
// user asked for, not something the builder vetoes -- there is deliberately no general
// copper-vs-core refusal in the build. What is pinned here is MVB++'s own PLACEMENT on a design
// whose turns fit their window with room to spare; a failure means a router put copper in the
// ferrite, and is not to be relaxed away.
//
// Deliberately on the PATH (centreline) API: it exercises the same routing as the solid build
// without depending on wire assembly, so a defect in the assembler cannot mask -- or fake -- a
// routing regression.
TEST_CASE("Real winding: the drum's connections stay out of the core flange (ABT #353)",
          "[realwinding]") {
    auto magneticJson = loadFixture("realwinding_drum_we_ti.json");
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);

    mvb::MagneticBuilder builder;
    // Hands the core solids down to ConductorBuilder as routing obstacles.
    auto paths = builder.buildRealWindingPaths(enriched);
    REQUIRE(!paths.empty());
    auto coreShapes = builder.buildCoreNamed(enriched.get_core());
    REQUIRE(!coreShapes.empty());

    // The obstacle, measured from the CORE SOLID itself rather than from any dimension in the
    // fixture: the flange radius is the core's own bounding radius, and the groove floor/ceiling
    // are found by walking the axis of the winding band until the classifier reports material.
    // Nothing here can be defused by editing a number in the JSON.
    double flangeR = 0.0;
    for (const auto& ns : coreShapes) {
        Bnd_Box bx;
        BRepBndLib::Add(ns.shape, bx);
        double x0, y0, z0, x1, y1, z1;
        bx.Get(x0, y0, z0, x1, y1, z1);
        flangeR = std::max({flangeR, std::abs(x0), std::abs(x1), std::abs(z0), std::abs(z1)});
    }
    REQUIRE(flangeR > 0.0);

    std::vector<std::unique_ptr<BRepClass3d_SolidClassifier>> cls;
    for (const auto& ns : coreShapes)
        for (TopExp_Explorer se(ns.shape, TopAbs_SOLID); se.More(); se.Next())
            cls.push_back(std::make_unique<BRepClass3d_SolidClassifier>(se.Current()));
    REQUIRE(!cls.empty());
    auto material = [&](double x, double y, double z) {
        for (auto& c : cls) {
            c->Perform(gp_Pnt(x, y, z), 1e-9);
            if (c->State() == TopAbs_IN) return true;
        }
        return false;
    };

    // The groove and the two flanges, MEASURED from the solid (this drum's flanges differ:
    // the bottom one is the full 7.8 mm OD, the top one only 5.0 mm). Walk the post's own
    // radius up and down until material starts -- that is the groove face -- then walk radially
    // inside each flange band to find how far that flange reaches.
    const double step = flangeR / 2000.0;
    double postR = 0.0;
    for (double r = step; r < flangeR; r += step)
        if (material(r, 0.0, 0.0)) postR = r;
    REQUIRE(postR > 0.0);
    const double rGroove = postR + 4.0 * step;
    REQUIRE(!material(rGroove, 0.0, 0.0));
    double yFloor = 0.0, yCeil = 0.0;
    for (double y = 0.0; y > -flangeR * 4.0; y -= step)
        if (material(rGroove, y, 0.0)) { yFloor = y + step; break; }
    for (double y = 0.0; y < flangeR * 4.0; y += step)
        if (material(rGroove, y, 0.0)) { yCeil = y - step; break; }
    REQUIRE(yFloor < 0.0);
    REQUIRE(yCeil > 0.0);
    double rBottomFlange = 0.0, rTopFlange = 0.0;
    for (double r = rGroove; r < flangeR + step; r += step) {
        if (material(r, yFloor - 4.0 * step, 0.0)) rBottomFlange = r;
        if (material(r, yCeil + 4.0 * step, 0.0)) rTopFlange = r;
    }
    REQUIRE(rBottomFlange > postR);
    REQUIRE(rTopFlange > postR);
    std::fprintf(stderr,
                 "[ABT353] drum measured from the solid: post r=%.4f mm, groove y=[%.4f, %.4f] "
                 "mm, bottom flange to r=%.4f mm, top flange to r=%.4f mm\n",
                 postR * 1e3, yFloor * 1e3, yCeil * 1e3, rBottomFlange * 1e3, rTopFlange * 1e3);

    int inFlange = 0, inCore = 0;
    double deepest = 0.0;   // worst excursion past a groove face, over the flange (metres)
    for (const auto& p : paths) {
        for (const auto& prim : p.prims) {
            for (const auto& q : prim) {
                const double r = std::hypot(q[0], q[2]);
                const double ux = r > 1e-12 ? q[0] / r : 1.0;
                const double uz = r > 1e-12 ? q[2] / r : 0.0;
                // (a) the ticket's own measurement: the wire TUBE reaching past the groove floor
                //     or ceiling while still under that side's flange is copper inside ferrite.
                {
                    const double over =
                        std::max(r <= rBottomFlange ? yFloor - (q[1] - p.wireRadius) : -1.0,
                                 r <= rTopFlange ? (q[1] + p.wireRadius) - yCeil : -1.0);
                    if (over > 1e-9) {
                        INFO("copper at r=" << r * 1e3 << " mm y=" << q[1] * 1e3
                                            << " mm reaches " << over * 1e3
                                            << " mm past the groove face (floor " << yFloor * 1e3
                                            << ", ceiling " << yCeil * 1e3 << " mm, flanges r="
                                            << rBottomFlange * 1e3 << "/" << rTopFlange * 1e3
                                            << " mm) in '" << p.name << "'");
                        ++inFlange;
                        deepest = std::max(deepest, over);
                    }
                }
                // (b) the general statement: no part of the wire tube is inside a core solid.
                const std::array<std::array<double, 3>, 5> probes{{
                    {q[0], q[1], q[2]},
                    {q[0], q[1] - p.wireRadius, q[2]},
                    {q[0], q[1] + p.wireRadius, q[2]},
                    {q[0] - ux * p.wireRadius, q[1], q[2] - uz * p.wireRadius},
                    {q[0] + ux * p.wireRadius, q[1], q[2] + uz * p.wireRadius}}};
                for (const auto& pr : probes) {
                    if (!material(pr[0], pr[1], pr[2])) continue;
                    INFO("copper at (" << q[0] * 1e3 << "," << q[1] * 1e3 << "," << q[2] * 1e3
                                       << ") mm has tube material inside the core, in '" << p.name
                                       << "'");
                    ++inCore;
                    break;
                }
            }
        }
    }
    std::fprintf(stderr, "[ABT353] deepest excursion into a flange band: %.4f mm\n",
                 deepest * 1e3);
    CHECK(inFlange == 0);
    CHECK(inCore == 0);
}

// A FOIL TERMINAL IS MKF'S AXIAL LEAD, WELDED TO ITS SHEET (ABT #1907, Alf 2026-10-18/19).
//
// The example states each foil end's lead: connections[].exit "axial" with the round
// connections[].leadConductor "Round 0.5 - Grade 1". MKF plans it (ConnectionRoute::axialLead):
// tangent to the sheet's outer face along the sheet's height, then along the column axis to the
// window edge's row -- half a lead diameter inside the edge, tangent to the flange, which it never
// crosses (Alf, 2026-11-06) -- where it turns 90 degrees and runs out along the layer axis; and the
// WELD STRIP that joins it to the sheet (AxialLead::weld), because tangent copper touches along a
// line only and carries no current. MVB++ draws exactly that and fuses sheet, strips and leads into
// the parallel's ONE body, whose only port caps are the lead tips. This holds every parallel to it:
// one valid solid, no lead body of its own and no solder anywhere; the lead drawn on the stated
// conductor's copper from MKF's attach to MKF's end row, its copper's top half a conductor above
// that row; a cap at each tip and none on the sheet's edges; and the strip at MKF's numbers,
// measured as the copper in the slab around the lead's rise: the sheet's, the lead's and the wedge
// the strip fills between them, which is set by MKF's width (a strip of another width, or none,
// changes it).
// 2026-11-15 (Alf, "Rewrite to #2291"): the test asserted the earlier plan -- the lead straight
// through the end face to one diameter past the flange -- in three places: the end itself, the
// body's extent along the column, and the slab, which it placed at the port cap (then on the rise,
// now at the tip of the radial run). Fixture unchanged.
TEST_CASE("Real winding: a foil terminal is MKF's axial lead, welded to its sheet into one body and "
          "turning out at the window edge",
          "[realwinding][foil]") {
    auto magneticJson = loadFixture("two_switch_forward_transformer_complete.json");
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
    const auto routes = enriched.get_mutable_coil().get_connection_layout().routes;
    const double wall = enriched.get_mutable_coil().resolve_bobbin().get_processed_description().value().get_wall_thickness();
    auto sheetWire = enriched.get_mutable_coil().resolve_wire(1);
    REQUIRE(sheetWire.get_type() == MAS::WireType::FOIL);
    const double sheetThickness = sheetWire.get_maximum_conducting_width();
    const double sheetHeight = sheetWire.get_maximum_conducting_height();

    mvb::MagneticBuilder builder;
    auto named = builder.buildAllNamed(enriched, /*includeBobbin=*/false, /*symmetryPlanes=*/0,
                                       /*wirePolygonSegments=*/0,
                                       mvb::DEFAULT_CORE_POLYGON_SEGMENTS,
                                       /*paintCoating=*/false, /*emitCoatingShells=*/false,
                                       /*includeInsulation=*/false, /*coreCoatingThickness=*/0.0,
                                       /*useRealWindingGeometry=*/true, /*femReady=*/true);
    for (const auto& ns : named) {
        INFO("solid '" << ns.name << "'");
        CHECK(ns.role != mvb::Role::Solder);
        CHECK(ns.name.find("solder") == std::string::npos);
        CHECK(ns.name.find(" entrance lead") == std::string::npos);
        CHECK(ns.name.find(" exit lead") == std::string::npos);
    }
    auto find = [&](const std::string& n) {
        for (const auto& ns : named)
            if (ns.name == n) return ns.shape;
        FAIL("no shape named '" << n << "' in the build");
        return TopoDS_Shape{};
    };

    int leads = 0;
    for (const auto& route : routes) {
        if (route.winding != "Secondary") continue;
        const bool entrance = route.kind == OpenMagnetics::ConnectionKind::TERMINAL_ENTRANCE;
        if (!entrance && route.kind != OpenMagnetics::ConnectionKind::TERMINAL_EXIT) continue;
        const std::string sheetName = "Secondary parallel " + std::to_string(route.parallel);
        INFO(sheetName << (entrance ? " entrance" : " exit"));
        REQUIRE(route.axialLead);
        const auto& axial = route.axialLead.value();
        const auto& weld = axial.weld;
        // MKF's plan is the stated conductor, through the flange, with its weld strip.
        CHECK(axial.outerDiameter > axial.conductingDiameter);
        CHECK(std::abs(axial.flangeOuterFace - axial.windowEdge) == Catch::Approx(wall).margin(1e-12));
        // The rise ends on the window edge's row, half an outer diameter inside the edge, and the lead turns there.
        CHECK(std::abs(axial.end - axial.windowEdge) == Catch::Approx(0.5 * axial.outerDiameter).margin(1e-12));
        CHECK(std::abs(axial.end) < std::abs(axial.windowEdge));
        CHECK(axial.radialLength > 0.0);
        REQUIRE(wall > 0.0);
        REQUIRE(weld.width > 0.0);
        REQUIRE(weld.layerTo > weld.layerFrom);

        // ONE body: sheet, both leads and both strips.
        const TopoDS_Shape body = find(sheetName);
        int solids = 0;
        for (TopExp_Explorer e(body, TopAbs_SOLID); e.More(); e.Next()) ++solids;
        REQUIRE(solids == 1);
        CHECK(BRepCheck_Analyzer(body).IsValid());
        // The lead is in it, up to MKF's end row: its radial run lies on that row, so the copper's own extent along
        // the column is the row plus half the lead's conductor.
        Bnd_Box bb;
        BRepBndLib::AddOptimal(body, bb, /*useTriangulation=*/false, /*useShapeTolerance=*/false);
        double bx0, by0, bz0, bx1, by1, bz1;
        bb.Get(bx0, by0, bz0, bx1, by1, bz1);
        CHECK((axial.end > 0 ? by1 : -by0) ==
              Catch::Approx(std::abs(axial.end) + 0.5 * axial.conductingDiameter).margin(1e-9));

        // Its port cap at this end: the lead's copper disc at MKF's end, at the lead's slot.
        const TopoDS_Shape cap = find(sheetName + " terminal " + std::to_string(entrance ? 0 : 1));
        GProp_GProps cp;
        BRepGProp::SurfaceProperties(cap, cp);
        const double r = 0.5 * axial.conductingDiameter;
        CHECK(cp.Mass() == Catch::Approx(std::numbers::pi * r * r).epsilon(1e-6));
        CHECK(cp.CentreOfMass().Y() == Catch::Approx(axial.end).margin(1e-9));
        CHECK(std::abs(cp.CentreOfMass().X()) == Catch::Approx(axial.alongFace).margin(1e-9));
        // The cap is the tip of the radial run. The rise is the lead's cylinder along the column axis at this slot:
        // its own axis gives where it stands on the layer axis of the connection face.
        double zLead = std::numeric_limits<double>::quiet_NaN();
        for (TopExp_Explorer fe(body, TopAbs_FACE); fe.More(); fe.Next()) {
            BRepAdaptor_Surface ad(TopoDS::Face(fe.Current()), false);
            if (ad.GetType() != GeomAbs_Cylinder) continue;
            const gp_Cylinder cylinder = ad.Cylinder();
            if (std::abs(cylinder.Radius() - 0.5 * axial.conductingDiameter) > 1e-9) continue;
            if (std::abs(std::abs(cylinder.Axis().Direction().Y()) - 1.0) > 1e-9) continue;
            if (std::abs(cylinder.Location().X() - cp.CentreOfMass().X()) > 1e-7) continue;
            zLead = cylinder.Location().Z();
        }
        REQUIRE(std::isfinite(zLead));   // the rise was found, so the slab below is placed on it
        CHECK(std::abs(cp.CentreOfMass().Z()) > std::abs(zLead));

        // The copper in the slab around the lead -- one lead outer diameter along the face, the
        // attach along the turn axis, from the sheet's inner face to the lead's top on the layer
        // axis: the sheet's, the lead's, and the strip's wedge at MKF's width, nothing else.
        const double zs = zLead > 0 ? 1.0 : -1.0;
        const double zSheetMid = zLead - zs * (axial.layerAxis - weld.layerFrom);
        const double zA = zSheetMid - zs * 0.5 * sheetThickness, zB = zLead + zs * r;
        const double xC = cp.CentreOfMass().X();
        const gp_Pnt lo(xC - 0.5 * axial.outerDiameter, std::min(weld.from, weld.to), std::min(zA, zB));
        const gp_Pnt hi(xC + 0.5 * axial.outerDiameter, std::max(weld.from, weld.to), std::max(zA, zB));
        BRepAlgoAPI_Common inSlab(body, BRepPrimAPI_MakeBox(lo, hi).Shape());
        REQUIRE(inSlab.IsDone());
        GProp_GProps sp;
        BRepGProp::VolumeProperties(inSlab.Shape(), sp);
        const double a = 0.5 * weld.width;
        const double wedge = weld.width * r - (a * std::sqrt(r * r - a * a) + r * r * std::asin(a / r));
        const double attach = std::abs(weld.to - weld.from);
        CHECK(attach == Catch::Approx(sheetHeight).margin(1e-9));
        const double expected = attach * (axial.outerDiameter * sheetThickness + std::numbers::pi * r * r + wedge);
        INFO("slab copper " << sp.Mass() * 1e9 << " mm^3, expected " << expected * 1e9 << " mm^3 (wedge "
                            << wedge * attach * 1e9 << " mm^3, weld width " << weld.width * 1e3 << " mm)");
        INFO("cap centre (" << cp.CentreOfMass().X() * 1e3 << ", " << cp.CentreOfMass().Y() * 1e3 << ", "
                            << cp.CentreOfMass().Z() * 1e3 << ") mm, rise at layer axis " << axial.layerAxis * 1e3
                            << " mm, weld layers " << weld.layerFrom * 1e3 << " .. " << weld.layerTo * 1e3 << " mm, slab z "
                            << zA * 1e3 << " .. " << zB * 1e3 << " mm, y " << weld.from * 1e3 << " .. " << weld.to * 1e3
                            << " mm, body box x " << bx0 * 1e3 << " .. " << bx1 * 1e3 << ", z " << bz0 * 1e3 << " .. " << bz1 * 1e3);
        CHECK(sp.Mass() == Catch::Approx(expected).epsilon(1e-6));
        ++leads;
    }
    REQUIRE(leads == 16);   // 8 parallels, two ends each
    // No cap on a sheet's edge: two per parallel, the lead tips.
    size_t caps = 0;
    for (const auto& ns : named)
        if (ns.name.rfind("Secondary parallel ", 0) == 0 && ns.name.find(" terminal ") != std::string::npos) ++caps;
    CHECK(caps == 16);
}

// Alf, 2026-11-25 (a T 48/28/16 wound edge-on with Rectangular 4x1.06, real winding): "wrong corners" -- every turn
// was straight slabs with square corners. A toroid wrap's corner is bent at MKF's radius when the wire's section clears
// it; that was judged by the conductor's "radius", which for a flat wire is its half DIAGONAL, while MKF's bend for a
// flat wire is half its outer width. So no flat wire ever passed, and every corner of every turn was mitred sharp, in
// the drawing and in the part. What the bend has to clear is the section's half width in the bend's plane.
TEST_CASE("Real winding: a flat wire's toroid wraps turn their corners at MKF's bend radius", "[realwinding][toroid][flatwire]") {
    auto magneticJson = loadFixture("realwinding_toroid_rect.json");
    const size_t turns = magneticJson.at("coil").at("functionalDescription").at(0).at("numberTurns").get<size_t>();
    REQUIRE(turns > 3);
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
    mvb::MagneticBuilder builder;
    // The 3D view's drawing: the conductor is the tube along its path, one triangulated face per piece of the path, so
    // the faces count the pieces. A wrap is the bore, the top face, the rim and the bottom face (two bore pieces: the
    // crossing splits it), and between them its four corners.
    builder.setDisplayTriangles(true);
    const auto named = builder.buildAllNamed(enriched, /*includeBobbin=*/true, /*symmetryPlanes=*/0,
                                             /*wirePolygonSegments=*/0, mvb::DEFAULT_CORE_POLYGON_SEGMENTS,
                                             /*paintCoating=*/true, /*emitCoatingShells=*/false,
                                             /*includeInsulation=*/false, /*coreCoatingThickness=*/0.0,
                                             /*useRealWindingGeometry=*/true, /*femReady=*/false);
    size_t conductors = 0;
    for (const auto& ns : named) {
        if (ns.role != mvb::Role::Turn) continue;
        ++conductors;
        size_t pieces = 0;
        for (TopExp_Explorer ex(ns.shape, TopAbs_FACE); ex.More(); ex.Next()) ++pieces;
        INFO(ns.name << ": " << pieces << " pieces of path for " << turns << " turns");
        CHECK(pieces >= 9 * (turns - 1));   // five straights and four corners a wrap; mitred sharp it was five
    }
    CHECK(conductors == 1);
}

// ABT #2564 (a user, 2026-11-25: "the engine doesn't label what solids are windings"). The builder names every piece
// of a conductor after the stretch of the route it draws, and the STEP export writes each piece as its own product
// under the conductor's. A toroid's conductor arrives as a compound of compounds, the export named only the direct
// children of the conductor's assembly, found none, and every piece of the winding was written as a product called
// "SOLID". The file is read as a viewer reads it: by its PRODUCT names.
TEST_CASE("Real winding: every piece of a toroid's winding is a named product of the STEP file", "[realwinding][step][abt2564]") {
    auto magneticJson = loadFixture("realwinding_toroid.json");
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
    mvb::MagneticBuilder builder;
    const auto named = builder.buildAllNamed(enriched, /*includeBobbin=*/true, /*symmetryPlanes=*/0,
                                             /*wirePolygonSegments=*/0, mvb::DEFAULT_CORE_POLYGON_SEGMENTS,
                                             /*paintCoating=*/false, /*emitCoatingShells=*/false,
                                             /*includeInsulation=*/false, /*coreCoatingThickness=*/0.0,
                                             /*useRealWindingGeometry=*/true, /*femReady=*/false);
    const mvb::NamedShape* conductor = nullptr;
    for (const auto& ns : named)
        if (ns.name == "Primary parallel 0") conductor = &ns;
    REQUIRE(conductor != nullptr);
    size_t pieces = 0;
    for (TopExp_Explorer ex(conductor->shape, TopAbs_SOLID); ex.More(); ex.Next()) ++pieces;
    REQUIRE(pieces > 10);
    REQUIRE(conductor->partNames.size() == pieces);

    const std::string path = outputPath("abt2564_toroid_named_pieces.step");
    REQUIRE(mvb::exportSTEP(named, path));
    std::ifstream file(path);
    REQUIRE(file.is_open());
    std::string text((std::istreambuf_iterator<char>(file)), std::istreambuf_iterator<char>());
    // Line ends mean nothing in a STEP file: the writer wraps at 72 columns, also in the middle of a long name.
    text.erase(std::remove_if(text.begin(), text.end(), [](char c) { return c == '\n' || c == '\r'; }), text.end());
    std::multiset<std::string> products;
    const std::regex product(R"(PRODUCT\(\s*'([^']*)')");
    for (auto it = std::sregex_iterator(text.begin(), text.end(), product); it != std::sregex_iterator(); ++it)
        products.insert((*it)[1].str());
    size_t namedPieces = 0;
    for (const auto& part : conductor->partNames) {
        INFO("piece '" << part << "'");
        CHECK(products.count(part) == 1);
        if (products.count(part) == 1) ++namedPieces;
    }
    CHECK(namedPieces == pieces);
    // Nothing in the file is an anonymous product: the core is called by its name too.
    INFO(products.count("SOLID") << " products are called SOLID, " << products.count("COMPOUND") << " COMPOUND");
    CHECK(products.count("SOLID") == 0);
    CHECK(products.count("COMPOUND") == 0);
    // And the winding read back is the winding that was built (the file is in millimetres).
    GProp_GProps built;
    BRepGProp::VolumeProperties(conductor->shape, built);
    double readBack = -1.0;
    for (const auto& ns : mvb::importSTEP(path))
        if (ns.name == "Primary parallel 0") {
            GProp_GProps props;
            BRepGProp::VolumeProperties(ns.shape, props);
            readBack = props.Mass();
        }
    INFO("built " << built.Mass() * 1e9 << " mm^3, read back " << readBack << " mm^3");
    CHECK(std::abs(readBack - built.Mass() * 1e9) < 1e-6 * built.Mass() * 1e9);
}

// ABT #2571: the file the mesher writes for itself keeps every shape as it was built. A mounted toroid's welded
// conductor is a compound that holds its one solid, under the mounting's placement. Handed over flat (what a file for
// a person gets, ABT #2564) the solid alone is written, as a placed copy: its geometry in the unmounted frame and a
// transformation. The mesher reads its file back, applies the transformation, and meshes copper that differs from the
// built one in the last bits: 05_pfc_inductor_t4020_hf60 and 12_boost_inductor_t5026_26 then keep a flat tetrahedron
// the optimiser otherwise removes and fail the quality floor (1.0.7). Kept nested, the copper is written where it stands.
TEST_CASE("Real winding: the mesher's STEP file writes a mounted toroid's conductor where it stands", "[realwinding][step][abt2571]") {
    std::ifstream f(std::string(MAS_EXAMPLES_DIR) + "/05_pfc_inductor_t4020_hf60.json");
    REQUIRE(f.is_open());
    json mas;
    f >> mas;
    auto enriched = mvb::magnetic_autocomplete_safe(mas.at("magnetic"), /*useRealWindingGeometry=*/true);
    mvb::MagneticBuilder builder;
    // As the mesher builds it for the corpus: FEM-ready, every junction welded (the recipe's geometry.weld_all).
    struct WeldAll {
        const char* before = std::getenv("MVB_WELD_ALL");
        const std::string kept = before ? before : "";
        WeldAll() { setenv("MVB_WELD_ALL", "1", 1); }
        ~WeldAll() { if (before) setenv("MVB_WELD_ALL", kept.c_str(), 1); else unsetenv("MVB_WELD_ALL"); }
    };
    std::vector<mvb::NamedShape> named;
    {
        WeldAll weldAll;
        named = builder.buildAllNamed(enriched, /*includeBobbin=*/false, /*symmetryPlanes=*/0,
                                      /*wirePolygonSegments=*/0, mvb::DEFAULT_CORE_POLYGON_SEGMENTS,
                                      /*paintCoating=*/false, /*emitCoatingShells=*/false,
                                      /*includeInsulation=*/false, /*coreCoatingThickness=*/0.0,
                                      /*useRealWindingGeometry=*/true, /*femReady=*/true);
    }
    const mvb::NamedShape* conductor = nullptr;
    for (const auto& ns : named)
        if (ns.name == "Primary parallel 0") conductor = &ns;
    REQUIRE(conductor != nullptr);
    // The premise: one solid inside a compound, standing under a placement.
    REQUIRE(conductor->shape.ShapeType() == TopAbs_COMPOUND);
    size_t solids = 0;
    bool placed = false;
    for (TopExp_Explorer ex(conductor->shape, TopAbs_SOLID); ex.More(); ex.Next()) {
        ++solids;
        placed = placed || !ex.Current().Location().IsIdentity();
    }
    REQUIRE(solids == 1);
    REQUIRE(placed);

    const auto placedCopiesIn = [](const std::string& path) {
        std::ifstream file(path);
        REQUIRE(file.is_open());
        std::string text((std::istreambuf_iterator<char>(file)), std::istreambuf_iterator<char>());
        text.erase(std::remove_if(text.begin(), text.end(), [](char c) { return c == '\n' || c == '\r'; }), text.end());
        const std::regex transformation(R"(=\s*ITEM_DEFINED_TRANSFORMATION\()");
        return static_cast<size_t>(std::distance(std::sregex_iterator(text.begin(), text.end(), transformation), std::sregex_iterator()));
    };
    const std::vector<mvb::NamedShape> one{*conductor};
    const std::string flatPath = outputPath("abt2571_toroid_flat.step");
    const std::string nestedPath = outputPath("abt2571_toroid_nested.step");
    mvb::StepExportOptions forPerson, forMesher;
    forPerson.nurbsPeriodicSolids = forMesher.nurbsPeriodicSolids = true;   // the FEM product, as the mesher asks for it
    forMesher.keepShapeNesting = true;
    REQUIRE(mvb::exportSTEP(one, flatPath, forPerson));
    REQUIRE(mvb::exportSTEP(one, nestedPath, forMesher));
    const size_t flatCopies = placedCopiesIn(flatPath), nestedCopies = placedCopiesIn(nestedPath);
    INFO("placed copies: " << flatCopies << " in the flat file, " << nestedCopies << " in the nested one");
    CHECK(flatCopies > nestedCopies);   // flat, the solid is a placed copy
    // Both files are the same copper.
    double volumes[2] = {0.0, 0.0};
    const std::string paths[2] = {flatPath, nestedPath};
    for (int k = 0; k < 2; ++k)
        for (const auto& ns : mvb::importSTEP(paths[k])) {
            GProp_GProps props;
            BRepGProp::VolumeProperties(ns.shape, props);
            volumes[k] += props.Mass();
        }
    INFO("flat " << volumes[0] << " mm^3, nested " << volumes[1] << " mm^3");
    CHECK(volumes[0] > 0.0);
    CHECK(std::abs(volumes[0] - volumes[1]) < 1e-9 * volumes[0]);
}

// ABT #2564: the same for the parts that have no piece names. A core piece and a bobbin are compounds of compounds;
// the writer made a product called "COMPOUND" of every inner one, between the part and its solids (the bobbin's since
// it is no longer cut by the turns, 88638be; a core piece's always).
TEST_CASE("Real winding: no part of the STEP file is an anonymous product", "[realwinding][step][abt2564]") {
    auto magneticJson = loadFixture("realwinding_e138_rectcolumn.json");   // E 13/7/4 with its bobbin
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
    mvb::MagneticBuilder builder;
    const auto named = builder.buildAllNamed(enriched, /*includeBobbin=*/true, /*symmetryPlanes=*/0,
                                             /*wirePolygonSegments=*/0, mvb::DEFAULT_CORE_POLYGON_SEGMENTS,
                                             /*paintCoating=*/false, /*emitCoatingShells=*/false,
                                             /*includeInsulation=*/false, /*coreCoatingThickness=*/0.0,
                                             /*useRealWindingGeometry=*/true, /*femReady=*/false);
    size_t solids = 0, bobbinSolids = 0;
    for (const auto& ns : named)
        for (TopExp_Explorer ex(ns.shape, TopAbs_SOLID); ex.More(); ex.Next()) {
            ++solids;
            if (ns.role == mvb::Role::Bobbin) ++bobbinSolids;
        }
    REQUIRE(bobbinSolids > 1);   // the premise: a bobbin of several solids is in the drawing
    const std::string path = outputPath("abt2564_e138_named_parts.step");
    REQUIRE(mvb::exportSTEP(named, path));
    std::ifstream file(path);
    REQUIRE(file.is_open());
    std::string text((std::istreambuf_iterator<char>(file)), std::istreambuf_iterator<char>());
    text.erase(std::remove_if(text.begin(), text.end(), [](char c) { return c == '\n' || c == '\r'; }), text.end());
    std::multiset<std::string> products;
    const std::regex product(R"(PRODUCT\(\s*'([^']*)')");
    for (auto it = std::sregex_iterator(text.begin(), text.end(), product); it != std::sregex_iterator(); ++it)
        products.insert((*it)[1].str());
    INFO(products.count("SOLID") << " products are called SOLID, " << products.count("COMPOUND") << " COMPOUND");
    CHECK(products.count("SOLID") == 0);
    CHECK(products.count("COMPOUND") == 0);
    // And every solid that was built is read back.
    size_t readBack = 0;
    for (const auto& ns : mvb::importSTEP(path))
        for (TopExp_Explorer ex(ns.shape, TopAbs_SOLID); ex.More(); ex.Next()) ++readBack;
    CHECK(readBack == solids);
}

// ABT #1111 (2026-09-06). The FEM product's periodic-face -> B-spline pass used to run in
// buildAllNamed, in METRES; exportSTEP then scaled the poles x1000 and left the knots alone, so
// every length-parametrised B-spline direction (a facet strip's generatrix, a planar cap) spanned
// 1000 mm of geometry per parameter unit. BOPAlgo converts 3D tolerances to parameter space
// through exactly that ratio and reported sporadic self-intersections on faceted revolves: 11 of
// 38 corpus designs at --segments 12, each one clean again once rescaled to metres. The pass now
// runs inside the exporter on the millimetre shape. This reads the written file back and checks
// the invariant directly: no B-spline face may span more than a few millimetres of geometry per
// parameter unit (a well-parametrised conversion spans ~1 mm/unit along a length, ~r mm/rad
// along an angle), and every solid must pass BOPAlgo's self-intersection analysis.
TEST_CASE("Real winding: the FEM STEP's B-splines are parametrised in the millimetres they are "
          "written in",
          "[realwinding][step][nurbs]") {
    auto magneticJson = loadFixture("realwinding_e138_rectcolumn.json");  // E 13/7/4, 6 turns, 0.4 mm round
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);

    mvb::MagneticBuilder builder;
    auto named = builder.buildAllNamed(enriched, /*includeBobbin=*/false, /*symmetryPlanes=*/0,
                                       /*wirePolygonSegments=*/12,
                                       mvb::DEFAULT_CORE_POLYGON_SEGMENTS,
                                       /*paintCoating=*/false, /*emitCoatingShells=*/false,
                                       /*includeInsulation=*/false, /*coreCoatingThickness=*/0.0,
                                       /*useRealWindingGeometry=*/true, /*femReady=*/true);
    REQUIRE_FALSE(named.empty());

    const std::string path = outputPath("abt1111_e138_seg12_fem.step");
    mvb::StepExportOptions opts;
    opts.nurbsPeriodicSolids = true;
    REQUIRE(mvb::exportSTEP(named, path, opts));

    const auto back = mvb::importSTEP(path);
    REQUIRE_FALSE(back.empty());
    int bsplineFaces = 0, periodicFaces = 0, solids = 0, faulty = 0;
    double worstMmPerUnit = 0.0;
    std::string worstFace;
    for (const auto& ns : back) {
        for (TopExp_Explorer se(ns.shape, TopAbs_SOLID); se.More(); se.Next(), ++solids) {
            int fidx = 0;
            for (TopExp_Explorer fe(se.Current(), TopAbs_FACE); fe.More(); fe.Next(), ++fidx) {
                const TopoDS_Face f = TopoDS::Face(fe.Current());
                Handle(Geom_Surface) srf = BRep_Tool::Surface(f);
                if (!srf.IsNull() && (srf->IsUPeriodic() || srf->IsVPeriodic())) ++periodicFaces;
                BRepAdaptor_Surface ad(f, false);
                if (ad.GetType() != GeomAbs_BSplineSurface) continue;
                ++bsplineFaces;
                // Resolution(1 mm) is the parameter step that moves the surface by 1 mm, i.e.
                // 1 / (mm per parameter unit). Metre-scale knots under mm poles give 1e-3.
                for (double res : {ad.UResolution(1.0), ad.VResolution(1.0)}) {
                    if (!(res > 0.0)) continue;
                    const double mmPerUnit = 1.0 / res;
                    if (mmPerUnit > worstMmPerUnit) {
                        worstMmPerUnit = mmPerUnit;
                        worstFace = ns.name + " solid " + std::to_string(solids) + " face " +
                                    std::to_string(fidx);
                    }
                }
            }
            BOPAlgo_ArgumentAnalyzer an;
            an.SetShape1(se.Current());
            an.SelfInterMode() = Standard_True;
            an.ArgumentTypeMode() = Standard_False;
            an.Perform();
            if (an.HasFaulty()) ++faulty;
        }
    }
    INFO("solids " << solids << ", B-spline faces " << bsplineFaces << ", periodic faces left "
                   << periodicFaces << ", worst parametrisation " << worstMmPerUnit
                   << " mm per parameter unit at " << worstFace);
    // The design carries faceted revolves at 12 segments, so the pass had something to convert.
    REQUIRE(bsplineFaces > 0);
    CHECK(periodicFaces == 0);
    // Length-parametrised directions span ~1 mm/unit, angles ~r mm/rad (r < 1 mm here). The
    // metre-frame conversion this guards against sits at 1000.
    CHECK(worstMmPerUnit < 20.0);
    CHECK(faulty == 0);
    std::filesystem::remove(path);
}

// ABT #1111 (2026-09-06) revolved every arc tighter than kFacetTightArcExactRatio wire radii on the exact round
// profile even in faceted mode. ABT #2274 (Alf, 2026-11-14: "why are round corners not using the 12 segments in
// their curvature"; then "Facet them") turned that off: a corner swept round against faceted neighbours left a
// circle/12-gon step at both ends and a joint the glued fuse could not take. The in-memory FEM product keeps its
// analytic surfaces (the B-spline re-expression happens in the exporter), so the rule is visible directly: a
// faceted winding carries NO torus -- its tightest arcs, the toroid's window corners, are swept on the polygon.
TEST_CASE("Real winding: faceted mode sweeps every arc on the polygon, tight corners included",
          "[realwinding][tightarc]") {
    // A toroid: its window corners are the tightest ARC3 pieces the assembler emits. (A rect-column design's
    // corners are pitched SPIRALs and would exercise nothing here.)
    auto magneticJson = loadFixture("realwinding_toroid.json");
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);

    mvb::MagneticBuilder builder;
    auto named = builder.buildAllNamed(enriched, /*includeBobbin=*/false, /*symmetryPlanes=*/0,
                                       /*wirePolygonSegments=*/12,
                                       mvb::DEFAULT_CORE_POLYGON_SEGMENTS,
                                       /*paintCoating=*/false, /*emitCoatingShells=*/false,
                                       /*includeInsulation=*/false, /*coreCoatingThickness=*/0.0,
                                       /*useRealWindingGeometry=*/true, /*femReady=*/true);
    REQUIRE_FALSE(named.empty());

    int conductorFaces = 0, tori = 0;
    for (const auto& ns : named) {
        if (ns.name.find(" parallel ") == std::string::npos || ns.name.find(" terminal ") != std::string::npos)
            continue;
        for (TopExp_Explorer fe(ns.shape, TopAbs_FACE); fe.More(); fe.Next()) {
            ++conductorFaces;
            BRepAdaptor_Surface ad(TopoDS::Face(fe.Current()), false);
            if (ad.GetType() == GeomAbs_Torus) ++tori;
        }
    }
    INFO("conductor faces " << conductorFaces << ", torus faces " << tori);
    REQUIRE(conductorFaces > 0);   // the filter matched the winding
    CHECK(tori == 0);
}

TEST_CASE("Real winding: the weld mode decides whether a conductor ships as one body or as its pieces",
          "[realwinding][weld]") {
    CHECK(mvb::parseWeldMode("off") == mvb::WeldMode::Off);
    CHECK(mvb::parseWeldMode("auto") == mvb::WeldMode::Auto);
    CHECK(mvb::parseWeldMode("all") == mvb::WeldMode::All);
    CHECK_THROWS_AS(mvb::parseWeldMode("On"), std::invalid_argument);
    CHECK(std::string(mvb::weldModeName(mvb::WeldMode::All)) == "all");

    auto magneticJson = loadFixture("realwinding_toroid.json");
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
    auto conductorSolids = [&](std::optional<mvb::WeldMode> mode) {
        mvb::MagneticBuilder builder;
        if (mode) builder.setWeldMode(*mode);
        auto named = builder.buildAllNamed(enriched, /*includeBobbin=*/false, /*symmetryPlanes=*/0,
                                           /*wirePolygonSegments=*/12,
                                           mvb::DEFAULT_CORE_POLYGON_SEGMENTS,
                                           /*paintCoating=*/false, /*emitCoatingShells=*/false,
                                           /*includeInsulation=*/false, /*coreCoatingThickness=*/0.0,
                                           /*useRealWindingGeometry=*/true, /*femReady=*/true);
        int solids = 0, conductors = 0;
        for (const auto& ns : named) {
            if (ns.name.find(" parallel ") == std::string::npos ||
                ns.name.find(" terminal ") != std::string::npos)
                continue;
            ++conductors;
            for (TopExp_Explorer e(ns.shape, TopAbs_SOLID); e.More(); e.Next()) ++solids;
        }
        REQUIRE(conductors > 0);
        return std::pair<int, int>(conductors, solids);
    };
    const auto off = conductorSolids(mvb::WeldMode::Off);
    const auto autoMode = conductorSolids(mvb::WeldMode::Auto);
    const auto all = conductorSolids(mvb::WeldMode::All);
    INFO("conductors " << autoMode.first << ": solids off " << off.second << ", auto "
                       << autoMode.second << ", all " << all.second);
    // Auto and All close every conductor into one body; Off ships the abutting pieces.
    CHECK(autoMode.second == autoMode.first);
    CHECK(all.second == all.first);
    CHECK(off.first == autoMode.first);
    CHECK(off.second > 10 * off.first);
}

TEST_CASE("Real winding: a faceted toroid has no exactly round corner and no lune at its corners",
          "[realwinding][tightarc]") {
    // ABT #1853. A toroid's window corners are revolved exactly round, and the face chord between
    // them is a radius-varying spiral. Without a round transition the chord's 12-gon met the
    // corner's circle on one plane and left 12 circular-segment faces per joint, each
    // r^2 (pi/6 - sin(pi/6)) / 2 = 0.0118 r^2 in area and r (1 - cos(pi/12)) = 3.4% r deep -- the
    // micron lunes AlfFEM's surface mesher fails on (current_transformer: 7,152 of them).
    // 2026-11-15 (Alf, "Rewrite the check"): since 2026-11-14 ("why are round corners not using the 12
    // segments in their curvature") a corner is swept on the same 12-gon as the chords it joins, so the
    // circle-to-polygon joint the lunes came from no longer exists. The test used to require the exact
    // (torus) corners and then count lunes at their joints; it now holds the faceted build to both
    // halves of that: no exactly round face is left, and no arc-bounded sliver face anywhere on the
    // copper. Fixture unchanged.
    auto magneticJson = loadFixture("realwinding_toroid.json");
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
    mvb::MagneticBuilder builder;
    auto named = builder.buildAllNamed(enriched, /*includeBobbin=*/false, /*symmetryPlanes=*/0,
                                       /*wirePolygonSegments=*/12,
                                       mvb::DEFAULT_CORE_POLYGON_SEGMENTS,
                                       /*paintCoating=*/false, /*emitCoatingShells=*/false,
                                       /*includeInsulation=*/false, /*coreCoatingThickness=*/0.0,
                                       /*useRealWindingGeometry=*/true, /*femReady=*/true);
    REQUIRE_FALSE(named.empty());
    // The wire radius is the copper's own (the build draws the conducting diameter).
    const double r = 0.5 * enriched.get_mutable_coil().resolve_wire(0).get_maximum_conducting_width();
    REQUIRE(r > 0.0);
    int planar = 0, lunes = 0, tori = 0, copperFaces = 0;
    for (const auto& ns : named) {
        if (ns.name.find(" parallel ") == std::string::npos) continue;
        for (TopExp_Explorer fe(ns.shape, TopAbs_FACE); fe.More(); fe.Next()) {
            ++copperFaces;
            BRepAdaptor_Surface ad(TopoDS::Face(fe.Current()), false);
            if (ad.GetType() == GeomAbs_Torus) ++tori;
        }
    }
    REQUIRE(copperFaces > 0);   // the conductors were found, so the counts below count something
    CHECK(tori == 0);           // every corner is swept on the 12-gon
    for (const auto& ns : named) {
        if (ns.name.find(" parallel ") == std::string::npos) continue;
        for (TopExp_Explorer fe(ns.shape, TopAbs_FACE); fe.More(); fe.Next()) {
            BRepAdaptor_Surface ad(TopoDS::Face(fe.Current()), false);
            if (ad.GetType() != GeomAbs_Plane) continue;
            ++planar;
            GProp_GProps g;
            BRepGProp::SurfaceProperties(fe.Current(), g);
            if (g.Mass() >= 0.05 * r * r) continue;
            // A lune is bounded by an arc of the circle. The staggered continuation's flat rim
            // wedges between two collinear prisms (straight-edged triangles, by design -- see
            // mitredFacetPrism) are not lunes.
            bool arc = false;
            for (TopExp_Explorer ee(fe.Current(), TopAbs_EDGE); ee.More() && !arc; ee.Next())
                arc = BRepAdaptor_Curve(TopoDS::Edge(ee.Current())).GetType() != GeomAbs_Line;
            if (arc) ++lunes;
        }
    }
    INFO("wire radius " << r * 1e6 << " um: " << tori << " torus faces, " << planar
                        << " planar faces, " << lunes << " arc-bounded under 0.05 r^2");
    CHECK(lunes == 0);
}

// ---------------------------------------------------------------------------------------
// TOROID TERMINALS DROP TO ONE PLANE (Alf, 2026-09-12; ABT #1159, superseding the #1155 x/z tip
// pinning). ABT #1248 moved these checks to the EXPORTED frame (buildRealWindingPaths now returns
// it, the frame of the STEP) and runs them in BOTH mountings: before #1248 the paths came back in
// the build frame, where the drops ran -Y while the STEP showed them along +Z. The -Y direction
// and the one-plane assertions are unchanged; the "not gratuitously lower" bound now also accepts
// a plane set by the CORE (a standing ring's bare rim can reach below the copper). Every toroidal terminal lead ends with a -Y drop past the rim, and every tip of the
// component lies on ONE XZ plane below the lowest copper surface by max(2 OD of the thinnest
// wire, 1 OD of the thickest) -- like a real toroid dressed for the board. Under the old rule the tips pointed
// radially from their own crossing azimuths, sat on a circle, and common_mode_choke_complete was
// refused outright ("runs nearly parallel to the common terminal plane").
namespace {
struct ToroidPlaneReport { size_t tips; double planeY; double lowestCopperY; double clearance; };

ToroidPlaneReport requireToroidTerminalsOnOnePlane(const std::string& fixture,
                                                   MAS::OrientationEnum mounting) {
    OpenMagnetics::SettingsGuard<MAS::OrientationEnum> mountingGuard(
        OpenMagnetics::Settings::GetInstance(), &OpenMagnetics::Settings::get_toroid_mounting,
        &OpenMagnetics::Settings::set_toroid_mounting, mounting);
    auto magneticJson = loadFixture(fixture);
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
    mvb::MagneticBuilder builder;
    std::vector<mvb::ConductorBuilder::PathPolyline> paths;
    // Includes the collision gate: the now-parallel drops are checked against each other.
    REQUIRE_NOTHROW(paths = builder.buildRealWindingPaths(enriched));
    REQUIRE(!paths.empty());

    struct Tip { std::string owner; std::array<double, 3> p, u; };
    std::vector<Tip> tips;
    double odMax = 0.0, odMin = std::numeric_limits<double>::max();
    for (const auto& path : paths) {
        tips.push_back({path.name + " end0", path.end0, path.dir0});
        tips.push_back({path.name + " end1", path.end1, path.dir1});
        odMax = std::max(odMax, 2.0 * path.wireRadius);
        odMin = std::min(odMin, 2.0 * path.wireRadius);
    }
    const double clearance = std::max(2.0 * odMin, odMax);
    double planeLo = std::numeric_limits<double>::max(), planeHi = std::numeric_limits<double>::lowest();
    for (const auto& t : tips) {
        INFO(fixture << ": " << t.owner << " at (" << t.p[0] * 1e3 << ", " << t.p[1] * 1e3 << ", "
                     << t.p[2] * 1e3 << ") mm dir (" << t.u[0] << ", " << t.u[1] << ", " << t.u[2] << ")");
        // Every terminal points straight down: the port normal is -Y for all of them.
        CHECK(std::fabs(t.u[0]) < 1e-9);
        CHECK(std::fabs(t.u[2]) < 1e-9);
        CHECK(t.u[1] < -(1.0 - 1e-9));
        planeLo = std::min(planeLo, t.p[1]);
        planeHi = std::max(planeHi, t.p[1]);
    }
    INFO(fixture << ": tip plane y spans [" << planeLo * 1e3 << ", " << planeHi * 1e3 << "] mm");
    CHECK(planeHi - planeLo < 1e-9);

    // The plane sits `clearance` below the lowest copper that is NOT a drop. A sampled point
    // whose envelope reaches below (plane + clearance) must belong to a drop: same (x, z) as a tip.
    double lowest = std::numeric_limits<double>::max();
    for (const auto& path : paths) {
        for (const auto& prim : path.prims) {
            for (const auto& q : prim) {
                bool onDrop = false;
                for (const auto& t : tips)
                    if (std::hypot(q[0] - t.p[0], q[2] - t.p[2]) < 1e-6) { onDrop = true; break; }
                if (onDrop) continue;
                lowest = std::min(lowest, q[1] - path.wireRadius);
            }
        }
    }
    // The core in the exported frame: the plane clears it too (ABT #1248).
    Bnd_Box coreBox;
    const auto frame = mvb::MagneticBuilder::toroidMountingFrameOf(enriched);
    for (const auto& ns : builder.buildCoreNamed(enriched.get_core()))
        BRepBndLib::AddOptimal(BRepBuilderAPI_Transform(ns.shape, frame.toExported, true).Shape(),
                               coreBox, false, false);
    REQUIRE_FALSE(coreBox.IsVoid());
    const double coreBottom = coreBox.CornerMin().Y();
    INFO(fixture << (mounting == MAS::OrientationEnum::VERTICAL ? " VERTICAL" : " HORIZONTAL")
                 << ": lowest non-drop copper surface " << lowest * 1e3 << " mm, core bottom "
                 << coreBottom * 1e3 << " mm, plane "
                 << planeLo * 1e3 << " mm, clearance max(2 OD_thin, 1 OD_thick) = "
                 << clearance * 1e3 << " mm");
    CHECK(planeLo <= lowest - clearance + 1e-9);
    CHECK(planeLo <= coreBottom - clearance + 1e-9);
    lowest = std::min(lowest, coreBottom);
    // ... and not gratuitously lower. The lowest non-drop copper is the rim fillet's underside,
    // and the consumer polyline samples that arc coarsely enough to miss its extremum by ~10 % of
    // an OD (measured 0.12 / 0.06 / 0.40 mm on CMC / buck / CT), so the bound carries a
    // quarter-OD (of the thickest wire) of slack; the builder measures the same arcs finer.
    CHECK(planeLo >= lowest - clearance - 0.25 * odMax);
    return {tips.size(), planeLo, lowest, clearance};
}
} // namespace

TEST_CASE("Real winding: CMC toroid terminals all drop to one plane below the part (ABT #1159)",
          "[realwinding][toroidtips]") {
    // Two windings on opposite sides of the ring: under the radial-tip rule no common plane
    // could hold their four tips. Now all four drop in -Y onto one plane.
    for (auto m : {MAS::OrientationEnum::VERTICAL, MAS::OrientationEnum::HORIZONTAL}) {
        const auto r = requireToroidTerminalsOnOnePlane("common_mode_choke_complete.json", m);
        CHECK(r.tips == 4);
    }
}

TEST_CASE("Real winding: the 3-parallel buck toroid's six terminals share one plane (ABT #1155)",
          "[realwinding][toroidtips]") {
    // Six leads at six azimuths, six drops, one plane, and the gate proves the parallel drops
    // clear each other.
    for (auto m : {MAS::OrientationEnum::VERTICAL, MAS::OrientationEnum::HORIZONTAL}) {
        const auto r = requireToroidTerminalsOnOnePlane("buck_inductor_complete.json", m);
        CHECK(r.tips == 6);
    }
}

TEST_CASE("Real winding: single-turn toroid primary drops both terminals without collision",
          "[realwinding][toroidtips]") {
    // A one-turn bore-through conductor: entrance and exit share the crossing azimuth, so the
    // exit's drop from the top face would run straight through the entrance lead below unless
    // the router moves it -- and the gate must SEE that pair (same turn ordinal, different
    // terminals).
    for (auto m : {MAS::OrientationEnum::VERTICAL, MAS::OrientationEnum::HORIZONTAL}) {
        const auto r = requireToroidTerminalsOnOnePlane("current_transformer_complete.json", m);
        CHECK(r.tips >= 4);
    }
}

// =====================================================================================
// PSPS E16 flyback, 2p / 4p (Alf's web export custom_magnetic (56), 2026-09-23).
//
// E16/8/5, P-S-S-P interleaved, Primary 10t x 2p, Secondary 4t x 4p, 0.5 mm round, U
// sections. Every parallel crosses from its section 0 to its section 1 exactly once, on the
// -Z face, through a radial step at its lane slot. The design MKF accepts is refused by the
// gate (Primary p0's step and p1's band run 1.5 um apart) and, with the gate skipped, shows
// three more defects Alf read off the STEP. The tests below pin each contract; they were
// written FAILING ([!shouldfail]) on 2026-09-23 and flipped the same day, the cm37 way, when
// MKF gave each side-by-side sibling its own band row (#1361), a level inter-section return
// became one step at the crossing with no lane (#1360), and lanes went per face in parallel
// order (#1359) -- the design then built CERTIFIED CLEAR (0 nm, every pair proven). Any
// regression in that chain shows here as the gate's own refusal.
//
//   ABT #1359  lane order  -- the lanes must respect the parallel order along the travel
//              direction, per winding. Today they are allocated over ALL conductors,
//              centre-out alternating, which puts the Secondary's steps at 3, 1, 0, 2 along
//              the face and the Primary's inverted in X.
//   ABT #1360  pitch-true  -- the incoming face reaches the row AT the slot, the radial step
//              is the return's only primitive, and the next turn slopes away FROM the slot.
//              Today: wrap cut at the slot, stub up (0.121 mm), stub down, flat run to x = 0.
//   ABT #1361  (MKF) both Primary parallels share ONE band row; side by side on a rect
//              former that is unroutable in-plane. Only the certified build pins it.
namespace {

constexpr const char* kPspsFixture = "realwinding_psps_e16_flyback_2p4p.json";

OpenMagnetics::Magnetic enrichPsps() {
    auto magneticJson = loadFixture(kPspsFixture);
    mvb::patch_dimension_nominals(magneticJson);   // the CLI's own preprocessing
    return mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
}

// The two lane probes need the centrelines of a design the gate refuses. The documented
// diagnostic gate (ConductorBuilder::Options::diagnosticSkipCollisionCheck, reached from the
// outside as MVB_SKIP_COLLISION_CHECK) exists for exactly this: "Tools and tests investigating
// a specific refusal only". Scoped, so no other test inherits it.
struct ScopedSkipCollisionCheck {
    ScopedSkipCollisionCheck() { setenv("MVB_SKIP_COLLISION_CHECK", "1", 1); }
    ~ScopedSkipCollisionCheck() { unsetenv("MVB_SKIP_COLLISION_CHECK"); }
};

using Poly = std::vector<std::array<double, 3>>;
double dxOf(const Poly& p) { return p.back()[0] - p.front()[0]; }
double dyOf(const Poly& p) { return p.back()[1] - p.front()[1]; }
double dzOf(const Poly& p) { return p.back()[2] - p.front()[2]; }

struct SectionCrossing {
    size_t step;         // prims index of the radial step (dx = 0, |dz| >= a layer)
    double slotX;        // the lane the step sits on
    double travelSign;   // +1 / -1: sign of dx of the last face run before the step
};

// The inter-section returns of one conductor: a radial step is a non-lead primitive that
// crosses one layer's depth in z (the layer direction on the -Z face) without moving along
// the face, carrying at most the entry turn's residual (half a wire) in y. Nothing else on
// this design does that -- the -X / +X faces move 6.35 mm in z, the corners are arcs, the
// stubs (seg 0 / seg 2) move only in y.
std::vector<SectionCrossing> sectionCrossings(const mvb::ConductorBuilder::PathPolyline& path) {
    std::vector<SectionCrossing> out;
    for (size_t i = 0; i < path.prims.size(); ++i) {
        if (path.primIsLead[i]) continue;
        const auto& p = path.prims[i];
        if (std::abs(dxOf(p)) > 1e-6 || std::abs(dyOf(p)) > 3e-4 ||
            std::abs(dzOf(p)) < 3e-4 || std::abs(dzOf(p)) > 2e-3)
            continue;
        SectionCrossing c{i, p.front()[0], 0.0};
        for (size_t k = i; k-- > 0;) {
            if (std::abs(dxOf(path.prims[k])) > 1e-3) {
                c.travelSign = dxOf(path.prims[k]) > 0 ? 1.0 : -1.0;
                break;
            }
        }
        REQUIRE(c.travelSign != 0.0);
        out.push_back(c);
    }
    return out;
}

int parallelOf(const std::string& pathName) {
    const auto at = pathName.rfind("parallel ");
    REQUIRE(at != std::string::npos);
    return std::stoi(pathName.substr(at + 9));
}
std::string windingOf(const std::string& pathName) {
    return pathName.substr(0, pathName.rfind(" parallel "));
}

}  // namespace

TEST_CASE("Real winding: the PSPS E16 flyback (2p / 4p) builds CERTIFIED CLEAR (ABT #1359/#1360/#1361)",
          "[realwinding][psps]") {
    auto enriched = enrichPsps();
    mvb::MagneticBuilder builder;
    // EXACTLY the CLI's path and config (mvbpp_step_generator --real): that is where Alf saw
    // the refusal. The gate is the assertion.
    mvb::DrawConfig cfg{"step", /*includeBobbin=*/true, /*scale=*/1.0, /*symmetryPlanes=*/0};
    cfg.useRealWindingGeometry = true;
    REQUIRE_NOTHROW(builder.drawMagnetic(enriched, outputPath(""), cfg));
}

TEST_CASE("Real winding: inter-section lanes follow the parallel order along the travel direction (ABT #1359)",
          "[realwinding][psps]") {
    ScopedSkipCollisionCheck diagnostic;
    auto enriched = enrichPsps();
    mvb::MagneticBuilder builder;
    // The probe reads MKF's routing, so it draws sharp corners: a round dragback end puts a 1.05r arc between the
    // radial step and the face it is probed against (Alf, 2026-11-01).
    builder.setRoundedLeadCorners(false);
    const auto paths = builder.buildRealWindingPaths(enriched);
    REQUIRE(paths.size() == 6);   // Primary x 2, Secondary x 4

    // winding -> (parallel, slot measured along the travel direction)
    std::map<std::string, std::vector<std::pair<int, double>>> lanes;
    for (const auto& path : paths) {
        const auto crossings = sectionCrossings(path);
        INFO(path.name);
        REQUIRE(crossings.size() == 1);   // one section 0 -> section 1 return per conductor
        lanes[windingOf(path.name)].push_back(
            {parallelOf(path.name), crossings[0].slotX * crossings[0].travelSign});
    }
    REQUIRE(lanes.size() == 2);
    for (auto& [winding, byParallel] : lanes) {
        std::sort(byParallel.begin(), byParallel.end());
        for (size_t i = 1; i < byParallel.size(); ++i) {
            INFO(winding << ": parallel " << byParallel[i - 1].first << " at "
                         << byParallel[i - 1].second * 1e3 << " mm, parallel "
                         << byParallel[i].first << " at " << byParallel[i].second * 1e3
                         << " mm along the travel direction");
            // Alf: p0 steps first, the last parallel last -- never 3, 1, 0, 2. Equal when the
            // returns need no lane at all (a level return steps at the crossing itself).
            CHECK(byParallel[i].second >= byParallel[i - 1].second);
        }
    }
}

TEST_CASE("Real winding: an inter-section return is pitch-true at both ends -- the radial step alone (ABT #1360)",
          "[realwinding][psps]") {
    ScopedSkipCollisionCheck diagnostic;
    auto enriched = enrichPsps();
    mvb::MagneticBuilder builder;
    // The probe reads MKF's routing, so it draws sharp corners: a round dragback end puts a 1.05r arc between the
    // radial step and the face it is probed against (Alf, 2026-11-01).
    builder.setRoundedLeadCorners(false);
    const auto paths = builder.buildRealWindingPaths(enriched);
    REQUIRE(paths.size() == 6);

    for (const auto& path : paths) {
        const auto crossings = sectionCrossings(path);
        INFO(path.name);
        REQUIRE(crossings.size() == 1);
        const size_t s = crossings[0].step;
        REQUIRE(s > 0);
        REQUIRE(s + 1 < path.prims.size());
        const auto& before = path.prims[s - 1];
        const auto& after = path.prims[s + 1];
        // The primitive feeding the step is the incoming FACE, climbing its pitch to the row --
        // not a stub standing at the slot (dx = 0). Today Secondary p3 arrives 0.121 mm low
        // and seg 0 stands the difference.
        INFO("before the step: dx = " << dxOf(before) * 1e3 << " mm, dy = " << dyOf(before) * 1e3 << " mm");
        CHECK(std::abs(dxOf(before)) > 1e-3);
        CHECK(std::abs(dyOf(before)) > 1e-5);
        // The primitive leaving the step is the next turn's FACE, sloping away from the slot --
        // not a stub (seg 2, dx = 0) and not the flat walk back to the plane (seg 3, dy = 0).
        INFO("after the step: dx = " << dxOf(after) * 1e3 << " mm, dy = " << dyOf(after) * 1e3 << " mm");
        CHECK(std::abs(dxOf(after)) > 1e-3);
        CHECK(std::abs(dyOf(after)) > 1e-5);
    }
}

// ---- ABT #1403: no kinked bridge, and nothing unsound leaves the assembler ------------------
namespace {
struct ScopedEnv1403 {
    std::string name;
    ScopedEnv1403(const char* n, const char* v) : name(n) { setenv(n, v, 1); }
    ~ScopedEnv1403() { unsetenv(name.c_str()); }
};
}   // namespace

// The isolated buck-boost's Primary top wraps ended their climb at a 2.23 deg C0 kink (a helix
// meeting the level run past its station). The assembler judged it "bridged" -- its wedge under
// the sampling sag -- grew the helix into the level run and welded two caps crossing at 2.2 deg
// into a non-manifold sliver. Read straight off the centreline, as the assembler will judge it:
// no junction may be BRIDGED at a nonzero angle. (A bridged junction is only sound when it is
// tangent; a kink under the sag is still a kink.)
TEST_CASE("Real winding: no junction is bridged at a nonzero angle -- isolated buck-boost (ABT #1403)",
          "[realwinding][abt1403]") {
    ScopedEnv1403 plane("MVB_FAN_TERMINALS_ON_PLANE", "1");
    auto magneticJson = loadFixture("realwinding_isolated_buckboost_litz_2p.json");
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
    mvb::MagneticBuilder builder;
    const auto paths = builder.buildRealWindingPaths(enriched);
    REQUIRE_FALSE(paths.empty());
    size_t junctions = 0, spiralArc = 0, kinkedBridges = 0;
    std::ostringstream kinked;
    kinked.precision(9);
    for (const auto& path : paths) {
        for (const auto& j : path.junctions) {
            ++junctions;
            const bool sa = (j.fromKind == mvb::Primitive::SPIRAL && j.toKind == mvb::Primitive::ARC3) ||
                            (j.fromKind == mvb::Primitive::ARC3 && j.toKind == mvb::Primitive::SPIRAL);
            if (sa) ++spiralArc;
            if (j.verdict == mvb::JunctionVerdict::Bridge && j.angle > mvb::kTangentJunctionAngle) {
                ++kinkedBridges;
                kinked << "\n  " << path.name << ": '" << j.fromLabel << "' -> '" << j.toLabel << "' bridged at "
                       << j.angle * 180.0 / std::numbers::pi << " deg";
            }
        }
    }
    // The filter matched: the paths carry junctions, and SPIRAL<->ARC3 ones among them (the
    // level runs past the stations are arcs).
    REQUIRE(junctions > 0);
    REQUIRE(spiralArc > 0);
    // (Listed here, on the assertion they belong to: an UNSCOPED_INFO in the loop was consumed by the REQUIREs above.)
    INFO("kinked bridged junctions:" << kinked.str());
    CHECK(kinkedBridges == 0);
}

// The refusal itself, on the minimal chain that produced the defect: a helix at the measured
// slope (dy/ds 0.038858) running into a LEVEL arc at the same radius -- a 2.23 deg SPIRAL->ARC3
// kink whose wedge (8.85 um) sits under the sag (9.11 um) of the 0.455 mm Litz. assembleWire must
// throw naming the pieces, not bridge and weld it.
TEST_CASE("Assembler: a kinked SPIRAL->ARC3 bridge is refused, not welded (ABT #1403)",
          "[realwinding][abt1403]") {
    ScopedEnv1403 weld("MVB_WELD_ALL", "1");
    const double rw = 0.455368e-3, r = 8.3866e-3, slope = 0.038858;
    const double azSpan = std::numbers::pi / 2.0;
    mvb::Primitive helix;
    helix.kind = mvb::Primitive::SPIRAL;
    helix.spiral = {0.0, 0.0, r, 0.0, 0.0, r, slope * r * azSpan, azSpan};
    helix.label = "test helix";
    mvb::Primitive level;
    level.kind = mvb::Primitive::ARC3;
    const double y1 = helix.spiral.y1;
    level.arc.c = gp_Pnt(0.0, y1, 0.0);
    level.arc.axis = gp_XYZ(0.0, 1.0, 0.0);
    level.arc.v0 = mvb::azPointC(0.0, 0.0, r, y1, azSpan).XYZ() - level.arc.c.XYZ();
    level.arc.sweep = 0.3;
    level.label = "test level run";
    const double ang = mvb::junctionAngle(helix, level, rw);
    INFO("junction angle " << ang * 180.0 / std::numbers::pi << " deg");
    REQUIRE(ang > mvb::kTangentJunctionAngle);
    REQUIRE(mvb::junctionVerdict(ang, helix.kind, level.kind, rw) == mvb::JunctionVerdict::Bridge);
    const std::vector<const mvb::Primitive*> chain{&helix, &level};
    REQUIRE_THROWS_WITH(mvb::assembleWire(chain, rw, 12, mvb::CornerStyle::BisectionMitre, nullptr,
                                          false, "test conductor"),
                        Catch::Matchers::ContainsSubstring("refusing to bridge and weld"));
}

// ABT #1278 (13_current_sense, a 0.1 mm wire bent at 56.9 um). A faceted bend is the wire's 12-gon revolved about
// the bend axis. In the metre frame OCC's revolve took a polygon edge lying a few degrees off that axis for one
// parallel to it and made a CYLINDER of it instead of a cone: 3.4 um of vertex tolerance and 0.38 % of the bend's
// volume gone, at the section phases 13_current_sense reaches on its second layer -- where the dragback's bends then
// neither glued nor fused with the straight between them, the Secondary's weld split and its mesh failed. The bend is
// built here at every section phase a 12-gon has (the bend axis turned in 2.5-degree steps through one facet), between
// two straights, welded: one valid solid of exactly the swept volume, no vertex looser than the model's resolution.
TEST_CASE("Assembler: a faceted bend is revolved exactly at every phase of its section to the bend axis (ABT #1278)",
          "[realwinding][abt1278]") {
    ScopedEnv1403 weld("MVB_WELD_ALL", "1");
    const double rw = 50e-6, bend = 56.890675e-6, leg = 400e-6;
    const int segments = 12;
    int built = 0;
    for (int step = 0; step < 12; ++step) {
        const double phi = step * 2.5 * std::numbers::pi / 180.0;
        const gp_XYZ axis(std::cos(phi), std::sin(phi), 0.0);
        const gp_XYZ dIn(0.0, 0.0, 1.0);
        const gp_XYZ dOut = axis.Crossed(dIn);   // the travel direction a quarter turn about `axis` later
        const gp_Pnt bendStart(0.0, 0.0, 0.0);
        mvb::Primitive in;
        in.kind = mvb::Primitive::SEG;
        in.seg = {gp_Pnt(bendStart.XYZ() - dIn * leg), bendStart};
        in.label = "test straight in";
        mvb::Primitive arc;
        arc.kind = mvb::Primitive::ARC3;
        arc.arc.c = gp_Pnt(bendStart.XYZ() + dOut * bend);
        arc.arc.axis = axis;
        arc.arc.v0 = bendStart.XYZ() - arc.arc.c.XYZ();
        arc.arc.sweep = std::numbers::pi / 2.0;
        arc.label = "test bend";
        const gp_Pnt bendEnd(arc.arc.c.XYZ() + dIn * bend);
        mvb::Primitive out;
        out.kind = mvb::Primitive::SEG;
        out.seg = {bendEnd, gp_Pnt(bendEnd.XYZ() + dOut * leg)};
        out.label = "test straight out";
        const std::vector<const mvb::Primitive*> chain{&in, &arc, &out};
        const TopoDS_Shape wire = mvb::assembleWire(chain, rw, segments, mvb::CornerStyle::BisectionMitre, nullptr, false,
                                                    "test conductor");
        INFO("bend axis " << step * 2.5 << " deg from world x");
        REQUIRE_FALSE(wire.IsNull());
        CHECK(BRepCheck_Analyzer(wire).IsValid());
        int solids = 0;
        for (TopExp_Explorer e(wire, TopAbs_SOLID); e.More(); e.Next()) ++solids;
        CHECK(solids == 1);
        GProp_GProps props;
        BRepGProp::VolumeProperties(wire, props);
        // a regular 12-gon inscribed in the wire's circle, carried along the centreline (Pappus for the bend)
        const double section = 0.5 * segments * rw * rw * std::sin(2.0 * std::numbers::pi / segments);
        const double exact = section * (2.0 * leg + bend * std::numbers::pi / 2.0);
        INFO("volume " << props.Mass() << " m3, exact " << exact << " m3");
        CHECK(std::abs(props.Mass() - exact) <= 1e-6 * exact);
        double worst = 0.0;
        for (TopExp_Explorer e(wire, TopAbs_VERTEX); e.More(); e.Next())
            worst = std::max(worst, BRep_Tool::Tolerance(TopoDS::Vertex(e.Current())));
        INFO("loosest vertex " << worst << " m; Precision::Confusion() = " << Precision::Confusion() << " m");
        CHECK(worst <= Precision::Confusion() * (1.0 + 1e-9));
        ++built;
    }
    REQUIRE(built == 12);
}

// WHAT A CORNER LEAVES OF A TURN'S STRAIGHT OVER RETURNS IS NO STRAIGHT (ABT #4076). MKF keeps a turn's outline level beside
// its lead's or its return's corner for exactly the bend radius. The wire climbs along that stretch, so the bend's tangent
// stopped 1.7 nm to 2.6 um short of the outline's own bend and a ring that wide stood between the two (0.07 to 0.98 um on
// 06_llc). The outline's bend is drawn to meet the corner's, and every joint with a bend
// on either side stays exactly tangent.
TEST_CASE("Real winding: a turn over returns has no sliver of straight beside its corners, and only tangent joints -- "
          "06_llc (ABT #4076)",
          "[realwinding][abt4076]") {
    std::ifstream f(std::string(MAS_EXAMPLES_DIR) + "/06_llc_xfmr_eq4128_3c97.json");
    REQUIRE(f.good());
    json j = json::parse(f);
    auto magneticJson = j.contains("magnetic") ? j.at("magnetic") : j;
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
    mvb::MagneticBuilder builder;
    const auto paths = builder.buildRealWindingPaths(enriched);
    REQUIRE_FALSE(paths.empty());
    const auto overReturns = [](const std::string& label) { return label.find("(over dragback)") != std::string::npos; };
    size_t straights = 0, joints = 0, bendMeetsBend = 0;
    for (const auto& path : paths)
        for (size_t k = 0; k < path.junctions.size(); ++k) {
            const auto& here = path.junctions[k];
            if (overReturns(here.toLabel) || overReturns(here.fromLabel)) {
                INFO(path.name << ": '" << here.fromLabel << "' | '" << here.toLabel << "' turns " << here.angle << " rad");
                if (here.fromKind == mvb::Primitive::SEG && here.toKind == mvb::Primitive::SEG) {
                    // two straights: the connection plane, where MKF's climb goes from one lap's slope to the next (1.6 deg
                    // at most here, onto the level run to a return: its point stands 26 nm off MKF's bend)
                    CHECK(here.angle < 0.03);
                } else {
                    ++joints;
                    CHECK(here.angle <= 1e-12);
                }
                bendMeetsBend += here.fromKind == mvb::Primitive::ARC3 && here.toKind == mvb::Primitive::SPIRAL;
            }
            if (k + 1 == path.junctions.size() || here.toKind != mvb::Primitive::SEG || !overReturns(here.toLabel)) continue;
            const auto& a = here.at;
            const auto& b = path.junctions[k + 1].at;
            const double length = std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
            ++straights;
            INFO(path.name << ": '" << here.toLabel << "' is " << length * 1e6 << " um long");
            CHECK(length > 0.05 * path.wireRadius);   // slivers: below 0.004 r; the shortest straight drawn on purpose: over 0.1 r
        }
    CHECK(straights > 0);        // the premise: turns ride over returns here,
    CHECK(joints > 0);
    CHECK(bendMeetsBend > 0);    // and somewhere a corner's bend hands over to the outline's
}

// NOR DOES A TURN OVER FOUR RETURNS SIDE BY SIDE (ABT #4076). The four parallels' returns stand 1.1155 mm apart, a hair over
// the wire they lift, so MKF's outline bends twice at each and has 3.65 um of straight between the two. The two are drawn as one bend.
// The rule went by the coating's thickness alone, and this wire is unserved litz: 0.04 um. The three slivers a turn put 485
// flat tetrahedra into the mesh.
TEST_CASE("Real winding: litz without a serving has no sliver of straight between two bends over returns -- "
          "flyback_transformer_complete (ABT #4076)",
          "[realwinding][abt4076]") {
    std::ifstream f(std::string(MAS_EXAMPLES_DIR) + "/complete/flyback_transformer_complete.json");
    REQUIRE(f.good());
    json j = json::parse(f);
    auto magneticJson = j.contains("magnetic") ? j.at("magnetic") : j;
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
    mvb::MagneticBuilder builder;
    const auto paths = builder.buildRealWindingPaths(enriched);
    REQUIRE_FALSE(paths.empty());
    const auto overReturns = [](const std::string& label) { return label.find("(over dragback)") != std::string::npos; };
    size_t straights = 0;
    for (const auto& path : paths)
        for (size_t k = 0; k + 1 < path.junctions.size(); ++k) {
            const auto &here = path.junctions[k], &next = path.junctions[k + 1];
            if (here.toKind != mvb::Primitive::SEG || !overReturns(here.toLabel)) continue;
            if (here.fromKind == mvb::Primitive::SEG || next.toKind == mvb::Primitive::SEG) continue;   // between two bends
            const double length = std::hypot(here.at[0] - next.at[0], here.at[1] - next.at[1], here.at[2] - next.at[2]);
            ++straights;
            INFO(path.name << ": '" << here.toLabel << "' is " << length * 1e6 << " um long");
            CHECK(length > 0.05 * path.wireRadius);
        }
    CHECK(straights > 0);   // the premise: turns bend, run straight and bend again over returns here
}

// A WINDING PINNED TO THE OTHER FACE IS DRAWN THERE (ABT #4206). On a round column every winding was drawn on -Z, whatever face MKF
// gave it, so the Secondary's leads came out of the Primary's side without a word. On its own face its turns pass over the Primary's
// returns with their backs, and MKF lifts them there (ABT #4203): the enamel gate, which throws on any overlap, reads the copper.
TEST_CASE("Real winding: a round column's winding leaves on the connection face MKF gives it, over the other face's returns -- "
          "PQ 32/30, 60 + 12 turns (ABT #4206)",
          "[realwinding][abt4206]") {
    const auto ride = GENERATE(RideShape::HALF_TURN, RideShape::LOCAL_BUMP);
    CAPTURE(ride == RideShape::LOCAL_BUMP);
    const RideSetting setting(ride);
    // The catalogue bobbin's pins decide the faces; the design is MKF's own test's (approved by Alf on 2026-12-27).
    const json magneticJson = json::parse(R"({
        "coil": {"bobbin": "Bobbin PQ 32/30", "functionalDescription": [
            {"name": "Primary", "numberTurns": 60, "numberParallels": 1, "isolationSide": "primary", "wire": "Round 0.5 - Grade 1"},
            {"name": "Secondary", "numberTurns": 12, "numberParallels": 1, "isolationSide": "secondary", "wire": "Round 0.5 - Grade 1"}]},
        "core": {"name": "PQ 32/30", "functionalDescription":
            {"type": "twoPieceSet", "material": "N87", "shape": "PQ 32/30", "gapping": [], "numberStacks": 1}}})");
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
    const auto layout = enriched.get_mutable_coil().get_connection_layout();
    std::map<std::string, int> faceOf;
    size_t returns = 0;
    for (const auto& route : layout.routes) {
        faceOf[route.winding] = route.side;
        returns += route.laneAzimuth.has_value();
    }
    REQUIRE(faceOf.at("Primary") != faceOf.at("Secondary"));   // the premise: opposite faces, and returns to pass over
    REQUIRE(returns > 0);
    mvb::MagneticBuilder builder;
    const auto paths = builder.buildRealWindingPaths(enriched);
    REQUIRE(paths.size() == 2);
    for (const auto& path : paths) {
        const bool primary = path.name.find("Primary") != std::string::npos;
        const double sign = faceOf.at(primary ? "Primary" : "Secondary") == 0 ? -1.0 : 1.0;
        for (const auto& tip : {path.end0, path.end1}) {
            INFO(path.name << " ends at z = " << tip[2] * 1e3 << " mm");
            CHECK(sign * tip[2] > 5e-3);
        }
    }
}

// THE SIDES OF A TURN OVER RETURNS RUN ON THROUGH ITS JOINTS (ABT #4076). At a tangent joint into a long straight the
// assembler turns a faceted wire's sides by half a facet (04_forward's 12 mm runs need it), which puts a ring of 24 corners
// there. A turn laid on MKF's outline over the returns has two such joints at every bend, and 13_current_sense's mesh had 66
// flat tetrahedra about them. The same three pieces are welded as part of such a turn and as any other wire: the ring's
// short edges stand only in the second.
TEST_CASE("Assembler: the sides of a turn over returns run on through its tangent joints (ABT #4076)",
          "[realwinding][abt4076]") {
    ScopedEnv1403 weld("MVB_WELD_ALL", "1");
    const double rw = 50e-6, bend = 400e-6, leg = 2e-3, turn = 0.5;
    const int segments = 12;
    const auto shortEdges = [&](bool overReturns) {
        mvb::Primitive in, arc, out;
        in.kind = mvb::Primitive::SEG;
        in.seg = {gp_Pnt(-leg, 0.0, bend), gp_Pnt(0.0, 0.0, bend)};
        in.label = "test straight in";
        arc.kind = mvb::Primitive::ARC3;
        arc.arc.c = gp_Pnt(0.0, 0.0, 0.0);
        arc.arc.axis = gp_XYZ(0.0, 1.0, 0.0);
        arc.arc.v0 = gp_XYZ(0.0, 0.0, bend);
        arc.arc.sweep = turn;
        arc.label = "test bend";
        const gp_XYZ end(bend * std::sin(turn), 0.0, bend * std::cos(turn)), away(std::cos(turn), 0.0, -std::sin(turn));
        out.kind = mvb::Primitive::SEG;
        out.seg = {gp_Pnt(end), gp_Pnt(end + away * leg)};
        out.label = "test straight out";
        in.overReturns = arc.overReturns = out.overReturns = overReturns;
        const std::vector<const mvb::Primitive*> chain{&in, &arc, &out};
        const TopoDS_Shape wire = mvb::assembleWire(chain, rw, segments, mvb::CornerStyle::BisectionMitre, nullptr, false,
                                                    "test conductor");
        REQUIRE_FALSE(wire.IsNull());
        CHECK(BRepCheck_Analyzer(wire).IsValid());
        const double facet = 2.0 * rw * std::sin(std::numbers::pi / segments);
        size_t n = 0;
        for (TopExp_Explorer e(wire, TopAbs_EDGE); e.More(); e.Next()) {
            GProp_GProps length;
            BRepGProp::LinearProperties(e.Current(), length);
            n += length.Mass() < 0.9 * facet;
        }
        return n;
    };
    CHECK(shortEdges(true) == 0);
    CHECK(shortEdges(false) > 0);   // the premise: the half-facet turn does cut its ring
}

// ABT #1278. A layer change's radial step of one wire diameter, bent at half a diameter at both ends, is all bend: on
// a flat face its two bends would meet. On the wrap's circle the end fillet stops the circle's sagitta short, and that
// residue used to stand as a straight between the two bends -- 0.59 to 0.69 um long on 13_current_sense's four layer
// changes, shorter than the mesher's own snapping distance. The step's corner now starts where the end fillet stops,
// so the fillet hands over to a bend, never to a straight, at both ends of every layer change.
TEST_CASE("Real winding: a layer change that is all bend has no straight between its end fillet and its corner -- "
          "13_current_sense (ABT #1278)",
          "[realwinding][abt1278]") {
    // Both rides (ABT #4076; Alf, 2026-12-27): the displaced half turn as it was, and the local bump.
    const auto ride = GENERATE(RideShape::HALF_TURN, RideShape::LOCAL_BUMP);
    const bool local = ride == RideShape::LOCAL_BUMP;
    CAPTURE(local);
    const RideSetting setting(ride);
    std::ifstream f(std::string(MAS_EXAMPLES_DIR) + "/13_current_sense_er95_n87.json");
    REQUIRE(f.good());
    json j = json::parse(f);
    auto magneticJson = j.contains("magnetic") ? j.at("magnetic") : j;
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
    mvb::MagneticBuilder builder;
    const auto paths = builder.buildRealWindingPaths(enriched);
    REQUIRE_FALSE(paths.empty());
    const auto labelledDragback = [](const std::string& label) { return label.find("(dragback) ") != std::string::npos; };
    // On the local bump the bend between a turn over returns and a return is the return's piece: "(dragback) seg N junction fillet".
    const auto endFillet = [&](const std::string& label) { return local && label.find("junction fillet") != std::string::npos; };
    const auto ofDragback = [&](const std::string& label) { return labelledDragback(label) && !endFillet(label); };
    const auto wrapFillet = [&](const std::string& label) {
        return (label.find("fillet arc") != std::string::npos && !labelledDragback(label)) || endFillet(label);
    };
    size_t starts = 0, ends = 0, straightStarts = 0, straightEnds = 0;
    std::ostringstream straights;
    for (const auto& path : paths)
        for (const auto& jn : path.junctions) {
            if (wrapFillet(jn.fromLabel) && ofDragback(jn.toLabel)) {
                ++starts;
                if (jn.toKind != mvb::Primitive::ARC3) {
                    ++straightStarts;
                    straights << "\n  " << path.name << ": '" << jn.fromLabel << "' -> '" << jn.toLabel << "'";
                }
            }
            if (ofDragback(jn.fromLabel) && wrapFillet(jn.toLabel)) {
                ++ends;
                if (jn.fromKind != mvb::Primitive::ARC3) {
                    ++straightEnds;
                    straights << "\n  " << path.name << ": '" << jn.fromLabel << "' -> '" << jn.toLabel << "'";
                }
            }
        }
    // The filter matched: the Secondary's 80 turns lie in five layers, four layer changes, each with both ends.
    REQUIRE(starts == 4);
    REQUIRE(ends == 4);
    INFO("end fillets meeting a straight:" << straights.str());
    CHECK(straightStarts == 0);
    CHECK(straightEnds == 0);
}

// ABT #2474. 06_llc's Primary changes layer five times per parallel, each by a radial step of one wire diameter out and
// one ride over a wire back in, bent at half a diameter at both ends. At exactly MKF's radius the fillet on the wrap's
// circle and the step's corner left 3.2 - 7.9 um of straight between them (10 micron-long solids per parallel in the
// STEP, and the mesh's shortest edges): the circle's sagitta over one bend, plus, on the lanes the next layer's ride was
// not sized for, that ride's excess. Shorter than the wire's coating (17 um), such a straight is no straight: the two
// bends share one radius, 0.6 - 1.5 % above MKF's, at which they meet.
TEST_CASE("Real winding: the two bends of a one-diameter layer step share the radius at which they meet -- 06_llc "
          "(ABT #2474)",
          "[realwinding][abt2474]") {
    // Both rides (ABT #4076; Alf, 2026-12-27): the displaced half turn as it was, and the local bump.
    const auto ride = GENERATE(RideShape::HALF_TURN, RideShape::LOCAL_BUMP);
    const bool local = ride == RideShape::LOCAL_BUMP;
    CAPTURE(local);
    const RideSetting setting(ride);
    std::ifstream f(std::string(MAS_EXAMPLES_DIR) + "/06_llc_xfmr_eq4128_3c97.json");
    REQUIRE(f.good());
    json j = json::parse(f);
    auto magneticJson = j.contains("magnetic") ? j.at("magnetic") : j;
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
    mvb::MagneticBuilder builder;
    const auto paths = builder.buildRealWindingPaths(enriched);
    REQUIRE_FALSE(paths.empty());
    const auto labelledDragback = [](const std::string& label) { return label.find("(dragback) ") != std::string::npos; };
    // On the local bump the bend between a turn over returns and a return is the return's piece: "(dragback) seg N junction fillet".
    const auto endFillet = [&](const std::string& label) { return local && label.find("junction fillet") != std::string::npos; };
    const auto ofDragback = [&](const std::string& label) { return labelledDragback(label) && !endFillet(label); };
    const auto wrapFillet = [&](const std::string& label, int kind) {
        return kind == mvb::Primitive::ARC3 && label.find("fillet") != std::string::npos && !ofDragback(label);
    };
    const auto stepBend = [&](const std::string& label, int kind) {
        return kind == mvb::Primitive::ARC3 && label.find("(dragback) bend") != std::string::npos;
    };
    size_t steps = 0, withStraight = 0;
    double least = std::numeric_limits<double>::max(), most = 0.0, widestMismatch = 0.0, mkf = 0.0;
    std::ostringstream straights;
    for (const auto& path : paths) {
        if (path.name.rfind("Primary", 0) != 0) continue;
        for (const auto& jn : path.junctions) {
            // a step's two bends in travel order: fillet then bend (stepping out), or bend then fillet (stepping in)
            const bool out = wrapFillet(jn.fromLabel, jn.fromKind) && ofDragback(jn.toLabel);
            const bool in = ofDragback(jn.fromLabel) && wrapFillet(jn.toLabel, jn.toKind);
            if (!out && !in) continue;
            ++steps;
            if (!(out ? stepBend(jn.toLabel, jn.toKind) : stepBend(jn.fromLabel, jn.fromKind))) {
                ++withStraight;
                straights << "\n  " << path.name << ": '" << jn.fromLabel << "' -> '" << jn.toLabel << "'";
                continue;
            }
            least = std::min({least, jn.fromArcRadius, jn.toArcRadius});
            most = std::max({most, jn.fromArcRadius, jn.toArcRadius});
            widestMismatch = std::max(widestMismatch, std::abs(jn.fromArcRadius - jn.toArcRadius));
        }
        mkf = path.wireRadius;
    }
    // The filter matched: three parallels, five layer changes each, a step out and a step in per change.
    REQUIRE(steps == 30);
    INFO("steps whose fillet meets a straight:" << straights.str());
    CHECK(withStraight == 0);
    // One radius per step (the solve closes to 1e-14 m), above the copper's own radius, and all thirty within 2 % of
    // each other (measured 0.268628 to 0.270973 mm against MKF's 0.267).
    INFO("bend radii from " << least * 1e3 << " to " << most * 1e3 << " mm; widest fillet/corner mismatch " << widestMismatch * 1e9 << " nm");
    CHECK(widestMismatch < 1e-11);
    CHECK(least > mkf);
    CHECK(most < 1.02 * least);
}

// ABT #2645 (sweep design transformer_ETD_LITZ). A return on a round column lands on its turn's circle a fraction of a
// degree past its lane (the radial step ends where the bend onto the wrap is square), and the landing wrap starts
// there. Its height was read on the turn's helix at the LANE, so the wrap began that fraction of a degree of climb low
// and kept the deficit for its whole revolution: 1.107 um on the ETD design, where an entrance lead passes under that
// wrap with the 0.3 um MKF's level row leaves it (776 nm of enamel overlap, certified, and the drawing refused). The
// wrap now starts ON its helix: station height at the connection plane plus the layer's advance over the angle to
// the point it starts at.
TEST_CASE("Real winding: the wrap a return lands on starts on its turn's helix -- 06_llc (ABT #2645)",
          "[realwinding][landinghelix][abt2645]") {
    // Both rides (ABT #4076; Alf, 2026-12-27): the displaced half turn as it was, and the local bump.
    const auto ride = GENERATE(RideShape::HALF_TURN, RideShape::LOCAL_BUMP);
    const bool local = ride == RideShape::LOCAL_BUMP;
    CAPTURE(local);
    const RideSetting setting(ride);
    std::ifstream f(std::string(MAS_EXAMPLES_DIR) + "/06_llc_xfmr_eq4128_3c97.json");
    REQUIRE(f.good());
    json j = json::parse(f);
    auto magneticJson = j.contains("magnetic") ? j.at("magnetic") : j;
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
    mvb::MagneticBuilder builder;
    const auto paths = builder.buildRealWindingPaths(enriched);
    REQUIRE_FALSE(paths.empty());
    REQUIRE(enriched.get_coil().get_turns_description());
    const auto turns = enriched.get_coil().get_turns_description().value();
    std::map<std::string, size_t> turnByName;
    for (size_t t = 0; t < turns.size(); ++t) turnByName[turns[t].get_name()] = t;
    const auto ofDragback = [](const std::string& label) { return label.find("(dragback) ") != std::string::npos; };
    const double pi = std::numbers::pi;
    auto coil = enriched.get_coil();
    const auto layout = coil.get_connection_layout();
    const auto outlineOf = [&](const std::string& conductor, double radius) -> const OpenMagnetics::RideOutline& {
        for (const auto& route : layout.routes)
            if (route.winding + " parallel " + std::to_string(route.parallel) == conductor) return layout.rideOutlines.at(route.side).at(radius);
        throw std::runtime_error("MKF routes nothing for " + conductor);
    };
    size_t landings = 0;
    double worst = 0.0, widestOffLane = 0.0;
    std::ostringstream table;
    table.precision(9);
    for (const auto& path : paths) {
        for (size_t k = 0; k + 1 < path.junctions.size(); ++k) {
            const auto& stepIn = path.junctions[k];         // the return's last piece -> the landing wrap's first
            if (!ofDragback(stepIn.fromLabel) || ofDragback(stepIn.toLabel)) continue;
            // that first piece (the bend) -> the wrap's helix; on the local bump the bend is the return's own last piece
            const bool ownBend = local && stepIn.toLabel.find("fillet") == std::string::npos;
            const auto& onHelix = ownBend ? stepIn : path.junctions[k + 1];
            if ((!ownBend && onHelix.toKind != mvb::Primitive::SPIRAL) || ofDragback(onHelix.toLabel)) continue;
            // "wrap 'A' -> 'B'...": the landing turn A and the turn B its wrap climbs to
            const std::string& label = onHelix.toLabel;
            const size_t a0 = label.find('\''), a1 = label.find('\'', a0 + 1);
            const size_t b0 = label.find('\'', a1 + 1), b1 = label.find('\'', b0 + 1);
            REQUIRE(b1 != std::string::npos);
            const auto landingIt = turnByName.find(label.substr(a0 + 1, a1 - a0 - 1));
            const auto nextIt = turnByName.find(label.substr(b0 + 1, b1 - b0 - 1));
            REQUIRE(landingIt != turnByName.end());
            REQUIRE(nextIt != turnByName.end());
            const auto landing = turns[landingIt->second].get_coordinates();
            const auto next = turns[nextIt->second].get_coordinates();
            REQUIRE(std::abs(next.at(0) - landing.at(0)) < 1e-9);   // one layer: the wrap is that layer's helix
            // The helix starts on the connection face (-Z), at azimuth acos(x / r) about the column axis' direction
            // (x = r cos(az), the plane at 90 degrees, wraps towards larger azimuth).
            REQUIRE(onHelix.at[2] < 0.0);
            REQUIRE(std::abs(onHelix.at[0]) < landing.at(0));
            // On the local bump MKF plans the climb by the share of the turn's outline.
            const double azimuth = local ? pi / 2 + pastThePlaneAlong(outlineOf(path.name, landing.at(0)), onHelix.at[0])
                                         : std::acos(onHelix.at[0] / landing.at(0));
            const double onPlane = landing.at(1) + (next.at(1) - landing.at(1)) * (azimuth - pi / 2) / (2 * pi);
            ++landings;
            worst = std::max(worst, std::abs(onHelix.at[1] - onPlane));
            widestOffLane = std::max(widestOffLane, std::abs(azimuth - pi / 2));
            table << "\n  " << path.name << " '" << label << "': starts " << (azimuth - pi / 2) * 180 / pi
                  << " deg past the plane at " << onHelix.at[1] * 1e3 << " mm, helix there " << onPlane * 1e3 << " mm ("
                  << (onHelix.at[1] - onPlane) * 1e9 << " nm)";
        }
    }
    INFO("landing wraps:" << table.str());
    // The filter matched: three Primary parallels, five layer changes each (ABT #2474's count), plus the Secondaries'.
    REQUIRE(landings >= 15);
    // ... and they do start off the plane, or reading the helix at the lane and at the start would be the same thing.
    CHECK(widestOffLane > 1e-3);
    CHECK(worst < 1e-9);
}

// ABT #2645 (Alf, 2026-12-08: "Rise only as forced"; sweep design transformer_EER_LITZ, corpus design
// flyback_transformer_complete). A return's lane may lie a few degrees past the connection plane, where its layer's last
// wrap reaches its closing station. Travelling those degrees level (ABT #1366), a wire on a tightly packed layer was met
// from below by the next turn (EER: 4.0 um of enamel overlap); keeping the layer's whole climb it stayed in contact with
// the bend of the sibling that left above it (the flyback: 1 to 9 nm inside it). MKF states per return the height the
// wire gains on the way (ConnectionRoute::laneClimb: only what the copper under it forces) and MVB++ draws a straight
// travel from the station to that height at the lane.
TEST_CASE("Real winding: a wire travels from its station to its return's lane gaining what MKF states -- 06_llc "
          "(ABT #2645)",
          "[realwinding][climbtolane][abt2645]") {
    // Both rides (ABT #4076; Alf, 2026-12-27): the displaced half turn as it was, and the local bump.
    const auto ride = GENERATE(RideShape::HALF_TURN, RideShape::LOCAL_BUMP);
    const bool local = ride == RideShape::LOCAL_BUMP;
    CAPTURE(local);
    const RideSetting setting(ride);
    std::ifstream f(std::string(MAS_EXAMPLES_DIR) + "/06_llc_xfmr_eq4128_3c97.json");
    REQUIRE(f.good());
    json j = json::parse(f);
    auto magneticJson = j.contains("magnetic") ? j.at("magnetic") : j;
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
    mvb::MagneticBuilder builder;
    const auto paths = builder.buildRealWindingPaths(enriched);
    REQUIRE_FALSE(paths.empty());
    auto coil = enriched.get_coil();
    REQUIRE(coil.get_turns_description());
    const auto turns = coil.get_turns_description().value();
    std::map<std::string, size_t> turnByName;
    for (size_t t = 0; t < turns.size(); ++t) turnByName[turns[t].get_name()] = t;
    const auto layout = coil.get_connection_layout();
    const auto outlineOf = [&](const std::string& conductor, double radius) -> const OpenMagnetics::RideOutline& {
        for (const auto& route : layout.routes)
            if (route.winding + " parallel " + std::to_string(route.parallel) == conductor) return layout.rideOutlines.at(route.side).at(radius);
        throw std::runtime_error("MKF routes nothing for " + conductor);
    };
    const auto ofDragback = [](const std::string& label) { return label.find("(dragback) ") != std::string::npos; };
    const double pi = std::numbers::pi;
    size_t offPlane = 0, climbing = 0, level = 0, pastThePlane = 0;
    double worst = 0.0;
    std::ostringstream table;
    table.precision(9);
    for (const auto& route : layout.routes) {
        if (route.kind != OpenMagnetics::ConnectionKind::Z_DRAGBACK || !route.laneAzimuth) continue;
        REQUIRE(route.laneApproach.has_value());
        REQUIRE(route.laneClimb.has_value());
        if (!(route.laneAzimuth.value() > 0)) continue;
        ++offPlane;
        const bool climbs = route.laneApproach.value() == OpenMagnetics::LaneApproach::CLIMBING;
        (climbs ? climbing : level) += 1;
        // The closing station the return leaves and the turn that station closes.
        const auto closingIt = turnByName.find(route.fromTurn);
        REQUIRE(closingIt != turnByName.end());
        REQUIRE(closingIt->second > 0);
        const auto& closing = turns[closingIt->second];
        size_t closed = closingIt->second;
        do {
            --closed;
        } while (closed > 0 && (turns[closed].get_winding() != closing.get_winding() || turns[closed].get_parallel() != closing.get_parallel()));
        REQUIRE(turns[closed].get_winding() == closing.get_winding());
        REQUIRE(turns[closed].get_parallel() == closing.get_parallel());
        REQUIRE(std::abs(turns[closed].get_coordinates().at(0) - closing.get_coordinates().at(0)) < 1e-9);
        const double radius = closing.get_coordinates().at(0);
        const double station = closing.get_coordinates().at(1);
        const double advance = station - turns[closed].get_coordinates().at(1);
        // Every point where a piece of the layer's last wrap that lies ON the layer (a spiral: the helix, its easing, its
        // travel to the lane) hands over to the next piece, past the connection plane (before it the wire is on its
        // layer's helix whatever MKF says): on the straight line from the closing station to that station's height plus
        // MKF's laneClimb at the lane. The azimuth is read from x alone (a wrap riding over a return is moved along z,
        // not x).
        const std::string conductor = route.winding + " parallel " + std::to_string(route.parallel);
        const std::string wrapLabel = "wrap '" + turns[closed].get_name() + "' -> '" + closing.get_name() + "'";
        bool found = false;
        for (const auto& path : paths) {
            if (path.name != conductor) continue;
            const auto pastPlane = [&](const auto& joint) {   // along the wrap: on the local bump, along its outline
                return local ? pastThePlaneAlong(outlineOf(conductor, radius), joint.at[0]) : std::acos(joint.at[0] / radius) - pi / 2;
            };
            // On the local bump the wrap's first pieces end past the plane too, a lap before: its travel to the lane is what
            // follows its last joint on the near side of the plane.
            size_t travel = 0;
            for (size_t k = 0; local && k < path.junctions.size(); ++k) {
                const auto& joint = path.junctions[k];
                if (joint.fromLabel.rfind(wrapLabel, 0) != 0 || ofDragback(joint.fromLabel)) continue;
                if (joint.at[2] < 0.0 && std::abs(joint.at[0]) < radius && pastPlane(joint) <= 1e-9) travel = k + 1;
            }
            for (size_t k = travel; k < path.junctions.size(); ++k) {
                const auto& joint = path.junctions[k];
                if (joint.fromLabel.rfind(wrapLabel, 0) != 0 || ofDragback(joint.fromLabel)) continue;
                // the wrap's bend off its layer is not on the layer
                if (local ? joint.fromKind == mvb::Primitive::ARC3 : joint.fromKind != mvb::Primitive::SPIRAL) continue;
                if (!(joint.at[2] < 0.0) || !(std::abs(joint.at[0]) < radius)) continue;   // on the connection face
                const double past = pastPlane(joint);
                if (!(past > 1e-9)) continue;
                const double lane = local ? pastThePlaneAlong(outlineOf(conductor, radius),
                                                              layout.rideOutlines.at(route.side).leaving(route.rideReturn.value()).x)
                                          : route.laneAzimuth.value();
                const double expected = station + route.laneClimb.value() * std::min(1.0, past / lane);
                found = true;
                ++pastThePlane;
                worst = std::max(worst, std::abs(joint.at[1] - expected));
                table << "\n  " << conductor << " '" << wrapLabel << "' " << (climbs ? "CLIMBING" : "LEVEL") << ", lane "
                      << route.laneAzimuth.value() * 180 / pi << " deg: '" << joint.fromLabel << "' ends " << past * 180 / pi
                      << " deg past the plane at " << joint.at[1] * 1e3 << " mm, expected " << expected * 1e3 << " mm ("
                      << (joint.at[1] - expected) * 1e9 << " nm); MKF's climb to the lane " << route.laneClimb.value() * 1e6 << " um";
            }
        }
        INFO("the return '" << route.fromTurn << "' -> '" << route.toTurn << "' of " << conductor);
        REQUIRE(found);
    }
    INFO("returns off the plane:" << table.str());
    // The filter matched: returns off the plane exist and pieces of their wraps end past the plane.
    std::cout << "[abt2645] 06_llc as drawn: returns off the plane " << offPlane << ", rising " << climbing << ", level " << level
              << ", hand-over points past the plane " << pastThePlane << std::endl;
    REQUIRE(offPlane > 0);
    CHECK(climbing + level == offPlane);
    CHECK(pastThePlane > 0);
    CHECK(worst < 1e-9);
}

// The manifold gate, on shapes whose defect is certain by construction: a solid holding the same
// closed shell twice uses every edge four times (non-manifold). A single box passes.
// (Self-intersection is not a draw-time check any more -- see the [stepvalidity] tests.)
TEST_CASE("Assembler: the manifold gate throws on a non-manifold solid (ABT #1403)",
          "[realwinding][abt1403]") {
    auto shellOf = [](const TopoDS_Shape& s) {
        TopExp_Explorer x(s, TopAbs_SHELL);
        REQUIRE(x.More());
        return TopoDS::Shell(x.Current());
    };
    const TopoDS_Shape box = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), 1.0, 1.0, 1.0).Shape();
    CHECK(mvb::requireManifoldCopper(box, "clean box") == 1);

    BRep_Builder bb;
    TopoDS_Solid doubled;
    bb.MakeSolid(doubled);
    bb.Add(doubled, shellOf(box));
    bb.Add(doubled, shellOf(box));
    CHECK_THROWS_WITH(mvb::requireManifoldCopper(doubled, "doubled shell"),
                      Catch::Matchers::ContainsSubstring("NON-MANIFOLD"));
}

// ---- ABT #1400: every port clears the copper it does not cut -----------------------------------
// AlfFEM's port rule (include/mvb/PortPlane.h), applied to the FEM product exactly as the mesher
// meets it: for every "<conductor> terminal <k>" cap, h = the half-diagonal of the cap's bounding
// box; the port face lies kPortPlaneInsetCaps h inside the cap (into the lead); every conductor
// solid that does not cross that face must lie at least kPortPlaneGuardCaps h inside it. On the
// two-switch forward (the corpus draw: --real --fem --segments 12, MVB_FAN_TERMINALS_ON_PLANE=1,
// MVB_WELD_ALL=1) the Primary entrance Litz tip ended 0.6995 mm past the outermost Secondary
// foil's copper, against the 0.7545 mm its 0.539 mm cap needs, and AlfFEM refused the mesh. Bounding
// boxes are AddOptimal (the true extent, not the pole hull): this measures the geometry.
// Foil sheet ends and a foil lead's soldered end are joints, not ports: a cap touching another
// conductor or solder body is skipped, as AlfFEM now does, and so is a foil sheet's end cap (below).
TEST_CASE("Real winding: every port plane clears the copper it does not cut -- two-switch forward (ABT #1400)",
          "[realwinding][port]") {
    ScopedEnv1403 plane("MVB_FAN_TERMINALS_ON_PLANE", "1");
    ScopedEnv1403 weld("MVB_WELD_ALL", "1");
    auto magneticJson = loadFixture("realwinding_two_switch_forward_litz_foil.json");
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
    mvb::MagneticBuilder builder;
    const auto built = builder.buildAllNamed(enriched, /*includeBobbin=*/true, /*symmetryPlanes=*/0,
                                             /*wirePolygonSegments=*/12, /*corePolygonSegments=*/12,
                                             /*paintCoating=*/false, /*emitCoatingShells=*/false,
                                             /*includeInsulation=*/false, /*coreCoatingThickness=*/0.0,
                                             /*useRealWindingGeometry=*/true, /*femReady=*/true);
    REQUIRE_FALSE(built.empty());
    auto boxOf = [](const TopoDS_Shape& s) {
        Bnd_Box b;
        BRepBndLib::AddOptimal(s, b, /*useTriangulation=*/false, /*useShapeTolerance=*/false);
        std::array<double, 6> r{};
        b.Get(r[0], r[1], r[2], r[3], r[4], r[5]);
        return r;
    };
    struct Body { std::string name; TopoDS_Shape solid; std::array<double, 6> box; };
    std::vector<Body> conductors, joints;   // conductor solids; conductor + solder bodies for contact
    for (const auto& ns : built) {
        if (ns.shape.IsNull() || ns.name.find(" terminal ") != std::string::npos) continue;
        const bool solder = ns.role == mvb::Role::Solder;
        const bool copper = ns.role == mvb::Role::Turn;
        if (!solder && !copper) continue;
        for (TopExp_Explorer e(ns.shape, TopAbs_SOLID); e.More(); e.Next()) {
            if (copper) conductors.push_back({ns.name, e.Current(), boxOf(e.Current())});
            joints.push_back({ns.name, e.Current(), boxOf(e.Current())});
        }
    }
    REQUIRE(conductors.size() > 2);
    size_t capsChecked = 0, jointsSkipped = 0;
    double worstMargin = std::numeric_limits<double>::max();
    for (const auto& ns : built) {
        const auto at = ns.name.find(" terminal ");
        if (at == std::string::npos || ns.shape.IsNull()) continue;
        const std::string owner = ns.name.substr(0, at);
        const auto cb = boxOf(ns.shape);
        const double h = mvb::portCapHalfDiagonal(cb[0], cb[1], cb[2], cb[3], cb[4], cb[5]);
        // A JOINT touches another body (AlfFEM: exact contact within 1e-3 of the cap's own size).
        bool joint = false;
        for (const auto& b : joints) {
            if (b.name == owner) continue;
            BRepExtrema_DistShapeShape d(ns.shape, b.solid);
            REQUIRE(d.IsDone());
            if (d.Value() <= 1e-3 * h) { joint = true; break; }
        }
        if (joint) { ++jointsSkipped; continue; }
        // A FOIL parallel is ONE body (ABT #1907): its sheet, its axial leads and the weld strips
        // between them are fused, and its only caps are the lead tips -- the sheet's edges carry
        // none, and no lead is a body of its own.
        for (const auto& b : conductors) {
            INFO("conductor '" << b.name << "'");
            CHECK(b.name != owner + " entrance lead");
            CHECK(b.name != owner + " exit lead");
        }
        // The cap's plane normal and the side it faces: the axis is the normal's dominant
        // component; outward is away from its own conductor's bulk.
        TopExp_Explorer fx(ns.shape, TopAbs_FACE);
        REQUIRE(fx.More());
        BRepAdaptor_Surface sf(TopoDS::Face(fx.Current()));
        REQUIRE(sf.GetType() == GeomAbs_Plane);
        const gp_Dir n = sf.Plane().Axis().Direction();
        const double an[3] = {std::abs(n.X()), std::abs(n.Y()), std::abs(n.Z())};
        const int axis = (an[0] >= an[1] && an[0] >= an[2]) ? 0 : (an[1] >= an[2] ? 1 : 2);
        INFO("cap '" << ns.name << "' normal (" << n.X() << ", " << n.Y() << ", " << n.Z() << ")");
        REQUIRE(an[axis] > 0.99);   // the 0.5 inset is the axis-aligned cap's
        const double capC = 0.5 * (cb[axis] + cb[axis + 3]);
        double ownLo = std::numeric_limits<double>::max(), ownHi = std::numeric_limits<double>::lowest();
        for (const auto& b : conductors)
            if (b.name == owner) { ownLo = std::min(ownLo, b.box[axis]); ownHi = std::max(ownHi, b.box[axis + 3]); }
        REQUIRE(ownLo < ownHi);
        const double s = (capC - ownLo) < (ownHi - capC) ? -1.0 : 1.0;   // outward sign on the axis
        const double tip = s * capC;
        const double portPlane = tip - mvb::kPortPlaneInsetCaps * h;
        ++capsChecked;
        for (const auto& b : conductors) {
            double lo = s * b.box[axis], hi = s * b.box[axis + 3];
            if (lo > hi) std::swap(lo, hi);
            if (lo <= portPlane && hi >= portPlane) continue;   // crosses: the port face slices it
            const double margin = (tip - hi) - mvb::portPlaneClearance(h);
            if (margin < worstMargin)
                std::fprintf(stderr, "[port-test] '%s' vs '%s': tip to copper %.6f mm, needs %.6f mm (h %.6f mm)\n",
                             ns.name.c_str(), b.name.c_str(), (tip - hi) * 1e3,
                             mvb::portPlaneClearance(h) * 1e3, h * 1e3);
            worstMargin = std::min(worstMargin, margin);
            INFO("'" << b.name << "' copper at " << hi * 1e3 << " mm, tip at " << tip * 1e3
                     << " mm: tip to copper " << (tip - hi) * 1e3 << " mm against "
                     << mvb::portPlaneClearance(h) * 1e3 << " mm (cap half-diagonal " << h * 1e3 << " mm)");
            CHECK(margin >= 0.0);
        }
    }
    std::fprintf(stderr, "[port-test] caps checked %zu, joints skipped %zu, "
                         "worst margin %.6f mm\n", capsChecked, jointsSkipped,
                 worstMargin * 1e3);
    REQUIRE(capsChecked > 0);
}

// Under the FEM plane pin (MVB_FAN_TERMINALS_ON_PLANE, set by the 3-D mesher: the port is one
// planar face) every terminal of 14_dab_xfmr_pm8770_n97 ends on a port plane: the design builds, and
// the caps that face one way lie in one plane.
// History: with MVB++'s own lead fan a block of this design's parallels had a member with no slot on
// the plane. It took the plane anyway (NaN azimuth, a clearance certificate that spun until "box
// budget exhausted", corpus C2) and was then refused by name ("cannot all end on the terminal
// plane"), which this test asserted. With MKF's terminal lanes and the joint layer-link step every
// member has its lane, so the design is no longer refused (Alf, 2026-11-16: "Assert it builds"). No
// fixture reaches the refusal any more.
TEST_CASE("Real winding: under the FEM terminal-plane pin 14_dab builds with every terminal cap on a port plane",
          "[realwinding][terminal-plane]") {
    std::ifstream f(std::string(MAS_EXAMPLES_DIR) + "/14_dab_xfmr_pm8770_n97.json");
    REQUIRE(f.good());
    const json mas = json::parse(f);
    auto enriched = mvb::magnetic_autocomplete_safe(mas.at("magnetic"), /*useRealWindingGeometry=*/true);
    REQUIRE(std::getenv("MVB_FAN_TERMINALS_ON_PLANE") == nullptr);
    ScopedEnv1403 plane("MVB_FAN_TERMINALS_ON_PLANE", "1");
    mvb::MagneticBuilder builder;
    std::vector<mvb::NamedShape> built;
    REQUIRE_NOTHROW(built = builder.buildAllNamed(enriched, /*includeBobbin=*/false, /*symmetryPlanes=*/0,
                                                  mvb::DEFAULT_WIRE_POLYGON_SEGMENTS, mvb::DEFAULT_CORE_POLYGON_SEGMENTS,
                                                  /*paintCoating=*/false, /*emitCoatingShells=*/false,
                                                  /*includeInsulation=*/false, /*coreCoatingThickness=*/0.0,
                                                  /*useRealWindingGeometry=*/true, /*femReady=*/true));
    // Each cap is a planar face; caps are grouped by the way they face (axis and sign of the normal's
    // dominant component, outward from the cap's own conductor), and each group lies in one plane.
    std::map<std::string, std::array<double, 6>> boxOfConductor;
    for (const auto& ns : built) {
        if (ns.shape.IsNull() || ns.role != mvb::Role::Turn || ns.name.find(" terminal ") != std::string::npos) continue;
        Bnd_Box b;
        BRepBndLib::AddOptimal(ns.shape, b, /*useTriangulation=*/false, /*useShapeTolerance=*/false);
        std::array<double, 6> r{};
        b.Get(r[0], r[1], r[2], r[3], r[4], r[5]);
        auto found = boxOfConductor.find(ns.name);
        if (found == boxOfConductor.end()) { boxOfConductor[ns.name] = r; continue; }
        for (int k = 0; k < 3; ++k) {
            found->second[k] = std::min(found->second[k], r[k]);
            found->second[k + 3] = std::max(found->second[k + 3], r[k + 3]);
        }
    }
    std::map<std::pair<int, int>, std::vector<std::pair<std::string, double>>> capsByFacing;
    size_t caps = 0;
    for (const auto& ns : built) {
        const auto at = ns.name.find(" terminal ");
        if (at == std::string::npos || ns.shape.IsNull()) continue;
        INFO("cap '" << ns.name << "'");
        TopExp_Explorer fx(ns.shape, TopAbs_FACE);
        REQUIRE(fx.More());
        BRepAdaptor_Surface sf(TopoDS::Face(fx.Current()));
        REQUIRE(sf.GetType() == GeomAbs_Plane);
        const gp_Dir n = sf.Plane().Axis().Direction();
        const double an[3] = {std::abs(n.X()), std::abs(n.Y()), std::abs(n.Z())};
        const int axis = (an[0] >= an[1] && an[0] >= an[2]) ? 0 : (an[1] >= an[2] ? 1 : 2);
        GProp_GProps capProps;
        BRepGProp::SurfaceProperties(ns.shape, capProps);
        const gp_Pnt c = capProps.CentreOfMass();
        const double capC = axis == 0 ? c.X() : (axis == 1 ? c.Y() : c.Z());
        // Axis-aligned to the kernel's point resolution: over the cap's own extent the tilt moves no point of it
        // further than Precision::Confusion off the port plane (measured: 9.5e-6 rad on 'Primary parallel 0 terminal 1').
        {
            Bnd_Box capBox;
            BRepBndLib::AddOptimal(ns.shape, capBox, /*useTriangulation=*/false, /*useShapeTolerance=*/false);
            double x0, y0, z0, x1, y1, z1;
            capBox.Get(x0, y0, z0, x1, y1, z1);
            const double reach = 0.5 * std::sqrt((x1 - x0) * (x1 - x0) + (y1 - y0) * (y1 - y0) + (z1 - z0) * (z1 - z0));
            const double tilt = std::acos(std::min(1.0, an[axis]));
            INFO("tilt " << tilt << " rad over a reach of " << reach * 1e3 << " mm");
            CHECK(tilt * reach <= Precision::Confusion());
        }
        const auto own = boxOfConductor.find(ns.name.substr(0, at));
        REQUIRE(own != boxOfConductor.end());
        const int sign = (capC - own->second[axis]) < (own->second[axis + 3] - capC) ? -1 : 1;
        capsByFacing[{axis, sign}].push_back({ns.name, capC});
        ++caps;
    }
    // 14_dab: every parallel of every winding has an entrance and an exit cap.
    size_t parallels = 0;
    for (const auto& winding : enriched.get_coil().get_functional_description()) parallels += size_t(winding.get_number_parallels());
    CHECK(caps == 2 * parallels);
    for (const auto& [facing, members] : capsByFacing) {
        for (const auto& [name, at] : members) {
            INFO("cap '" << name << "' at " << at * 1e3 << " mm on axis " << facing.first << " facing " << facing.second
                         << "; '" << members.front().first << "' at " << members.front().second * 1e3 << " mm");
            CHECK(std::abs(at - members.front().second) <= Precision::Confusion());
        }
    }
}

// A coil MKF wound with real-winding geometry is drawn with MKF's real-winding lead plan.
// MKF plans connection routes lazily, at the query, and several of its lead rules are gated on
// Settings coil_use_real_winding_geometry -- among them the section-local terminal (ABT #1487: on
// axially stacked sections a lead leaves at its own section's height). magnetic_autocomplete_safe
// holds that setting only for the enrichment, so every draw-time route query used to see it off
// and got the ideal-wind plan, in which a lead runs axially through the neighbouring sections to
// the window edge. LeadBendPolicy (held by every ConductorBuilder entry) now declares the coil
// real-wound for the whole draw. Fixture: MKF's own abt1487_pq65_sp_contiguous.json, unchanged.
TEST_CASE("Draw-time lead routes are MKF's real-winding plan", "[realwinding][leadroute]") {
    const std::filesystem::path fixture =
        std::filesystem::path(MKF_TEST_DATA_DIR) / "abt1487_pq65_sp_contiguous.json";
    std::ifstream f(fixture);
    REQUIRE(f.good());
    nlohmann::json j = nlohmann::json::parse(f);
    mvb::patch_dimension_nominals(j);
    auto& settings = OpenMagnetics::Settings::GetInstance();
    // The ambient state a draw runs in after enrichment: real-winding geometry off.
    OpenMagnetics::SettingsGuard<bool> ambient(settings,
        &OpenMagnetics::Settings::get_coil_use_real_winding_geometry,
        &OpenMagnetics::Settings::set_coil_use_real_winding_geometry, false);
    const auto enriched = mvb::magnetic_autocomplete_safe(mvb::magnetic_from_json(j), true);
    REQUIRE_FALSE(settings.get_coil_use_real_winding_geometry());

    using Routes = std::vector<std::vector<std::vector<double>>>;
    auto routesUnder = [&](std::optional<bool> real) {
        mvb::ConductorBuilder::LeadBendPolicy policy;
        std::optional<OpenMagnetics::SettingsGuard<bool>> g;
        if (real) g.emplace(settings,
            &OpenMagnetics::Settings::get_coil_use_real_winding_geometry,
            &OpenMagnetics::Settings::set_coil_use_real_winding_geometry, *real);
        OpenMagnetics::Coil coil = enriched.get_coil();
        Routes w;
        for (const auto& r : coil.get_connection_layout().routes) w.push_back(r.waypoints);
        return w;
    };
    const Routes realPlan = routesUnder(true);
    const Routes idealPlan = routesUnder(false);
    REQUIRE_FALSE(realPlan.empty());
    // Premise: on this design the two rule sets plan different leads. If MKF ever plans them
    // alike, this test no longer guards anything -- report it, do not change the fixture.
    REQUIRE(realPlan != idealPlan);

    CHECK(routesUnder(std::nullopt) == realPlan);
    // The policy restores the caller's setting when it ends.
    CHECK_FALSE(settings.get_coil_use_real_winding_geometry());
}

// The assembler's general fuse may leave a piece out of the boolean when the piece lies entirely inside the copper before
// it (A u B = A). That is only safe on proof. On 13_current_sense (ABT #1278) a cut that came back EMPTY was taken as the
// proof for a 2.1 mm dragback descent against a 0.06 mm bend, and the descent vanished from the conductor: an open circuit
// in a STEP that still looked whole from the outside. mvb::pieceLiesInside asks three measures to agree (box, vertices,
// cut). The cut is the only measure a healthy boolean needs -- the bar across the C below is caught by nothing else -- and
// the box and the vertices are what stands when the boolean is the thing that failed.
TEST_CASE("Assembler: a piece is absorbed only when it is proven to lie inside the copper before it (ABT #1278)",
          "[realwinding][absorb]") {
    const double mm = 1e-3;
    const auto box = [&](double x0, double y0, double z0, double x1, double y1, double z1) -> TopoDS_Shape {
        return BRepPrimAPI_MakeBox(gp_Pnt(x0 * mm, y0 * mm, z0 * mm), gp_Pnt(x1 * mm, y1 * mm, z1 * mm)).Shape();
    };
    const auto volumeOf = [](const TopoDS_Shape& sh) {
        GProp_GProps g;
        BRepGProp::VolumeProperties(sh, g);
        return g.Mass();
    };
    const auto inside = [&](const TopoDS_Shape& piece, const TopoDS_Shape& host) {
        return mvb::pieceLiesInside(piece, volumeOf(piece), host);
    };
    const TopoDS_Shape slab = box(0, 0, 0, 3, 3, 1);

    SECTION("a piece strictly inside is inside") { CHECK(inside(box(1, 1, 0.25, 2, 2, 0.75), slab)); }
    SECTION("a piece flush with the host's faces is inside") { CHECK(inside(box(0, 0, 0, 1, 1, 1), slab)); }
    SECTION("the host is inside itself") { CHECK(inside(slab, slab)); }
    SECTION("a long piece through a small host is not inside it") {
        // the sizes of 13_current_sense's case: a 2.1 mm descent of a 0.1 mm wire, a bend 0.12 mm across
        const TopoDS_Shape bend = box(0, 0, 0, 0.12, 0.12, 0.12);
        const TopoDS_Shape descent = box(-2.1, 0.01, 0.01, 0.06, 0.11, 0.11);
        CHECK_FALSE(inside(descent, bend));
        CHECK(volumeOf(descent) > 10.0 * volumeOf(bend));   // the fixture is the case: the piece dwarfs its host
    }
    SECTION("a piece within the host's box with a corner in the open is not inside") {
        const TopoDS_Shape ball = BRepPrimAPI_MakeSphere(gp_Pnt(0, 0, 0), 1.0 * mm).Shape();
        CHECK_FALSE(inside(box(0.6, 0.6, 0.6, 0.7, 0.7, 0.7), ball));   // far corner 1.21 mm from the centre
        CHECK(inside(box(0.3, 0.3, 0.3, 0.5, 0.5, 0.5), ball));         // far corner 0.87 mm from the centre
    }
    SECTION("a bar across the opening of a C is not inside the C, though its box and every vertex are") {
        BRepAlgoAPI_Cut notch(slab, box(1, 1, 0, 2, 3, 1));
        REQUIRE(notch.IsDone());
        const TopoDS_Shape c = notch.Shape();
        REQUIRE(volumeOf(c) == Catch::Approx(7.0 * mm * mm * mm).epsilon(1e-9));
        const TopoDS_Shape bar = box(0.5, 2, 0.25, 2.5, 2.5, 0.75);   // ends in the two arms, middle over the opening
        size_t vertices = 0;
        BRepClass3d_SolidClassifier in(c);
        for (TopExp_Explorer ex(bar, TopAbs_VERTEX); ex.More(); ex.Next(), ++vertices) {
            in.Perform(BRep_Tool::Pnt(TopoDS::Vertex(ex.Current())), Precision::Confusion());
            CHECK(in.State() == TopAbs_IN);
        }
        REQUIRE(vertices > 0);
        CHECK_FALSE(inside(bar, c));
        CHECK(inside(box(0.25, 2, 0.25, 0.75, 2.5, 0.75), c));   // the same bar cut down to one arm
    }
    SECTION("nothing is proven about a null shape or a piece of no volume") {
        CHECK_FALSE(mvb::pieceLiesInside(TopoDS_Shape(), 1.0, slab));
        CHECK_FALSE(mvb::pieceLiesInside(box(1, 1, 0.25, 2, 2, 0.75), 1.0, TopoDS_Shape()));
        CHECK_FALSE(mvb::pieceLiesInside(box(1, 1, 0.25, 2, 2, 0.75), 0.0, slab));
    }
}

// ABT #2547: a rectangular wire's MAS edgeRadius rounds its section in every path that draws it,
// idealised and real, through TurnBuilder::sectionCornerRadius. The design is
// realwinding_toroid_rect.json as it is (12 turns of 0.9 x 0.6 mm enamelled wire, which carries no
// edgeRadius and so stays sharp); these tests give its wire a radius in memory, the fixture file is
// unchanged.
namespace {

json with_edge_radius(json magneticJson, std::optional<double> radius) {
    for (auto& winding : magneticJson.at("coil").at("functionalDescription")) {
        auto& wire = winding.at("wire");
        REQUIRE(wire.is_object());
        REQUIRE(wire.at("type") == "rectangular");
        if (radius) {
            wire["edgeRadius"] = json{{"nominal", *radius}};
        }
        else {
            wire.erase("edgeRadius");
        }
    }
    return magneticJson;
}

double conductor_volume(const json& magneticJson, bool realWinding, mvb::EnamelGateVerdict* verdict = nullptr) {
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, realWinding);
    mvb::MagneticBuilder builder;
    auto named = builder.buildAllNamed(enriched, /*includeBobbin=*/false, 0, mvb::DEFAULT_WIRE_POLYGON_SEGMENTS,
                                       /*corePolygonSegments=*/0, /*paintCoating=*/false, false, false, 0.0,
                                       realWinding, /*femReady=*/false, /*skipGeometryChecks=*/false, verdict);
    double volume = 0;
    for (const auto& shape : named) {
        if (shape.role == mvb::Role::Turn) {
            volume += shapeVolume(shape.shape);
        }
    }
    REQUIRE(volume > 0.0);
    return volume;
}

// Per Turn-role shape, its solids in build order.
std::vector<std::vector<TopoDS_Shape>> turn_solids(const json& magneticJson, bool realWinding, bool paintCoating) {
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, realWinding);
    mvb::MagneticBuilder builder;
    auto named = builder.buildAllNamed(enriched, /*includeBobbin=*/false, 0, mvb::DEFAULT_WIRE_POLYGON_SEGMENTS,
                                       /*corePolygonSegments=*/0, paintCoating, false, false, 0.0, realWinding, /*femReady=*/false);
    std::vector<std::vector<TopoDS_Shape>> turns;
    for (const auto& shape : named) {
        if (shape.role != mvb::Role::Turn) continue;
        turns.emplace_back();
        for (TopExp_Explorer e(shape.shape, TopAbs_SOLID); e.More(); e.Next()) turns.back().push_back(e.Current());
    }
    return turns;
}

}  // namespace

TEST_CASE("A rounded rectangular wire's toroid turns: volume in the ratio of the sections", "[realwinding][edge-radius]") {
    // 0.9 x 0.6 mm, r = 0.15 mm (a quarter of the thickness).
    const double width = 0.0009, thickness = 0.0006, radius = 0.00015;
    const double sectionRatio = (width * thickness - (4 - std::numbers::pi) * radius * radius) / (width * thickness);
    const auto fixture = loadFixture("realwinding_toroid_rect.json");
    SECTION("idealised turns") {
        // The idealised toroid turn is its tubes and chord runs (prisms of the section) and four
        // quarter-swept corners bent at half the wire's width about an axis its inner side lies on.
        // A straight piece holds the rounded section: its volume is the sharp one's times the ratio
        // of the sections. A corner keeps its two axis-side corners sharp (a rounded edge leaving the
        // axis tangentially revolves into a horn, no solid): its volume is Pappus of that D-section,
        // whose centroid lies inward of the rectangle's, so its ratio is (A_D x_D) / (A x).
        const double halfWidth = width / 2, bend = halfWidth;   // the builder's bend: max(w, h) / 2
        const double spandrel = (1 - std::numbers::pi / 4) * radius * radius;
        const double spandrelOffset = (halfWidth - radius) + 2 * radius / (3 * (4 - std::numbers::pi));
        const double areaD = width * thickness - 2 * spandrel;
        const double centroidD = bend - 2 * spandrel * spandrelOffset / areaD;
        const double cornerRatio = areaD * centroidD / (width * thickness * bend);
        const auto rounded = turn_solids(with_edge_radius(fixture, radius), false, false);
        const auto sharp = turn_solids(with_edge_radius(fixture, std::nullopt), false, false);
        REQUIRE(rounded.size() == sharp.size());
        REQUIRE(!rounded.empty());
        for (size_t turn = 0; turn < rounded.size(); ++turn) {
            REQUIRE(rounded[turn].size() == sharp[turn].size());
            size_t corners = 0;
            for (size_t piece = 0; piece < rounded[turn].size(); ++piece) {
                INFO("turn " << turn << " piece " << piece);
                CHECK(BRepCheck_Analyzer(rounded[turn][piece]).IsValid());
                const double ratio = shapeVolume(rounded[turn][piece]) / shapeVolume(sharp[turn][piece]);
                INFO("ratio " << ratio << " (section " << sectionRatio << ", corner " << cornerRatio << ")");
                const bool straight = std::abs(ratio - sectionRatio) <= 1e-9 * sectionRatio;
                const bool corner = std::abs(ratio - cornerRatio) <= 1e-9 * cornerRatio;
                CHECK((straight || corner));
                corners += corner ? 1 : 0;
            }
            CHECK(corners == 4);
        }
    }
    SECTION("real winding, and the enamel gate still certifies it") {
        mvb::EnamelGateVerdict roundedVerdict = mvb::EnamelGateVerdict::NotRun;
        mvb::EnamelGateVerdict sharpVerdict = mvb::EnamelGateVerdict::NotRun;
        const double rounded = conductor_volume(with_edge_radius(fixture, radius), true, &roundedVerdict);
        const double sharp = conductor_volume(with_edge_radius(fixture, std::nullopt), true, &sharpVerdict);
        INFO("rounded " << rounded << " m^3, sharp " << sharp << " m^3, section ratio " << sectionRatio);
        // The real winding's leads and bends carry the same section as its wraps.
        CHECK(rounded / sharp == Catch::Approx(sectionRatio).margin(1e-3));
        CHECK(sharpVerdict == mvb::EnamelGateVerdict::Certified);
        CHECK(roundedVerdict == mvb::EnamelGateVerdict::Certified);
    }
    SECTION("real winding drawn coated: the wrap corners turn about their own inner side") {
        // MKF bends a flat wire edgewise at half its OUTER width, so the coated section's inner side lies on the
        // bend axis of every wrap corner. With the edges rounded all round, each corner revolved into a horn and
        // the conductor came out as 105 solids, 16 of them invalid, where the sharp one is one valid solid.
        const auto rounded = turn_solids(with_edge_radius(fixture, radius), true, /*paintCoating=*/true);
        const auto sharp = turn_solids(with_edge_radius(fixture, std::nullopt), true, /*paintCoating=*/true);
        REQUIRE(rounded.size() == sharp.size());
        REQUIRE(!rounded.empty());
        double roundedVolume = 0.0, sharpVolume = 0.0;
        for (size_t conductor = 0; conductor < rounded.size(); ++conductor) {
            INFO("conductor " << conductor << ": " << rounded[conductor].size() << " solids rounded, " << sharp[conductor].size() << " sharp");
            CHECK(rounded[conductor].size() == sharp[conductor].size());
            size_t invalid = 0;
            for (const auto& solid : rounded[conductor]) {
                invalid += BRepCheck_Analyzer(solid).IsValid() ? 0 : 1;
                roundedVolume += shapeVolume(solid);
            }
            CHECK(invalid == 0);
            for (const auto& solid : sharp[conductor]) sharpVolume += shapeVolume(solid);
        }
        // The coated section is 0.98 x 0.68 mm with corners of 0.19 mm (the copper's and the coating): its straights
        // carry the fully rounded section, its corners the one with the axis-side corners sharp, so the copper drawn
        // lies between the two section ratios.
        const double coatedWidth = 0.00098, coatedThickness = 0.00068, coatedRadius = 0.00019;
        const double coatedSectionRatio = (coatedWidth * coatedThickness - (4 - std::numbers::pi) * coatedRadius * coatedRadius) /
                                          (coatedWidth * coatedThickness);
        INFO("rounded " << roundedVolume << " m^3, sharp " << sharpVolume << " m^3, fully rounded section ratio " << coatedSectionRatio);
        CHECK(roundedVolume < sharpVolume);
        CHECK(roundedVolume / sharpVolume > coatedSectionRatio - 1e-3);
    }
    SECTION("real winding: edges rounded almost to a half round still weld into one solid") {
        // Flat winding wire is rolled with an edge radius close to half its thickness (4 x 1.06 mm: 0.5 mm, which
        // leaves a side flat of 0.06 mm). Here 0.28 mm on the 0.6 mm thickness leaves a side flat of 0.04 mm down
        // every straight. The union's sheet guard took that flat for a leftover of the boolean and refused both
        // welds, so the conductor came out as its loose pieces where the sharp wire is one solid.
        const double nearHalfRound = 0.00028;
        CHECK(mvb::rectNarrowestFaceRatio(width, thickness, nearHalfRound) == Catch::Approx((thickness - 2 * nearHalfRound) / thickness));
        CHECK(mvb::rectNarrowestFaceRatio(width, thickness, 0.0) == 1.0);
        const auto rounded = turn_solids(with_edge_radius(fixture, nearHalfRound), true, /*paintCoating=*/false);
        const auto sharp = turn_solids(with_edge_radius(fixture, std::nullopt), true, /*paintCoating=*/false);
        REQUIRE(rounded.size() == sharp.size());
        REQUIRE(!rounded.empty());
        double roundedVolume = 0.0, sharpVolume = 0.0;
        for (size_t conductor = 0; conductor < rounded.size(); ++conductor) {
            INFO("conductor " << conductor << ": " << rounded[conductor].size() << " solids rounded, " << sharp[conductor].size() << " sharp");
            REQUIRE(sharp[conductor].size() == 1);
            CHECK(rounded[conductor].size() == 1);
            for (const auto& solid : rounded[conductor]) {
                CHECK(BRepCheck_Analyzer(solid).IsValid());
                roundedVolume += shapeVolume(solid);
            }
            sharpVolume += shapeVolume(sharp[conductor].front());
        }
        const double nearHalfRoundRatio = (width * thickness - (4 - std::numbers::pi) * nearHalfRound * nearHalfRound) / (width * thickness);
        INFO("rounded " << roundedVolume << " m^3, sharp " << sharpVolume << " m^3, section ratio " << nearHalfRoundRatio);
        CHECK(roundedVolume / sharpVolume == Catch::Approx(nearHalfRoundRatio).margin(1e-3));
    }
}

// ABT #3536. A ONE-TURN CONDUCTOR IS DRAWN FROM ITS ENTRANCE LANE TO ITS EXIT LANE. A turn that no wrap carries on from used
// to be a ring from the middle of its connection face to the middle, whatever lanes MKF gave its leads: it did not meet them,
// and it ran across the gap MKF keeps between the two, where a neighbour's lead climbs.
namespace {

using Path = mvb::ConductorBuilder::PathPolyline;

std::vector<Path> pathsOf(const OpenMagnetics::Magnetic& magnetic) {
    OpenMagnetics::Coil coil = magnetic.get_coil();
    return mvb::ConductorBuilder::buildAllPaths(coil, coil.resolve_bobbin().get_processed_description().value(), false, {});
}

// Every piece of the centreline begins where the one before it ends.
void requireUnbroken(const Path& path) {
    for (size_t i = 1; i < path.prims.size(); ++i) {
        const auto& a = path.prims[i - 1].back();
        const auto& b = path.prims[i].front();
        INFO(path.name << ", piece " << i << " of " << path.prims.size());
        CHECK(std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]) < 1e-9);
    }
}

// Every one-turn conductor of `magnetic`: one unbroken centreline, whose turn runs from the lead at MKF's entrance lane to
// the lead at its exit lane. Returns how many there were.
size_t requireRingsBetweenLanes(const OpenMagnetics::Magnetic& magnetic, const std::vector<Path>& paths) {
    OpenMagnetics::Coil coil = magnetic.get_coil();
    const auto layout = coil.get_connection_layout();
    size_t rings = 0;
    for (const auto& winding : coil.get_functional_description()) {
        if (winding.get_number_turns() != 1) continue;
        for (int64_t parallel = 0; parallel < winding.get_number_parallels(); ++parallel) {
            const std::string name = winding.get_name() + " parallel " + std::to_string(parallel);
            INFO(name);
            std::optional<double> entrance, exit;
            for (const auto& r : layout.routes) {
                if (r.winding != winding.get_name() || r.parallel != parallel) continue;
                if (r.kind == OpenMagnetics::ConnectionKind::TERMINAL_ENTRANCE) entrance = r.exitSlot;
                if (r.kind == OpenMagnetics::ConnectionKind::TERMINAL_EXIT) exit = r.exitSlot;
            }
            REQUIRE(entrance);
            REQUIRE(exit);
            const auto path = std::find_if(paths.begin(), paths.end(), [&](const Path& p) { return p.name == name; });
            REQUIRE(path != paths.end());
            requireUnbroken(*path);
            size_t first = 0, last = path->prims.size();
            while (first < last && path->primIsLead[first]) ++first;
            while (last > first && path->primIsLead[last - 1]) --last;
            REQUIRE(first < last);
            // Which way a face is turned in the assembly is the winding's connection side; the lanes are stated on the face.
            const double side = path->prims[first].front()[2] < 0 ? 1.0 : -1.0;
            // The straight run of each lead next to the turn (its bend into the turn, where it has one, counts as lead) ...
            const auto runAt = [&](auto from, auto to) {
                for (auto i = from; i != to; i < to ? ++i : --i)
                    if (std::abs(path->prims[i].front()[0] - path->prims[i].back()[0]) < 1e-12) return side * path->prims[i].front()[0];
                throw std::runtime_error(name + ": no straight lead run on the connection face");
            };
            CHECK(std::abs(runAt(static_cast<long>(first) - 1, -1L) - *entrance) < 1e-9);
            CHECK(std::abs(runAt(static_cast<long>(last), static_cast<long>(path->prims.size())) - *exit) < 1e-9);
            // ... and the turn stays on its own side of it: it does not run past the lead.
            CHECK(side * path->prims[first].front()[0] <= *entrance + 1e-9);
            CHECK(side * path->prims[last - 1].back()[0] >= *exit - 1e-9);
            ++rings;
        }
    }
    return rings;
}

}  // namespace

TEST_CASE("Real winding: a one-turn conductor runs from lane to lane on an oblong and on a rectangular column",
          "[realwinding][loneturn]") {
    // MKF's own test designs. On the EL 25's oblong column the connection face is the cap's arc, and the lanes stand on it.
    for (const auto& [file, count] : std::vector<std::pair<std::string, size_t>>{{"simplest_transformer.json", 2}, {"error_C_shape.json", 1}}) {
        DYNAMIC_SECTION(file) {
            std::ifstream f(std::filesystem::path(MKF_TEST_DATA_DIR) / file);
            REQUIRE(f.good());
            json j = json::parse(f);
            if (j.contains("magnetic")) j = json(j.at("magnetic"));
            const auto magnetic = mvb::magnetic_autocomplete_safe(j, true);
            CHECK(requireRingsBetweenLanes(magnetic, pathsOf(magnetic)) == count);
        }
    }
}

TEST_CASE("Real winding: the last turn on an oblong column meets its lead at an exit lane off the centre", "[realwinding][loneturn]") {
    // MKF's own test design, 21 turns in three layers, exit lane 0.367 mm. The lane stands on the cap's arc, nearer the column
    // than its apex, and the lead used to stop at the apex' depth, 18 um short of the turn.
    std::ifstream f(std::filesystem::path(MKF_TEST_DATA_DIR) / "buck_inductor three layers.json");
    REQUIRE(f.good());
    json j = json::parse(f);
    if (j.contains("magnetic")) j = json(j.at("magnetic"));
    const auto paths = pathsOf(mvb::magnetic_autocomplete_safe(j, true));
    REQUIRE(paths.size() == 1);
    requireUnbroken(paths.front());
}

TEST_CASE("Real winding: a level ring refuses the lanes and rows it cannot be drawn at", "[realwinding][loneturn]") {
    using OpenMagnetics::ConnectionKind;
    auto terminal = [](ConnectionKind kind, double lane) {
        OpenMagnetics::ConnectionRoute r;
        r.winding = "W";
        r.parallel = 0;
        r.kind = kind;
        r.exitSlot = lane;
        r.wrapDirection = -1;
        r.waypoints = {{0.005, 0.001}, {0.005, 0.001}};
        return r;
    };
    OpenMagnetics::ConnectionLayout layout;
    layout.routes = {terminal(ConnectionKind::TERMINAL_ENTRANCE, -0.002), terminal(ConnectionKind::TERMINAL_EXIT, 0.001)};
    auto& in = layout.routes[0];
    auto& out = layout.routes[1];
    auto read = [&] { return mvb::levelRingLanes(layout, "W", 0, 0.001, "'W parallel 0 turn 0'"); };
    auto reasonOf = [](const std::function<void()>& f) -> std::optional<mvb::RefusalReason> {
        try { f(); } catch (const mvb::Refusal& e) { return e.reason(); }
        return std::nullopt;
    };
    const auto lanes = read();
    CHECK(lanes.entrance == -0.002);
    CHECK(lanes.exit == 0.001);

    SECTION("a lane without a wrap direction") {
        in.wrapDirection.reset();
        CHECK(reasonOf(read) == mvb::RefusalReason::InconsistentMasData);
    }
    SECTION("a row start or a row end at another height") {
        auto& r = GENERATE(0, 1) == 0 ? in : out;
        r.rowEndX = *r.exitSlot;
        r.rowEndFromX = 0.004;
        r.rowEndFromHeight = 0.001;
        r.rowEndHeight = 0.001;
        CHECK_FALSE(reasonOf(read));
        r.rowEndHeight = 0.0012;
        CHECK(reasonOf(read) == mvb::RefusalReason::NoTerminalLeadRoute);
    }
    SECTION("a slot ramp that meets the turn at another height") {
        out.slotRampLength = 0.001;
        out.waypoints.front()[1] = 0.0013;
        out.slotRampEndHeight = 0.0003;
        CHECK_FALSE(reasonOf(read));
        out.slotRampEndHeight = 0.0002;
        CHECK(reasonOf(read) == mvb::RefusalReason::NoTerminalLeadRoute);
    }
    SECTION("an exit left of the entrance") {
        CHECK_FALSE(reasonOf([] { mvb::requireRingEndsAfterItsStart(-0.002, 0.001, "W"); }));
        CHECK(reasonOf([] { mvb::requireRingEndsAfterItsStart(0.001, -0.002, "W"); }) == mvb::RefusalReason::NoTerminalLeadRoute);
    }
}

// A straight whose two end planes cross inside the wire has no prism that can start on its neighbour's mitre cut. The
// handoff rule ("shorter than three facet chords") kept such pieces on the knife construction at 16 sides, but it
// counts chords, so on a finer polygon it let them through and the builder threw ("the prism that must start on the
// mitre cut ... was refused"). Measured 2026-12-15: this GaN inductor (E 13/8, its entrance lead's first straight) and
// the EP13 EMI filter were refused at 48 sides, built at 16..40. Capacitance meshes use 48 sides (Alf, 2026-12-15).
TEST_CASE("Real winding: a 48-sided wire builds where a straight is too short for its two mitres",
          "[realwinding][connectivity][seg48]") {
    // Built the way AlfFEM's mesher builds it (Mesh3d.cpp): lead tips on one plane, welded pieces, no pins, the bobbin.
    ScopedEnv1403 plane("MVB_FAN_TERMINALS_ON_PLANE", "1");
    ScopedEnv1403 weld("MVB_WELD_ALL", "1");
    struct NoPins {
        NoPins() { auto& s = OpenMagnetics::Settings::GetInstance(); s.set_coil_connect_leads_to_pins(false); s.set_coil_quick_bobbin_generate_pins(false); }
        ~NoPins() { OpenMagnetics::Settings::GetInstance().reset(); }
    } noPins;
    auto magneticJson = loadFixture("realwinding_e138_gan_short_lead_straight.json");
    auto enriched = mvb::magnetic_autocomplete_safe(magneticJson, /*useRealWindingGeometry=*/true);
    mvb::MagneticBuilder builder;
    std::vector<mvb::NamedShape> named;
    REQUIRE_NOTHROW(named = builder.buildAllNamed(enriched, /*includeBobbin=*/true, /*symmetryPlanes=*/0,
                                                  /*wirePolygonSegments=*/48, mvb::DEFAULT_CORE_POLYGON_SEGMENTS,
                                                  /*paintCoating=*/false, /*emitCoatingShells=*/false,
                                                  /*includeInsulation=*/false, /*coreCoatingThickness=*/0.0,
                                                  /*useRealWindingGeometry=*/true, /*femReady=*/true));
    int conductors = 0;
    for (const auto& ns : named) {
        if (ns.name.find("parallel") == std::string::npos || ns.name.find("terminal") != std::string::npos) continue;
        ++conductors;
        INFO("conductor: " << ns.name);
        REQUIRE(shapeVolume(ns.shape) > 0.0);
        REQUIRE(connectedSolidComponents(ns.shape) == 1);
    }
    REQUIRE(conductors > 0);
}

// A layout stored as a real winding holds more crossings than turns; its closed turns come from MKF's ideal layout of the same coil.
TEST_CASE("A coil stored as a real winding has one closed turn per turn in its ideal model", "[ideal][abt4273]") {
    const auto rings = [](const nlohmann::json& magnetic) {
        mvb::MagneticBuilder b;
        std::map<std::string, int> out;
        for (const auto& s : b.buildAllNamed(mvb::magnetic_autocomplete_safe(magnetic, /*useRealWindingGeometry=*/false)))
            if (s.role == mvb::Role::Turn) ++out[s.name.substr(0, s.name.find(" parallel"))];
        return out;
    };
    SECTION("interleaved, RM 12") {
        const auto stored = loadFixture("sweep_transformer_rm12_litz_one_radial_step.json");
        REQUIRE(stored.at("coil").at("turnsDescription").size() == 25);
        const auto drawn = rings(stored);
        CHECK(drawn.at("Primary") == 18);
        CHECK(drawn.at("Secondary") == 3);
        // Wound again from its stated sections: still interleaved, each section with the turns it states.
        const auto split = [](const nlohmann::json& coil) {
            std::vector<std::pair<std::string, double>> out;
            for (const auto& section : coil.at("sectionsDescription"))
                if (section.at("type") == "conduction")
                    out.emplace_back(section.at("partialWindings")[0].at("winding"), section.at("partialWindings")[0].at("parallelsProportion")[0]);
            return out;
        };
        nlohmann::json ideal;
        OpenMagnetics::to_json(ideal, mvb::magnetic_autocomplete_safe(stored, false).get_coil());
        const auto before = split(stored.at("coil")), after = split(ideal);
        REQUIRE(before.size() == 4);
        REQUIRE(after.size() == before.size());
        for (size_t k = 0; k < before.size(); ++k) {
            CHECK(after[k].first == before[k].first);
            CHECK(after[k].second == Catch::Approx(before[k].second));
        }
    }
    SECTION("toroid, whose last pass has no outer crossing") {
        const auto given = loadFixture("realwinding_toroid.json");
        nlohmann::json stored;
        OpenMagnetics::to_json(stored, mvb::magnetic_autocomplete_safe(given, /*useRealWindingGeometry=*/true));
        int turns = 0;
        for (const auto& [winding, count] : rings(stored)) turns += count;
        CHECK(turns == 12);
    }
}

// A coated drawing of a foil was refused: its leads lie on bare copper. MKF winds the sheets bare, a film between them (Alf, 2026-12-30).
TEST_CASE("A coated drawing shows a foil bare, at the pitch MKF winds it, and the wire beside it coated", "[foil][abt4273]") {
    const bool real = GENERATE(true, false);
    CAPTURE(real);
    const auto enriched = mvb::magnetic_autocomplete_safe(loadFixture("realwinding_two_switch_forward_litz_foil.json"), real);
    const auto copperOf = [&](bool paintCoating) {
        mvb::MagneticBuilder b;
        std::map<std::string, double> out;
        for (const auto& s : b.buildAllNamed(enriched, /*includeBobbin=*/false, 0, 0, 12, paintCoating, false, false, 0.0, real, /*femReady=*/false)) {
            if (s.role != mvb::Role::Turn && s.role != mvb::Role::TurnCoating) continue;
            GProp_GProps props;
            BRepGProp::VolumeProperties(s.shape, props);
            out[s.name.substr(0, s.name.find(' '))] += props.Mass();
        }
        return out;
    };
    const auto coated = copperOf(true), bare = copperOf(false);
    CHECK(coated.at("Secondary") == Catch::Approx(bare.at("Secondary")).epsilon(1e-6));
    auto coil = enriched.get_coil();
    const MAS::Wire litz = coil.resolve_wire(0);
    const double outer = mvb::TurnBuilder::wireDimensions(litz, true).first, copper = mvb::TurnBuilder::wireDimensions(litz, false).first;
    CHECK(outer > copper);
    CHECK(coated.at("Primary") / bare.at("Primary") == Catch::Approx(outer * outer / (copper * copper)).epsilon(5e-3));
}

#include "mvb/mesh/SizeField.h"
#include "mvb/mesh/FlatTets.h"
#include <array>
#include <functional>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <vector>

#include <gmsh.h>

#include <algorithm>
#include <numeric>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <cerrno>
#include <csignal>
#include <cstdlib>
#include <cstring>
#include <sstream>
#include <string>

#include <sys/wait.h>
#include <unistd.h>
#include <chrono>
#include <thread>

namespace mvb::mesh {

namespace gf = gmsh::model::mesh::field;
namespace go = gmsh::option;

double wire_scale_target(double surface_radius) {
    if (!(surface_radius > 0.0)) throw std::invalid_argument("wire_scale_target: the surface radius must be > 0");
    return 1.2 * surface_radius;
}

double foil_scale_target(double thickness) {
    if (!(thickness > 0.0)) throw std::invalid_argument("foil_scale_target: the foil thickness must be > 0");
    return 2.0 * thickness;
}

std::optional<std::string> winding_of_conductor_region(const std::string& region) {
    if (region.rfind("winding_", 0) == 0) return region.substr(8);
    if (region.rfind("turn_", 0) == 0) {
        const auto last = region.rfind('_');
        if (last > 5) return region.substr(5, last - 5);
    }
    return std::nullopt;
}

std::map<std::string, double> automatic_conductor_targets(const std::vector<std::string>& conductor_regions,
                                                          const std::map<std::string, double>& wire_target_by_winding) {
    std::map<std::string, double> targets;
    for (const auto& region : conductor_regions) {
        const auto winding = winding_of_conductor_region(region);
        if (!winding) continue;
        const auto it = wire_target_by_winding.find(*winding);
        if (it == wire_target_by_winding.end())
            throw std::runtime_error("mesh sizing: conductor region '" + region + "' belongs to no winding of the coil's "
                                     "functional description; it has no wire to be sized from");
        targets["winding_" + *winding] = it->second;
    }
    return targets;
}

bool corridor_binds(double bound, double target_a, double target_b) { return bound < std::max(target_a, target_b); }

std::vector<std::size_t> corridors_about(const std::vector<NeighbourApproach>& approaches) {
    std::vector<std::size_t> order(approaches.size()), out;
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::sort(order.begin(), order.end(), [&](std::size_t l, std::size_t r) { return approaches[l].segment < approaches[r].segment; });
    std::optional<std::size_t> best, tightest;
    for (std::size_t k = 0; k < order.size(); ++k) {
        const NeighbourApproach& a = approaches[order[k]];
        if (!a.touching && (!best || a.size < approaches[*best].size)) best = order[k];
        const bool last = k + 1 == order.size() || approaches[order[k + 1]].segment != a.segment + 1 ||
                          approaches[order[k + 1]].conductor != a.conductor;
        if (!last || !best) continue;
        out.push_back(*best);
        if (!tightest || approaches[*best].size < approaches[*tightest].size) tightest = best;
        best.reset();
    }
    std::erase_if(out, [&](std::size_t k) { return k != *tightest && !approaches[k].crosses; });
    return out;
}

double chord_bound(double radius, double gap) {
    if (!(radius > 0.0)) throw std::invalid_argument("chord_bound: the radius of curvature must be > 0");
    if (!(gap >= 0.0)) throw std::invalid_argument("chord_bound: the gap must be >= 0");
    return 0.8 * std::sqrt(4.0 * radius * gap);
}

double widest_binding_gap(double radius, double target) {
    if (!(radius > 0.0)) throw std::invalid_argument("widest_binding_gap: the radius of curvature must be > 0");
    if (!(target > 0.0)) throw std::invalid_argument("widest_binding_gap: the target must be > 0");
    return std::min((target / 0.8) * (target / 0.8) / (4.0 * radius), radius / 0.32);
}

bool surfaces_face(double cos_normals, double radius, double target) {
    if (!(radius > 0.0)) throw std::invalid_argument("surfaces_face: the radius of curvature must be > 0");
    if (!(target > 0.0)) throw std::invalid_argument("surfaces_face: the target must be > 0");
    const double alpha = std::acos(std::clamp(-cos_normals, -1.0, 1.0));   // 0 between the parallel walls of a gap
    return alpha < std::min(target / (2.0 * radius), 0.5 * std::numbers::pi);
}

double skin_depth(double f_hz, double sigma, double mur) {
    if (!(f_hz > 0.0))  throw std::invalid_argument("skin_depth: frequency must be > 0");
    if (!(sigma > 0.0)) throw std::invalid_argument("skin_depth: conductivity must be > 0");
    if (!(mur > 0.0))   throw std::invalid_argument("skin_depth: mu_r must be > 0");
    const double mu0 = 4.0e-7 * std::numbers::pi;
    return 1.0 / std::sqrt(std::numbers::pi * f_hz * mu0 * mur * sigma);
}

SizeFieldBuilder::SizeFieldBuilder(int dim, double air_target, const SizingPolicy& policy)
    : dim_(dim), air_target_(air_target), policy_(policy) {
    if (dim_ != 2 && dim_ != 3) throw std::invalid_argument("SizeFieldBuilder: dim must be 2 or 3");
    if (!(air_target_ > 0.0))   throw std::invalid_argument("SizeFieldBuilder: air_target must be > 0");
}

void SizeFieldBuilder::add_distance_refinement(const std::vector<double>& entities, double size_min,
                                               double dist_min, double dist_max, int sampling) {
    if (entities.empty() || !(size_min > 0.0)) return;   // nothing to refine toward
    if (dist_min <= 0.0) dist_min = size_min;
    if (dist_max <= 0.0) dist_max = policy_.dist_band * size_min;
    const int df = gf::add("Distance");
    gf::setNumbers(df, dim_ == 2 ? "CurvesList" : "SurfacesList", entities);
    // SAMPLING AT AN ABSOLUTE SPACING. gmsh's Distance is the distance to a POINT CLOUD on the entities, and
    // "Sampling" spaces that cloud relative to each face (bbox diagonal / Sampling), whatever the band it feeds:
    //  - a long face is under-sampled. 21_interleaved_flyback's welded wire is 27 mm x 0.1 mm strips, sampled every
    //    ~0.25 mm, against a 0.02-0.04 mm band (fast mode, halo 0.2): between two samples the copper surface itself
    //    was outside the band and took the 10 mm air size. Triangles that long on a curved wire cut the next turn,
    //    64 um away -- tetgen's "PLC Error: a segment and a facet intersect", then a winding with zero elements;
    //  - a small face is over-sampled. 02_flyback's 20,552 copper faces (13,488 under 0.01 mm^2) got ~1e4 points
    //    each, ~2e8 points and >13 GB of a 16.6 GB mesher peak.
    // The fork's "SamplingDistance" spaces the cloud at an absolute s on every face (~area/s^2 points). The
    // distance to such a cloud overestimates the true one by at most s/sqrt(3), so both thresholds move out by
    // that much: every point within dist_min of the entities is then guaranteed the fine size, at half an element
    // of spacing, without needing a cloud finer than the elements it sizes.
    const double spacing = 0.5 * size_min;
    const double cloud_error = spacing / std::numbers::sqrt3;
    gf::setNumber(df, "Sampling", static_cast<double>(sampling));   // unused once SamplingDistance is set
    gf::setNumber(df, "SamplingDistance", spacing);
    const int tf = gf::add("Threshold");
    gf::setNumber(tf, "InField", df);
    gf::setNumber(tf, "SizeMin", size_min);
    gf::setNumber(tf, "SizeMax", air_target_);
    gf::setNumber(tf, "DistMin", dist_min + cloud_error);
    gf::setNumber(tf, "DistMax", dist_max + cloud_error);
    gf::setNumber(tf, "StopAtDistMax", 1);   // far field defers to the ceiling, not this threshold
    fields_.push_back(tf);
    finest_ = std::min(finest_, size_min);
}

void SizeFieldBuilder::add_curve_size(const std::vector<double>& curves, double size) {
    if (curves.empty()) return;
    if (dim_ != 3) throw std::invalid_argument("add_curve_size: 3D models only");
    if (!(size > 0.0)) throw std::invalid_argument("add_curve_size: size must be > 0");
    const int fc = gf::add("Constant");
    gf::setNumbers(fc, "CurvesList", curves);
    gf::setNumber(fc, "VIn", size);
    gf::setNumber(fc, "VOut", air_target_);
    gf::setNumber(fc, "IncludeBoundary", 0);
    fields_.push_back(fc);
    finest_ = std::min(finest_, size);
}

void SizeFieldBuilder::add_point_refinement(const std::vector<double>& points, double size_min,
                                            double dist_min, double dist_max) {
    if (points.empty() || !(size_min > 0.0)) return;
    if (!(dist_max > dist_min)) throw std::invalid_argument("add_point_refinement: dist_max must exceed dist_min");
    const int df = gf::add("Distance");
    gf::setNumbers(df, "PointsList", points);
    const int tf = gf::add("Threshold");
    gf::setNumber(tf, "InField", df);
    gf::setNumber(tf, "SizeMin", size_min);
    gf::setNumber(tf, "SizeMax", air_target_);
    gf::setNumber(tf, "DistMin", dist_min);
    gf::setNumber(tf, "DistMax", dist_max);
    gf::setNumber(tf, "StopAtDistMax", 1);
    fields_.push_back(tf);
    finest_ = std::min(finest_, size_min);
}

void SizeFieldBuilder::add_region_size(const std::vector<double>& regions, double size_in) {
    if (regions.empty() || !(size_in > 0.0)) return;
    const int fc = gf::add("Constant");
    gf::setNumbers(fc, dim_ == 2 ? "SurfacesList" : "VolumesList", regions);
    gf::setNumber(fc, "VIn", size_in);
    gf::setNumber(fc, "VOut", air_target_);
    gf::setNumber(fc, "IncludeBoundary", 1);
    fields_.push_back(fc);
    finest_ = std::min(finest_, size_in);
}

void SizeFieldBuilder::add_box(double size_in, double x0, double y0, double z0,
                               double x1, double y1, double z1, double thickness) {
    if (!(size_in > 0.0)) return;
    const int fb = gf::add("Box");
    gf::setNumber(fb, "VIn", size_in);
    gf::setNumber(fb, "VOut", air_target_);
    gf::setNumber(fb, "XMin", x0); gf::setNumber(fb, "XMax", x1);
    gf::setNumber(fb, "YMin", y0); gf::setNumber(fb, "YMax", y1);
    gf::setNumber(fb, "ZMin", z0); gf::setNumber(fb, "ZMax", z1);
    gf::setNumber(fb, "Thickness", thickness);
    fields_.push_back(fb);
    finest_ = std::min(finest_, size_in);
}

void SizeFieldBuilder::add_cylinder(double size_in, double radius, double thickness,
                                    double cx, double cy, double cz, double ax, double ay, double az) {
    if (!(size_in > 0.0) || !(radius > 0.0)) return;
    const int fc = gf::add("Cylinder");
    gf::setNumber(fc, "VIn", size_in);
    gf::setNumber(fc, "VOut", air_target_);
    gf::setNumber(fc, "Radius", radius);
    gf::setNumber(fc, "XCenter", cx); gf::setNumber(fc, "YCenter", cy); gf::setNumber(fc, "ZCenter", cz);
    gf::setNumber(fc, "XAxis", ax); gf::setNumber(fc, "YAxis", ay); gf::setNumber(fc, "ZAxis", az);
    (void)thickness;   // gmsh Cylinder has a hard VIn/VOut step; the surrounding Min grades it
    fields_.push_back(fc);
    finest_ = std::min(finest_, size_in);
}

void SizeFieldBuilder::add_ring_bands(char axis, const std::vector<RingBand>& bands) {
    if (bands.empty()) return;
    // Cylindrical coordinates about the revolution axis, written in gmsh's MathEval variables.
    std::string rad, along;
    switch (axis) {
        case 'X': case 'x': rad = "sqrt(y^2+z^2)"; along = "x"; break;
        case 'Y': case 'y': rad = "sqrt(x^2+z^2)"; along = "y"; break;
        case 'Z': case 'z': rad = "sqrt(x^2+y^2)"; along = "z"; break;
        default: throw std::invalid_argument(
            "SizeFieldBuilder::add_ring_bands: axis must be X, Y or Z");
    }
    auto F = [](double v) { char s[64]; std::snprintf(s, sizeof s, "%.10g", v); return std::string(s); };
    std::string expr;
    std::size_t used = 0;
    for (const auto& b : bands) {
        if (!(b.size_in > 0.0) || !(b.tube > 0.0) || !(b.thickness > 0.0) || !(b.radius > 0.0))
            throw std::invalid_argument("SizeFieldBuilder::add_ring_bands: size_in, radius, tube "
                                        "and thickness must all be > 0");
        if (b.size_in >= air_target_) continue;   // coarser than the ceiling: refines nothing
        // Distance from the band circle, in the (radius, along-axis) half-plane.
        const std::string d = "sqrt((" + rad + "-(" + F(b.radius) + "))^2+((" + along + ")-(" +
                              F(b.axis_pos) + "))^2)";
        const std::string ramp = "min(1,max(0,(" + d + "-(" + F(b.tube) + "))/(" +
                                 F(b.thickness) + ")))";
        const std::string term = "(" + F(b.size_in) + "+(" + F(air_target_ - b.size_in) + ")*" +
                                 ramp + ")";
        expr = expr.empty() ? term : ("min(" + expr + "," + term + ")");
        finest_ = std::min(finest_, b.size_in);
        ++used;
    }
    if (!used) return;
    const int fe = gf::add("MathEval");
    gf::setString(fe, "F", expr);
    fields_.push_back(fe);
}

void SizeFieldBuilder::add_ceiling(double size) {
    if (!(size > 0.0)) return;
    const int fc = gf::add("MathEval");
    char buf[64]; std::snprintf(buf, sizeof(buf), "%.10g", size);
    gf::setString(fc, "F", buf);
    fields_.push_back(fc);
}

int SizeFieldBuilder::finalize(double min_floor) {
    if (fields_.empty())
        throw std::runtime_error("SizeFieldBuilder::finalize: no size sub-fields were added");
    std::vector<double> tags(fields_.begin(), fields_.end());
    const int fmin = gf::add("Min");
    gf::setNumbers(fmin, "FieldsList", tags);
    gf::setAsBackgroundMesh(fmin);
    // The Min field is now authoritative: silence every competing size source so it isn't
    // overridden by point sizes / boundary extension.
    go::setNumber("Mesh.MeshSizeFromPoints", 0);
    go::setNumber("Mesh.MeshSizeExtendFromBoundary", 0);
    // Curvature: cheap and robust in 2D (clamped below); in 3D it inflates count and fights HXT.
    go::setNumber("Mesh.MeshSizeFromCurvature", dim_ == 2 ? static_cast<double>(policy_.N_curv) : 0.0);
    // Derived floor: half the finest feature size, so gmsh never coarsens below what a field asks.
    if (min_floor <= 0.0) min_floor = (finest_ < 1e29) ? 0.5 * finest_ : 0.0;
    if (min_floor > 0.0) go::setNumber("Mesh.MeshSizeMin", min_floor);
    go::setNumber("Mesh.MeshSizeMax", air_target_);
    return fmin;
}

std::vector<int> algorithm_chain_3d() {
    if (const char* e = std::getenv("ALFFEM_ALGO3D")) return { std::atoi(e) };  // debug override
    // ALFFEM_ALGO3D_CHAIN="1,10" sets the whole chain and its ORDER, keeping a fallback. The default
    // below puts HXT first for its failure SHAPE, which is the right call in general -- but on the
    // real-winding corpus HXT wins rarely and crashes often (2026-09-20: of six meshes, FIVE were
    // produced by Delaunay and one by HXT, at the cost of a segfault and a fallback on most designs),
    // so a run over that corpus is better off asking Delaunay first and keeping HXT as the escape.
    if (const char* c = std::getenv("ALFFEM_ALGO3D_CHAIN")) {
        std::vector<int> chain; std::string tok;
        for (std::istringstream is(c); std::getline(is, tok, ','); )
            if (!tok.empty()) chain.push_back(std::atoi(tok.c_str()));
        if (chain.empty())
            throw std::runtime_error("ALFFEM_ALGO3D_CHAIN is set but empty -- give a comma-separated "
                                     "list of gmsh 3D algorithm ids, e.g. \"1,10\"");
        return chain;
    }
    // HXT first, Delaunay as fallback. The order matters because of their FAILURE SHAPES, not
    // their success rates: when HXT can't mesh, it fails in seconds ("HXT 3D mesh failed"), so
    // the fallback still gets its turn; when tetgen-Delaunay can't cope it can STALL for hours
    // in boundary recovery, starving every algorithm after it (measured on e138 at the 88 um
    // auto target: algo 1 burned a full 3600 s timeout flat at 0.5 GB; HXT then meshed the same
    // model in 458 s / 202k tets). Never 7 (MMG3D) for first pass.
    return { 10, 1 };
}

std::vector<int> algorithm_chain_2d(bool boundary_layer) {
    if (const char* e = std::getenv("ALFFEM_ALGO2D")) return { std::atoi(e) };
    if (boundary_layer) return { 7, 6 };   // BAMG honours the anisotropic BL metric
    return { 6, 5 };                        // Frontal-Delaunay -> Delaunay
}

int outer_face_algorithm_2d() { return 5; }

std::size_t nodes_in_enclosed_fine_zone(int algorithm2d) {
    if (gmsh::isInitialized()) throw std::runtime_error("nodes_in_enclosed_fine_zone: a gmsh session is already open");
    gmsh::initialize();
    struct Close { ~Close() { gmsh::finalize(); } } close;
    go::setNumber("General.Terminal", 0);
    gmsh::model::add("enclosed_fine_zone");
    const double mm = 1e-3;
    const int face = gmsh::model::occ::addRectangle(-22.5 * mm, -22.5 * mm, 0.0, 45.0 * mm, 45.0 * mm);
    const int a = gmsh::model::occ::addPoint(0.0, -8.0 * mm, -3.64 * mm), b = gmsh::model::occ::addPoint(0.0, 8.0 * mm, -3.64 * mm);
    const int line = gmsh::model::occ::addLine(a, b);
    gmsh::model::occ::synchronize();
    const int df = gf::add("Distance");
    gf::setNumbers(df, "CurvesList", {static_cast<double>(line)});
    gf::setNumber(df, "Sampling", 200);
    const int tf = gf::add("Threshold");
    gf::setNumber(tf, "InField", df);
    gf::setNumber(tf, "SizeMin", 0.67 * mm);
    gf::setNumber(tf, "SizeMax", 10.0 * mm);
    gf::setNumber(tf, "DistMin", 5.35 * mm);
    gf::setNumber(tf, "DistMax", 10.0 * mm);
    gf::setNumber(tf, "StopAtDistMax", 1);
    const int cf = gf::add("MathEval");
    gf::setString(cf, "F", "0.01");
    const int mf = gf::add("Min");
    gf::setNumbers(mf, "FieldsList", {static_cast<double>(tf), static_cast<double>(cf)});
    gf::setAsBackgroundMesh(mf);
    go::setNumber("Mesh.MeshSizeFromPoints", 0);
    go::setNumber("Mesh.MeshSizeExtendFromBoundary", 0);
    go::setNumber("Mesh.MeshSizeFromCurvature", 0);
    gmsh::model::mesh::setAlgorithm(2, face, algorithm2d);
    gmsh::model::mesh::generate(2);
    std::vector<std::size_t> tags; std::vector<double> xyz, uv;
    gmsh::model::mesh::getNodes(tags, xyz, uv, 2, face, /*includeBoundary=*/true);
    std::size_t inside = 0;
    for (std::size_t i = 0; i + 2 < xyz.size(); i += 3)
        if (std::fabs(xyz[i]) < 4.0 * mm && std::fabs(xyz[i + 1]) < 8.0 * mm) ++inside;
    return inside;
}

int faceted_wire_face_algorithm_2d() { return 5; }

std::size_t flat_tets_in_faceted_bend(int algorithm2d) {
    if (gmsh::isInitialized()) throw std::runtime_error("flat_tets_in_faceted_bend: a gmsh session is already open");
    gmsh::initialize();
    struct Close { ~Close() { gmsh::finalize(); } } close;
    go::setNumber("General.Terminal", 0);
    go::setNumber("General.NumThreads", 1);
    gmsh::model::add("faceted_bend");
    namespace occ = gmsh::model::occ;
    const double mm = 1e-3, r = 0.3767 * mm, bend = 1.835 * mm - r;
    const int n = 12;
    std::vector<int> points, lines;
    for (int k = 0; k < n; ++k) {
        const double a = 2.0 * std::acos(-1.0) * k / n;   // a vertex on the bend's outer equator
        points.push_back(occ::addPoint(bend + r * std::cos(a), r * std::sin(a), 0.0));
    }
    for (int k = 0; k < n; ++k) lines.push_back(occ::addLine(points[k], points[(k + 1) % n]));
    const int section = occ::addPlaneSurface({occ::addCurveLoop(lines)});
    gmsh::vectorpair turned, in, out;
    occ::revolve({{2, section}}, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, std::acos(-1.0) / 2.0, turned);
    if (turned.empty() || turned.front().first != 2)
        throw std::runtime_error("flat_tets_in_faceted_bend: the revolve did not return its end face first");
    occ::extrude({{2, section}}, 0.0, 0.0, 6.0 * mm, in);
    occ::extrude({turned.front()}, -6.0 * mm, 0.0, 0.0, out);
    occ::removeAllDuplicates();
    occ::synchronize();
    go::setNumber("Mesh.MeshSizeMin", 0.48 * mm);
    go::setNumber("Mesh.MeshSizeMax", 0.48 * mm);
    go::setNumber("Mesh.MeshSizeFromPoints", 0);
    go::setNumber("Mesh.MeshSizeExtendFromBoundary", 0);
    go::setNumber("Mesh.MeshSizeFromCurvature", 0);
    go::setNumber("Mesh.Algorithm3D", 1);
    gmsh::vectorpair faces;
    gmsh::model::getEntities(faces, 2);
    for (const auto& f : faces) gmsh::model::mesh::setAlgorithm(2, f.second, algorithm2d);
    gmsh::model::mesh::generate(3);
    std::vector<std::size_t> tets, nodeTags;
    gmsh::model::mesh::getElementsByType(4, tets, nodeTags);
    if (tets.empty()) throw std::runtime_error("flat_tets_in_faceted_bend: the bend did not mesh");
    std::vector<double> gamma;
    gmsh::model::mesh::getElementQualities(tets, gamma, "gamma");
    return static_cast<std::size_t>(std::count_if(gamma.begin(), gamma.end(), [](double g) { return g < 0.1; }));
}

double ridge_sag_share_default() { return 0.5; }

RidgeSagBound bound_ridge_sag(SizeFieldBuilder& sizer, const std::vector<int>& facetedFaces, double share, double conductorSize) {
    if (!(share >= 0.0) || !(share < 1.0)) throw std::invalid_argument("bound_ridge_sag: the share must be in [0, 1)");
    if (!(conductorSize > 0.0)) throw std::invalid_argument("bound_ridge_sag: the conductor size must be > 0");
    RidgeSagBound out;
    if (share == 0.0 || facetedFaces.empty()) return out;
    using Vec = std::array<double, 3>;
    const auto sub = [](const Vec& a, const Vec& b) { return Vec{a[0] - b[0], a[1] - b[1], a[2] - b[2]}; };
    const auto dot = [](const Vec& a, const Vec& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; };
    const auto norm = [&](const Vec& a) { return std::sqrt(dot(a, a)); };
    std::map<int, std::vector<int>> facesOfCurve;      // curve -> the faceted faces it bounds
    std::map<int, std::vector<int>> curvesOfFace;
    for (int f : std::set<int>(facetedFaces.begin(), facetedFaces.end())) {
        gmsh::vectorpair bd;
        gmsh::model::getBoundary({{2, f}}, bd, false, false, false);
        for (const auto& dt : bd) {
            facesOfCurve[std::abs(dt.second)].push_back(f);
            curvesOfFace[f].push_back(std::abs(dt.second));
        }
    }
    const auto endsOf = [](int c) {
        gmsh::vectorpair bd;
        gmsh::model::getBoundary({{1, c}}, bd, false, false, false);
        std::set<int> pts;
        for (const auto& dt : bd) pts.insert(dt.second);
        return pts;
    };
    std::map<int, std::vector<double>> curvesBySizeBin;   // floor(log(lmax) / log(1.1)) -> curves
    for (const auto& [c, fs] : facesOfCurve) {
        if (fs.size() != 2) continue;
        double lo = 0.0, hi = 0.0;
        { std::vector<double> mn, mx; gmsh::model::getParametrizationBounds(1, c, mn, mx); lo = mn.at(0); hi = mx.at(0); }
        std::vector<double> xyz;
        gmsh::model::getValue(1, c, {lo, 0.5 * (lo + hi), hi}, xyz);
        const Vec p0{xyz.at(0), xyz.at(1), xyz.at(2)}, pm{xyz.at(3), xyz.at(4), xyz.at(5)}, p1{xyz.at(6), xyz.at(7), xyz.at(8)};
        // the circle through the arc's two ends and its middle: the middle's offset from the chord
        const double chordLen = norm(sub(p1, p0));
        if (!(chordLen > 0.0)) continue;   // a closed curve is no ridge of a bend
        const Vec mid{0.5 * (p0[0] + p1[0]), 0.5 * (p0[1] + p1[1]), 0.5 * (p0[2] + p1[2])};
        const Vec rise = sub(pm, mid);     // from the chord's middle to the arc's middle: away from the centre
        const double h = norm(rise);
        if (h < 1e-6 * chordLen) continue;  // straight
        ++out.ridgeArcs;
        const double radius = (0.25 * chordLen * chordLen + h * h) / (2.0 * h);
        const double length = 4.0 * radius * std::atan(2.0 * h / chordLen);   // the arc subtends 4 atan(2 h / chord)
        const Vec toCentre{-rise[0] / h, -rise[1] / h, -rise[2] / h};
        // the two ridges beside this one, one across each facet, at their points closest to its middle
        const std::set<int> myEnds = endsOf(c);
        std::vector<Vec> across;
        for (int f : fs) {
            std::optional<Vec> best;
            double bestD = std::numeric_limits<double>::infinity();
            for (int other : curvesOfFace.at(f)) {
                if (other == c) continue;
                bool sharesEnd = false;
                for (int pt : endsOf(other)) sharesEnd = sharesEnd || myEnds.count(pt) > 0;
                if (sharesEnd) continue;
                // The point of that ridge nearest this one's middle, found on the curve's own parametrisation.
                // gmsh's projection needs the edge's 3D curve, and an edge a boolean left with its curve on the surface
                // only has none: "OpenCASCADE curve is null in projection" stopped flyback_transformer_complete's mesh
                // (2026-12-01). Evaluating the edge works for every kind.
                std::vector<double> mn, mx;
                gmsh::model::getParametrizationBounds(1, other, mn, mx);
                double uLo = mn.at(0), uHi = mx.at(0);
                Vec qa{};
                bool isPoint = false;
                // nine values across the span, then the span narrowed to the two steps around the nearest, five
                // times: the point is placed to 1/2048 of the ridge's length, a micron on a 2 mm arc
                for (int round = 0; round < 5; ++round) {
                    const int n = 9;
                    std::vector<double> us(n), pts;
                    for (int k = 0; k < n; ++k) us[k] = uLo + (uHi - uLo) * k / (n - 1);
                    gmsh::model::getValue(1, other, us, pts);
                    if (round == 0) {
                        // A facet that narrows to a point there has no ridge across it: its edge at the point is a
                        // degenerate one, every parameter the same vertex.
                        double extent = 0.0;
                        for (int k = 1; k < n; ++k)
                            extent += norm(sub(Vec{pts.at(3 * k), pts.at(3 * k + 1), pts.at(3 * k + 2)}, Vec{pts.at(0), pts.at(1), pts.at(2)}));
                        if (!(extent > 1e-12 * chordLen)) { isPoint = true; break; }
                    }
                    int nearest = 0;
                    double nearestD = std::numeric_limits<double>::infinity();
                    for (int k = 0; k < n; ++k) {
                        const Vec at{pts.at(3 * k), pts.at(3 * k + 1), pts.at(3 * k + 2)};
                        const double dk = norm(sub(at, pm));
                        if (dk < nearestD) { nearestD = dk; nearest = k; qa = at; }
                    }
                    const double step = (uHi - uLo) / (n - 1);
                    const double centre = us[nearest];
                    uLo = std::max(uLo, centre - step);
                    uHi = std::min(uHi, centre + step);
                }
                if (isPoint) continue;
                const double d = norm(sub(qa, pm));
                if (d < bestD) { bestD = d; best = qa; }
            }
            if (best) across.push_back(*best);
        }
        if (across.size() != 2) continue;   // a facet cut down to a triangle has no ridge across it
        // the middle of the two neighbouring ridges lies 2 x dip under this one, along the copper's inward normal
        const Vec inward{0.5 * (across[0][0] + across[1][0]) - pm[0], 0.5 * (across[0][1] + across[1][1]) - pm[1],
                         0.5 * (across[0][2] + across[1][2]) - pm[2]};
        const double twoDip = norm(inward);
        if (!(twoDip > 0.0)) continue;      // coplanar facets: no ridge
        const double dip = 0.5 * twoDip;
        const double cosPhi = dot(inward, toCentre) / twoDip;
        if (!(cosPhi > 0.0)) continue;      // concave side or the flanks: the chord does not sag into the copper
        const double lmax = std::sqrt(8.0 * share * radius * dip / cosPhi);
        if (!(lmax < conductorSize)) continue;   // the conductor's own size already holds it
        if (!(lmax < length)) continue;          // one edge over the whole arc is inside the bound
        ++out.bounded;
        const int bin = static_cast<int>(std::floor(std::log(lmax) / std::log(1.1)));
        curvesBySizeBin[bin].push_back(static_cast<double>(c));
        // the class's lower edge is the size given: never above a curve's own bound
        const double size = std::pow(1.1, bin);
        if (!out.tightest || size < out.tightest->size) out.tightest = RidgeSagBound::Arc{size, radius, dip, cosPhi, length, pm};
    }
    for (const auto& [bin, curves] : curvesBySizeBin) sizer.add_curve_size(curves, std::pow(1.1, bin));
    out.sizeClasses = curvesBySizeBin.size();
    return out;
}

RidgeSagBound ridge_sag_bound_on_half_cone(double share) {
    if (gmsh::isInitialized()) throw std::runtime_error("ridge_sag_bound_on_half_cone: a gmsh session is already open");
    gmsh::initialize();
    struct Close { ~Close() { gmsh::finalize(); } } close;
    go::setNumber("General.Terminal", 0);
    gmsh::model::add("half_cone");
    const double mm = 1e-3;
    // Half a cone, base radius 5 mm, apex 10 mm up: its curved face has the base arc, two straight generators and,
    // at the apex, a degenerate edge that shares no end with the arc.
    gmsh::model::occ::addCone(0.0, 0.0, 0.0, 0.0, 0.0, 10.0 * mm, 5.0 * mm, 0.0, -1, std::acos(-1.0));
    gmsh::model::occ::synchronize();
    gmsh::vectorpair faces;
    gmsh::model::getEntities(faces, 2);
    std::vector<int> all;
    for (const auto& f : faces) all.push_back(f.second);
    SizeFieldBuilder sizer(3, 1.0 * mm);
    return bound_ridge_sag(sizer, all, share, 1.0 * mm);
}

StraightCurves hold_short_straight_curves_to_their_ends() {
    const auto start = std::chrono::steady_clock::now();
    StraightCurves out;
    double sizeMin = 0.0, sizeFactor = 0.0;
    go::getNumber("Mesh.MeshSizeMin", sizeMin);
    go::getNumber("Mesh.MeshSizeFactor", sizeFactor);
    out.finestSize = sizeMin * sizeFactor;   // gmsh clamps every size up to the minimum, then scales it by the factor
    gmsh::vectorpair curves;
    gmsh::model::getEntities(curves, 1);
    out.curves = curves.size();
    gmsh::vectorpair straight;
    std::map<int, double> shortOnes;   // curve -> its length, the straight splines shorter than the finest size
    std::set<int> curved;              // the curves that are not straight: gmsh keeps a node on each one's middle
    for (const auto& c : curves) {
        std::string type;
        gmsh::model::getType(1, c.second, type);
        if (type == "Line") continue;
        std::vector<double> mn, mx, pts;
        gmsh::model::getParametrizationBounds(1, c.second, mn, mx);
        const int n = 9;
        std::vector<double> us(n);
        for (int k = 0; k < n; ++k) us[k] = mn.at(0) + (mx.at(0) - mn.at(0)) * k / (n - 1);
        gmsh::model::getValue(1, c.second, us, pts);
        const double ex = pts.at(3 * n - 3) - pts.at(0), ey = pts.at(3 * n - 2) - pts.at(1), ez = pts.at(3 * n - 1) - pts.at(2);
        const double chord = std::sqrt(ex * ex + ey * ey + ez * ez);
        if (!(chord > 0.0)) { curved.insert(c.second); continue; }   // closed, or a point
        double off = 0.0;               // the farthest of the nine points from the chord
        for (int k = 1; k + 1 < n; ++k) {
            const double qx = pts[3 * k] - pts[0], qy = pts[3 * k + 1] - pts[1], qz = pts[3 * k + 2] - pts[2];
            const double cx = qy * ez - qz * ey, cy = qz * ex - qx * ez, cz = qx * ey - qy * ex;
            off = std::max(off, std::sqrt(cx * cx + cy * cy + cz * cz) / chord);
        }
        // straight to rounding: the points of a straight spline come back within 1e-14 of their chord's length
        if (!(off <= 1e-9 * chord)) { curved.insert(c.second); continue; }
        straight.push_back(c);
        if (chord < out.finestSize) shortOnes.emplace(c.second, chord);
    }
    out.straightSplines = straight.size();
    // THE SIDES OF ONE SMALL FACE ARE TREATED ALIKE. A curved side keeps a middle node whatever its length, and it has
    // ONLY that one while it is shorter than two local sizes (gmsh's count is int(a + 1.99) nodes, a the length in
    // local sizes); no local size is below the finest, so a curved side shorter than twice the finest size has exactly
    // one. On a face with such a side, a held straight side leaves its two ends A, B and the lone middle nodes P, Q of
    // the curved sides that leave them: four nodes of a flat facet on one circle with nothing inside it, and the
    // tetrahedraliser lays a tet of no height across them. Every new flat tet of the rule's first form was one of
    // these (06_llc 9, 14_dab 4, 10_emi 1; 2026-12-02; curved sides of 20 to 214 um beside straight ones of 52 to
    // 207 um): the facets where a faceted wire bends on a short arc. A straight side of such a face keeps its middle
    // node. Beside a LONG curved side it is still held: that is where the rule pays (the bend strips of a wire round
    // a rectangular column: 02_flyback's tets below 0.1 went from 38,884 to 829).
    gmsh::vectorpair faces;
    gmsh::model::getEntities(faces, 2);
    std::map<int, bool> oneMiddleNode;   // a curved curve -> shorter than twice the finest size
    const auto shortCurved = [&](int curve) {
        if (!curved.count(curve)) return false;
        auto found = oneMiddleNode.find(curve);
        if (found == oneMiddleNode.end()) {
            double length = 0.0;
            gmsh::model::occ::getMass(1, curve, length);
            found = oneMiddleNode.emplace(curve, length < 2.0 * out.finestSize).first;
        }
        return found->second;
    };
    for (const auto& f : faces) {
        std::vector<int> upward, sides;
        gmsh::model::getAdjacencies(2, f.second, upward, sides);
        bool held = false;
        for (int side : sides) held = held || shortOnes.count(std::abs(side)) > 0;
        if (!held) continue;
        bool hasShortCurvedSide = false;
        for (int side : sides) hasShortCurvedSide = hasShortCurvedSide || shortCurved(std::abs(side));
        if (!hasShortCurvedSide) continue;
        for (int side : sides) out.keptBesideACurvedSide += shortOnes.erase(std::abs(side));
    }
    // A FACE IS NOT LEFT WITH ONLY ITS CORNERS. A face of four or more sides whose every side would be held carries
    // no node but its corners, and the corners of a flat four-sided facet (a rectangle, a trapezoid with equal legs)
    // lie on one circle with nothing inside it: the tetrahedraliser is then free to put a tet of no height across the
    // four of them (06_llc, 14_dab, 10_emi, 2026-12-02: every new flat tet of the rule sat on such a strip of a wire's
    // facets, 15 to 30 um wide). Its longest side keeps gmsh's middle node, which lies inside that circle. Faces in
    // tag order; a face that a neighbour's choice already gave a node is left as it is.
    for (const auto& f : faces) {
        std::vector<int> upward, sides;
        gmsh::model::getAdjacencies(2, f.second, upward, sides);
        if (sides.size() < 4) continue;
        int longest = 0;
        double longestChord = 0.0;
        bool everySideHeld = true;
        for (int side : sides) {
            const auto found = shortOnes.find(std::abs(side));
            if (found == shortOnes.end()) { everySideHeld = false; break; }
            if (found->second > longestChord) { longestChord = found->second; longest = found->first; }
        }
        if (!everySideHeld) continue;
        shortOnes.erase(longest);
        ++out.keptForACornerOnlyFace;
    }
    if (!straight.empty()) gmsh::model::mesh::removeConstraints(straight);   // what an earlier call held, at another size
    for (const auto& [c, chord] : shortOnes) gmsh::model::mesh::setTransfiniteCurve(c, 2);
    out.heldToEnds = shortOnes.size();
    out.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    return out;
}

SplineStrip mesh_spline_strip(double size, bool arcSides) {
    if (gmsh::isInitialized()) throw std::runtime_error("mesh_spline_strip: a gmsh session is already open");
    if (!(size > 0.0)) throw std::invalid_argument("mesh_spline_strip: the size must be > 0");
    gmsh::initialize();
    struct Close { ~Close() { gmsh::finalize(); } } close;
    go::setNumber("General.Terminal", 0);
    gmsh::model::add("spline_strip");
    namespace occ = gmsh::model::occ;
    const double mm = 1e-3;
    if (arcSides) {
        // a quarter of a ring, radii 2 mm and 2.2 mm: two arcs of 3.1 and 3.5 mm between two straight ends of 0.2 mm
        const int o = occ::addPoint(0.0, 0.0, 0.0), a = occ::addPoint(2.0 * mm, 0.0, 0.0), b = occ::addPoint(0.0, 2.0 * mm, 0.0),
                  c = occ::addPoint(0.0, 2.2 * mm, 0.0), d = occ::addPoint(2.2 * mm, 0.0, 0.0);
        const int ab = occ::addCircleArc(a, o, b), bc = occ::addBSpline({b, c}, -1, 1), cd = occ::addCircleArc(c, o, d),
                  da = occ::addBSpline({d, a}, -1, 1);
        occ::addPlaneSurface({occ::addCurveLoop({ab, bc, cd, da})});
        occ::remove({{0, o}});
    } else {
        const int a = occ::addPoint(0.0, 0.0, 0.0), b = occ::addPoint(1.0 * mm, 0.0, 0.0), c = occ::addPoint(1.0 * mm, 0.2 * mm, 0.0),
                  d = occ::addPoint(0.0, 0.2 * mm, 0.0);
        const int ab = occ::addBSpline({a, b}, -1, 1), bc = occ::addBSpline({b, c}, -1, 1), cd = occ::addBSpline({c, d}, -1, 1),
                  da = occ::addBSpline({d, a}, -1, 1);
        occ::addPlaneSurface({occ::addCurveLoop({ab, bc, cd, da})});
    }
    occ::synchronize();
    go::setNumber("Mesh.MeshSizeMin", size);
    go::setNumber("Mesh.MeshSizeMax", size);
    go::setNumber("Mesh.MeshSizeFromPoints", 0);
    go::setNumber("Mesh.MeshSizeExtendFromBoundary", 0);
    go::setNumber("Mesh.MeshSizeFromCurvature", 0);
    SplineStrip out;
    out.curves = hold_short_straight_curves_to_their_ends();
    gmsh::model::mesh::generate(2);
    std::vector<std::size_t> tags;
    std::vector<double> xyz, uv;
    gmsh::model::mesh::getNodes(tags, xyz, uv);
    out.nodes = tags.size();
    return out;
}

SplineTriangle mesh_spline_triangle(double size, bool holdShortStraightCurves, bool curvedSide) {
    if (gmsh::isInitialized()) throw std::runtime_error("mesh_spline_triangle: a gmsh session is already open");
    if (!(size > 0.0)) throw std::invalid_argument("mesh_spline_triangle: the size must be > 0");
    gmsh::initialize();
    struct Close { ~Close() { gmsh::finalize(); } } close;
    go::setNumber("General.Terminal", 0);
    gmsh::model::add("spline_triangle");
    namespace occ = gmsh::model::occ;
    const double mm = 1e-3;
    const int a = occ::addPoint(0.0, 0.0, 0.0), b = occ::addPoint(1.0 * mm, 0.0, 0.0), c = occ::addPoint(0.5 * mm, 0.866 * mm, 0.0);
    const int bulge = occ::addPoint(0.15 * mm, 0.5 * mm, 0.0);   // off the side c-a: that side is curved
    const int ab = occ::addBSpline({a, b}, -1, 1), bc = occ::addBSpline({b, c}, -1, 1),
              ca = curvedSide ? occ::addBSpline({c, bulge, a}, -1, 2) : occ::addBSpline({c, a}, -1, 1);
    occ::addPlaneSurface({occ::addCurveLoop({ab, bc, ca})});
    occ::remove({{0, bulge}});
    occ::synchronize();
    go::setNumber("Mesh.MeshSizeMin", size);
    go::setNumber("Mesh.MeshSizeMax", size);
    go::setNumber("Mesh.MeshSizeFromPoints", 0);
    go::setNumber("Mesh.MeshSizeExtendFromBoundary", 0);
    go::setNumber("Mesh.MeshSizeFromCurvature", 0);
    SplineTriangle out;
    if (holdShortStraightCurves) out.curves = hold_short_straight_curves_to_their_ends();
    gmsh::model::mesh::generate(2);
    std::vector<std::size_t> tags;
    std::vector<double> xyz, uv;
    gmsh::model::mesh::getNodes(tags, xyz, uv);
    out.nodes = tags.size();
    return out;
}

double worst_tet_in_tight_faceted_bend(double share) {
    if (gmsh::isInitialized()) throw std::runtime_error("worst_tet_in_tight_faceted_bend: a gmsh session is already open");
    gmsh::initialize();
    struct Close { ~Close() { gmsh::finalize(); } } close;
    go::setNumber("General.Terminal", 0);
    go::setNumber("General.NumThreads", 1);
    gmsh::model::add("tight_faceted_bend");
    namespace occ = gmsh::model::occ;
    const double mm = 1e-3, r = 0.4 * mm, bend = 0.822 * mm - r, size = 0.48 * mm;
    const int n = 12;
    std::vector<int> points, lines;
    for (int k = 0; k < n; ++k) {
        const double a = 2.0 * std::acos(-1.0) * k / n;   // a vertex on the bend's outer equator
        points.push_back(occ::addPoint(bend + r * std::cos(a), r * std::sin(a), 0.0));
    }
    for (int k = 0; k < n; ++k) lines.push_back(occ::addLine(points[k], points[(k + 1) % n]));
    const int section = occ::addPlaneSurface({occ::addCurveLoop(lines)});
    gmsh::vectorpair turned, in, out;
    occ::revolve({{2, section}}, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, std::acos(-1.0) / 2.0, turned);
    if (turned.empty() || turned.front().first != 2)
        throw std::runtime_error("worst_tet_in_tight_faceted_bend: the revolve did not return its end face first");
    occ::extrude({{2, section}}, 0.0, 0.0, 3.0 * mm, in);
    occ::extrude({turned.front()}, -3.0 * mm, 0.0, 0.0, out);
    occ::removeAllDuplicates();
    occ::synchronize();
    go::setNumber("Mesh.MeshSizeFromCurvature", 0);
    go::setNumber("Mesh.Algorithm3D", 1);
    go::setNumber("Mesh.Optimize", 0);
    go::setNumber("Mesh.OptimizeNetgen", 0);
    gmsh::vectorpair faces;
    gmsh::model::getEntities(faces, 2);
    std::vector<int> faceted;
    for (const auto& f : faces) {
        gmsh::model::mesh::setAlgorithm(2, f.second, faceted_wire_face_algorithm_2d());
        faceted.push_back(f.second);
    }
    SizeFieldBuilder sizer(3, size);
    sizer.add_ceiling(size);
    const RidgeSagBound bound = bound_ridge_sag(sizer, faceted, share, size);
    sizer.finalize(bound.tightest ? std::min(size, bound.tightest->size) : size);
    gmsh::model::mesh::generate(3);
    std::vector<std::size_t> tets, nodeTags;
    gmsh::model::mesh::getElementsByType(4, tets, nodeTags);
    if (tets.empty()) throw std::runtime_error("worst_tet_in_tight_faceted_bend: the bend did not mesh");
    std::vector<double> gamma;
    gmsh::model::mesh::getElementQualities(tets, gamma, "gamma");
    return *std::min_element(gamma.begin(), gamma.end());
}

static std::size_t element_count(int dim) {
    std::vector<int> et; std::vector<std::vector<std::size_t>> en, ev;
    gmsh::model::mesh::getElements(et, en, ev, dim);
    std::size_t n = 0;
    for (std::size_t i = 0; i < et.size(); ++i) n += en[i].size();
    return n;
}

// Algorithms whose FAILURE MODE can kill the process instead of throwing. HXT (10) corrupts
// its heap on some surface triangulations -- observed as SIGSEGV, "free(): invalid",
// "double free", "malloc():" and "Fatal glibc error" on the SAME design across runs -- so the
// fallback below, which only catches C++ exceptions, never got its turn: the process was gone.
// The corpus compensated by restarting the whole mesher at a COARSER conductor target, i.e. it
// answered a crash with a mesh nobody asked for.
// A 3D meshing algorithm can kill the process instead of throwing: gmsh's HXT (10) corrupts its
// heap on some surface triangulations -- SIGSEGV, "free(): invalid", "double free", "malloc():",
// "Fatal glibc error" on the SAME design across runs. generate_robust's fallback only catches C++
// exceptions, so the process was gone before the fallback could run and the corpus compensated by
// re-meshing at a different target.
//
// So the PARENT never meshes. It forks a child per algorithm and supervises: the child returns
// normally and goes on to finish the whole run (it is a full copy of this process), so on success
// the parent has nothing left to do and just propagates the child's exit status. Only a death BY
// SIGNAL brings the parent back for the next algorithm.
//
// Why the parent must not mesh the fallback itself, which is how this was first written: after an
// isolated HXT crash the parent DID mesh successfully with Delaunay and then died silently inside
// the optimiser (buck_inductor_complete, twice, 2026-09-19) -- while the same Delaunay mesh at the
// same target in a FRESH process completed and wrote its file. Whatever the forked crash leaves
// behind, a parent that has never meshed does not carry it. Keeping the parent a pure supervisor
// costs one fork per attempt and no CAD rework, because fork copies the built model.
// Returns: 0 = this attempt crashed, try the next. 1 = this IS the child, carry on with the run.
static int fork_attempt(int dim, int algo, const std::string& algo_opt, bool escalate) {
    std::fflush(nullptr);                 // no buffered output duplicated into the child
    const pid_t pid = fork();
    if (pid < 0)
        throw std::runtime_error(std::string("generate_robust: fork failed: ") + std::strerror(errno));
    if (pid == 0) {
        // TEST HOOK: ALFFEM_MESH_FAULT_INJECT=<algo> makes this child die by SIGSEGV on that
        // algorithm. The crash is nondeterministic in the wild (HXT meshed the same input
        // cleanly on one run and segfaulted on the next), so without this the RECOVERY path
        // cannot be exercised on demand -- and an untested recovery path is the one that fails
        // when it is finally needed.
        if (const char* fi = std::getenv("ALFFEM_MESH_FAULT_INJECT")) {
            if (std::atoi(fi) == algo) {
                std::fprintf(stderr, "[mesh] FAULT INJECTION: killing this child on algo %d\n", algo);
                std::fflush(nullptr);
                std::raise(SIGSEGV);
            }
        }
        try {
            go::setNumber(algo_opt, algo);
            if (escalate) go::setNumber("Mesh.ToleranceInitialDelaunay", 1e-9);
            gmsh::model::mesh::generate(dim);      // may die here; the parent survives
            if (element_count(dim) == 0) _exit(70);          // empty mesh: distinct from a crash
        } catch (const std::exception& e) {
            std::fprintf(stderr, "[mesh] algo %d threw: %s\n", algo, e.what());
            _exit(71);                                       // a refusal, not a crash
        }
        return 1;                               // child carries on and finishes the run
    }
    int status = 0;
    while (waitpid(pid, &status, 0) < 0 && errno == EINTR) {}
    if (WIFSIGNALED(status)) {
        std::fprintf(stderr, "[mesh] algo %d died on signal %d (%s) [recovered: next algorithm, "
                             "same target]\n", algo, WTERMSIG(status), strsignal(WTERMSIG(status)));
        return 0;
    }
    if (WIFEXITED(status) && (WEXITSTATUS(status) == 70 || WEXITSTATUS(status) == 71)) {
        std::fprintf(stderr, "[mesh] algo %d did not mesh (exit %d) [recovered: next algorithm]\n",
                     algo, WEXITSTATUS(status));
        return 0;
    }
    // The child WAS the run: it meshed, wrote the output and exited. Do not redo any of it.
    _exit(WIFEXITED(status) ? WEXITSTATUS(status) : 1);
}

// REFINEMENT-RATE MONITOR (ABT #1637). A Delaunay attempt that "stalls" is not silent and not stuck:
// measured 2026-10-12 on AlfFEM's C2 plan, active_clamp's 3D refinement ran ~7 'It.' per second for
// two hours (worst tet radius 79 -> 1.087, still converging to the 1.0 stop), where a good mesh
// (02_flyback) runs ~3400 per second and finishes. Wall time cannot tell them apart -- good corpus
// meshes take up to 7338 s -- but the RATE can, by about 500x. This monitor measures it and reports
// it; it never kills. The kill threshold is set only once the rate has been logged on more designs.
//
// How it reads the rate: gmsh prints 'It. N - ... worst tet radius R' every 500 iterations to
// stdout (and flushes), but only with General.Terminal on, and its public logger copies its buffer
// without a lock, so it cannot be read from a second thread while generate() runs. So for the 3D
// generate only, fd 1 goes into a pipe and a reader thread parses it. gmsh's terminal output is
// forwarded to the real stdout only when ALFFEM_GMSH_VERBOSE asked for it, so a default run prints
// exactly what it printed before plus the rate lines on stderr. Anything else that writes to
// stdout during the generate step is captured too -- the mesher writes its own logs to stderr.
//
// It needs a second thread, and the single-threaded WASM build has none: there std::thread's constructor
// throws "Resource temporarily unavailable", which made EVERY 3D mesh in the browser fail (found 2026-11-22
// by meshing in the built module; the quick WASM suite meshes nothing). Without threads the rate cannot be
// read while generate() runs, so that build says so once and meshes unmonitored.
#if defined(__EMSCRIPTEN__) && !defined(__EMSCRIPTEN_PTHREADS__)
class RefinementRateMonitor {
public:
    RefinementRateMonitor() {
        std::fprintf(stderr, "[mesh] 3D refinement rate: not monitored, this build has no threads\n");
    }
    RefinementRateMonitor(const RefinementRateMonitor&) = delete;
    RefinementRateMonitor& operator=(const RefinementRateMonitor&) = delete;
};
#else
class RefinementRateMonitor {
public:
    RefinementRateMonitor() {
        go::getNumber("General.Terminal", _terminalWas);
        _forward = std::getenv("ALFFEM_GMSH_VERBOSE") != nullptr;
        std::fflush(stdout);
        int fds[2];
        if (pipe(fds) != 0)
            throw std::runtime_error(std::string("refinement-rate monitor: pipe failed: ") + std::strerror(errno));
        _savedStdout = dup(STDOUT_FILENO);
        if (_savedStdout < 0 || dup2(fds[1], STDOUT_FILENO) < 0) {
            const int e = errno;
            close(fds[0]); close(fds[1]);
            if (_savedStdout >= 0) close(_savedStdout);
            throw std::runtime_error(std::string("refinement-rate monitor: dup failed: ") + std::strerror(e));
        }
        close(fds[1]);
        _readEnd = fds[0];
        go::setNumber("General.Terminal", 1);
        try {
            _reader = std::thread([this] { read_loop(); });
        } catch (const std::exception& e) {
            // The destructor does not run for a constructor that throws: give stdout back here.
            go::setNumber("General.Terminal", _terminalWas);
            std::fflush(stdout);
            dup2(_savedStdout, STDOUT_FILENO);
            close(_savedStdout);
            close(_readEnd);
            throw std::runtime_error(std::string("refinement-rate monitor: no reader thread: ") + e.what());
        }
    }
    ~RefinementRateMonitor() {
        go::setNumber("General.Terminal", _terminalWas);
        std::fflush(stdout);
        dup2(_savedStdout, STDOUT_FILENO);     // closes the pipe's last write end: the reader sees EOF
        close(_savedStdout);
        _reader.join();
        close(_readEnd);
        if (_iterations > 0)
            std::fprintf(stderr, "[mesh] 3D refinement: It. %ld in %.0f s (%.0f it/s overall), worst tet "
                                 "radius %g at the end\n",
                         _iterations, _lastTime - _firstTime,
                         _lastTime > _firstTime ? (_iterations - _firstIt) / (_lastTime - _firstTime) : 0.0,
                         _lastRadius);
    }
    RefinementRateMonitor(const RefinementRateMonitor&) = delete;
    RefinementRateMonitor& operator=(const RefinementRateMonitor&) = delete;

private:
    static double now() {
        return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
    }
    void line(const std::string& l) {
        if (_forward) {
            const std::string out = l + "\n";
            (void)!write(_savedStdout, out.data(), out.size());
        }
        // tetgen prints WHERE a boundary recovery failed (the point, the segment's nodes and curve, the
        // facet's nodes and surface) straight to stdout; gmsh's own error keeps only the first line. Those
        // three lines are the whole diagnosis of a self-intersecting surface mesh, so they are kept.
        if (l.find("PLC Error") != std::string::npos || l.rfind("  Segment:", 0) == 0 || l.rfind("  Facet:", 0) == 0)
            std::fprintf(stderr, "[mesh] %s\n", l.c_str());
        long it = 0; double radius = 0.0;
        const auto p = l.find("It. ");
        if (p == std::string::npos || std::sscanf(l.c_str() + p, "It. %ld - %*d nodes created - worst tet radius %lf",
                                                  &it, &radius) != 2)
            return;
        const double t = now();
        if (it == 0) {                 // a refinement pass starts (gmsh may run more than one)
            if (_iterations > 0)
                std::fprintf(stderr, "[mesh] 3D refinement pass: It. %ld in %.0f s, worst tet radius %g\n",
                             _iterations, _lastTime - _firstTime, _lastRadius);
            _firstTime = _windowTime = t; _firstIt = _windowIt = 0;
        }
        _iterations = it; _lastTime = t; _lastRadius = radius;
        if (t - _windowTime >= 60.0) {
            std::fprintf(stderr, "[mesh] 3D refinement rate: %.0f it/s over the last %.0f s (It. %ld, worst "
                                 "tet radius %g, %.0f s into refinement)\n",
                         (it - _windowIt) / (t - _windowTime), t - _windowTime, it, radius, t - _firstTime);
            _windowTime = t; _windowIt = it;
        }
    }
    void read_loop() {
        std::string pending;
        char buf[4096];
        for (;;) {
            const ssize_t n = read(_readEnd, buf, sizeof buf);
            if (n < 0 && errno == EINTR) continue;
            if (n <= 0) break;
            pending.append(buf, static_cast<std::size_t>(n));
            for (std::size_t nl; (nl = pending.find('\n')) != std::string::npos; pending.erase(0, nl + 1))
                line(pending.substr(0, nl));
        }
        if (!pending.empty()) line(pending);
    }

    double _terminalWas = 0;
    bool _forward = false;
    int _savedStdout = -1, _readEnd = -1;
    std::thread _reader;
    long _iterations = 0, _firstIt = 0, _windowIt = 0;
    double _firstTime = 0, _windowTime = 0, _lastTime = 0, _lastRadius = 0;
};
#endif

int generate_robust(int dim, const std::vector<int>& chain) {
    const std::string algo_opt = (dim == 3) ? "Mesh.Algorithm3D" : "Mesh.Algorithm";
    // ISOLATION IS OFF BY DEFAULT -- it CAUSED more crashes than it caught (2026-09-20).
    //
    // fork() here happens AFTER gmsh has gone multithreaded (ALFFEM_GMSH_THREADS=12, plus OCC's own
    // pool), so the child inherits malloc arenas and thread-pool state left by threads that do not
    // exist in it, and then runs the whole remaining job in that state. That is undefined
    // behaviour, and it showed: with isolation on, BOTH algorithms died by signal on the same
    // design at the same target -- algo 1 SIGSEGV and algo 10 "corrupted double-linked list" --
    // 6 signal deaths each across the pass. Two entirely separate code paths corrupting the heap on
    // identical input is not a property of either algorithm.
    // The control settles it: 05_pfc_inductor_t4020_hf60 at the identical target with
    // ALFFEM_MESH_ISOLATE=0 meshed cleanly, algo 1, 2474451 tets in 631 s, no crash, while the
    // corpus with isolation on crashed on that same design repeatedly.
    // ALFFEM_MESH_ISOLATE=1 re-enables it. Making it safe means forking BEFORE any thread is
    // created (a supervisor at process start that re-runs the whole job), not here.
    const bool isolate = dim == 3 && std::getenv("ALFFEM_MESH_ISOLATE")
                      && std::atoi(std::getenv("ALFFEM_MESH_ISOLATE")) != 0;
    // THE INSERTION VOLUME FLOOR (ABT #1853). gmsh's cavity test is exact, so a refinement
    // point coplanar with a cavity face up to rounding passes it and leaves a tet of no
    // volume: refinement circumcentres stack on lines parallel to straight copper edges
    // (482 such lines on 12_boost), and two from a pair of parallel lines are coplanar
    // with any two from the other (gamma 1e-28), or one lands 49 nm from a surface node
    // (05_pfc). The fork's Mesh.MinInsertedTetVolumeRatio refuses such a point.
    double insertVolumeFloor = 1e-6;
    if (const char* v = std::getenv("ALFFEM_MESH_INSERT_VFLOOR")) {
        char* end = nullptr;
        insertVolumeFloor = std::strtod(v, &end);
        if (end == v || *end != '\0' || !(insertVolumeFloor >= 0.0))
            throw std::invalid_argument(std::string("mesher.insert_volume_floor must be a number >= 0, got '") + v + "'");
    }
    if (dim == 3) go::setNumber("Mesh.MinInsertedTetVolumeRatio", insertVolumeFloor);
    std::string failures;
    for (std::size_t i = 0; i < chain.size(); ++i) {
        const int algo = chain[i];
        try {
            if (isolate) {
                if (fork_attempt(dim, algo, algo_opt, i > 0) == 0) {
                    failures += "algo " + std::to_string(algo) + ": crashed or refused (isolated); ";
                    continue;
                }
                std::fprintf(stderr, "[mesh] %dD meshed by algo %d%s\n", dim, algo,
                             i ? " (after an earlier algorithm failed)" : "");
                return algo;                    // this IS the child, carrying on with the run
            }
            go::setNumber(algo_opt, algo);
            if (i > 0) go::setNumber("Mesh.ToleranceInitialDelaunay", 1e-9);  // escalate on retry
            if (dim == 3) {
                RefinementRateMonitor rate;
                gmsh::model::mesh::generate(dim);
            } else {
                gmsh::model::mesh::generate(dim);
            }
            if (element_count(dim) > 0) {
                std::fprintf(stderr, "[mesh] %dD meshed by algo %d%s\n", dim, algo,
                             i ? " (after an earlier algorithm failed)" : "");
                return algo;
            }
            failures += "algo " + std::to_string(algo) + ": empty mesh; ";
        } catch (const std::exception& e) {
            failures += "algo " + std::to_string(algo) + ": " + e.what() + "; ";
            try { gmsh::model::mesh::clear(); } catch (...) {}
        }
    }
    throw std::runtime_error("generate_robust(" + std::to_string(dim) + "D): all algorithms failed: " + failures);
}

void validate_regions_nonempty(int topdim) {
    gmsh::vectorpair groups;
    gmsh::model::getPhysicalGroups(groups, topdim);
    std::string empty;
    for (const auto& [dim, tag] : groups) {
        std::string name; gmsh::model::getPhysicalName(dim, tag, name);
        std::vector<int> ents; gmsh::model::getEntitiesForPhysicalGroup(dim, tag, ents);
        std::size_t n = 0;
        for (int e : ents) {
            std::vector<int> et; std::vector<std::vector<std::size_t>> en, ev;
            gmsh::model::mesh::getElements(et, en, ev, dim, e);
            for (std::size_t i = 0; i < et.size(); ++i) n += en[i].size();
        }
        if (n == 0) empty += (empty.empty() ? "" : ", ") + (name.empty() ? ("tag " + std::to_string(tag)) : name);
    }
    if (!empty.empty())
        throw std::runtime_error("mesh validation: region(s) have ZERO elements (swallowed by the "
                                 "fragment or mis-classified): " + empty);
}

namespace {
// What the optimiser was given and what it returned, in the one number MFEM cares about: gamma
// (inscribed/circumscribed radius, 1 = regular tet). Printed so an optimiser pass can be judged by
// what it bought, not assumed.
void report_tet_quality(const char* when) {
    std::vector<int> et; std::vector<std::vector<std::size_t>> en, ev;
    gmsh::model::mesh::getElements(et, en, ev, 3);
    std::vector<std::size_t> tets;
    for (std::size_t i = 0; i < et.size(); ++i)
        if (et[i] == 4) tets.insert(tets.end(), en[i].begin(), en[i].end());
    if (tets.empty()) return;
    std::vector<double> q;
    gmsh::model::mesh::getElementQualities(tets, q, "gamma");
    double qmin = std::numeric_limits<double>::max();
    std::size_t below001 = 0, below01 = 0;
    for (double v : q) {
        qmin = std::min(qmin, v);
        if (v < 0.01) ++below001;
        if (v < 0.1) ++below01;
    }
    std::fprintf(stderr, "[mesh] tet quality %s: %zu tets, min gamma %.3g, %zu below 0.01, %zu below 0.1\n",
                 when, q.size(), qmin, below001, below01);
}
double seconds_now() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}
}  // namespace

namespace {
// distance from p to a polyline (consecutive points joined)
double distance_to_polyline(const double p[3], const std::vector<std::array<double, 3>>& line) {
    double best = std::numeric_limits<double>::max();
    for (std::size_t k = 0; k + 1 < line.size(); ++k) {
        const auto& a = line[k]; const auto& b = line[k + 1];
        double ab[3], ap[3], ab2 = 0.0, t = 0.0;
        for (int m = 0; m < 3; ++m) { ab[m] = b[m] - a[m]; ap[m] = p[m] - a[m]; ab2 += ab[m] * ab[m]; t += ap[m] * ab[m]; }
        t = (ab2 > 0.0) ? std::clamp(t / ab2, 0.0, 1.0) : 0.0;
        double d2 = 0.0;
        for (int m = 0; m < 3; ++m) { const double e = ap[m] - t * ab[m]; d2 += e * e; }
        best = std::min(best, d2);
    }
    if (best == std::numeric_limits<double>::max())
        throw std::runtime_error("mesher.quality_floor: a touching-turn centreline has fewer than two points");
    return std::sqrt(best);
}
}  // namespace

bool centrelines_touch(const std::vector<std::array<double, 3>>& a, double rA,
                       const std::vector<std::array<double, 3>>& b, double rB) {
    if (!(rA > 0.0) || !(rB > 0.0)) throw std::invalid_argument("centrelines_touch: the radii must be > 0");
    const double reach = rA + rB;
    double lo[2][3], hi[2][3];
    const std::vector<std::array<double, 3>>* L[2] = {&a, &b};
    for (int s = 0; s < 2; ++s) {
        if (L[s]->size() < 2) throw std::invalid_argument("centrelines_touch: a centreline has fewer than two points");
        for (int m = 0; m < 3; ++m) { lo[s][m] = std::numeric_limits<double>::max(); hi[s][m] = std::numeric_limits<double>::lowest(); }
        for (const auto& q : *L[s]) for (int m = 0; m < 3; ++m) { lo[s][m] = std::min(lo[s][m], q[m]); hi[s][m] = std::max(hi[s][m], q[m]); }
    }
    for (int m = 0; m < 3; ++m)
        if (lo[0][m] > hi[1][m] + reach || lo[1][m] > hi[0][m] + reach) return false;
    // closest approach: the vertices of each against the other's segments (the arcs are chords, hence the 1 %)
    double dmin = std::numeric_limits<double>::max();
    for (const auto& v : a) { const double p[3] = {v[0], v[1], v[2]}; dmin = std::min(dmin, distance_to_polyline(p, b)); }
    for (const auto& v : b) { const double p[3] = {v[0], v[1], v[2]}; dmin = std::min(dmin, distance_to_polyline(p, a)); }
    return std::fabs(dmin - reach) <= 0.01 * reach;
}

bool in_touching_turn_cusp(const double p[3], const TouchingTurnContact& t) {
    const double sa = distance_to_polyline(p, t.centrelineA) - t.radiusA;
    const double sb = distance_to_polyline(p, t.centrelineB) - t.radiusB;
    const double r = std::min(t.radiusA, t.radiusB);
    // Near both surfaces, where the wedge is narrower than about 40 degrees. A tet in air may lie a little inside a
    // turn's TRUE cylinder: the meshed surface is facets inside it (sagitta h^2 / 8r, 17 um for 0.24 mm on r = 0.43 mm);
    // the 78 E 42 tets reached -0.054 r on the nearer turn and 0.088 r for the sum.
    return sa >= -0.1 * r && sb >= -0.1 * r && sa + sb <= 0.12 * r;
}

void require_tet_quality(const std::function<std::vector<TouchingTurnContact>()>& touchingContacts) {
    double floor = 1e-6;
    if (const char* v = std::getenv("ALFFEM_MESH_QMIN")) {
        char* end = nullptr;
        floor = std::strtod(v, &end);
        if (end == v || *end != '\0' || !(floor >= 0.0))
            throw std::invalid_argument(std::string("mesher.quality_floor must be a number >= 0, got '") + v + "'");
    }
    if (floor == 0.0) return;
    std::vector<int> et; std::vector<std::vector<std::size_t>> en, ev;
    gmsh::model::mesh::getElements(et, en, ev, 3);
    std::vector<std::size_t> tets;
    for (std::size_t i = 0; i < et.size(); ++i)
        if (et[i] == 4) tets.insert(tets.end(), en[i].begin(), en[i].end());
    if (tets.empty()) return;
    std::vector<double> q;
    gmsh::model::mesh::getElementQualities(tets, q, "gamma");
    std::vector<std::size_t> belowIdx;
    for (std::size_t i = 0; i < q.size(); ++i)
        if (q[i] < floor) belowIdx.push_back(i);
    if (belowIdx.empty()) return;
    // a tet's centroid and the name of its region
    auto locate = [&](std::size_t i, double c[3], std::string& region) {
        int type = 0, dim = 0, tag = 0; std::vector<std::size_t> nodes;
        gmsh::model::mesh::getElement(tets[i], type, nodes, dim, tag);
        c[0] = c[1] = c[2] = 0.0;
        for (std::size_t n : nodes) {
            std::vector<double> xyz, uvw; int nd = 0, nt = 0;
            gmsh::model::mesh::getNode(n, xyz, uvw, nd, nt);
            for (int k = 0; k < 3; ++k) c[k] += xyz[static_cast<std::size_t>(k)] / static_cast<double>(nodes.size());
        }
        region = "volume " + std::to_string(tag);
        std::vector<int> groups; gmsh::model::getPhysicalGroupsForEntity(3, tag, groups);
        if (!groups.empty()) gmsh::model::getPhysicalName(3, groups.front(), region);
    };
    // TOUCHING-TURN CUSPS (ABT #2738): see the header
    std::vector<TouchingTurnContact> contacts;
    if (touchingContacts) contacts = touchingContacts();
    std::size_t below = 0, worst = 0, exempt = 0;
    bool haveWorst = false;
    std::set<std::size_t> cuspContacts;
    for (std::size_t i : belowIdx) {
        double c[3]; std::string region;
        locate(i, c, region);
        bool inCusp = false;
        if (region == "air") {
            for (std::size_t k = 0; k < contacts.size() && !inCusp; ++k)
                if (in_touching_turn_cusp(c, contacts[k])) { inCusp = true; cuspContacts.insert(k); }
        }
        if (inCusp) { ++exempt; continue; }
        ++below;
        if (!haveWorst || q[i] < q[worst]) { worst = i; haveWorst = true; }
    }
    if (exempt > 0)
        std::fprintf(stderr, "[mesh] quality floor: %zu tet(s) below %g are in air in the cusp of %zu touching turn pair(s) "
                     "(no tetrahedron there can be well shaped) and are not refused\n", exempt, floor, cuspContacts.size());
    if (below == 0) return;
    double c[3]; std::string region;
    locate(worst, c, region);
    char buf[512];
    std::snprintf(buf, sizeof buf, "mesh quality: %zu of %zu tetrahedra are below the quality floor %g (mesher.quality_floor); "
                  "the worst has gamma %.3g, in '%s' at (%.4f, %.4f, %.4f) mm", below, q.size(), floor, q[worst],
                  region.c_str(), c[0] * 1e3, c[1] * 1e3, c[2] * 1e3);
    throw std::runtime_error(buf);
}

namespace {
// The flat tets the optimiser leaves, refilled volume by volume (see FlatTets.h). `bound` is the gamma below which a tet counts
// as flat in report_tet_quality; the new ones are sought at its next mark, and a hole holds at most what a node's own
// surroundings do (about 24 tets), three times over.
void refill_flat_tets_of_the_model() {
    constexpr double bound = 0.01, wanted = 0.1;
    constexpr std::size_t most = 72;
    const double t0 = seconds_now();
    std::size_t flat = 0, refilled = 0, left = 0;
    double worst = 1.0;
    gmsh::vectorpair volumes;
    gmsh::model::getEntities(volumes, 3);
    for (const auto& [dim, tag] : volumes) {
        std::vector<std::size_t> ids, nodes;
        gmsh::model::mesh::getElementsByType(4, ids, nodes, tag);
        if (ids.empty()) continue;
        std::vector<double> q;
        gmsh::model::mesh::getElementQualities(ids, q, "gamma");
        if (std::none_of(q.begin(), q.end(), [&](double g) { return g < bound; })) continue;
        gmsh::vectorpair embedded;
        gmsh::model::mesh::getEmbedded(dim, tag, embedded);
        if (!embedded.empty())
            throw std::runtime_error("mesh: volume " + std::to_string(tag) + " has " + std::to_string(embedded.size()) +
                                     " face(s), curve(s) or point(s) embedded in it, which refilling its flat tets would not keep");
        TetMesh mesh;
        std::vector<std::size_t> nodeTags;
        std::vector<double> xyz, uvw;
        gmsh::model::mesh::getNodes(nodeTags, xyz, uvw, dim, tag, /*includeBoundary=*/true, /*returnParametricCoord=*/false);
        std::vector<std::size_t> order(nodeTags.size());
        std::iota(order.begin(), order.end(), std::size_t{0});
        std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return nodeTags[a] < nodeTags[b]; });
        std::vector<std::size_t> tagOf;   // ascending; a node on two boundary entities is listed twice
        for (std::size_t k : order) {
            if (!tagOf.empty() && tagOf.back() == nodeTags[k]) continue;
            tagOf.push_back(nodeTags[k]);
            mesh.nodes.push_back({xyz[3 * k], xyz[3 * k + 1], xyz[3 * k + 2]});
        }
        const std::size_t given = tagOf.size();
        mesh.tets.resize(ids.size());
        mesh.region.assign(ids.size(), tag);
        for (std::size_t t = 0; t < ids.size(); ++t) {
            for (int k = 0; k < 4; ++k) {
                const auto it = std::lower_bound(tagOf.begin(), tagOf.end(), nodes[4 * t + static_cast<std::size_t>(k)]);
                if (it == tagOf.end() || *it != nodes[4 * t + static_cast<std::size_t>(k)])
                    throw std::runtime_error("mesh: a tet of volume " + std::to_string(tag) + " uses a node the volume does not list");
                mesh.tets[t][static_cast<std::size_t>(k)] = static_cast<std::size_t>(it - tagOf.begin());
            }
            const auto& n = mesh.tets[t];
            if (tet_volume(mesh.nodes[n[0]], mesh.nodes[n[1]], mesh.nodes[n[2]], mesh.nodes[n[3]]) < 0.0) std::swap(mesh.tets[t][2], mesh.tets[t][3]);
        }
        const FlatTetRefill done = refill_flat_tets(mesh, bound, wanted, most);
        flat += done.flat;
        refilled += done.refilled;
        left += done.left;
        if (done.refilled == 0) continue;
        worst = std::min(worst, done.worst);
        std::size_t nextNode = 0, nextElement = 0;
        gmsh::model::mesh::getMaxNodeTag(nextNode);
        gmsh::model::mesh::getMaxElementTag(nextElement);
        std::vector<std::size_t> newNodes, goneTets, newTets, newTetNodes;
        std::vector<double> newXyz;
        for (std::size_t k = given; k < mesh.nodes.size(); ++k) {
            tagOf.push_back(++nextNode);
            newNodes.push_back(nextNode);
            newXyz.insert(newXyz.end(), mesh.nodes[k].begin(), mesh.nodes[k].end());
        }
        for (std::size_t t : done.removed) goneTets.push_back(ids[t]);
        for (const auto& n : done.added) {
            newTets.push_back(++nextElement);
            for (std::size_t k : n) newTetNodes.push_back(tagOf[k]);
        }
        gmsh::model::mesh::removeElements(dim, tag, goneTets);
        gmsh::model::mesh::addNodes(dim, tag, newNodes, newXyz);
        gmsh::model::mesh::addElementsByType(tag, 4, newTets, newTetNodes);
    }
    if (flat > 0)
        std::fprintf(stderr, "[mesh] flat tets (gamma below %g): %zu, %zu hole(s) refilled about them, worst new gamma %.3g, %zu left where "
                     "nothing better fits; %.2f s\n", bound, flat, refilled, worst, left, seconds_now() - t0);
}
}  // namespace

void optimize_mesh(int topdim) {
    try {
        gmsh::option::setNumber("Mesh.Optimize", 1);
        if (topdim == 3) {
            report_tet_quality("before the optimiser");
            // NETGEN IS OFF BY DEFAULT (2026-10-13). It is serial and it REFINES: 15_gan went from 254k to
            // 418k tets in 69-90 s, for a worst gamma of ~1e-3 instead of ~1e-6 and no fewer poor tets; on
            // 21_interleaved_flyback (5.4M tets) it ran over an hour without finishing. AlfFEM solved
            // 15_gan on both meshes: P_total -0.12 %, P_ac -1.6 %, 183 vs 186 FGMRES iterations, no
            // sliver below the solver's volume floor. One small single-winding inductor is the evidence,
            // so mesher.optimize_netgen = 1 keeps the pass available.
            bool netgen = false;
            if (const char* v = std::getenv("ALFFEM_MESH_NETGEN")) {
                const std::string s(v);
                if (s == "1") netgen = true;
                else if (s != "0") throw std::invalid_argument("mesher.optimize_netgen must be 0 or 1, got '" + s + "'");
            }
            if (netgen) {
                const double t0 = seconds_now();
                gmsh::option::setNumber("Mesh.OptimizeNetgen", 1);
                gmsh::model::mesh::optimize("Netgen");
                std::fprintf(stderr, "[mesh] Netgen optimiser: %.0f s\n", seconds_now() - t0);
                report_tet_quality("after Netgen");
            } else {
                std::fprintf(stderr, "[mesh] Netgen optimiser: off (mesher.optimize_netgen = 1 runs it)\n");
            }
        }
        const double t0 = seconds_now();
        gmsh::model::mesh::optimize("");
        if (topdim == 3) {
            std::fprintf(stderr, "[mesh] gmsh optimiser: %.0f s\n", seconds_now() - t0);
            report_tet_quality("after the gmsh optimiser");
        }
    } catch (const std::invalid_argument&) {
        throw;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "[mesh] optimize warning: %s\n", e.what());
    }
    if (topdim == 3) refill_flat_tets_of_the_model();   // outside the try: a refill that fails is a wrong mesh, not a poorer one
}


ThinSolidRefinement add_thin_solid_refinement(SizeFieldBuilder& builder, double thin_cut,
                                              int elements_across, double min_aspect) {
    if (!(thin_cut > 0.0))
        throw std::invalid_argument("add_thin_solid_refinement: thin_cut must be > 0");
    if (elements_across < 1)
        throw std::invalid_argument("add_thin_solid_refinement: elements_across must be >= 1");
    ThinSolidRefinement out;
    gmsh::vectorpair vols;
    gmsh::model::occ::getEntities(vols, 3);
    if (vols.empty()) gmsh::model::getEntities(vols, 3);
    std::vector<double> faces;
    double thinnest = std::numeric_limits<double>::max();
    for (const auto& dt : vols) {
        double x0, y0, z0, x1, y1, z1;
        try {
            gmsh::model::getBoundingBox(dt.first, dt.second, x0, y0, z0, x1, y1, z1);
        } catch (const std::exception&) {
            continue;
        }
        const double bboxMin = std::min(std::min(x1 - x0, y1 - y0), z1 - z0);
        const double dmax = std::max(std::max(x1 - x0, y1 - y0), z1 - z0);
        gmsh::vectorpair bnd;
        gmsh::model::getBoundary({dt}, bnd, /*combined=*/false, /*oriented=*/false);
        // A BOUNDING BOX CANNOT SEE A RING'S WALL. The bbox is the right thickness for a wire
        // piece, and blind for any solid that wraps around something: a foil band 25 um thick on
        // a 10 mm radius has a bbox 21 mm on its smallest side, so the detector reported "no
        // solid thinner than 61.578 mm; nothing to refine" and left every band one element thick
        // (ABT #970 spike, 2026-09-04). The same blindness applies to a toroid's conductor rings.
        //
        // 4V/S is thickness measured on the solid itself, not on a box around it: for a slab of
        // thickness t the surface is ~2A and 4V/S = 2t; for a cylinder of radius r it is exactly
        // the diameter 2r. Taking the MINIMUM of the two keeps every existing case bit-identical
        // (a wire's bbox already gives its diameter, which is what elements_across means) and
        // makes a wrapped solid visible at twice its wall, which is finite where the bbox was
        // infinite. Exactness for the wrapped case is the caller's elements_across to spend.
        double area = 0.0;
        for (const auto& f : bnd) {
            if (f.first != 2) continue;
            double a = 0.0;
            try {
                gmsh::model::occ::getMass(2, f.second, a);
            } catch (const std::exception&) {
                a = 0.0;
            }
            area += std::abs(a);
        }
        double volume = 0.0;
        try {
            gmsh::model::occ::getMass(3, dt.second, volume);
        } catch (const std::exception&) {
            volume = 0.0;
        }
        volume = std::abs(volume);
        const double hydraulic = area > 0.0 ? 4.0 * volume / area
                                            : std::numeric_limits<double>::max();
        const double dmin = std::min(bboxMin, hydraulic);
        if (!(dmin > 0.0) || dmin > thin_cut) continue;
        if (!(dmax >= min_aspect * dmin)) continue;   // chunky: a core half or a bobbin
        ++out.solids;
        thinnest = std::min(thinnest, dmin);
        for (const auto& f : bnd)
            if (f.first == 2) faces.push_back(static_cast<double>(std::abs(f.second)));
    }
    if (faces.empty()) return out;
    std::sort(faces.begin(), faces.end());
    faces.erase(std::unique(faces.begin(), faces.end()), faces.end());
    out.faces = faces.size();
    out.thinnest = thinnest;
    out.size_min = thinnest / elements_across;
    builder.add_distance_refinement(faces, out.size_min);
    return out;
}
}  // namespace mvb::mesh

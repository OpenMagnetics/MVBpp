#include "mvb/MillimetreFrame.h"
#include "mvb/Refusal.h"
#include "mvb/Symmetry.h"

#include <BRepAlgoAPI_Common.hxx>
#include <BRepBndLib.hxx>
#include <BRepGProp.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <Bnd_Box.hxx>
#include <GProp_GProps.hxx>
#include <TopAbs_ShapeEnum.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <gp_Pnt.hxx>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace mvb {

const char* to_string(SymmetryPlane p) {
    switch (p) {
        case SymmetryPlane::None: return "None";
        case SymmetryPlane::XY:   return "XY";
        case SymmetryPlane::YZ:   return "YZ";
        case SymmetryPlane::XZ:   return "XZ";
    }
    return "?";
}

void plane_axes(SymmetryPlane p, int& i_normal, int& i_in_a, int& i_in_b) {
    switch (p) {
        case SymmetryPlane::XY: i_normal = 2; i_in_a = 0; i_in_b = 1; return;
        case SymmetryPlane::YZ: i_normal = 0; i_in_a = 1; i_in_b = 2; return;
        case SymmetryPlane::XZ: i_normal = 1; i_in_a = 0; i_in_b = 2; return;
        case SymmetryPlane::None:
        default:                i_normal = -1; i_in_a = -1; i_in_b = -1;
    }
}

namespace {

double shape_volume(const TopoDS_Shape& s) {
    if (s.IsNull()) return 0.0;
    GProp_GProps props;
    BRepGProp::VolumeProperties(s, props);
    return std::max(props.Mass(), 0.0);
}

// Return the axis index normal to a symmetry plane (the symmetry planes all
// pass through the origin so a single coordinate is enough to classify a
// point or AABB against the plane). XY -> z, YZ -> x, XZ -> y.
int plane_normal_axis(SymmetryPlane p) {
    switch (p) {
        case SymmetryPlane::XY: return 2;
        case SymmetryPlane::YZ: return 0;
        case SymmetryPlane::XZ: return 1;
        case SymmetryPlane::None:
        default:                return -1;
    }
}

// Cheap AABB extents along a single axis, or {NaN, NaN} for a null shape.
std::pair<double, double> shape_axis_extent(const TopoDS_Shape& s, int axis) {
    if (s.IsNull() || axis < 0) {
        return {std::numeric_limits<double>::quiet_NaN(),
                std::numeric_limits<double>::quiet_NaN()};
    }
    Bnd_Box bb;
    BRepBndLib::Add(s, bb);
    if (bb.IsVoid()) {
        return {std::numeric_limits<double>::quiet_NaN(),
                std::numeric_limits<double>::quiet_NaN()};
    }
    double xmin, ymin, zmin, xmax, ymax, zmax;
    bb.Get(xmin, ymin, zmin, xmax, ymax, zmax);
    const double mins[3] = {xmin, ymin, zmin};
    const double maxs[3] = {xmax, ymax, zmax};
    return {mins[axis], maxs[axis]};
}

// Side classification of a shape's AABB against a plane through the origin
// on the given axis. +1: fully on positive side. -1: fully on negative side.
// 0: straddles the plane (needs a boolean Common to measure the half-volume).
// The eps absorbs OCCT bbox padding noise: a shape whose bbox sits in [eps,
// large] is treated as fully positive (the bbox is overestimated already).
int classify_axis(double bb_min, double bb_max, double eps = 1e-9) {
    if (bb_min >= -eps) return +1;
    if (bb_max <=  eps) return -1;
    return 0;
}

// Build a solid axis-aligned box occupying one half of the bounding box.
TopoDS_Shape make_halfspace(SymmetryPlane plane, SymmetryHalf half,
                            const ShapeBBox& b) {
    const double dx = b.xmax - b.xmin;
    const double dy = b.ymax - b.ymin;
    const double dz = b.zmax - b.zmin;
    const double diag = std::sqrt(dx * dx + dy * dy + dz * dz);
    const double pad = std::max(diag * 2.0, 1e-3);
    const double cx = 0.5 * (b.xmin + b.xmax);
    const double cy = 0.5 * (b.ymin + b.ymax);
    const double cz = 0.5 * (b.zmin + b.zmax);

    double lx_min = cx - pad, lx_max = cx + pad;
    double ly_min = cy - pad, ly_max = cy + pad;
    double lz_min = cz - pad, lz_max = cz + pad;

    switch (plane) {
        case SymmetryPlane::YZ:
            if (half == SymmetryHalf::Positive) lx_min = 0.0;
            else                                 lx_max = 0.0;
            break;
        case SymmetryPlane::XZ:
            if (half == SymmetryHalf::Positive) ly_min = 0.0;
            else                                 ly_max = 0.0;
            break;
        case SymmetryPlane::XY:
            if (half == SymmetryHalf::Positive) lz_min = 0.0;
            else                                 lz_max = 0.0;
            break;
        case SymmetryPlane::None:
            break;
    }

    BRepPrimAPI_MakeBox mk(gp_Pnt(lx_min, ly_min, lz_min),
                           gp_Pnt(lx_max, ly_max, lz_max));
    return mk.Solid();
}

double volume_on_side(const std::vector<NamedShape>& shapes,
                      const TopoDS_Shape& halfspace) {
    // Kept for binary compatibility / potential future callers. The analyze
    // path now does AABB-prefiltered per-shape ops directly.
    double v = 0.0;
    for (const auto& ns : shapes) {
        if (ns.shape.IsNull()) continue;
        const TopoDS_Shape side = mm::common(ns.shape, halfspace);   // ABT #3609: in the millimetre frame
        if (side.IsNull()) continue;
        v += shape_volume(side);
    }
    return v;
}

// Enumerate all solid sub-shapes of a (possibly compound) result. Returns
// each as a separate TopoDS_Shape so consumers can name them individually.
std::vector<TopoDS_Shape> flatten_solids(const TopoDS_Shape& s) {
    std::vector<TopoDS_Shape> out;
    if (s.IsNull()) return out;
    if (s.ShapeType() == TopAbs_SOLID) {
        out.push_back(s);
        return out;
    }
    for (TopExp_Explorer ex(s, TopAbs_SOLID); ex.More(); ex.Next()) {
        out.push_back(ex.Current());
    }
    return out;
}

} // namespace

ShapeBBox aggregate_bbox(const std::vector<NamedShape>& shapes) {
    Bnd_Box box;
    for (const auto& ns : shapes) {
        if (!ns.shape.IsNull()) BRepBndLib::Add(ns.shape, box);
    }
    ShapeBBox out{0, 0, 0, 0, 0, 0};
    if (!box.IsVoid()) {
        box.Get(out.xmin, out.ymin, out.zmin, out.xmax, out.ymax, out.zmax);
    }
    return out;
}

SymmetryResult analyze_symmetry(const std::vector<NamedShape>& shapes,
                                double tolerance) {
    SymmetryResult out;
    struct Part {
        const NamedShape* ns = nullptr;
        double V = 0.0, size = 0.0;      // volume; diagonal of the bounding box, the length its tolerance is taken of
        std::array<double, 3> centre{}, lo{}, hi{};
    };
    const auto centreOf = [](const TopoDS_Shape& shape) {
        GProp_GProps props;
        BRepGProp::VolumeProperties(shape, props);
        const gp_Pnt c = props.CentreOfMass();
        return std::array<double, 3>{c.X(), c.Y(), c.Z()};
    };
    std::vector<Part> parts;
    double V_total = 0.0;
    for (const auto& ns : shapes) {
        Part part{&ns, shape_volume(ns.shape)};
        if (part.V <= 0.0) continue;
        Bnd_Box bb;
        BRepBndLib::Add(ns.shape, bb);
        bb.Get(part.lo[0], part.lo[1], part.lo[2], part.hi[0], part.hi[1], part.hi[2]);
        part.size = std::sqrt(bb.SquareExtent());
        part.centre = centreOf(ns.shape);
        V_total += part.V;
        parts.push_back(part);
    }
    if (parts.empty()) return out;
    const ShapeBBox bb = aggregate_bbox(shapes);

    // A plane is a symmetry plane when every part is its own mirror image or has one: a part of the same role, winding and
    // material. Balancing the whole assembly's volume instead (ABT #3820) accepted a primary on +x against an equal
    // secondary on -x, and the cut then dropped a winding.
    for (SymmetryPlane p : {SymmetryPlane::XY, SymmetryPlane::YZ, SymmetryPlane::XZ}) {
        SymmetryCandidate c;
        c.plane = p;
        const int axis = plane_normal_axis(p);
        const auto mirrored = [&](std::array<double, 3> a, const std::array<double, 3>& b, double length) {
            a[axis] = -a[axis];
            return std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]) <= tolerance * length;
        };
        const TopoDS_Shape halfspace = make_halfspace(p, SymmetryHalf::Positive, bb);
        std::vector<const Part*> alone;   // the parts that are not their own mirror image
        double V_pos = 0.0;
        for (const Part& part : parts) {
            const int side = classify_axis(part.lo[axis], part.hi[axis]);
            if (side != 0) {
                if (side > 0) V_pos += part.V;
                alone.push_back(&part);
                continue;
            }
            const TopoDS_Shape positive = mm::common(part.ns->shape, halfspace);   // ABT #3609: in the millimetre frame
            if (positive.IsNull())
                throw std::runtime_error("analyze_symmetry: the cut of '" + part.ns->name + "' at the " + to_string(p) + " plane failed");
            const double plus = shape_volume(positive), minus = part.V - plus;
            V_pos += plus;
            bool own = plus > 0.0 && minus > 0.0 && std::abs(plus - minus) <= tolerance * part.V;
            if (own) {
                const auto a = centreOf(positive);
                std::array<double, 3> b{};
                for (int i = 0; i < 3; ++i) b[i] = (part.V * part.centre[i] - plus * a[i]) / minus;
                own = mirrored(a, b, part.size);
            }
            if (!own) alone.push_back(&part);
        }
        c.volume_plus  = V_pos;
        c.volume_minus = V_total - V_pos;
        c.volume_asymmetry = std::abs(c.volume_plus - c.volume_minus) / V_total;
        std::vector<bool> taken(alone.size(), false);
        for (std::size_t i = 0; i < alone.size() && c.broken_by.empty(); ++i) {
            if (taken[i]) continue;
            const Part& a = *alone[i];
            std::size_t j = i + 1;
            for (; j < alone.size(); ++j) {
                const Part& b = *alone[j];
                if (!taken[j] && a.ns->role == b.ns->role && a.ns->winding == b.ns->winding && a.ns->materialName == b.ns->materialName &&
                    std::abs(a.V - b.V) <= tolerance * a.V && mirrored(a.centre, b.centre, a.size)) break;
            }
            if (j == alone.size()) c.broken_by = a.ns->name;
            else taken[j] = true;
        }
        c.valid = c.broken_by.empty();
        out.candidates.push_back(c);
        if (c.valid) out.valid_planes.push_back(p);
    }
    return out;
}

std::vector<NamedShape> cut_half_space(const NamedShape& in,
                                       SymmetryPlane plane,
                                       SymmetryHalf  half,
                                       const ShapeBBox& bbox) {
    std::vector<NamedShape> out;
    if (plane == SymmetryPlane::None || in.shape.IsNull()) {
        out.push_back(in);
        return out;
    }
    // AABB short-circuit: if the shape is entirely on the keep side, copy it
    // through; if entirely on the discard side, drop it. Same logic as the
    // analyze_symmetry pre-filter; saves boolean Common on every untouched
    // core half / bobbin flange / outer turn.
    const int axis = plane_normal_axis(plane);
    auto extent = shape_axis_extent(in.shape, axis);
    if (!std::isnan(extent.first)) {
        int side = classify_axis(extent.first, extent.second);
        const int keepSign = (half == SymmetryHalf::Positive) ? +1 : -1;
        if (side == keepSign)        { out.push_back(in); return out; }
        if (side == -keepSign)       { return out; }
        // side == 0: shape straddles, fall through to boolean cut
    }
    TopoDS_Shape halfspace = make_halfspace(plane, half, bbox);
    const TopoDS_Shape result = mm::common(in.shape, halfspace);   // ABT #3609: in the millimetre frame
    if (result.IsNull())
        throw std::runtime_error("cut_half_space: the cut of '" + in.name + "' at the " + to_string(plane) + " plane failed");
    const auto solids = flatten_solids(result);
    if (solids.empty()) return out;  // whole shape was on the other side

    // Everything the part carries (role, winding, material) survives the cut; the names of its solids do not, their number changes.
    for (std::size_t i = 0; i < solids.size(); ++i) {
        out.push_back(in);
        out.back().shape = solids[i];
        out.back().partNames.clear();
        if (solids.size() > 1) out.back().name += "_" + std::to_string(i);
    }
    return out;
}

std::vector<NamedShape> cut_half_space(const std::vector<NamedShape>& in,
                                       SymmetryPlane plane,
                                       SymmetryHalf  half,
                                       const ShapeBBox& bbox) {
    std::vector<NamedShape> out;
    out.reserve(in.size());
    for (const auto& ns : in) {
        auto r = cut_half_space(ns, plane, half, bbox);
        out.insert(out.end(),
                   std::make_move_iterator(r.begin()),
                   std::make_move_iterator(r.end()));
    }
    return out;
}

std::vector<NamedShape> cut_to_region(
    const std::vector<NamedShape>& in,
    const std::vector<std::pair<SymmetryPlane, SymmetryHalf>>& cuts,
    const ShapeBBox& bbox) {
    std::vector<NamedShape> current = in;
    for (const auto& [plane, half] : cuts) {
        current = cut_half_space(current, plane, half, bbox);
        if (current.empty()) break;
    }
    return current;
}

// ---- High-level helpers --------------------------------------------------

namespace {

// Centroid of a shape via mass properties — works for solids, faces, and
// edges (BRepGProp picks the right integral based on dimensionality).
gp_Pnt shape_centroid(const TopoDS_Shape& s) {
    GProp_GProps props;
    if (TopExp_Explorer(s, TopAbs_SOLID).More()) {
        BRepGProp::VolumeProperties(s, props);
    } else if (TopExp_Explorer(s, TopAbs_FACE).More()) {
        BRepGProp::SurfaceProperties(s, props);
    } else {
        BRepGProp::LinearProperties(s, props);
    }
    return props.CentreOfMass();
}

} // namespace

std::vector<NamedShape> filter_by_side(const std::vector<NamedShape>& in,
                                       const std::array<int, 3>& axisSign,
                                       double eps) {
    if (axisSign[0] == 0 && axisSign[1] == 0 && axisSign[2] == 0) return in;
    std::vector<NamedShape> out;
    out.reserve(in.size());
    for (const auto& ns : in) {
        if (ns.shape.IsNull()) continue;
        gp_Pnt c = shape_centroid(ns.shape);
        const double coord[3] = { c.X(), c.Y(), c.Z() };
        bool keep = true;
        for (int i = 0; i < 3; ++i) {
            if (axisSign[i] == 0) continue;
            // |coord| within eps of plane → on the plane, keep it.
            if (std::abs(coord[i]) <= eps) continue;
            const double signed_v = coord[i] * axisSign[i];
            if (signed_v < 0) { keep = false; break; }
        }
        if (keep) out.push_back(ns);
    }
    return out;
}

std::array<int, 3> parse_side_spec(const std::string& spec) {
    std::array<int, 3> out{0, 0, 0};
    std::string s = spec;
    // strip whitespace + lowercase
    s.erase(std::remove_if(s.begin(), s.end(),
                            [](unsigned char c) { return std::isspace(c); }),
            s.end());
    std::string lower = s;
    std::transform(lower.begin(), lower.end(), lower.begin(),
                   [](unsigned char c) { return std::tolower(c); });
    if (lower.empty() || lower == "auto" || lower == "none") return out;

    int sign = 0;
    for (char c : s) {
        if (c == '+') { sign = +1; continue; }
        if (c == '-') { sign = -1; continue; }
        int axis;
        switch (c) {
            case 'X': case 'x': axis = 0; break;
            case 'Y': case 'y': axis = 1; break;
            case 'Z': case 'z': axis = 2; break;
            default:
                throw std::invalid_argument(
                    "parse_side_spec: bad token '" + std::string(1, c) +
                    "' in '" + spec + "' (expected +X/-X/+Y/-Y/+Z/-Z)");
        }
        if (sign == 0) {
            throw std::invalid_argument(
                "parse_side_spec: missing +/- before axis in '" + spec + "'");
        }
        out[axis] = sign;
        sign = 0;
    }
    return out;
}

std::vector<NamedShape> apply_symmetry(const std::vector<NamedShape>& in,
                                       int nPlanes) {
    if (nPlanes <= 0 || in.empty()) return in;
    const SymmetryResult res = analyze_symmetry(in);
    if (nPlanes > static_cast<int>(res.valid_planes.size())) {
        std::string why;
        for (const auto& c : res.candidates)
            if (!c.valid) why += std::string("; ") + to_string(c.plane) + ": '" + c.broken_by + "' has no mirror image";
        throw Refusal(RefusalReason::FewerSymmetryPlanesThanAsked,
                      "apply_symmetry: " + std::to_string(nPlanes) + " symmetry cut(s) asked and the part has " +
                          std::to_string(res.valid_planes.size()) + " symmetry plane(s)" + why);
    }
    std::vector<std::pair<SymmetryPlane, SymmetryHalf>> cuts;
    for (int i = 0; i < nPlanes; ++i) cuts.emplace_back(res.valid_planes[i], SymmetryHalf::Positive);
    ShapeBBox bb = aggregate_bbox(in);
    return cut_to_region(in, cuts, bb);
}

int parse_symmetry_spec(const std::string& spec) {
    std::string s = spec;
    std::transform(s.begin(), s.end(), s.begin(),
                   [](unsigned char c) { return std::tolower(c); });
    if (s.empty() || s == "auto" || s == "none" || s == "0") return 0;
    if (s == "half"    || s == "1") return 1;
    if (s == "quarter" || s == "2") return 2;
    if (s == "eighth"  || s == "3") return 3;
    // Try numeric
    try {
        int n = std::stoi(spec);
        if (n < 0 || n > 3) {
            throw std::invalid_argument(
                "parse_symmetry_spec: out of range " + spec +
                " (expected 0..3 or auto/half/quarter/eighth)");
        }
        return n;
    } catch (const std::exception&) {
        throw std::invalid_argument(
            "parse_symmetry_spec: bad value '" + spec +
            "' (expected auto/half/quarter/eighth or 0..3)");
    }
}

} // namespace mvb

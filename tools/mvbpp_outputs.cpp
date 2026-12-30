// mvbpp_outputs <mas.json>: draws one design as each output that is not the FEM mesh, checks it and says how long it took:
//   web      the real winding, fast and unwelded, as triangles;
//   ideal    every turn a closed loop, solids, whole and cut at each number of symmetry planes the design has;
//   section  2D faces of both windings on XY, XZ and YZ, through the middle and off it, and of the ideal one's symmetry cut.
// (The mesh is mvbpp_mesh_export's.) One tab-separated row per check: output, what, OK or the reason, seconds.
// Exits 0 when every row is OK, 1 when one is not, 2 when the design cannot be read.
#include "mvb/MagneticBuilder.h"
#include "mvb/SectionBuilder.h"
#include "mvb/Symmetry.h"
#include "mvb/Utils.h"
#include "constructive_models/Magnetic.h"

#include <BRepBndLib.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepGProp.hxx>
#include <BRep_Tool.hxx>
#include <Bnd_Box.hxx>
#include <GProp_GProps.hxx>
#include <Poly_Triangulation.hxx>
#include <Standard_Failure.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>

#include <nlohmann/json.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <functional>
#include <iostream>
#include <sstream>
#include <tuple>

using Shapes = std::vector<mvb::NamedShape>;

static bool allGood = true;

// Runs one check; `body` returns what it found and throws what is wrong.
static void row(const std::string& output, const std::string& what, const std::function<std::string()>& body) {
    const auto t0 = std::chrono::steady_clock::now();
    std::string verdict, found;
    try {
        found = body();
        verdict = "OK";
    } catch (const std::exception& e) {
        verdict = e.what();
    } catch (const Standard_Failure& e) {
        verdict = std::string("OCCT: ") + (e.GetMessageString() ? e.GetMessageString() : "unnamed");
    }
    for (char& c : verdict)
        if (c == '\n' || c == '\t') c = ' ';
    if (verdict != "OK") allGood = false;
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << output << '\t' << what << '\t' << verdict << '\t' << seconds << '\t' << found << std::endl;
}

static double volumeOf(const Shapes& shapes) {
    double total = 0.0;
    for (const auto& s : shapes) {
        if (s.shape.IsNull()) throw std::runtime_error("'" + s.name + "' has no shape");
        GProp_GProps props;
        BRepGProp::VolumeProperties(s.shape, props);
        if (!(props.Mass() > 0.0)) throw std::runtime_error("'" + s.name + "' has no volume");
        total += props.Mass();
    }
    return total;
}

static double areaOf(const Shapes& faces) {
    double total = 0.0;
    for (const auto& f : faces) {
        GProp_GProps props;
        BRepGProp::SurfaceProperties(f.shape, props);
        total += std::abs(props.Mass());
    }
    return total;
}

static std::string number(double v) {
    std::ostringstream o;
    o.precision(7);
    o << v;
    return o.str();
}

// Every conductor the plane passes through has to be in the section.
static std::string checkSection(const Shapes& solids, mvb::SectionPlane plane, double offset) {
    const Shapes faces = mvb::SectionBuilder::cut2DFaces(solids, plane, offset);
    size_t crossed = 0;
    for (const auto& s : solids) {
        if (s.role != mvb::Role::Turn) continue;
        Bnd_Box box;
        BRepBndLib::AddOptimal(s.shape, box, /*useTriangulation=*/false, /*useShapeTolerance=*/false);   // Add takes the hull of the poles
        double lo[3], hi[3];
        box.Get(lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]);
        const int axis = plane == mvb::SectionPlane::YZ ? 0 : plane == mvb::SectionPlane::XZ ? 1 : 2;
        const double inside = 0.01 * (hi[axis] - lo[axis]);   // clear of the box's own slack
        if (offset < lo[axis] + inside || offset > hi[axis] - inside) continue;
        ++crossed;
        const auto its = [&](const mvb::NamedShape& f) { return f.name.rfind(s.name, 0) == 0; };
        if (std::none_of(faces.begin(), faces.end(), its)) throw std::runtime_error("the plane cuts '" + s.name + "' and the section does not show it");
    }
    if (faces.empty()) throw std::runtime_error("the section is empty");
    return std::to_string(faces.size()) + " faces, " + std::to_string(crossed) + " conductors, " + number(areaOf(faces) * 1e6) + " mm2";
}

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "usage: mvbpp_outputs <mas.json>\n";
        return 2;
    }
    nlohmann::json j;
    try {
        std::ifstream(argv[1]) >> j;
        if (j.contains("magnetic")) j = j.at("magnetic");
        mvb::patch_dimension_nominals(j);
    } catch (const std::exception& e) {
        std::cerr << e.what() << "\n";
        return 2;
    }
    const int segments = mvb::DEFAULT_CORE_POLYGON_SEGMENTS;
    const auto build = [&](bool real) {
        mvb::MagneticBuilder b;
        b.setDisplayTriangles(real);
        const auto magnetic = mvb::magnetic_autocomplete_safe(j, real);
        return b.buildAllNamed(magnetic, /*includeBobbin=*/true, /*symmetryPlanes=*/0, /*wire*/ 0, segments, /*paintCoating=*/true,
                               /*emitCoatingShells=*/false, /*includeInsulation=*/false,
                               mvb::MagneticBuilder::declaredCoreCoatingThickness(magnetic.get_core()), real, /*femReady=*/false);
    };
    const auto sections = [&](const std::string& what, const Shapes& solids) {
        const mvb::ShapeBBox box = mvb::aggregate_bbox(solids);
        const std::tuple<const char*, mvb::SectionPlane, double, double> planes[] = {{"XY", mvb::SectionPlane::XY, box.zmin, box.zmax},
                                                                                    {"XZ", mvb::SectionPlane::XZ, box.ymin, box.ymax},
                                                                                    {"YZ", mvb::SectionPlane::YZ, box.xmin, box.xmax}};
        for (const auto& [name, plane, lo, hi] : planes)
            for (const double at : {0.0, lo + 0.37 * (hi - lo)})   // the middle, and a plane no design is symmetric about
                row("section", what + " " + name + (at == 0.0 ? " middle" : " off middle"), [&] { return checkSection(solids, plane, at); });
    };

    row("web", "triangles", [&] {
        const Shapes shapes = build(true);
        size_t triangles = 0;
        for (const auto& s : shapes) {
            size_t its = 0;
            for (TopExp_Explorer f(s.shape, TopAbs_FACE); f.More(); f.Next()) {
                TopLoc_Location at;
                if (const auto mesh = BRep_Tool::Triangulation(TopoDS::Face(f.Current()), at); !mesh.IsNull()) its += mesh->NbTriangles();
            }
            if (its == 0 && s.role == mvb::Role::Turn) throw std::runtime_error("'" + s.name + "' has no triangles");
            triangles += its;
        }
        return std::to_string(shapes.size()) + " shapes, " + std::to_string(triangles) + " triangles";
    });

    Shapes ideal;
    double whole = 0.0;
    row("ideal", "whole", [&] {
        ideal = build(false);
        for (const auto& s : ideal)
            if (!s.shape.IsNull() && !BRepCheck_Analyzer(s.shape).IsValid()) throw std::runtime_error("'" + s.name + "' is not a valid solid");
        whole = volumeOf(ideal);
        // One closed ring per turn and parallel: a stored real-winding layout holds more stations than turns ("..._ending").
        long asked = 0, rings = 0;
        for (const auto& w : j.at("coil").at("functionalDescription")) asked += w.at("numberTurns").get<long>() * w.at("numberParallels").get<long>();
        for (const auto& s : ideal) rings += s.role == mvb::Role::Turn || s.role == mvb::Role::TurnCoating;
        if (rings != asked) throw std::runtime_error(std::to_string(rings) + " closed turns drawn, the coil has " + std::to_string(asked));
        return std::to_string(ideal.size()) + " shapes, " + number(whole * 1e9) + " mm3";
    });
    if (!ideal.empty()) {
        sections("ideal", ideal);
        mvb::SymmetryResult symmetry;
        row("ideal", "symmetry", [&] {
            symmetry = mvb::analyze_symmetry(ideal);
            std::string found = std::to_string(symmetry.valid_planes.size()) + " planes";
            for (const auto& c : symmetry.candidates)
                if (!c.valid) found += std::string("; ") + mvb::to_string(c.plane) + " broken by '" + c.broken_by + "'";
            return found;
        });
        Shapes cut;
        for (int planes = 1; planes <= static_cast<int>(symmetry.valid_planes.size()); ++planes)
            row("ideal", "cut " + std::to_string(planes), [&] {
                cut = mvb::apply_symmetry(ideal, planes);
                const double share = volumeOf(cut) * std::pow(2.0, planes) / whole;
                if (std::abs(share - 1.0) > 1e-3) throw std::runtime_error("the cut holds " + number(share) + " of its share of the volume");
                return std::to_string(cut.size()) + " shapes";
            });
        if (!cut.empty()) {
            // The plane midway through what is left of the cut model, along each axis.
            const mvb::ShapeBBox box = mvb::aggregate_bbox(cut);
            const std::tuple<const char*, mvb::SectionPlane, double> planes[] = {{"XY", mvb::SectionPlane::XY, 0.5 * (box.zmin + box.zmax)},
                                                                                {"XZ", mvb::SectionPlane::XZ, 0.5 * (box.ymin + box.ymax)},
                                                                                {"YZ", mvb::SectionPlane::YZ, 0.5 * (box.xmin + box.xmax)}};
            for (const auto& [name, plane, at] : planes)
                row("section", std::string("cut ") + name, [&] { return checkSection(cut, plane, at); });
        }
    }

    Shapes real;
    row("section", "real winding, solids", [&] {
        mvb::MagneticBuilder b;
        const auto magnetic = mvb::magnetic_autocomplete_safe(j, true);
        real = b.buildAllNamed(magnetic, true, 0, 0, segments, true, false, false,
                               mvb::MagneticBuilder::declaredCoreCoatingThickness(magnetic.get_core()), true, false);
        return std::to_string(real.size()) + " shapes";
    });
    if (!real.empty()) sections("real", real);
    return allGood ? 0 : 1;
}

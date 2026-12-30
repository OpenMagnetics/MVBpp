#include "mvb/Utils.h"
#include "mvb/ConductorBuilder.h"   // the bend policy MKF is told about (ABT #1172)
#include "mvb/WireAssembler.h"
#include "mvb/Finding.h"
#include "mvb/Refusal.h"
#include "support/Exceptions.h"
#include "support/RideOverCoreRefusal.h"       // MKF's verdict on turns that ride over the returns
#include "constructive_models/MasMigration.h"   // MKF's reader of older MAS files
#include <algorithm>
#include <vector>
#include <BRepBuilderAPI_Sewing.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_MakeSolid.hxx>
#include <BRep_Tool.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Solid.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakeRevol.hxx>
#include <BRepOffsetAPI_ThruSections.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <TopTools_ListOfShape.hxx>
#include <TopExp_Explorer.hxx>
#include <TopAbs_ShapeEnum.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRep_Builder.hxx>
#include <GProp_GProps.hxx>
#include <BRepGProp.hxx>
#include <BRepBndLib.hxx>
#include <Bnd_Box.hxx>
#include <gp_Pnt.hxx>
#include <gp_Ax2.hxx>
#include <gp_Ax3.hxx>
#include <gp_Dir.hxx>
#include <gp_Trsf.hxx>
#include <gp_Vec.hxx>
#include <variant>
#include <stdexcept>
#include <sstream>
#include <iostream>
#include <numbers>
#include <map>

// MKF headers for safe autocomplete
#include "constructive_models/Core.h"
#include "constructive_models/Coil.h"
#include "constructive_models/Magnetic.h"
#include "support/Utils.h"

namespace mvb {

double flatten_dimension(const MAS::Dimension& dim) {
    if (std::holds_alternative<MAS::DimensionWithTolerance>(dim)) {
        const auto& dwt = std::get<MAS::DimensionWithTolerance>(dim);
        if (dwt.get_nominal()) {
            return *dwt.get_nominal();
        }
        if (dwt.get_maximum().has_value() && dwt.get_minimum().has_value()) {
            return (*dwt.get_maximum() + *dwt.get_minimum()) / 2.0;
        }
        if (dwt.get_maximum().has_value()) {
            return *dwt.get_maximum();
        }
        if (dwt.get_minimum().has_value()) {
            return *dwt.get_minimum();
        }
        throw std::runtime_error("DimensionWithTolerance missing nominal value");
    }
    return std::get<double>(dim);
}

std::map<std::string, double> flatten_dimensions(const std::map<std::string, MAS::Dimension>& dims) {
    std::map<std::string, double> result;
    for (const auto& [key, dim] : dims) {
        result[key] = flatten_dimension(dim);
    }
    return result;
}

double require_dimension(const std::map<std::string, double>& dims,
                         const std::string& key,
                         const std::string& shapeName) {
    auto it = dims.find(key);
    if (it == dims.end()) {
        throw std::runtime_error("shape '" + shapeName + "' has no dimension " + key
                                 + ", which its profile cannot be built without");
    }
    if (!(it->second > 0.0)) {
        throw std::runtime_error("shape '" + shapeName + "' has dimension " + key + " = "
                                 + std::to_string(it->second)
                                 + ", which its profile cannot be built from");
    }
    return it->second;
}

TopoDS_Wire build_polygon_circle(double radius, int segments, bool circumscribed) {
    if (segments <= 0) {
        gp_Circ circ(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), radius);
        BRepBuilderAPI_MakeEdge edge(circ);
        BRepBuilderAPI_MakeWire wire(edge);
        return wire.Wire();
    }
    // Circumscribed: apothem = radius, so every chord stays at or beyond the nominal
    // circle and a carved void contains the nominal void (see Utils.h faceting rule).
    double vertexRadius =
        circumscribed ? radius / std::cos(std::numbers::pi / segments) : radius;
    BRepBuilderAPI_MakePolygon poly;
    for (int i = 0; i < segments; ++i) {
        double angle = 2.0 * std::numbers::pi * i / segments;
        poly.Add(gp_Pnt(vertexRadius * std::cos(angle), vertexRadius * std::sin(angle), 0.0));
    }
    poly.Close();
    return BRepBuilderAPI_MakeWire(poly.Wire()).Wire();
}

TopoDS_Shape build_polygon_cylinder(double height, double radius, int segments,
                                    bool circumscribed) {
    if (segments <= 0) {
        return BRepPrimAPI_MakeCylinder(radius, height).Shape();
    }
    TopoDS_Wire wire = build_polygon_circle(radius, segments, circumscribed);
    BRepBuilderAPI_MakeFace face(wire);
    gp_Vec vec(0, 0, height);
    return BRepPrimAPI_MakePrism(face.Face(), vec).Shape();
}

TopoDS_Shape build_polygon_ring(double turn_radius, double wire_radius,
                                 double y, int cross_segments,
                                 int revolution_segments) {
    // Fallback: analytic torus via MakeRevol of a polygonal cross-section.
    // Produces CYLINDRICAL/TOROIDAL_SURFACE in STEP; useful if you need the
    // old behaviour.
    if (revolution_segments <= 0) {
        gp_Ax2 profile_plane(gp_Pnt(turn_radius, y, 0.0),
                             gp_Dir(0, 0, 1), gp_Dir(1, 0, 0));
        TopoDS_Wire prof_wire = build_polygon_circle(wire_radius, cross_segments);
        BRepBuilderAPI_Transform xform(
            prof_wire,
            gp_Trsf()  // identity — then rotate + translate
        );
        // Place the polygon face in `profile_plane`:
        gp_Trsf t;
        gp_Ax3 from(gp_Pnt(0,0,0), gp_Dir(0,0,1), gp_Dir(1,0,0));
        gp_Ax3 to(profile_plane);
        t.SetDisplacement(from, to);
        BRepBuilderAPI_Transform placer(prof_wire, t);
        TopoDS_Wire placed_wire = TopoDS::Wire(placer.Shape());
        BRepBuilderAPI_MakeFace face(placed_wire);
        gp_Ax1 rev_axis(gp_Pnt(0.0, y, 0.0), gp_Dir(0, 1, 0));
        return BRepPrimAPI_MakeRevol(face.Face(), rev_axis,
                                      2.0 * std::numbers::pi - 1e-6).Shape();
    }

    // ABT #2734/#2735: the ring is built from its own planar faces, sewn into one closed solid. It used to be a ruled
    // ThruSections loft over N + 1 sections whose last one coincides with the first: OCCT closed it as an OPEN loft
    // with two end caps on the same plane, so every ring carried a zero-thickness seam at azimuth 0 (25 BOPAlgo
    // self-intersections per turn on an ETD 29) and gmsh met overlapping facets or zero-quality slivers there. The
    // surface is the same: between neighbouring stations a polygon edge sweeps a planar isosceles trapezoid (its two
    // chords are both perpendicular to the azimuth bisector), so each face is exactly the ruled face the loft made.
    if (cross_segments < 3) {
        throw std::invalid_argument("build_polygon_ring: a faceted ring needs at least 3 cross-section sides");
    }
    if (revolution_segments < 3) {
        throw std::invalid_argument("build_polygon_ring: a faceted ring needs at least 3 azimuthal stations");
    }
    if (!(wire_radius > 0.0) || !(turn_radius > wire_radius)) {
        throw std::invalid_argument("build_polygon_ring: needs 0 < wire radius < turn radius");
    }
    // Station i (azimuth 2 pi i / N about +Y), polygon vertex j (angle 2 pi j / M in the plane of the radial
    // direction and +Y, as build_polygon_circle places it): computed once and shared by every face that uses it.
    const int N = revolution_segments, M = cross_segments;
    std::vector<std::vector<gp_Pnt>> vertex(N, std::vector<gp_Pnt>(M));
    for (int i = 0; i < N; ++i) {
        const double azimuth = 2.0 * std::numbers::pi * i / N;
        for (int j = 0; j < M; ++j) {
            const double phi = 2.0 * std::numbers::pi * j / M;
            const double rho = turn_radius + wire_radius * std::cos(phi);
            vertex[i][j] = gp_Pnt(rho * std::cos(azimuth), y + wire_radius * std::sin(phi), rho * std::sin(azimuth));
        }
    }
    BRepBuilderAPI_Sewing sewing(1e-9 * turn_radius);
    for (int i = 0; i < N; ++i) {
        const int k = (i + 1) % N;
        for (int j = 0; j < M; ++j) {
            const int l = (j + 1) % M;
            BRepBuilderAPI_MakePolygon quad(vertex[i][j], vertex[i][l], vertex[k][l], vertex[k][j], Standard_True);
            BRepBuilderAPI_MakeFace face(quad.Wire(), Standard_True);
            if (!face.IsDone()) {
                throw std::runtime_error("build_polygon_ring: a ring facet is not planar");
            }
            sewing.Add(face.Face());
        }
    }
    sewing.Perform();
    TopoDS_Shell shell;
    int shells = 0;
    for (TopExp_Explorer e(sewing.SewedShape(), TopAbs_SHELL); e.More(); e.Next()) { shell = TopoDS::Shell(e.Current()); ++shells; }
    if (shells != 1 || !BRep_Tool::IsClosed(shell)) {
        throw std::runtime_error("build_polygon_ring: the ring facets did not sew into one closed shell");
    }
    BRepBuilderAPI_MakeSolid solidMaker(shell);
    if (!solidMaker.IsDone()) {
        throw std::runtime_error("build_polygon_ring: the closed ring shell did not make a solid");
    }
    TopoDS_Solid solid = solidMaker.Solid();
    // Orient the shell outward (the facets were added in no particular orientation).
    GProp_GProps props;
    BRepGProp::VolumeProperties(solid, props);
    if (props.Mass() < 0.0) solid.Reverse();
    // Its validity (BRepCheck, BOPAlgo self-intersection) is verified by the [polygon-ring] test, not here: no
    // verification passes while a 3D is generated (Alf, 2026-11-30).
    return solid;
}

TopoDS_Shape rotate_shape(const TopoDS_Shape& shape, double rx, double ry, double rz) {
    TopoDS_Shape result = shape;
    if (rx != 0.0) {
        gp_Trsf trsf;
        trsf.SetRotation(gp_Ax1(gp_Pnt(0,0,0), gp_Dir(1,0,0)), rx);
        result = BRepBuilderAPI_Transform(result, trsf).Shape();
    }
    if (ry != 0.0) {
        gp_Trsf trsf;
        trsf.SetRotation(gp_Ax1(gp_Pnt(0,0,0), gp_Dir(0,1,0)), ry);
        result = BRepBuilderAPI_Transform(result, trsf).Shape();
    }
    if (rz != 0.0) {
        gp_Trsf trsf;
        trsf.SetRotation(gp_Ax1(gp_Pnt(0,0,0), gp_Dir(0,0,1)), rz);
        result = BRepBuilderAPI_Transform(result, trsf).Shape();
    }
    return result;
}

gp_Trsf translation_trsf(double x, double y, double z) {
    gp_Trsf trsf;
    trsf.SetTranslation(gp_Vec(x, y, z));
    return trsf;
}

TopoDS_Shape translate_shape(const TopoDS_Shape& shape, double x, double y, double z) {
    return BRepBuilderAPI_Transform(shape, translation_trsf(x, y, z)).Shape();
}

void patch_dimension_nominals(nlohmann::json& j) {
    if (j.is_object()) {
        // If this looks like a dimension object with min/max but no nominal, add one
        bool hasMin = j.contains("minimum") && !j["minimum"].is_null();
        bool hasMax = j.contains("maximum") && !j["maximum"].is_null();
        if (hasMin || hasMax) {
            if (!j.contains("nominal") || j["nominal"].is_null()) {
                if (hasMin && hasMax) {
                    j["nominal"] = (j["minimum"].get<double>() + j["maximum"].get<double>()) / 2.0;
                } else if (hasMax) {
                    j["nominal"] = j["maximum"].get<double>();
                } else {
                    j["nominal"] = j["minimum"].get<double>();
                }
            }
        }
        for (auto& [key, val] : j.items()) {
            patch_dimension_nominals(val);
        }
    } else if (j.is_array()) {
        for (auto& elem : j) {
            patch_dimension_nominals(elem);
        }
    }
}

MAS::Magnetic magnetic_from_json(nlohmann::json j) {
    OpenMagnetics::compat::migrate_pre_1_0(j);
    return j.contains("magnetic") ? j.at("magnetic").get<MAS::Magnetic>() : j.get<MAS::Magnetic>();
}

std::string core_shape_family_to_string(MAS::CoreShapeFamily family) {
    switch (family) {
        case MAS::CoreShapeFamily::C: return "c";
        case MAS::CoreShapeFamily::DRUM: return "drum";
        case MAS::CoreShapeFamily::E: return "e";
        case MAS::CoreShapeFamily::EC: return "ec";
        case MAS::CoreShapeFamily::EFD: return "efd";
        case MAS::CoreShapeFamily::EI: return "ei";
        case MAS::CoreShapeFamily::EL: return "el";
        case MAS::CoreShapeFamily::ELP: return "elp";
        case MAS::CoreShapeFamily::EP: return "ep";
        case MAS::CoreShapeFamily::EPX: return "epx";
        case MAS::CoreShapeFamily::EQ: return "eq";
        case MAS::CoreShapeFamily::ER: return "er";
        case MAS::CoreShapeFamily::ETD: return "etd";
        case MAS::CoreShapeFamily::H: return "h";
        case MAS::CoreShapeFamily::LP: return "lp";
        case MAS::CoreShapeFamily::P: return "p";
        case MAS::CoreShapeFamily::PM: return "pm";
        case MAS::CoreShapeFamily::PQ: return "pq";
        case MAS::CoreShapeFamily::RM: return "rm";
        case MAS::CoreShapeFamily::ROD: return "rod";
        case MAS::CoreShapeFamily::T: return "t";
        case MAS::CoreShapeFamily::U: return "u";
        case MAS::CoreShapeFamily::UT: return "ut";
    }
    return "unknown";
}

namespace {
// How many stations each conductor (winding, parallel) of a stored layout has, and how many turns it asks for.
struct StationCount { long stations = 0, turns = 0; };
std::map<std::pair<std::string, long>, StationCount> stations_per_conductor(const nlohmann::json& coil) {
    std::map<std::pair<std::string, long>, StationCount> out;
    for (const auto& winding : coil.at("functionalDescription"))
        for (long parallel = 0; parallel < winding.at("numberParallels").get<long>(); ++parallel)
            out[{winding.at("name").get<std::string>(), parallel}].turns = winding.at("numberTurns").get<long>();
    for (const auto& turn : coil.at("turnsDescription")) ++out[{turn.at("winding").get<std::string>(), turn.at("parallel").get<long>()}].stations;
    return out;
}

// Whether the stored turns are the crossings of a real winding, which closed turns cannot be drawn from: a layer of N turns
// stores N + 1 stations (the last marks where its last turn ends, MKF Coil::name_turns_by_beginning), and a toroid's last pass
// through the hole goes out as a lead, without the outer crossing the others have.
bool stores_real_winding_stations(const nlohmann::json& coil) {
    if (!coil.contains("turnsDescription") || coil.at("turnsDescription").is_null() || coil.at("turnsDescription").empty()) return false;
    for (const auto& [conductor, count] : stations_per_conductor(coil))
        if (count.stations > count.turns) return true;
    size_t withOuter = 0;
    for (const auto& turn : coil.at("turnsDescription"))
        withOuter += turn.contains("additionalCoordinates") && !turn.at("additionalCoordinates").is_null();
    return withOuter > 0 && withOuter < coil.at("turnsDescription").size();
}
}  // namespace

OpenMagnetics::Magnetic magnetic_autocomplete_safe(const nlohmann::json& givenMagnetic,
                                                   bool useRealWindingGeometry) {
    using json = nlohmann::json;

    // CLOSED TURNS FROM A REAL-WINDING LAYOUT (Alf, 2026-12-29: "MKF's ideal layout"). Drawn station by station, a 4-turn coil came
    // out with 5 rings and a 12-turn toroid was refused. MKF winds the coil again as an ideal one from the sections it states, so
    // its interleaving, turn split and section places are kept. A stored ideal layout is drawn as it is.
    const bool windAsIdeal = !useRealWindingGeometry && givenMagnetic.contains("coil") && givenMagnetic.at("coil").is_object() &&
                             givenMagnetic.at("coil").contains("functionalDescription") && stores_real_winding_stations(givenMagnetic.at("coil"));
    json rewound;
    if (windAsIdeal) {
        rewound = givenMagnetic;
        rewound.at("coil").erase("turnsDescription");
        rewound.at("coil").erase("layersDescription");
    }
    const json& magneticJson = windAsIdeal ? rewound : givenMagnetic;

    // Flip MKF's real-winding setting for the duration of the enrichment only
    // (exception-safe; restores the previous value on every path out of this function).
    OpenMagnetics::SettingsGuard<bool> realWindingGuard(
        OpenMagnetics::Settings::GetInstance(),
        &OpenMagnetics::Settings::get_coil_use_real_winding_geometry,
        &OpenMagnetics::Settings::set_coil_use_real_winding_geometry,
        useRealWindingGeometry);

    // ABT #1172/#1237: MKF plans a pin run's corners as straight legs meeting at an obstacle edge,
    // and offsets each leg for the bend radius the lead will be drawn at (d >= R - (R - r) sin(theta/2),
    // Settings::lead_leg_clearance). MKF decides that radius (Coil::lead_bend_radius: the IEC 60317 rule
    // of the wire, the sleeve's rating, else the swept radius, i.e. SHARP); MVB++ draws it. MVB++ declares
    // no factor of its own (ABT #2274, Alf 2026-11-07: no 1.05), only the user's minimum-bend floor, and
    // clears any ambient factor so MKF never plans with a number MVB++ does not draw.
    OpenMagnetics::SettingsGuard<std::optional<double>> leadBendFactorGuard(
        OpenMagnetics::Settings::GetInstance(),
        &OpenMagnetics::Settings::get_coil_lead_bend_radius_factor,
        &OpenMagnetics::Settings::set_coil_lead_bend_radius_factor,
        std::nullopt);
    const double minBend = mvb::ConductorBuilder::Options().minBendRadius;
    OpenMagnetics::SettingsGuard<std::optional<double>> leadBendMinimumGuard(
        OpenMagnetics::Settings::GetInstance(),
        &OpenMagnetics::Settings::get_coil_lead_minimum_bend_radius,
        &OpenMagnetics::Settings::set_coil_lead_minimum_bend_radius,
        minBend > 0 ? std::optional<double>(minBend) : std::nullopt);

    json coreJson = magneticJson.contains("core") ? magneticJson.at("core") : json::object();

    // Construct OpenMagnetics::Core and Coil directly from JSON.
    // The key fix: pass false to Coil constructor to skip wind(),
    // which crashes for raw MAS files with "Basic" bobbins.
    // Also: if the "coil" key is missing or empty, use a default Coil —
    // Coil(empty_json, false) throws "key 'bobbin' not found".
    OpenMagnetics::Core core;
    try {
        core = OpenMagnetics::Core(coreJson);
    } catch (const std::exception& e) {
        throw std::runtime_error(std::string("magnetic_autocomplete_safe: Core ctor failed: ") + e.what());
    }
    OpenMagnetics::Coil coil;
    if (magneticJson.contains("coil") && !magneticJson.at("coil").is_null()
        && !magneticJson.at("coil").empty()) {
        try {
            coil = OpenMagnetics::Coil(magneticJson.at("coil"), false);
        } catch (const std::exception& e) {
            throw std::runtime_error(std::string("magnetic_autocomplete_safe: Coil ctor failed: ") + e.what());
        }
    }

    OpenMagnetics::Magnetic om;
    om.set_core(core);
    om.set_coil(coil);

    if (magneticJson.contains("distributorsInfo")) {
        om.set_distributors_info(magneticJson.at("distributorsInfo").get<std::optional<std::vector<MAS::DistributorInfo>>>());
    }
    if (magneticJson.contains("manufacturerInfo")) {
        om.set_manufacturer_info(magneticJson.at("manufacturerInfo").get<std::optional<MAS::MagneticManufacturerInfo>>());
    }
    if (magneticJson.contains("rotation")) {
        om.set_rotation(magneticJson.at("rotation").get<std::optional<std::vector<double>>>());
    }
    // ABT #3830: a shunt left behind here is missing from every drawing and mesh, without a word.
    if (magneticJson.contains("shunts")) {
        om.set_shunts(magneticJson.at("shunts").get<std::optional<std::vector<MAS::MagneticShunt>>>());
    }

    // If the coil has no windings (core-only visualizer), calling the full
    // OpenMagnetics::magnetic_autocomplete crashes because it calls get_wire(0)
    // on an empty functional_description vector. Enrich the core directly instead.
    if (om.get_coil().get_functional_description().empty()) {
        auto& mutCore = om.get_mutable_core();

        // Guarantee required fields that MKF unconditionally dereferences.
        if (!mutCore.get_functional_description().get_number_stacks()) {
            mutCore.get_mutable_functional_description().set_number_stacks(int64_t(1));
        }

        mutCore.resolve_shape();

        auto shapeFamily = mutCore.get_shape_family();
        if (shapeFamily == MAS::CoreShapeFamily::T) {
            mutCore.get_mutable_functional_description().set_type(MAS::CoreType::TOROIDAL);
        } else {
            mutCore.get_mutable_functional_description().set_type(MAS::CoreType::TWO_PIECE_SET);
        }

        mutCore.resolve_material();

        if (!mutCore.get_processed_description()) {
            mutCore.process_data();
            mutCore.process_gap();
        }

        auto geoDesc = mutCore.create_geometrical_description();
        mutCore.set_geometrical_description(geoDesc);

        return om;
    }

    // ABT #685 (Alf, 2026-08-16): opt-in fit relaxations for diagnostic/test flows. Default
    // off, like the MKF settings themselves; MVB_ALLOW_SQUISH turns both on so over-full
    // examples wind WITH blocking (bulging radially) instead of declining it.
    OpenMagnetics::SettingsGuard<bool> squishGuard(
        OpenMagnetics::Settings::GetInstance(),
        &OpenMagnetics::Settings::get_coil_allow_coating_squish,
        &OpenMagnetics::Settings::set_coil_allow_coating_squish,
        std::getenv("MVB_ALLOW_SQUISH") != nullptr);
    OpenMagnetics::SettingsGuard<bool> overflowGuard(
        OpenMagnetics::Settings::GetInstance(),
        &OpenMagnetics::Settings::get_coil_allow_horizontal_overflow,
        &OpenMagnetics::Settings::set_coil_allow_horizontal_overflow,
        std::getenv("MVB_ALLOW_SQUISH") != nullptr);
    // ABT #2646: MKF's own refusal to lay out the real winding (a CoilException with ErrorCode::COIL_WINDING_ERROR: a
    // layer with no room past its connection corridors, a spacing loop that does not settle, ...) reaches the caller
    // as a refusal with a reason, like every other one, and not as a bare exception a caller can only read the words
    // of. The decision is made on MKF's error code; its message is carried for the person.
    const auto autocompleted = [&]() {
        try {
            return OpenMagnetics::magnetic_autocomplete(om, json{});
        } catch (const OpenMagnetics::CoilException& mkf) {
            if (useRealWindingGeometry && mkf.code() == OpenMagnetics::ErrorCode::COIL_WINDING_ERROR)
                throw Refusal(RefusalReason::MkfCouldNotWind,
                              std::string("magnetic_autocomplete_safe: MKF could not lay out the real winding: ") + mkf.what());
            throw;
        }
    };
    auto enriched = autocompleted();
    if (windAsIdeal) {
        json coil;
        OpenMagnetics::to_json(coil, enriched.get_coil());
        if (!coil.contains("turnsDescription") || coil.at("turnsDescription").is_null())
            throw Refusal(RefusalReason::MkfCouldNotWind, "magnetic_autocomplete_safe: the coil is stored as a real winding, and MKF could not wind it "
                          "as an ideal one for its closed turns: " + enriched.get_coil().get_last_fit_failure());
        for (const auto& [conductor, count] : stations_per_conductor(coil))
            if (count.stations != count.turns)
                throw Refusal(RefusalReason::MkfCouldNotWind, "magnetic_autocomplete_safe: MKF's ideal layout of '" + conductor.first + "' parallel " +
                              std::to_string(conductor.second) + " has " + std::to_string(count.stations) + " turns, the winding has " + std::to_string(count.turns));
    }
    // ABT #685 (Alf, 2026-08-16): a layout whose real-winding blocking was DECLINED (the ABT
    // #650 gate: ideal wind does not fit) has turns sitting inside the connection corridors —
    // building it can only end in a gate collision that reads as a 3D bug. Refuse with the
    // real reason instead (no-fallbacks rule: the broken thing is named, not routed around).
    if (useRealWindingGeometry &&
        !enriched.get_coil().is_real_winding_blocking_applied()) {
        // ABT #869: blocking is also absent for a reason that has nothing to do with fit. Real
        // winding is not implemented for PLANAR (PCB) constructions — MKF's own ruling (ABT
        // #492): magnetic_autocomplete deliberately does not re-wind a planar coil when the flag
        // is on, so the flag simply never gets set and the design arrives here indistinguishable
        // from an over-full one. Saying "the ideal wind does not fit its window" about a planar
        // transformer sends the reader hunting a fit problem that does not exist (it cost
        // 09_planar_xfmr_er2510_3c94 a slot in the #869 fit class). Name the real reason.
        if (enriched.get_mutable_coil().is_planar()) {
            throw Refusal(RefusalReason::PlanarRealWindingUnsupported,
                "magnetic_autocomplete_safe: real winding geometry was requested for a PLANAR "
                "(PCB) construction, which MKF does not implement (ABT #492: leads, connection "
                "blocking and lead routing are for wound magnetics only). This is not a fit "
                "problem — the layout is fine; there is no real-winding model for it. Build it "
                "without --real, or implement planar real winding in MKF first.");
        }
        // MKF applies no blocking to a coil it could not wind at all: with the connection corridors reserved the
        // turns do not fit, the wind returns nothing, and "turns inside the corridors" would be said of a coil
        // that has no turns (ABT #2596: 49 turns of flattened litz fill a T 50/30/15's four rings ideally, and
        // do not fit once every ring after the first gives two slots to the input corridor). Say what happened,
        // with MKF's own account of the fit.
        {
            const auto& unwound = enriched.get_coil();
            const auto& turns = unwound.get_turns_description();
            if (!turns || turns->empty()) {
                const std::string& why = unwound.get_last_fit_failure();
                throw Refusal(RefusalReason::MkfProducedNoTurns,
                    "magnetic_autocomplete_safe: real winding geometry was requested and MKF produced 0 turns: "
                    "with the connection corridors reserved the winding does not fit its window" +
                    (why.empty() ? std::string() : " (MKF: " + why + ")") +
                    ". This design has no real-winding build; draw it without --real, or change the design.");
            }
        }
        throw Refusal(RefusalReason::MkfAppliedNoConnectionBlocking,
            "magnetic_autocomplete_safe: real winding geometry was requested but MKF did NOT "
            "apply connection blocking (the ideal wind does not fit its window — see MKF's "
            "coil log / MKF_BLOCKING_DIAG). The layout has turns inside the connection "
            "corridors and cannot be built as FEM-grade CAD. Fix the design data, or set "
            "MVB_ALLOW_SQUISH=1 (diagnostic) to allow coating squish and horizontal overflow.");
    }
    // ABT #864: the OTHER half of that contract. Blocking can be APPLIED and the BLOCKED layout
    // still not fit — the fixpoint grows layers until the winding walks radially out of the
    // window (13_current_sense: the 1-turn fat primary's two terminal leads reserve ~0.53 mm at
    // BOTH edges of every secondary layer, capacity 16 -> 4 turns/layer, 80 turns -> 20 layers,
    // copper at x=4.69 mm past the CORE edge 4.675 in a window ending at 3.8125). wind() returns
    // false for such a coil, but magnetic_autocomplete discards that bool, and the flag above is
    // latched from the IDEAL verdict before the blocking loop grows anything — so the only
    // signal died silently and the certified gate cannot see it (the displaced turns clear each
    // OTHER). Re-derive the final fit verdict here and refuse with MKF's own named reason.
    // ABT #864 amendment (Alf, 2026-08-24: "it's a bad design, but a possible one; if it
    // spreads and collides with the core we must show the user so he knows, but the coil is
    // correct — though really inefficient"). A blocked layout that does not fit its window is
    // BUILT, not refused: the coil itself is legal winding data, and the user must SEE the
    // copper leave the window/core to judge the design. The verdict still cannot pass silently
    // (that silence is what #864 was about), so it is said out loud here with MKF's own named
    // reason, and the build proceeds.
    if (useRealWindingGeometry) {
        if (const auto outside = real_winding_layout_outside_window(enriched))
            mvb::finding(FindingKind::RealWindingLayoutOutsideWindow, {}, "magnetic_autocomplete_safe", "ABT #864",
                         RefusalReason::RealWindingOutsideWindow)
                << "the real-winding layout does not fit its winding window (" << *outside << "). It is drawn so the "
                   "overflow is seen: the coil is legal winding data, but it cannot hold its turns and their connection "
                   "corridors inside the window; expect copper outside the window, possibly inside the core. It cannot "
                   "be meshed.";
    }

    // No-fallbacks rule: if the design has windings but MKF produced zero
    // turnsDescription (typically because the winding does not fit the
    // bobbin window), surface that as a hard failure instead of returning
    // a magnetic with an empty turns list that silently propagates as a
    // zero-turn build.
    {
        const auto& coilE = enriched.get_coil();
        const auto& fd    = coilE.get_functional_description();
        if (!fd.empty()) {
            int64_t expected = 0;
            for (const auto& w : fd) {
                expected += w.get_number_turns() * w.get_number_parallels();
            }
            const auto& td = coilE.get_turns_description();
            const size_t got = td ? td->size() : 0;
            if (expected > 0 && got == 0) {
                std::ostringstream s;
                s << "magnetic_autocomplete_safe: MKF produced 0 turns for a coil "
                     "that declares " << expected
                  << " turns total — the winding likely does not fit the bobbin "
                     "window. Refusing to return a magnetic with an empty "
                     "turnsDescription.";
                throw Refusal(RefusalReason::MkfProducedNoTurns, s.str());
            }
        }
    }

    return enriched;
}

std::optional<std::string> real_winding_layout_outside_window(const OpenMagnetics::Magnetic& enriched) {
    OpenMagnetics::Coil coil = enriched.get_coil();   // MKF's two verdicts are not const: asked of a copy
    const bool layoutFits = coil.are_sections_and_layers_fitting();
    const bool copperInside = coil.are_turns_inside_winding_window();
    if (layoutFits && copperInside) {
        // ABT #2893 (Alf, 2026-12-03: "Keep the ride, MKF says does not fit"): the turns stand inside the window, but the
        // ones that ride over a return may still be pushed into the core. A core whose legs MKF does not know, a toroid
        // (its rides are planned along its faces) and a closed core without a lead exit give no verdict here; the mesh
        // export measures the copper against the core itself.
        OpenMagnetics::Core core = enriched.get_core();
        if (core.get_lead_exit_refusal()) return std::nullopt;
        const auto ride = OpenMagnetics::judge_ride_over_core(coil);
        if (ride.verdict == OpenMagnetics::RideOverCoreVerdict::MEETS_CORE) return ride.reason;
        return std::nullopt;
    }
    if (!coil._lastFitFailure.empty()) return coil._lastFitFailure;
    return std::string(!copperInside ? "turns lie outside the winding window" : "sections or layers exceed the winding window") +
           " (MKF names no turn)";
}

OpenMagnetics::Magnetic magnetic_autocomplete_safe(const MAS::Magnetic& magnetic,
                                                   bool useRealWindingGeometry) {
    json j;
    to_json(j, magnetic);
    return magnetic_autocomplete_safe(j, useRealWindingGeometry);
}

bool is_shape_usable(const TopoDS_Shape& shape) {
    if (shape.IsNull()) return false;
    Bnd_Box bb;
    BRepBndLib::Add(shape, bb);
    return !bb.IsVoid();
}

TopoDS_Shape cut_bobbin(const TopoDS_Shape& bobbin, const std::vector<TopoDS_Shape>& piercing) {
    if (std::getenv("MVB_NO_BOBBIN_CUT")) return bobbin;
    if (bobbin.IsNull()) return bobbin;

    // Scale into mm for the cut so coordinate magnitudes are well above
    // OCCT's 1e-7 numerical tolerance floor, then scale back to meters.
    const double S = 1000.0;
    gp_Trsf up;   up.SetScale(gp_Pnt(0, 0, 0), S);
    gp_Trsf down; down.SetScale(gp_Pnt(0, 0, 0), 1.0 / S);

    // Pre-scale tools once; reuse for every per-solid cut.
    // ABT #2489: only the tools that pass THROUGH a bobbin solid are cut out of it (a pin, a shunt, a foil's axial
    // lead through the flange). What merely rests against the bobbin -- the core in its tube, the wound turns on it
    // -- takes nothing out of it, and is no longer handed to the kernel. It used to be, eight tools a cut, with
    // OCCT's glue option (BOPAlgo_GlueShift), and that bought nothing: glue does not compute the intersections of a
    // tool that enters (a wire sunk 0.2 mm into a plate left the plate untouched, 1.79 mm^3 of it in copper), so
    // over the 38 corpus designs its 266 cuts removed 0 mm^3 and only split the bobbins' faces along the contact
    // lines (3172 faces where 1874 were built). And a cut intersects its tools with each other: a real-winding
    // conductor is one tool of hundreds of solids lying against its neighbours along every turn, so on
    // efd20_95_flyback_saturates (17 conductors, 205 turns, the wire at its outer diameter, one core as the WASM
    // engine runs) the cut took 707 s of a 741 s drawing. Copper that does enter the bobbin other than through the
    // tools named here is not cut out of it, as it was not before.
    struct ScaledTool { TopoDS_Shape shape; Bnd_Box box; };
    std::vector<ScaledTool> scaledTools;
    scaledTools.reserve(piercing.size());
    for (const auto& tool : piercing) {
        if (tool.IsNull()) continue;
        TopoDS_Shape s = BRepBuilderAPI_Transform(tool, up).Shape();
        Bnd_Box tb;
        BRepBndLib::Add(s, tb);
        if (tb.IsVoid()) continue;
        scaledTools.push_back({s, tb});
    }
    if (scaledTools.empty()) return bobbin;

    // Iterate solids in the bobbin. BobbinBuilder returns a compound of
    // body + topFlange + bottomFlange (3 solids) when flanges are present.
    // Per-solid AABB prefiltering means flange cuts only see the few turns
    // whose AABB actually pokes into the flange volume — typically 0 for a
    // tall winding. Drops `Cut` tool count from O(N) total to O(few) per
    // solid and is the difference between a multi-second BOP on a NURBS
    // bobbin against 50 polygonal turns and a near-instant compound result.
    std::vector<TopoDS_Shape> solids;
    for (TopExp_Explorer exp(bobbin, TopAbs_SOLID); exp.More(); exp.Next()) {
        solids.push_back(exp.Current());
    }
    if (solids.empty()) {
        // Bobbin isn't decomposable into solids — fall back to original
        // single-shape cut.
        solids.push_back(bobbin);
    }

    TopoDS_Compound resultComp;
    BRep_Builder cbld;
    cbld.MakeCompound(resultComp);

    // Chunk size for the BOP cut. Feeding more than ~10 tools to a single
    // BRepAlgoAPI_Cut blows the WASM heap (OCCT internally builds a full
    // bbox-pair table and intermediate shapes). 80-turn bobbin cuts then
    // crash with `Aborted()` mid-Build. Iterate `current <- current ∖ batch`
    // in fixed-size batches so peak BOP memory stays bounded regardless of
    // total tool count. Native (non-WASM) builds also benefit (linear vs
    // ~quadratic-on-tools growth in OCCT's internal data structures).
    constexpr std::size_t BOP_TOOL_CHUNK = 8;

    std::size_t solidIndex = 0;
    for (const auto& solid : solids) {
        const std::size_t thisSolid = solidIndex++;
        TopoDS_Shape solidScaled = BRepBuilderAPI_Transform(solid, up).Shape();
        Bnd_Box solidBox;
        BRepBndLib::Add(solidScaled, solidBox);

        std::vector<TopoDS_Shape> relevant;
        relevant.reserve(scaledTools.size());
        for (const auto& st : scaledTools) {
            if (solidBox.IsOut(st.box)) continue;
            relevant.push_back(st.shape);
        }
        if (relevant.empty()) {
            cbld.Add(resultComp, solid);
            continue;
        }

        TopoDS_Shape current = solidScaled;
        bool ok = true;
        std::string why;
        for (std::size_t i = 0; i < relevant.size();) {
            TopTools_ListOfShape args, batchTools;
            args.Append(current);
            std::size_t end = i;
            while (end < relevant.size() && end - i < BOP_TOOL_CHUNK) {
                batchTools.Append(relevant[end]);
                ++end;
            }
            i = end;

            BRepAlgoAPI_Cut cutter;
            cutter.SetArguments(args);
            cutter.SetTools(batchTools);
            cutter.SetUseOBB(true);
            cutter.SetRunParallel(true);
            cutter.SetCheckInverted(false);
            cutter.SetNonDestructive(false);
            cutter.Build();
            if (!cutter.IsDone()) { why = "the cut did not finish"; ok = false; break; }
            TopoDS_Shape step = cutter.Shape();
            if (step.IsNull())   { why = "the cut returned no shape"; ok = false; break; }
            current = step;
        }
        if (!ok)
            throw BobbinCutFailure("cut_bobbin: bobbin solid " + std::to_string(thisSolid) + " of " + std::to_string(solids.size()) +
                                   " against " + std::to_string(relevant.size()) + " piercing part(s): " + why);

        // Validate the cut before accepting it. The winding sits AGAINST the bobbin -- the
        // wire's inner radius equals the column's outer radius and the turns fit between the
        // flanges -- so a correct cut removes at most thin tangent slivers, never a large
        // fraction of a solid. OCCT's boolean (especially on an analytic exact-cylinder flange,
        // and non-deterministically under the parallel path) can instead COLLAPSE a solid to a
        // degenerate/inverted sheet. Detect either failure by volume and THROW: the uncut solid
        // would overlap what pierces it (ABT #2236).
        GProp_GProps origProps;
        BRepGProp::VolumeProperties(solidScaled, origProps);
        const double origVol = std::abs(origProps.Mass());
        double resultVol = 0.0;
        bool inverted = false;
        for (TopExp_Explorer exp(current, TopAbs_SOLID); exp.More(); exp.Next()) {
            GProp_GProps props;
            BRepGProp::VolumeProperties(exp.Current(), props);
            if (props.Mass() < 0) inverted = true;
            resultVol += props.Mass();
        }
        if (inverted || resultVol < 0.5 * origVol)
            throw BobbinCutFailure("cut_bobbin: bobbin solid " + std::to_string(thisSolid) + " of " + std::to_string(solids.size()) +
                                   " against " + std::to_string(relevant.size()) + " piercing part(s): the cut left " +
                                   std::to_string(resultVol) + " mm3 of " + std::to_string(origVol) + " mm3" +
                                   (inverted ? ", with an inverted solid" : "") + " (a collapsed cut)");

        TopoDS_Shape downScaled = BRepBuilderAPI_Transform(current, down).Shape();
        cbld.Add(resultComp, downScaled);
    }

    return resultComp;
}

} // namespace mvb

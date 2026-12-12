// Slab cores DS / HS / RS (MKF CorePieceSlab, ABT #263, MKF f31bca46).
//
// MKF learned the slab families and the adviser started choosing them (FSBB's default design
// advises a gapped DS 14/08), but MVB++'s shape factory had no builder for them. buildCoreShapes
// skipped the unknown family, every piece of the core was dropped, and the WASM drawCore
// reported the empty list as "side='' filtered out all geometry".
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "mvb/MagneticBuilder.h"
#include "mvb/Utils.h"
#include "mvb/shapes/ShapeBuilder.h"
#include "MAS.hpp"
#include "constructive_models/Core.h"
#include <nlohmann/json.hpp>
#include <BRepBndLib.hxx>
#include <BRepGProp.hxx>
#include <Bnd_Box.hxx>
#include <GProp_GProps.hxx>
#include <cmath>
#include <fstream>
#include <numbers>
#include <string>

using json = nlohmann::json;

namespace {

json slab_shape(const std::string& name) {
    std::ifstream f(std::string(MAS_DATA_DIR) + "/core_shapes.ndjson");
    REQUIRE(f.is_open());
    std::string line;
    while (std::getline(f, line)) {
        if (line.empty()) continue;
        json j = json::parse(line, nullptr, false);
        if (!j.is_discarded() && j.value("name", "") == name) {
            mvb::patch_dimension_nominals(j);
            return j;
        }
    }
    FAIL("shape " << name << " is not in core_shapes.ndjson");
    return {};
}

double nominal(const json& shape, const char* letter) {
    const auto& d = shape.at("dimensions").at(letter);
    return d.is_number() ? d.get<double>() : d.at("nominal").get<double>();
}

// Area of the disc of radius r that survives the two flats at |y| = c.
double clipped_disc(double r, double c) {
    if (r <= c) return std::numbers::pi * r * r;
    return std::numbers::pi * r * r - 2.0 * (r * r * std::acos(c / r) - c * std::sqrt(r * r - c * c));
}

OpenMagnetics::Core gapped_core(const json& shape, const std::string& type = "two-piece set") {
    json coreJson;
    coreJson["functionalDescription"] = {
        {"name", "slab"}, {"type", type}, {"material", "N97"}, {"shape", shape},
        {"gapping", json::array({ json{{"length", 0.0001}, {"type", "subtractive"}} })},
        {"numberStacks", 1},
    };
    return OpenMagnetics::Core(coreJson);
}

} // namespace

TEST_CASE("DS and HS pieces are pot cores cut to the flats", "[shapes][slab]") {
    for (const std::string name : {"DS 14/08", "HS 14/08", "DS 26/16", "HS 26/16"}) {
        INFO(name);
        json j = slab_shape(name);
        auto shape = j.get<MAS::CoreShape>();
        // Exact circles, so the closed form below is the whole check.
        auto builder = mvb::shapes::createShapeBuilder(shape.get_family(), "", 0);
        REQUIRE(builder != nullptr);
        auto piece = builder->buildPiece(shape);
        REQUIRE_FALSE(piece.IsNull());

        const double a = nominal(j, "A"), b = nominal(j, "B"), c = nominal(j, "C");
        const double d = nominal(j, "D"), e = nominal(j, "E"), f = nominal(j, "F");
        const double h = j["dimensions"].contains("H") ? nominal(j, "H") : 0.0;

        // Envelope: width A, height B, depth C (MKF CorePieceSlab: set_width(A), set_depth(C)).
        Bnd_Box box;
        BRepBndLib::AddOptimal(piece, box, false, false);
        double x0, y0, z0, x1, y1, z1;
        box.Get(x0, y0, z0, x1, y1, z1);
        CHECK((x1 - x0) == Catch::Approx(a).epsilon(0.01));
        CHECK((y1 - y0) == Catch::Approx(b).epsilon(0.01));
        CHECK((z1 - z0) == Catch::Approx(c).epsilon(0.01));

        // Volume against the closed form.
        const double hc = c / 2.0;
        const double expected = b * clipped_disc(a / 2.0, hc)
                              - d * (clipped_disc(e / 2.0, hc) - std::numbers::pi * f * f / 4.0)
                              - b * std::numbers::pi * h * h / 4.0;
        GProp_GProps props;
        BRepGProp::VolumeProperties(piece, props);
        CHECK(props.Mass() == Catch::Approx(expected).epsilon(0.002));
    }
}

TEST_CASE("A gapped DS core as MKF lays it out draws both halves", "[shapes][slab]") {
    auto core = gapped_core(slab_shape("DS 14/08"));
    mvb::MagneticBuilder builder;
    auto pieces = builder.buildCoreNamed(core);
    REQUIRE(pieces.size() == 2);
    for (const auto& p : pieces) {
        GProp_GProps props;
        BRepGProp::VolumeProperties(p.shape, props);
        CHECK(props.Mass() > 0.0);
    }
}

// ABT #1443: RS is ONE slab half paired with ONE plain pot round. MKF places the slab on top and
// the round below (Core::create_geometrical_description top/bottom halves; Temperature.cpp books
// the cut plate on the top yoke and the round plate on the bottom yoke). Exact circles (0
// segments), so the closed forms below are the whole check.
TEST_CASE("An RS set draws the slab on top and the plain pot round below", "[shapes][slab][rs]") {
    for (const std::string name : {"RS 14/08", "RS 23/11", "RS 30/19"}) {
        INFO(name);
        json j = slab_shape(name);
        json coreJson;
        coreJson["functionalDescription"] = {
            {"name", "rs"}, {"type", "two-piece set"}, {"material", "N97"}, {"shape", j},
            {"gapping", json::array()}, {"numberStacks", 1},
        };
        OpenMagnetics::Core core(coreJson);
        mvb::MagneticBuilder builder;
        auto pieces = builder.buildCoreNamed(core, 0);
        REQUIRE(pieces.size() == 2);

        const double a = nominal(j, "A"), b = nominal(j, "B"), c = nominal(j, "C");
        const double d = nominal(j, "D"), e = nominal(j, "E"), f = nominal(j, "F");
        const double h = j["dimensions"].contains("H") ? nominal(j, "H") : 0.0;
        const double pi = std::numbers::pi;
        const double hc = c / 2.0;
        const double slabVolume = b * clipped_disc(a / 2.0, hc)
                                - d * (clipped_disc(e / 2.0, hc) - pi * f * f / 4.0)
                                - b * pi * h * h / 4.0;
        const double roundVolume = b * pi * a * a / 4.0
                                 - d * (pi * e * e / 4.0 - pi * f * f / 4.0)
                                 - b * pi * h * h / 4.0;

        int slabs = 0, rounds = 0;
        for (const auto& p : pieces) {
            Bnd_Box box;
            BRepBndLib::AddOptimal(p.shape, box, false, false);
            double x0, y0, z0, x1, y1, z1;
            box.Get(x0, y0, z0, x1, y1, z1);
            GProp_GProps props;
            BRepGProp::VolumeProperties(p.shape, props);
            CHECK((x1 - x0) == Catch::Approx(a).epsilon(0.01));
            CHECK((y1 - y0) == Catch::Approx(b).epsilon(0.01));
            const bool top = (y0 + y1) / 2.0 > 0.0;
            if (top) {
                ++slabs;
                CHECK((z1 - z0) == Catch::Approx(c).epsilon(0.01));     // cut to the flats
                CHECK(props.Mass() == Catch::Approx(slabVolume).epsilon(0.002));
            } else {
                ++rounds;
                CHECK((z1 - z0) == Catch::Approx(a).epsilon(0.01));     // full round
                CHECK(props.Mass() == Catch::Approx(roundVolume).epsilon(0.002));
            }
        }
        CHECK(slabs == 1);
        CHECK(rounds == 1);
    }
}

TEST_CASE("A gapped RS core as MKF lays it out draws both halves", "[shapes][slab][rs]") {
    auto core = gapped_core(slab_shape("RS 23/11"));
    mvb::MagneticBuilder builder;
    auto pieces = builder.buildCoreNamed(core);
    REQUIRE(pieces.size() == 2);
    for (const auto& p : pieces) {
        GProp_GProps props;
        BRepGProp::VolumeProperties(p.shape, props);
        CHECK(props.Mass() > 0.0);
    }
}

// ABT #347. UI is a U piece closed by a flat I plate. The piece is the U builder's (its wound leg H where the
// record carries it, ABT #2587); the plate has the piece's footprint, A wide from where the piece starts, C deep and
// B2 thick, standing on the leg tips.
TEST_CASE("A UI core is a U piece closed by a plate of the piece's footprint", "[shapes][ui][abt347]") {
    for (const std::string name : {"UI 93/76/16", "UI 126/91/20"}) {
        INFO(name);
        const json j = slab_shape(name);
        auto core = gapped_core(j, "piece and plate");
        json ungapped;
        ungapped["functionalDescription"] = {
            {"name", "ui"}, {"type", "piece and plate"}, {"material", "N97"}, {"shape", j},
            {"gapping", json::array()}, {"numberStacks", 1},
        };
        mvb::MagneticBuilder builder;
        const auto pieces = builder.buildCoreNamed(OpenMagnetics::Core(ungapped), 0);
        REQUIRE(pieces.size() == 2);
        const double a = nominal(j, "A"), b = nominal(j, "B"), b2 = nominal(j, "B2"), c = nominal(j, "C");
        double x0[2], x1[2], y0[2], y1[2], volume[2];
        for (int i = 0; i < 2; ++i) {
            Bnd_Box box;
            BRepBndLib::AddOptimal(pieces[i].shape, box, false, false);
            double z0, z1;
            box.Get(x0[i], y0[i], z0, x1[i], y1[i], z1);
            CHECK((z1 - z0) == Catch::Approx(c).margin(1e-9));
            GProp_GProps props;
            BRepGProp::VolumeProperties(pieces[i].shape, props);
            volume[i] = props.Mass();
        }
        const int plate = (y1[0] - y0[0]) < (y1[1] - y0[1]) ? 0 : 1, piece = 1 - plate;
        CHECK((y1[piece] - y0[piece]) == Catch::Approx(b).margin(1e-9));
        CHECK((y1[plate] - y0[plate]) == Catch::Approx(b2).margin(1e-9));
        CHECK((x1[piece] - x0[piece]) == Catch::Approx(a).margin(1e-9));
        // the plate covers the piece and stands on its leg tips
        CHECK(x0[plate] == Catch::Approx(x0[piece]).margin(1e-9));
        CHECK(x1[plate] == Catch::Approx(x1[piece]).margin(1e-9));
        CHECK(y0[plate] == Catch::Approx(y1[piece]).margin(1e-9));
        CHECK(volume[plate] == Catch::Approx(a * b2 * c).epsilon(1e-9));

        // ABT #2601 (MKF): the return leg stands where MKF's own lateral column is, on the +x side of the wound
        // leg. RED until MKF gives the UI piece the rotation a two-piece set's bottom half gets.
        OpenMagnetics::Core processed(ungapped);
        const auto columns = processed.get_columns();
        REQUIRE(columns.size() >= 2);
        const double lateralX = columns[1].get_coordinates()[0];
        CHECK(lateralX > 0.0);
        CHECK(x1[piece] > lateralX);
        CHECK(x0[piece] < 0.0);
        CHECK(x0[piece] > -lateralX);
    }
}

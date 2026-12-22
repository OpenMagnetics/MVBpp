// Mirrors MVB Python's test_builder.py::test_all_shapes_generated.
// Iterates over MAS/data/core_shapes.ndjson and verifies every shape
// (excluding ui/pqi/ut, same exclusions as MVB Python) builds a non-empty
// solid via the C++ shape factory.
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <catch2/catch_approx.hpp>
#include "mvb/MagneticBuilder.h"
#include "mvb/Utils.h"
#include "mvb/shapes/ShapeBuilder.h"
#include "MAS.hpp"
#include <BRepAlgoAPI_Common.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <GeomAbs_SurfaceType.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Face.hxx>
#include <gp_Cylinder.hxx>
#include <cmath>
#include <BRepBndLib.hxx>
#include <BRepClass3d_SolidClassifier.hxx>
#include <BRepGProp.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <Bnd_Box.hxx>
#include <GProp_GProps.hxx>
#include <gp_Pnt.hxx>
#include <fstream>
#include <map>
#include <numbers>
#include <optional>
#include <sstream>
#include <set>
#include <string>
#include <vector>
#include <nlohmann/json.hpp>

using json = nlohmann::json;

static const std::set<std::string> EXCLUDED_FAMILIES = {"ui", "pqi", "ut"};

#ifndef MAS_DATA_DIR
#define MAS_DATA_DIR "."
#endif

TEST_CASE("All MAS core shapes build a non-empty solid",
          "[shapes][all_shapes]") {
    std::ifstream f(std::string(MAS_DATA_DIR) + "/core_shapes.ndjson");
    REQUIRE(f.is_open());

    int total = 0, skipped = 0, failed = 0;
    std::vector<std::string> failures;

    std::string line;
    while (std::getline(f, line)) {
        if (line.empty()) continue;
        json j = json::parse(line, nullptr, false);
        if (j.is_discarded()) continue;

        std::string family = j.value("family", "");
        std::string name = j.value("name", "?");
        if (EXCLUDED_FAMILIES.count(family)) { ++skipped; continue; }

        // Patch null dim subfields (same as the step generator does)
        mvb::patch_dimension_nominals(j);

        MAS::CoreShape shape;
        try {
            shape = j.get<MAS::CoreShape>();
        } catch (const std::exception& e) {
            failures.push_back(name + " (parse: " + e.what() + ")");
            ++failed; ++total;
            continue;
        }

        auto subtype = shape.get_family_subtype().value_or("");
        auto builder = mvb::shapes::createShapeBuilder(shape.get_family(), subtype);
        if (!builder) {
            failures.push_back(name + " (no builder)");
            ++failed; ++total;
            continue;
        }

        TopoDS_Shape piece;
        try {
            piece = builder->buildPiece(shape);
        } catch (const std::exception& e) {
            failures.push_back(name + " (build: " + e.what() + ")");
            ++failed; ++total;
            continue;
        }

        if (piece.IsNull()) {
            failures.push_back(name + " (null)");
            ++failed; ++total;
            continue;
        }

        GProp_GProps props;
        BRepGProp::VolumeProperties(piece, props);
        if (props.Mass() <= 0.0) {
            failures.push_back(name + " (zero volume)");
            ++failed;
        }
        ++total;
    }

    std::cerr << "[all_shapes] total=" << total << " skipped=" << skipped
              << " failed=" << failed << "\n";
    for (const auto& f : failures) std::cerr << "  FAIL: " << f << "\n";

    REQUIRE(total > 800);          // sanity: should hit ~882-952 shapes
    REQUIRE(failures.empty());
}

// ABT #1126. "Non-empty solid" above is a weak test: RM 7LP passed it for years while
// rendering as a mangled polyhedron, because its MAS record had no C and ShapeRM defaulted
// c to 0, extruding the profile with zero half-depth. Two things pin the fix.
//
// First, the data. TDK's RM 7 LP (B65819P) and Ferroxcube's RM7/ILP publish the same core
// to every digit -- l/A 0.52 mm^-1, le 23.5 mm, Ae 45.3 mm^2, Amin 39.6 mm^2, Ve 1060 mm^3 --
// and differ only in the height tolerance. So the two pieces must come out the same size.
// With C absent, RM 7LP's volume was a small fraction of its twin's.
//
// Second, the code. A shape whose profile needs a dimension it has not got must say so
// rather than build something from zero.
TEST_CASE("RM 7LP is the same core as its twin, and a missing dimension is refused",
          "[shapes][abt1126]") {
    std::ifstream f(std::string(MAS_DATA_DIR) + "/core_shapes.ndjson");
    REQUIRE(f.is_open());

    auto volumeOf = [](json j) {
        mvb::patch_dimension_nominals(j);
        auto shape = j.get<MAS::CoreShape>();
        auto builder = mvb::shapes::createShapeBuilder(shape.get_family(),
                                                      shape.get_family_subtype().value_or(""));
        REQUIRE(builder != nullptr);
        auto piece = builder->buildPiece(shape);
        REQUIRE_FALSE(piece.IsNull());
        GProp_GProps props;
        BRepGProp::VolumeProperties(piece, props);
        return props.Mass();
    };

    json lowProfile, twin;
    std::string line;
    while (std::getline(f, line)) {
        if (line.empty()) continue;
        json j = json::parse(line, nullptr, false);
        if (j.is_discarded()) continue;
        if (j.value("name", "") == "RM 7LP") lowProfile = j;
        if (j.value("name", "") == "RM 7/ILP") twin = j;
    }
    REQUIRE_FALSE(lowProfile.is_null());
    REQUIRE_FALSE(twin.is_null());

    double lowProfileVolume = volumeOf(lowProfile);
    double twinVolume = volumeOf(twin);
    INFO("RM 7LP = " << lowProfileVolume * 1e9 << " mm3, RM 7/ILP = " << twinVolume * 1e9 << " mm3");
    // 5%: the two records differ only in D's upper tolerance, so the pieces are the same
    // size to well within this. The degenerate build was out by far more.
    CHECK(lowProfileVolume == Catch::Approx(twinVolume).epsilon(0.05));

    // Take C away again and the builder must refuse, naming what is missing.
    json crippled = lowProfile;
    crippled["dimensions"].erase("C");
    mvb::patch_dimension_nominals(crippled);
    auto shape = crippled.get<MAS::CoreShape>();
    auto builder = mvb::shapes::createShapeBuilder(shape.get_family(),
                                                  shape.get_family_subtype().value_or(""));
    REQUIRE(builder != nullptr);
    REQUIRE_THROWS_WITH(builder->buildPiece(shape),
                        Catch::Matchers::ContainsSubstring("RM 7LP")
                            && Catch::Matchers::ContainsSubstring("dimension C"));
}

// Mirrors MVB Python's test_get_families: every family in core_shapes.ndjson
// (except ui/pqi) must be routable via the factory.
TEST_CASE("All MAS families are supported by the factory",
          "[shapes][get_families]") {
    std::ifstream f(std::string(MAS_DATA_DIR) + "/core_shapes.ndjson");
    REQUIRE(f.is_open());

    std::set<std::string> families;
    std::string line;
    while (std::getline(f, line)) {
        if (line.empty()) continue;
        json j = json::parse(line, nullptr, false);
        if (j.is_discarded()) continue;
        families.insert(j.value("family", ""));
    }

    std::vector<std::string> unsupported;
    for (const auto& fam : families) {
        if (fam == "ui" || fam == "pqi") continue;  // MVB Python excludes these
        // Look up via a minimal CoreShape just to test factory routing
        json stub = {{"family", fam}, {"name", "stub"},
                     {"type", "standard"}, {"dimensions", json::object()}};
        MAS::CoreShape s;
        try { s = stub.get<MAS::CoreShape>(); }
        catch (...) { unsupported.push_back(fam + " (parse failed)"); continue; }
        auto b = mvb::shapes::createShapeBuilder(s.get_family(), "");
        if (!b) unsupported.push_back(fam);
    }

    std::cerr << "[get_families] families=" << families.size()
              << " unsupported=" << unsupported.size() << "\n";
    for (const auto& u : unsupported) std::cerr << "  UNSUPPORTED: " << u << "\n";

    REQUIRE(unsupported.empty());
}

// ABT #1143. The RM fix above was one builder; every other one still read an absent dimension
// as zero and built something from it: a PQ whose lateral legs took an angle made up from E and
// F when G was missing, an E core with no window when D was, a shielded drum drawn as a bare drum
// when its ring letters were. A piece built from a missing letter is a different part, drawn and
// meshed as if it were the real one. This table is the contract: per family, the letters its
// piece cannot be built without. Take any one of them away from any catalogue shape of the family
// and the builder must refuse, naming the shape and the letter.
//
// Letters that are NOT here are the features only some records have, read as "no such feature"
// when absent, the way MKF reads the same records: F2 (the centre column's own depth; E, EL),
// G (the slot of an ER / EQ / EP / EPX), K of an EP (MKF: F / 2), J and L of a PQ (MKF: F / 2 and
// F + (C - F) / 3, both or neither), H (a centre hole or bore: RM, PM, drum), A2 (a drum's second
// flange), and the UR letters its subtype does not use.
TEST_CASE("No shape builder reads an absent dimension as zero", "[shapes][abt1143]") {
    const std::map<std::string, std::vector<std::string>> requiredOf = {
        {"e", {"A", "B", "C", "D", "E", "F"}},
        {"ei", {"A", "B", "C", "D", "E", "F"}},
        {"planarE", {"A", "B", "C", "D", "E", "F"}},
        {"planarEL", {"A", "B", "C", "D", "E", "F"}},
        {"efd", {"A", "B", "C", "D", "E", "F", "F2", "K", "q"}},
        {"er", {"A", "B", "C", "D", "E", "F"}},
        {"etd", {"A", "B", "C", "D", "E", "F"}},
        {"eq", {"A", "B", "C", "D", "E", "F"}},
        {"eer", {"A", "B", "C", "D", "E", "F"}},
        {"planarER", {"A", "B", "C", "D", "E", "F"}},
        {"ec", {"A", "B", "C", "D", "E", "F", "T", "s"}},
        {"ep", {"A", "B", "C", "D", "E", "F"}},
        {"epx", {"A", "B", "C", "D", "E", "F", "K"}},
        {"epc", {"A", "B", "C", "D", "E", "F", "F2"}},
        {"lp", {"A", "B", "C", "D", "E", "F"}},
        {"p", {"A", "B", "D", "E", "F"}},
        {"pm", {"A", "B", "D", "E", "F", "G", "alpha"}},
        {"pq", {"A", "B", "C", "D", "E", "F", "G"}},
        {"pqi", {"A", "B", "C", "D", "E", "F", "G"}},
        {"rm", {"A", "B", "C", "D", "E", "F", "G", "J"}},
        {"t", {"A", "B", "C"}},
        {"u", {"A", "B", "C", "D", "E"}},
        {"c", {"A", "B", "C", "D", "E"}},
        {"ur", {"A", "B", "C", "D"}},
        {"ut", {"A", "B", "C", "D", "E", "F"}},
        {"drum", {"A", "B", "C", "D", "E", "F"}},
        {"drumRing", {"A", "B", "C", "D", "E", "F", "J", "K", "L"}},
        {"drumSemishielded", {"A", "B", "C", "D", "E", "F"}},
    };

    std::ifstream f(std::string(MAS_DATA_DIR) + "/core_shapes.ndjson");
    REQUIRE(f.is_open());

    size_t shapes = 0, refusals = 0;
    std::set<std::string> familiesSeen;
    std::vector<std::string> failures;
    std::string line;
    while (std::getline(f, line)) {
        if (line.empty()) continue;
        json record = json::parse(line, nullptr, false);
        if (record.is_discarded()) continue;
        const std::string family = record.value("family", "");
        const std::string name = record.value("name", "?");
        const auto required = requiredOf.find(family);
        if (required == requiredOf.end()) continue;
        familiesSeen.insert(family);
        ++shapes;
        for (const auto& letter : required->second) {
            if (!record["dimensions"].contains(letter)) {
                failures.push_back(name + ": the catalogue record itself has no " + letter);
                continue;
            }
            json crippled = record;
            crippled["dimensions"].erase(letter);
            mvb::patch_dimension_nominals(crippled);
            const auto shape = crippled.get<MAS::CoreShape>();
            auto builder = mvb::shapes::createShapeBuilder(shape.get_family(), shape.get_family_subtype().value_or(""));
            if (!builder) {
                failures.push_back(name + ": no builder");
                break;
            }
            try {
                builder->buildPiece(shape);
                failures.push_back(name + " without " + letter + ": built anyway");
            } catch (const std::exception& e) {
                const std::string what = e.what();
                if (what.find(name) == std::string::npos || what.find("dimension " + letter) == std::string::npos) {
                    failures.push_back(name + " without " + letter + ": refused, but the message names neither: " + what);
                }
                ++refusals;
            }
        }
    }
    std::cerr << "[abt1143] " << shapes << " shapes of " << familiesSeen.size() << " families, " << refusals
              << " refusals, " << failures.size() << " failures\n";
    for (size_t i = 0; i < failures.size() && i < 40; ++i) std::cerr << "  FAIL: " << failures[i] << "\n";
    CHECK(failures.empty());
    // Every family of the table is in the catalogue, and the walk was not empty.
    CHECK(familiesSeen.size() == requiredOf.size());
    CHECK(shapes > 2000);
    CHECK(refusals > 8000);
}

namespace {

json catalogue_shape(const std::string& wanted) {
    std::ifstream f(std::string(MAS_DATA_DIR) + "/core_shapes.ndjson");
    REQUIRE(f.is_open());
    std::string line;
    while (std::getline(f, line)) {
        if (line.empty()) continue;
        json record = json::parse(line, nullptr, false);
        if (!record.is_discarded() && record.value("name", "") == wanted) return record;
    }
    FAIL("no catalogue shape named " << wanted);
    return json();
}

TopoDS_Shape piece_of(json record, int corePolygonSegments = 0) {
    mvb::patch_dimension_nominals(record);
    const auto shape = record.get<MAS::CoreShape>();
    auto builder = mvb::shapes::createShapeBuilder(shape.get_family(), shape.get_family_subtype().value_or(""), corePolygonSegments);
    REQUIRE(builder != nullptr);
    return builder->buildPiece(shape);
}

// The record's dimensions as the builders read them.
std::map<std::string, double> dimensions_of(json record) {
    mvb::patch_dimension_nominals(record);
    const auto dimensions = record.get<MAS::CoreShape>().get_dimensions();
    REQUIRE(dimensions.has_value());
    return mvb::flatten_dimensions(*dimensions);
}

double volume_of(const TopoDS_Shape& shape) {
    GProp_GProps props;
    BRepGProp::VolumeProperties(shape, props);
    return props.Mass();
}

}  // namespace

// The features that only some records carry are features: taking one away removes that feature
// and nothing else, and where MKF fills an absent letter by rule the piece is drawn with MKF's value.
TEST_CASE("A feature dimension is a feature, and MKF's rule fills what MKF fills", "[shapes][abt1143]") {
    SECTION("an RM's centre hole H") {
        const json withHole = catalogue_shape("RM 4");
        REQUIRE(withHole["dimensions"].contains("H"));
        json solid = withHole;
        solid["dimensions"].erase("H");
        const double b = dimensions_of(withHole).at("B");
        const double h = dimensions_of(withHole).at("H");
        const double hole = std::numbers::pi * h * h / 4.0 * b;
        CHECK(volume_of(piece_of(solid)) - volume_of(piece_of(withHole)) == Catch::Approx(hole).epsilon(1e-6));
    }
    SECTION("a PQ's lateral flank J and L") {
        // PQ 32/20 carries neither. MKF then takes J = F / 2 and L = F + (C - F) / 3; the same
        // record with those two written out is the same piece.
        const json plain = catalogue_shape("PQ 32/20");
        REQUIRE_FALSE(plain["dimensions"].contains("J"));
        REQUIRE_FALSE(plain["dimensions"].contains("L"));
        const auto dims = dimensions_of(plain);
        json written = plain;
        written["dimensions"]["J"] = {{"nominal", dims.at("F") / 2.0}};
        written["dimensions"]["L"] = {{"nominal", dims.at("F") + (dims.at("C") - dims.at("F")) / 3.0}};
        CHECK(volume_of(piece_of(written)) == Catch::Approx(volume_of(piece_of(plain))).epsilon(1e-9));
        // One of the two without the other is no flank at all.
        json half = plain;
        half["dimensions"]["J"] = {{"nominal", dims.at("F") / 2.0}};
        CHECK_THROWS_WITH(piece_of(half), Catch::Matchers::ContainsSubstring("PQ 32/20") && Catch::Matchers::ContainsSubstring("J and L"));
    }
}

// ABT #2586. EPC went through the EP pot builder, whose K (the post's place in the depth of the
// pot) no EPC record carries; read as zero it put the whole A x C profile on one side of the
// column axis and cut the EP's round window on its edge: EPC 25 came out with a half-disc pole of
// radius F / 2 at z = -5.75 .. 0 mm and a core spanning z = -8 .. 0. MKF models, and winds around,
// a stadium pole F x F2 centred on the axis of an E-like core (CorePieceEpc), so the bobbin and
// half of every turn lay outside the drawn core.
TEST_CASE("An EPC core is an E with a stadium pole centred on its axis", "[shapes][abt2586]") {
    size_t checked = 0;
    for (const std::string name : {"EPC 13", "EPC 17", "EPC 25", "EPC 30"}) {
        INFO(name);
        const json record = catalogue_shape(name);
        const auto dims = dimensions_of(record);
        const double a = dims.at("A"), b = dims.at("B"), c = dims.at("C"), d = dims.at("D"), e = dims.at("E"), f = dims.at("F"),
                     f2 = dims.at("F2");
        const TopoDS_Shape piece = piece_of(record);   // exact curves

        // Where it stands: A wide about the axis, B high below the mating plane y = 0, C deep about the axis.
        Bnd_Box box;
        BRepBndLib::AddOptimal(piece, box, /*useTriangulation=*/false, /*useShapeTolerance=*/false);
        double x0, y0, z0, x1, y1, z1;
        box.Get(x0, y0, z0, x1, y1, z1);
        const double micron = 1e-6;
        CHECK(x0 == Catch::Approx(-a / 2).margin(micron));
        CHECK(x1 == Catch::Approx(a / 2).margin(micron));
        CHECK(y0 == Catch::Approx(-b).margin(micron));
        CHECK(y1 == Catch::Approx(0.0).margin(micron));
        CHECK(z0 == Catch::Approx(-c / 2).margin(micron));
        CHECK(z1 == Catch::Approx(c / 2).margin(micron));

        // What a cut through the window shows: the two outer legs, (A - E) / 2 wide and C deep, and
        // the pole, a stadium F x F2 (MKF's column area: F F2 - (4 - pi) / 4 F2^2).
        const double slab = d / 10;
        const TopoDS_Shape cutter = BRepPrimAPI_MakeBox(gp_Pnt(-a, -d / 2 - slab / 2, -c), 2 * a, slab, 2 * c).Shape();
        BRepAlgoAPI_Common section(piece, cutter);
        REQUIRE(section.IsDone());
        const double stadium = f * f2 - (4 - std::numbers::pi) / 4 * f2 * f2;
        INFO("section " << volume_of(section.Shape()) / slab * 1e6 << " mm2, legs " << (a - e) * c * 1e6 << " mm2, stadium "
                        << stadium * 1e6 << " mm2");
        CHECK(volume_of(section.Shape()) / slab == Catch::Approx((a - e) * c + stadium).epsilon(1e-6));

        // The pole alone, about the axis: nothing of it beyond F / 2 along the width or F2 / 2 along the depth.
        const TopoDS_Shape poleRoom = BRepPrimAPI_MakeBox(gp_Pnt(-f / 2, -d / 2 - slab / 2, -f2 / 2), f, slab, f2).Shape();
        BRepAlgoAPI_Common pole(piece, poleRoom);
        REQUIRE(pole.IsDone());
        CHECK(volume_of(pole.Shape()) / slab == Catch::Approx(stadium).epsilon(1e-6));
        ++checked;
    }
    CHECK(checked == 4);
}

// ABT #2587. The U builder sized both legs (A - E) / 2 and never read H, the leg width MKF sizes
// the bobbin and the turns around. The two differ where a catalogue stores the window E as a
// reference value or a minimum: U 25/16/12 (Magnetics 0P42530UC) has a leg of 6.45 mm and a
// window of 12.7 mm "Ref.", so (A - E) / 2 drew the pre-2005 leg of 6.35 mm. With H both legs
// are H wide, the wound one about x = 0, and the window between them is what they leave of A, A - 2 H (MKF since
// ABT #2591; until then MVB++ drew the return leg as A - E - H).
TEST_CASE("A U core's wound leg is H when the record carries it", "[shapes][abt2587]") {
    const double micron = 1e-6;
    // A cut through the window: the wound leg stands on x = 0, the return leg on one side of it.
    struct Section { double woundHalf; double farEdge; double woundArea; double windowArea; double returnArea; };
    const auto cut = [&](const json& record, double wound, double window) {
        const auto dims = dimensions_of(record);
        const double a = dims.at("A"), c = dims.at("C"), d = dims.at("D");
        const TopoDS_Shape piece = piece_of(record);
        const double slab = d / 10;
        const auto band = [&](double x0, double x1) {
            const TopoDS_Shape room =
                BRepPrimAPI_MakeBox(gp_Pnt(std::min(x0, x1), -d / 2 - slab / 2, -c), std::abs(x1 - x0), slab, 2 * c).Shape();
            BRepAlgoAPI_Common common(piece, room);
            REQUIRE(common.IsDone());
            return common.Shape();
        };
        const TopoDS_Shape all = band(-2 * a, 2 * a);
        Bnd_Box box;
        BRepBndLib::AddOptimal(all, box, /*useTriangulation=*/false, /*useShapeTolerance=*/false);
        double x0, y0, z0, x1, y1, z1;
        box.Get(x0, y0, z0, x1, y1, z1);
        const double side = std::abs(x0) > std::abs(x1) ? -1.0 : 1.0;   // where the return leg is
        Section s;
        s.woundHalf = std::min(std::abs(x0), std::abs(x1));
        s.farEdge = std::max(std::abs(x0), std::abs(x1));
        s.woundArea = volume_of(band(-wound / 2, wound / 2)) / slab;
        s.windowArea = volume_of(band(side * (wound / 2 + micron), side * (wound / 2 + window - micron))) / slab;
        s.returnArea = volume_of(band(side * (wound / 2 + window), side * 2 * a)) / slab;
        return s;
    };

    size_t withH = 0;
    for (const std::string name : {"U 25/16/12", "U 22/21/6", "U 11/4/6", "U 93/76/32"}) {
        INFO(name);
        const json record = catalogue_shape(name);
        REQUIRE(record["dimensions"].contains("H"));
        const auto dims = dimensions_of(record);
        const double a = dims.at("A"), c = dims.at("C"), h = dims.at("H");
        const Section s = cut(record, h, a - 2 * h);
        CHECK(s.woundHalf == Catch::Approx(h / 2).margin(micron));
        CHECK(s.farEdge == Catch::Approx(a - h / 2).margin(micron));          // the outer width is A
        CHECK(s.woundArea == Catch::Approx(h * c).epsilon(1e-6));
        CHECK(s.windowArea == Catch::Approx(0.0).margin(1e-12));              // nothing in MKF's window, A - 2 H wide
        CHECK(s.returnArea == Catch::Approx(h * c).epsilon(1e-6));            // the return leg is H wide too
        ++withH;
    }
    CHECK(withH == 4);

    SECTION("the leg the letters disagree on") {
        // U 25/16/12: H 6.45 mm against (A - E) / 2 = 6.35 mm.
        const auto dims = dimensions_of(catalogue_shape("U 25/16/12"));
        CHECK(std::abs(dims.at("H") - (dims.at("A") - dims.at("E")) / 2) > 50 * micron);
    }
    SECTION("without H both legs are (A - E) / 2") {
        json record = catalogue_shape("U 25/16/12");
        record["dimensions"].erase("H");
        const auto dims = dimensions_of(record);
        const double a = dims.at("A"), c = dims.at("C"), e = dims.at("E");
        const Section s = cut(record, (a - e) / 2, e);
        CHECK(s.woundHalf == Catch::Approx((a - e) / 4).margin(micron));
        CHECK(s.woundArea == Catch::Approx((a - e) / 2 * c).epsilon(1e-6));
        CHECK(s.returnArea == Catch::Approx((a - e) / 2 * c).epsilon(1e-6));
    }
    SECTION("an H that leaves no window is refused") {
        json record = catalogue_shape("U 25/16/12");
        const auto dims = dimensions_of(record);
        record["dimensions"]["H"] = {{"nominal", dims.at("A") / 2}};
        CHECK_THROWS_AS(piece_of(record), std::runtime_error);
    }
}

// ABT #2737. ShapeBuilder::facetsRoundColumn() tells the bobbin whether the round column it sits on is an
// exact cylinder (the bore becomes that same cylinder) or an inscribed polygon (the bore stays a polygon
// circumscribed about it). A wrong answer is the EP 17 failure again, or its reverse (an exact bore touching
// a polygon column at every vertex), so each family's answer is checked against the piece it draws: a
// faceted family has no cylindrical face of the column's radius, an exact one has.
TEST_CASE("Each family says whether it draws its round column faceted, and the piece agrees",
          "[shapes][bobbin][abt2737]") {
    struct Case { const char* shape; const char* radiusLetter; };   // the letter whose half is the column radius
    const Case cases[] = {
        {"EP 17", "F"}, {"PM 87/70", "F"}, {"RM 10", "F"},                        // exact posts
        {"ETD 24/15/9", "F"}, {"ER 26/11/8", "F"}, {"P 18/11", "F"}, {"PQ 32/20", "F"},
        {"EPC 25", "F2"},                                                        // the stadium pole's end arcs
    };
    for (const auto& c : cases) {
        const json record = catalogue_shape(c.shape);
        json patched = record;
        mvb::patch_dimension_nominals(patched);
        const auto shape = patched.get<MAS::CoreShape>();
        auto builder = mvb::shapes::createShapeBuilder(shape.get_family(), shape.get_family_subtype().value_or(""), 12);
        REQUIRE(builder != nullptr);
        const double radius = dimensions_of(record).at(c.radiusLetter) / 2.0;
        const TopoDS_Shape piece = builder->buildPiece(shape);
        bool exactFace = false;
        for (TopExp_Explorer e(piece, TopAbs_FACE); e.More(); e.Next()) {
            BRepAdaptor_Surface s(TopoDS::Face(e.Current()));
            if (s.GetType() == GeomAbs_Cylinder && std::fabs(s.Cylinder().Radius() - radius) < 1e-9) exactFace = true;
        }
        INFO(c.shape << ": column radius " << radius * 1e3 << " mm, exact cylinder face " << exactFace
                     << ", facetsRoundColumn " << builder->facetsRoundColumn());
        CHECK(builder->facetsRoundColumn() == !exactFace);
    }
}

namespace {

// The catalogue record as the typed shape the builders take.
MAS::CoreShape shape_of(json record) {
    mvb::patch_dimension_nominals(record);
    return record.get<MAS::CoreShape>();
}

bool is_core(const TopoDS_Shape& piece, double x, double y, double z) {
    BRepClass3d_SolidClassifier classifier(piece, gp_Pnt(x, y, z), 1e-9);
    return classifier.State() == TopAbs_IN;
}

}  // namespace

// ABT #2700. A pot core was drawn as a closed cup: no wire slot, no notch, no centre hole. No winding could leave it,
// and the FEM got a solid post where the part has a hole. P 22/13 (subtype 2: A 21.6, B 6.7, C 14.9, D 4.7, E 18.2,
// F 9.25, G 3.7, H 4.55 mm) has all three openings; the piece stands with its column on y, mating face at y = 0, back
// plate below, slots on the x axis.
TEST_CASE("A pot core has its wire slots, its notches and its centre hole", "[shapes][abt2700]") {
    const MAS::CoreShape shape = shape_of(catalogue_shape("P 22/13"));
    REQUIRE(shape.get_family_subtype().value_or("") == "2");
    const auto dims = mvb::flatten_dimensions(*shape.get_dimensions());
    const double a = dims.at("A") / 2, b = dims.at("B"), c = dims.at("C") / 2, d = dims.at("D"), e = dims.at("E") / 2,
                 f = dims.at("F") / 2, h = dims.at("H") / 2;
    const auto builder = mvb::shapes::createShapeBuilder(shape.get_family(), *shape.get_family_subtype());
    REQUIRE(builder);
    const TopoDS_Shape piece = builder->buildPiece(shape);
    REQUIRE_FALSE(piece.IsNull());
    const double yWindow = -d / 2, yPlate = -b + (b - d) / 2;   // half-way up the window, half-way through the back plate
    const double rSkirt = (e + a) / 2, rPost = (h + f) / 2;

    SECTION("the skirt is open at the two slots and whole a quarter turn from them") {
        CHECK_FALSE(is_core(piece, rSkirt, yWindow, 0));
        CHECK_FALSE(is_core(piece, -rSkirt, yWindow, 0));
        CHECK(is_core(piece, 0, yWindow, rSkirt));
        CHECK(is_core(piece, 0, yWindow, -rSkirt));
    }
    SECTION("the post has its hole, through the back plate too") {
        CHECK_FALSE(is_core(piece, 0, yWindow, 0));
        CHECK_FALSE(is_core(piece, 0, yPlate, 0));
        CHECK(is_core(piece, rPost, yWindow, 0));
        CHECK(is_core(piece, 0, yWindow, rPost));
    }
    SECTION("the back plate is notched from C/2 outwards at the slots, and whole a quarter turn from them") {
        CHECK(is_core(piece, (f + c) / 2, yPlate, 0));
        CHECK_FALSE(is_core(piece, (c + a) / 2, yPlate, 0));
        CHECK_FALSE(is_core(piece, -(c + a) / 2, yPlate, 0));
        CHECK(is_core(piece, 0, yPlate, (c + a) / 2));
    }
}

// A subtype-2 pot core whose record has no notch distance C (12 of the 34 in the catalogue) gets its slot and no
// notch: nothing in the record says how deep one would be (Alf, 2026-12-01: "Slot only").
TEST_CASE("A pot core without a notch distance keeps its back plate whole", "[shapes][abt2700]") {
    const json record = catalogue_shape("P 41/25");
    REQUIRE(record.value("familySubtype", "") == "2");
    REQUIRE_FALSE(record.at("dimensions").contains("C"));
    const auto dims = dimensions_of(record);
    const double a = dims.at("A") / 2, b = dims.at("B"), d = dims.at("D"), e = dims.at("E") / 2;
    const TopoDS_Shape piece = piece_of(record);
    const double rSkirt = (e + a) / 2;
    CHECK_FALSE(is_core(piece, rSkirt, -d / 2, 0));           // the slot, over the window's height
    CHECK_FALSE(is_core(piece, -rSkirt, -d / 2, 0));
    CHECK(is_core(piece, rSkirt, -b + (b - d) / 2, 0));       // the back plate under it
    CHECK(is_core(piece, -rSkirt, -b + (b - d) / 2, 0));
}

// ABT #2702. An assembled core built its pieces with an empty subtype, so a PM piece of subtype 1 (PM 50/39) got
// subtype 2's openings: the assembly's half was not the piece the record describes. Since ABT #3617 (Alf, 2026-12-22)
// both PM subtypes cut the same openings, so the two pieces no longer differ; what is guarded is that the subtype the
// assembly hands the piece builder is the record's own (shapes::pieceSubtypeOf, which every record path uses), and
// that the assembled half is the piece built from the record.
TEST_CASE("A PM core of subtype 1 is assembled from subtype 1 pieces", "[shapes][abt2702]") {
    const MAS::CoreShape shape = shape_of(catalogue_shape("PM 50/39"));
    REQUIRE(shape.get_family_subtype().value_or("") == "1");
    CHECK(mvb::shapes::pieceSubtypeOf(shape) == "1");
    const double asRecord = volume_of(mvb::shapes::createShapeBuilder(shape.get_family(), "1")->buildPiece(shape));

    MAS::CoreGeometricalDescriptionElement half;
    half.set_type(MAS::CoreGeometricalDescriptionElementType::HALF_SET);
    half.set_coordinates({0.0, 0.0, 0.0});
    half.set_rotation(std::optional<std::vector<double>>(std::vector<double>{0.0, 0.0, 0.0}));
    half.set_shape(std::optional<MAS::CoreShapeDataOrNameUnion>(shape));
    MAS::MagneticCore core;
    core.set_geometrical_description(std::optional<std::vector<MAS::CoreGeometricalDescriptionElement>>(
        std::vector<MAS::CoreGeometricalDescriptionElement>{half}));
    mvb::MagneticBuilder builder;
    const auto pieces = builder.buildCoreNamed(core);
    REQUIRE(pieces.size() == 1);
    CHECK(volume_of(pieces[0].shape) == Catch::Approx(asRecord).epsilon(1e-9));
}

// ABT #3617 (Alf, 2026-12-22, "alpha + G"). A PM core's wire openings are wedges of angle alpha whose straight width at
// the outer wall's inner diameter E is G (Ferroxcube's D2: PM 50/39 23.4 mm min, PM 87/70 41.0 +- 1.5 mm; MKF's leg area
// uses the same chord). They were drawn from C/2 (subtype 2: from the post's edge to a 1.5 A/2 cutting tool) and missed
// it: 19.7 mm on PM 50/39, 43.6 mm on PM 87/70. Walked around the wall at mid-height, just outside the bore and a quarter
// of the wall further out, the piece is open over two arcs exactly as wide as the chord G and the angle alpha make them.
TEST_CASE("A PM core's wire openings are G wide at the bore, at the angle alpha", "[shapes][abt3617]") {
    for (const std::string name : {"PM 50/39", "PM 87/70"}) {
        DYNAMIC_SECTION(name) {
            const json record = catalogue_shape(name);
            const auto dims = dimensions_of(record);
            const double a = dims.at("A") / 2, b = dims.at("B"), e = dims.at("E") / 2, g = dims.at("G") / 2;
            const double tanHalf = std::tan(dims.at("alpha") / 2 * std::numbers::pi / 180);
            const double yApex = std::sqrt(e * e - g * g) - g / tanHalf;
            const TopoDS_Shape piece = piece_of(record);
            for (const double r : {e + 1e-3 * (a - e), e + 0.25 * (a - e)}) {
                // The edge x = (y - yApex) tan(alpha/2) meets the circle of radius r at phi off the wedge's axis:
                // r sin(phi) = (r cos(phi) - yApex) tan(alpha/2).
                double lo = 0, hi = std::numbers::pi / 2;
                for (int i = 0; i < 200; ++i) {
                    const double phi = (lo + hi) / 2;
                    (r * std::sin(phi) < (r * std::cos(phi) - yApex) * tanHalf ? lo : hi) = phi;
                }
                if (r < e + 0.1 * (a - e)) {
                    CHECK(r * std::sin(lo) == Catch::Approx(g * r / e).epsilon(1e-3));   // the chord G at the bore
                }
                // The piece's plan is (x, z) about its axis y (as the pot core tests above read it); count where it is open.
                const int samples = 1440;
                int open = 0;
                for (int k = 0; k < samples; ++k) {
                    const double t = 2 * std::numbers::pi * k / samples;
                    open += is_core(piece, r * std::cos(t), -b / 2, r * std::sin(t)) ? 0 : 1;
                }
                CHECK(open == Catch::Approx(samples * 2 * (2 * lo) / (2 * std::numbers::pi)).margin(4));
            }
        }
    }
}

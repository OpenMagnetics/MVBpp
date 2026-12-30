// The overlap audit of a STEP's solids (mvb::cad::audit_overlaps).
#include <catch2/catch_test_macros.hpp>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepBndLib.hxx>
#include <BRepGProp.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <GProp_GProps.hxx>
#include <gp_Ax2.hxx>
#include "mvb/mesh/StepAudit.h"

namespace {
mvb::cad::AuditPart partOf(const TopoDS_Shape& shape, const std::string& name) {
    mvb::cad::AuditPart part;
    part.shape = shape;
    part.name = part.body = name;
    BRepBndLib::Add(shape, part.box);
    GProp_GProps props;
    BRepGProp::VolumeProperties(shape, props);
    part.volume = props.Mass();
    return part;
}
TopoDS_Shape ring(double inner, double outer, double bottom, double height) {
    const gp_Ax2 at(gp_Pnt(0, 0, bottom), gp_Dir(0, 0, 1));
    return BRepAlgoAPI_Cut(BRepPrimAPI_MakeCylinder(at, outer, height).Shape(), BRepPrimAPI_MakeCylinder(at, inner, height).Shape()).Shape();
}
}  // namespace

// ABT #3797: the shared volume of a turn and the column it is sunk into all round is a ring, whose centroid lies on the axis,
// outside the turn; the audit took that for a kernel artefact and said NO OVERLAPS.
TEST_CASE("A turn sunk into its column all round is an overlap, a turn clear of it is not (ABT #3797)", "[audit][abt3797]") {
    const TopoDS_Shape column = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0, 0, -5), gp_Dir(0, 0, 1)), 5.0, 10.0).Shape();
    std::vector<mvb::cad::AuditPart> sunk{partOf(column, "E 20 core_0"), partOf(ring(4.9, 5.3, -0.2, 0.4), "Primary parallel 0")};
    CHECK(mvb::cad::audit_overlaps(sunk) == 1);
    std::vector<mvb::cad::AuditPart> clear{partOf(column, "E 20 core_0"), partOf(ring(5.1, 5.5, -0.2, 0.4), "Primary parallel 0")};
    CHECK(mvb::cad::audit_overlaps(clear) == 0);
}

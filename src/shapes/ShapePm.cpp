#include "mvb/shapes/ShapePm.h"
#include "mvb/Utils.h"
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>
#include <gp_Trsf.hxx>
#include <gp_Ax1.hxx>
#include <cmath>
#include <numbers>

namespace mvb {
namespace shapes {

// Cuts two wedge openings on ±Y (ABT #3617: angle alpha, width G at the bore), fuses the central F-radius column, optionally cuts the central H
// hole, then translates so the bottom is at Z = -B (matching ShapeP).
TopoDS_Shape ShapePm::applyExtras(const std::map<std::string, double>& dims,
                                  const TopoDS_Shape& piece) const {
    const double a = required(dims, "A") / 2.0;
    const double b = required(dims, "B");
    const double f = required(dims, "F") / 2.0;
    // H is the centre hole; a record without it has a solid post.
    const double h = featureDimension(dims, "H").value_or(0.0) / 2.0;
    // The opening angle of the two wedges, in degrees: every PM record carries it.
    const double alpha = required(dims, "alpha");
    if (!(alpha > 0.0 && alpha < 180.0)) {
        throw std::runtime_error("shape '" + m_shapeName + "' has a wedge angle alpha of " + std::to_string(alpha) + " degrees; it must be between 0 and 180");
    }
    const double tanHalfAlpha = std::tan((alpha / 2.0) * std::numbers::pi / 180.0);

    // ABT #3617 (Alf, 2026-12-22, "alpha + G"): each wire opening is the wedge of angle alpha whose straight width at the
    // outer wall's inner diameter E is G -- Ferroxcube's D2, the opening's width measured across at the bore (PM 50/39:
    // 23.4 mm min; PM 87/70: 41.0 +- 1.5 mm), and the chord MKF's CorePiecePm::get_lateral_leg_area uses, asin(G/E). Its
    // edges meet the bore at (+-G/2, yBore); its apex lies on the axis at yBore - (G/2) / tan(alpha/2), inside the centre
    // post, which is fused back below, so the V runs into the post as on the manufacturers' drawings. Both subtypes are
    // drawn so. The wedge was drawn from C/2 before (and, for subtype 2, from the post's edge to a cutting tool 1.5 A/2
    // long), which missed G at the bore: 19.7 mm on PM 50/39, 43.6 mm on PM 87/70.
    const double e = required(dims, "E") / 2.0;
    const double g = required(dims, "G") / 2.0;
    if (!(g < e)) {
        throw std::runtime_error("shape '" + m_shapeName + "' has a wire opening G of " + std::to_string(2 * g) +
                                 " m, not narrower than the bore E of " + std::to_string(2 * e) + " m it is measured at");
    }
    const double yBore = std::sqrt(e * e - g * g);
    const double yApex = yBore - g / tanHalfAlpha;
    if (!(yApex < f)) {
        throw std::runtime_error("shape '" + m_shapeName + "': the wire opening of angle alpha and width G at the bore has its "
                                 "apex outside the centre post, which the record's drawing does not describe");
    }
    // The wedge runs out past the outer radius A/2, where nothing is left to cut: its far end is twice A/2 out.
    const double yFar = 2.0 * a;
    const double halfFar = (yFar - yApex) * tanHalfAlpha;

    // Build wedge profile in XY, extrude by B in +Z.
    auto makeWedge = [&]() {
        BRepBuilderAPI_MakePolygon poly;
        poly.Add(gp_Pnt(0.0, yApex, 0.0));
        poly.Add(gp_Pnt(halfFar, yFar, 0.0));
        poly.Add(gp_Pnt(-halfFar, yFar, 0.0));
        poly.Close();
        BRepBuilderAPI_MakeFace face(poly.Wire());
        return BRepPrimAPI_MakePrism(face.Face(), gp_Vec(0, 0, b)).Shape();
    };

    TopoDS_Shape topWedge = makeWedge();
    TopoDS_Shape result = piece;
    result = done(mm::cut(result, topWedge), "cutting the first wedge opening");

    // Bottom wedge: the first turned 180 deg about Z.
    TopoDS_Shape bottomWedge = makeWedge();
    {
        gp_Trsf rot;
        rot.SetRotation(gp_Ax1(gp_Pnt(0,0,0), gp_Dir(0,0,1)), std::numbers::pi);
        bottomWedge = BRepBuilderAPI_Transform(bottomWedge, rot).Shape();
    }
    result = done(mm::cut(result, bottomWedge), "cutting the second wedge opening");

    // Add central column at full height B
    {
        TopoDS_Shape column = BRepPrimAPI_MakeCylinder(f, b).Shape();
        result = done(mm::fuse(result, column), "adding the centre post");
    }

    // Optional central hole H
    if (h > 0.0) {
        TopoDS_Shape hole = BRepPrimAPI_MakeCylinder(h, b).Shape();
        result = done(mm::cut(result, hole), "drilling the centre hole");
    }

    return translate_shape(result, 0.0, 0.0, -b);
}

} // namespace shapes
} // namespace mvb

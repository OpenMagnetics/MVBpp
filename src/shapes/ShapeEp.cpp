#include <numbers>
#include <cmath>
#include <Bnd_Box.hxx>
#include <BRepBndLib.hxx>
#include <stdexcept>
#include "mvb/shapes/ShapeEp.h"
#include "mvb/Utils.h"
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <gp_Pnt.hxx>

namespace mvb {
namespace shapes {

// EP cores: asymmetric profile (height C, top portion C-K, bottom K),
// circular winding window on top half + rectangular cut-out on bottom +
// optional G-slot above the central column. Mirrors MVB.js EPShape.
TopoDS_Face ShapeEp::buildProfile(const std::map<std::string, double>& dims) const {
    const double a = required(dims, "A") / 2.0;
    const double c = required(dims, "C");
    // K places the post in the depth of the pot. A record without it has the post half its own
    // diameter from the open face: MKF's rule for the same records (CorePieceEp, K = F / 2), so
    // the core is drawn where MKF computed it.
    const double k = featureDimension(dims, "K").value_or(required(dims, "F") / 2.0);

    double topC = c - k;
    double bottomC = k;

    BRepBuilderAPI_MakePolygon poly;
    poly.Add(gp_Pnt(-a, topC, 0.0));
    poly.Add(gp_Pnt( a, topC, 0.0));
    poly.Add(gp_Pnt( a, -bottomC, 0.0));
    poly.Add(gp_Pnt(-a, -bottomC, 0.0));
    poly.Close();
    BRepBuilderAPI_MakeFace face(poly.Wire());
    return face.Face();
}

TopoDS_Shape ShapeEp::buildWindingWindow(const std::map<std::string, double>& dims) const {
    const double b = required(dims, "B");
    const double c = required(dims, "C");
    const double d = required(dims, "D");
    const double e = required(dims, "E");
    const double f = required(dims, "F");
    // G is the slot above the post; most EP records have none, and MKF reads an absent or zero G
    // the same way (no aperture).
    const double g = featureDimension(dims, "G").value_or(0.0);

    double zBase = b - d;

    // Outer cylinder (winding window)
    TopoDS_Shape ww = BRepPrimAPI_MakeCylinder(e / 2.0, d).Shape();
    ww = translate_shape(ww, 0.0, 0.0, zBase);

    // Subtract central column
    TopoDS_Shape centralCol = BRepPrimAPI_MakeCylinder(f / 2.0, d).Shape();
    centralCol = translate_shape(centralCol, 0.0, 0.0, zBase);
    ww = done(mm::cut(ww, centralCol), "leaving the post in the winding window");

    // Top G-cube cutout (above the central column)
    if (g > 0.0) {
        gp_Pnt corner(-g / 2.0, f / 2.0, zBase);
        TopoDS_Shape topCube = BRepPrimAPI_MakeBox(corner, g, c, d).Shape();
        ww = done(mm::fuse(ww, topCube), "adding the G slot to the winding window");
    }

    // Bottom rectangle E × C × D, minus central column (stays in WW set)
    {
        gp_Pnt corner(-e / 2.0, -c, zBase);
        TopoDS_Shape bottomCube = BRepPrimAPI_MakeBox(corner, e, c, d).Shape();
        // Cut central column from this bottom box
        TopoDS_Shape centralCol2 = BRepPrimAPI_MakeCylinder(f / 2.0, d).Shape();
        centralCol2 = translate_shape(centralCol2, 0.0, 0.0, zBase);
        bottomCube = done(mm::cut(bottomCube, centralCol2), "leaving the post in the open side of the window");
        ww = done(mm::fuse(ww, bottomCube), "adding the open side to the winding window");
    }

    return ww;
}

// The gap knives of an EP or EPX piece (ABT #3818). The centre gap takes the whole post: F wide and postDepth deep (F for EP's
// round post, K + F/2 for EPX's oblong one); the box's corners must fall in the bore, which is checked. A gap MKF places at
// x = 0 behind the post ({0, y, -z}, its one LATERAL column) is the outer wall's: everything at that height except the post.
double ShapeEp::postDepth(const std::map<std::string, double>& dims) const { return required(dims, "F"); }

TopoDS_Shape ShapeEp::applyMachining(const TopoDS_Shape& piece,
                                     const MAS::Machining& machining,
                                     const std::map<std::string, double>& dims) const {
    const std::vector<double>& coords = machining.get_coordinates();
    if (coords.size() < 2) return piece;
    const double gapLength = machining.get_length();
    if (std::abs(gapLength) < 1e-12) return piece;       // zero-gap no-op
    const double xCoord = coords[0], yCoord = coords[1];
    if (std::abs(xCoord) >= 1e-12)
        return ShapeBuilder::applyMachining(piece, machining, dims);  // side column
    const double f = required(dims, "F"), e = required(dims, "E");
    // A corner of the post's box stands F/2 to the side and F/2 beyond the centre of the post's round end.
    if (!(std::numbers::sqrt2 * f < e))
        throw std::runtime_error("applyMachining: the bore of '" + m_shapeName + "' (E = " + std::to_string(e) +
                                 ") leaves no room for the knife of its post (F = " + std::to_string(f) + ")");
    TopoDS_Shape tool;
    if (coords.size() > 2 && std::abs(coords[2]) >= 1e-12) {
        Bnd_Box bb;
        BRepBndLib::Add(piece, bb);
        const double over = 1e-3;   // past every outer face, and off the parting plane, as the other shapes' side knives
        const double reach = 2.0 * (std::sqrt(bb.SquareExtent()) + over);
        const TopoDS_Shape slab = makeBox(reach, gapLength + over, reach);
        tool = mm::cut(slab, makeBox(f, gapLength + 2.0 * over, postDepth(dims)));
        if (tool.IsNull()) throw std::runtime_error("applyMachining: the outer wall's knife minus the post failed");
        tool = translate_shape(tool, 0.0, yCoord + (yCoord > 0 ? -over : over) / 2.0, 0.0);
    } else {
        tool = translate_shape(makeBox(f, gapLength, postDepth(dims)), 0.0, yCoord, 0.0);
    }
    const TopoDS_Shape cutter = mm::cut(piece, tool);
    if (cutter.IsNull()) throw std::runtime_error("applyMachining: the gap cut did not complete (OCCT boolean failed) at x=" + std::to_string(xCoord) + " y=" + std::to_string(yCoord) + " length=" + std::to_string(gapLength));
    return cutter;
}

TopoDS_Shape ShapeEp::applyExtras(const std::map<std::string, double>& dims,
                                  const TopoDS_Shape& piece) const {
    const double b = required(dims, "B");
    return translate_shape(piece, 0.0, 0.0, -b);
}

} // namespace shapes
} // namespace mvb

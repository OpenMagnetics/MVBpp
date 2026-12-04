#include <stdexcept>
#include <algorithm>
#include "mvb/shapes/ShapeP.h"
#include "mvb/Utils.h"
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <gp_Ax2.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <gp_Pnt.hxx>
#include <Bnd_Box.hxx>
#include <BRepBndLib.hxx>

namespace mvb {
namespace shapes {

TopoDS_Face ShapeP::buildProfile(const std::map<std::string, double>& dims) const {
    const double a = required(dims, "A") / 2.0;

    TopoDS_Wire outer = build_polygon_circle(a, m_corePolygonSegments);
    BRepBuilderAPI_MakeFace face(outer);
    return face.Face();
}

TopoDS_Shape ShapeP::buildWindingWindow(const std::map<std::string, double>& dims) const {
    const double b = required(dims, "B");
    const double d = required(dims, "D");
    const double e = required(dims, "E");
    const double f = required(dims, "F");

    double zCenter = b - d / 2.0;

    // build_polygon_cylinder creates a base-at-zero prism; shift down by d/2 to center it at zCenter
    // Window-carving tool: its outer boundary becomes the window wall the winding
    // faces — circumscribe so the carved window contains the nominal window.
    TopoDS_Shape outerCyl =
        build_polygon_cylinder(d, e / 2.0, m_corePolygonSegments, /*circumscribed=*/true);
    outerCyl = translate_shape(outerCyl, 0.0, 0.0, zCenter - d / 2.0);

    TopoDS_Shape innerCyl = build_polygon_cylinder(d, f / 2.0, m_corePolygonSegments);
    innerCyl = translate_shape(innerCyl, 0.0, 0.0, zCenter - d / 2.0);

    return done(BRepAlgoAPI_Cut(outerCyl, innerCyl), "leaving the centre post in the winding window");
}

TopoDS_Shape ShapeP::applyExtras(const std::map<std::string, double>& dims,
                                 const TopoDS_Shape& piece) const {
    const double b = required(dims, "B");
    return translate_shape(potSubtype_ ? cutPotOpenings(dims, piece) : piece, 0.0, 0.0, -b);
}

// A POT CORE IS NOT A CLOSED POT (ABT #2700). Until 2026-12 this builder drew family P as a round cup with a centre
// post and nothing else: no wire slot, no notch, no centre hole. The winding could not leave it (every P design was
// refused with "no core-free exit azimuth", ABT #2204), and the core a FEM received had a solid post where the part
// has a hole (P 22/13: H = 4.55 mm in a 9.25 mm post, 24 % of its area) and a whole skirt where the part has two
// slots. The openings are the ones the reference builder cuts (MVB, cadquery_builder.py, class P), by subtype, in
// the piece's own frame: back plate at z = 0, mating face at z = B, slots along the x axis.
//   1, 2  a wire slot G wide through the skirt on each side, over the window's height D;
//   2     and, where the record gives C, an outer notch G wide on each side from x = C/2 outwards, over the full
//         height B (C is the distance across the two notches). A record without C gets the slot and no notch: the
//         reference builder invented a depth there (0.95 x the half-chord where slot and window meet), and a made-up
//         factor is not a dimension of the part (Alf, widget 2026-12-01: "Slot only");
//   3     a stadium hole through the back plate on each side, G/2 wide, from the post to G/2 short of the window wall;
//   all   the centre hole H, where the record gives one.
TopoDS_Shape ShapeP::cutPotOpenings(const std::map<std::string, double>& dims, const TopoDS_Shape& piece) const {
    const std::string& subtype = *potSubtype_;
    if (subtype != "1" && subtype != "2" && subtype != "3" && subtype != "4")
        throw std::runtime_error("shape '" + m_shapeName + "' is a pot core of subtype '" + subtype +
                                 "'; the subtypes this builder knows are 1 to 4");
    const double a = required(dims, "A") / 2.0;
    const double b = required(dims, "B");
    const double d = required(dims, "D");
    const double e = required(dims, "E") / 2.0;
    const double f = required(dims, "F") / 2.0;
    // Past every face a tool crosses, so that no tool face lies on a face of the piece.
    const double over = 0.05 * a;
    TopoDS_Shape result = piece;
    auto cutBox = [&](double x0, double x1, double halfWidth, double z0, double z1, const char* step) {
        for (const double side : {1.0, -1.0}) {
            const gp_Pnt lo(side > 0 ? x0 : -x1, -halfWidth, z0), hi(side > 0 ? x1 : -x0, halfWidth, z1);
            result = done(BRepAlgoAPI_Cut(result, BRepPrimAPI_MakeBox(lo, hi).Shape()), step);
        }
    };
    if (subtype == "1" || subtype == "2") {
        const double g = required(dims, "G") / 2.0;
        if (!(g < e))
            throw std::runtime_error("shape '" + m_shapeName + "' has a wire slot G as wide as its winding window E");
        // The slot only has skirt to remove (E/2 .. A/2); the tool starts inside the empty window so that its inner
        // face touches nothing. Its floor is the window's floor, z = B - D.
        cutBox(0.5 * (f + e), a + over, g, b - d, b + over, "cutting a wire slot through the skirt");
        if (subtype == "2") {
            if (const auto c = featureDimension(dims, "C")) {
                const double notch = *c / 2.0;
                if (!(notch < a))
                    throw std::runtime_error("shape '" + m_shapeName + "' has a notch distance C not below its diameter A");
                cutBox(notch, a + over, g, -over, b + over, "cutting an outer notch");
            }
        }
    }
    else if (subtype == "3") {
        const double w = required(dims, "G") / 4.0;   // half of the hole's width G/2
        const double x0 = f + w, x1 = e - w;          // the centres of the stadium's two round ends
        if (!(x1 > x0))
            throw std::runtime_error("shape '" + m_shapeName + "' has no room between post and window wall for its back-plate holes");
        const double plate = b - d;
        for (const double side : {1.0, -1.0}) {
            const gp_Pnt lo(side > 0 ? x0 : -x1, -w, -over), hi(side > 0 ? x1 : -x0, w, plate + over);
            result = done(BRepAlgoAPI_Cut(result, BRepPrimAPI_MakeBox(lo, hi).Shape()), "cutting a back-plate hole");
            for (const double xc : {x0, x1}) {
                const gp_Ax2 axis(gp_Pnt(side * xc, 0.0, -over), gp_Dir(0, 0, 1));
                result = done(BRepAlgoAPI_Cut(result, BRepPrimAPI_MakeCylinder(axis, w, plate + 2.0 * over).Shape()),
                              "rounding a back-plate hole");
            }
        }
    }
    if (const auto h = featureDimension(dims, "H")) {
        if (!(*h / 2.0 < f))
            throw std::runtime_error("shape '" + m_shapeName + "' has a centre hole H as wide as its post F");
        const gp_Ax2 axis(gp_Pnt(0.0, 0.0, -over), gp_Dir(0, 0, 1));
        result = done(BRepAlgoAPI_Cut(result, BRepPrimAPI_MakeCylinder(axis, *h / 2.0, b + 2.0 * over).Shape()),
                      "drilling the centre hole");
    }
    return result;
}

// Round-column gap cut: cylinder of radius F/2, height = gap length,
// centered at machining.coordinates (matches MVB.js ERShape.applyMachining).
TopoDS_Shape ShapeP::applyMachining(const TopoDS_Shape& piece,
                                    const MAS::Machining& machining,
                                    const std::map<std::string, double>& dims) const {
    const auto& coords = machining.get_coordinates();
    if (coords.size() < 2) return piece;
    double gapLength = machining.get_length();
    if (gapLength <= 0.0) return piece;

    double xCoord = coords[0];
    double yCoord = coords[1];
    if (std::abs(xCoord) > 1e-12) {
        // SIDE-COLUMN GAP. This used to `return piece` with the note that a P-family core has
        // "no outer column to cut". PQ, RM and PM all derive from this class and all have outer
        // legs, and MKF emits one Machining per leg for an all-legs-ground core -- so every one
        // of those gaps was silently dropped and the FEM saw a core gapped on the centre post
        // only. Measured 2026-09-05 on PQ 20/16 (3 x 5 um): centre cut 0.1452 mm3, each lateral
        // 0.00000 mm3, and the core reached the mesher missing two thirds of its reluctance.
        // The knife: everything OUTSIDE the winding window (r > E/2) on this gap's side of the
        // core, one gap slab thick at the parting plane. That is the leg for PQ/RM/PM and the
        // skirt for a pot core -- whatever the outer structure is, the window cylinder is the
        // one boundary all of them share. Half-space per gap so each Machining cuts ITS leg and
        // the second cut is not a no-op. The knife overhangs every free face (1 mm) and extends
        // AWAY from the piece in y: nothing is there to over-cut, and coincident faces are what
        // makes OCCT's boolean drop a cut silently.
        // THE KNIFE IS SIZED FROM THE PIECE ITSELF (ABT #1720). It used to be max(A, C)/2: right
        // for PQ/RM/PM, whose footprint is A x C, but a POT core is round -- its footprint is A
        // and the MAS shape carries no C (P 59/36: A,B,D,E,F,G,H,M,r1) -- so every pot core with
        // side gaps threw "needs dimensions A, C and E". That is every pot core OMFEM meshes
        // without a functional gap: retype_residual_gaps turns MKF's 5 um residual gaps
        // (centre + one per side) into machined ones. The piece's bounding box is the outer
        // extent of whatever the family is, so no dimension is read for it at all.
        const double e = required(dims, "E");   // the winding window diameter
        Bnd_Box bb; BRepBndLib::Add(piece, bb);
        if (bb.IsVoid()) throw std::runtime_error("applyMachining: P-family side gap on an empty piece");
        double xmin, ymin, zmin, xmax, ymax, zmax; bb.Get(xmin, ymin, zmin, xmax, ymax, zmax);
        const double over = 1e-3;
        const double R = std::max({std::abs(xmin), std::abs(xmax), std::abs(zmin), std::abs(zmax)}) + over;   // past every outer face
        TopoDS_Shape knife = makeBox(R, gapLength + over, 2.0 * R);  // x in [-R/2, R/2] before shift
        knife = translate_shape(knife, (xCoord > 0 ? R : -R) / 2.0,  // x in [0, R] on the gap's side
                                yCoord + (yCoord > 0 ? -over : over) / 2.0, 0.0);
        gp_Ax2 winAxis(gp_Pnt(0.0, yCoord - gapLength - over, 0.0), gp_Dir(0, 1, 0));
        TopoDS_Shape window = BRepPrimAPI_MakeCylinder(winAxis, e / 2.0, 2.0 * (gapLength + over)).Shape();
        BRepAlgoAPI_Cut mk(knife, window);
        if (!mk.IsDone()) throw std::runtime_error("applyMachining: side knife minus window cylinder failed");
        BRepAlgoAPI_Cut cutter(piece, mk.Shape());
        if (!cutter.IsDone())
            throw std::runtime_error("applyMachining: the side gap cut did not complete (OCCT boolean failed) at x=" +
                                     std::to_string(xCoord) + " y=" + std::to_string(yCoord) + " length=" + std::to_string(gapLength));
        return cutter.Shape();
    }

    // Centre-column gap: cylinder along Y (the column axis after the
    // intrinsic -90°X rotation), radius F/2, height gapLength, centred at
    // Y = yCoord. Using default BRepPrimAPI_MakeCylinder orients along Z
    // and cuts a transverse slot through the column — same mistake Python
    // avoids by its coord system and ShapeEr handles via an explicit axis.
    const double f = required(dims, "F");
    gp_Ax2 cylAxis(gp_Pnt(0.0, yCoord - gapLength / 2.0, 0.0), gp_Dir(0, 1, 0));
    TopoDS_Shape tool = BRepPrimAPI_MakeCylinder(cylAxis, f / 2.0, gapLength).Shape();
    BRepAlgoAPI_Cut cutter(piece, tool);
    if (!cutter.IsDone()) throw std::runtime_error("applyMachining: the gap cut did not complete (OCCT boolean failed) at x=" + std::to_string(coords[0]) + " y=" + std::to_string(coords[1]) + " length=" + std::to_string(gapLength));
    return cutter.Shape();
}

} // namespace shapes
} // namespace mvb

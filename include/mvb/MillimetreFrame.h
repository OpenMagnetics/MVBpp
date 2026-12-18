#pragma once
// ABT #3609 (Alf, 2026-12-13): every sweep and cut is built in MILLIMETRES inside the function that builds it, and
// handed back in metres. The rest of MVB++ and every limit in it stays in metres. ONE EXCEPTION, measured and approved
// (Alf, 2026-12-18): the conductor weld in WireAssembler stays in metres (its general fuse on millimetre copies, as
// before); wholly in millimetres it left a self-intersecting vertex on a round-wire E16 fixture (see the weld).
//
// Why: OCCT's confusion tolerance is 1e-7 MODEL UNITS, and its sweep and boolean algorithms are calibrated for models
// measured in millimetres. In metres that tolerance is 0.1 um, the size of the details a wire drawing holds; in
// millimetres it is 0.1 nm. Built in metres, three things failed, each fixed only where it showed: the 06_llc weld
// fuse (mesh crash), the stadium weld (pieces 1.7-2.0e-4 mm apart), and the flat sweep that ends on a lead run (its
// shell never closed in metres at any tolerance; in millimetres it closed at the same precision).
//
// How to use it: put the OCCT call inside mm::inMillimetres. The lambda receives a Frame; every shape, length, point
// or axis that enters OCCT inside the lambda goes through the frame (frame(shape), frame.len(m), frame.pnt(p) ...),
// and what the lambda returns is scaled back to metres. A metre value that reaches OCCT inside the lambda without the
// frame is wrong by 1000, so the lambda holds the OCCT call and nothing else.
#include <BOPAlgo_GlueEnum.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Solid.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Ax1.hxx>
#include <gp_Ax2.hxx>
#include <gp_Ax3.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt.hxx>
#include <gp_Trsf.hxx>
#include <gp_Vec.hxx>

#include <utility>
#include <vector>

namespace mvb::mm {

// The metre -> millimetre unit conversion. Not a tuned value.
inline constexpr double kMillimetresPerMetre = 1000.0;

// A metre shape copied into the millimetre frame: geometry AND tolerances scaled by 1000, so the copy is the same model
// in other units (a solid at 1e-7 m arrives at 1e-4 mm) and only OCCT's own absolute constants now sit 1000 times
// finer against it. The tolerances are NOT tightened to the frame's confusion: the first version of ABT #3609 did that
// for every operand, and the weld then left an edge used by one face on round wrap corners (cm37 interleaved E16, e16
// contiguous kink), pieces whose seams meet within 1e-4 mm and not within 1e-7 mm. The mitre cuts that need the tight
// copy (ABT #860: at 1e-4 mm OCCT 7.9.3 calls a torus and a plane non-intersecting) keep their own toMitreFrame.
TopoDS_Shape up(const TopoDS_Shape& metres);
// Back to metres. The inverse scale divides the tolerances too, which would leave them below OCCT's own confusion;
// those are raised back to confusion and larger ones are left alone.
TopoDS_Shape down(const TopoDS_Shape& millimetres);

class Frame {
public:
    TopoDS_Shape operator()(const TopoDS_Shape& metres) const { return up(metres); }
    TopoDS_Wire wire(const TopoDS_Wire& metres) const { return TopoDS::Wire(up(metres)); }
    TopoDS_Face face(const TopoDS_Face& metres) const { return TopoDS::Face(up(metres)); }
    TopoDS_Edge edge(const TopoDS_Edge& metres) const { return TopoDS::Edge(up(metres)); }
    TopoDS_Solid solid(const TopoDS_Shape& metres) const { return TopoDS::Solid(up(metres)); }
    double len(double metres) const { return metres * kMillimetresPerMetre; }
    gp_Pnt pnt(const gp_Pnt& metres) const { return metres.Scaled(gp_Pnt(0, 0, 0), kMillimetresPerMetre); }
    gp_Vec vec(const gp_Vec& metres) const { return metres * kMillimetresPerMetre; }   // a displacement, not a direction
    gp_Ax1 ax1(const gp_Ax1& metres) const { return gp_Ax1(pnt(metres.Location()), metres.Direction()); }
    gp_Ax2 ax2(const gp_Ax2& metres) const { return gp_Ax2(pnt(metres.Location()), metres.Direction(), metres.XDirection()); }
    gp_Pln pln(const gp_Pln& metres) const {
        gp_Ax3 position = metres.Position();   // keeps the plane's handedness
        position.SetLocation(pnt(position.Location()));
        return gp_Pln(position);
    }
    // Measures taken inside the frame, back in metres.
    double metres(double millimetres) const { return millimetres / kMillimetresPerMetre; }
    double squareMetres(double squareMillimetres) const { return squareMillimetres / (kMillimetresPerMetre * kMillimetresPerMetre); }
    double cubicMetres(double cubicMillimetres) const {
        return cubicMillimetres / (kMillimetresPerMetre * kMillimetresPerMetre * kMillimetresPerMetre);
    }
};

// Runs build(frame) and returns its shape in metres. A null shape (the build failed) comes back null.
template <class Build>
TopoDS_Shape inMillimetres(Build&& build) {
    const Frame frame;
    const TopoDS_Shape millimetres = std::forward<Build>(build)(frame);
    if (millimetres.IsNull()) return millimetres;
    return down(millimetres);
}

// The booleans, built in the millimetre frame: metre operands in, metre result out, or a null shape when OCCT did not
// finish (IsDone false) or returned nothing. fuzzyMetres is OCCT's fuzzy value as a length in metres (0: none).
struct BooleanOptions {
    double fuzzyMetres = 0.0;
    BOPAlgo_GlueEnum glue = BOPAlgo_GlueOff;
    bool runParallel = false;
    bool useOBB = false;
    bool nonDestructive = false;
};
TopoDS_Shape fuse(const std::vector<TopoDS_Shape>& arguments, const std::vector<TopoDS_Shape>& tools,
                  const BooleanOptions& options = {});
TopoDS_Shape fuse(const TopoDS_Shape& argument, const TopoDS_Shape& tool, const BooleanOptions& options = {});
TopoDS_Shape cut(const std::vector<TopoDS_Shape>& arguments, const std::vector<TopoDS_Shape>& tools,
                 const BooleanOptions& options = {});
TopoDS_Shape cut(const TopoDS_Shape& argument, const TopoDS_Shape& tool, const BooleanOptions& options = {});
TopoDS_Shape common(const std::vector<TopoDS_Shape>& arguments, const std::vector<TopoDS_Shape>& tools,
                    const BooleanOptions& options = {});
TopoDS_Shape common(const TopoDS_Shape& argument, const TopoDS_Shape& tool, const BooleanOptions& options = {});

}  // namespace mvb::mm

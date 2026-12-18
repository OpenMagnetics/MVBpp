#include "mvb/MillimetreFrame.h"

#include <BRepAlgoAPI_Common.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <TopTools_ListOfShape.hxx>
#include <Precision.hxx>
#include <ShapeFix_ShapeTolerance.hxx>

namespace mvb::mm {

namespace {
const gp_Trsf& upTrsf() {
    static const gp_Trsf t = [] { gp_Trsf x; x.SetScale(gp_Pnt(0, 0, 0), kMillimetresPerMetre); return x; }();
    return t;
}
const gp_Trsf& downTrsf() {
    static const gp_Trsf t = [] { gp_Trsf x; x.SetScale(gp_Pnt(0, 0, 0), 1.0 / kMillimetresPerMetre); return x; }();
    return t;
}
}  // namespace

TopoDS_Shape up(const TopoDS_Shape& metres) {
    if (metres.IsNull()) return metres;
    return BRepBuilderAPI_Transform(metres, upTrsf(), Standard_True).Shape();
}

TopoDS_Shape down(const TopoDS_Shape& millimetres) {
    if (millimetres.IsNull()) return millimetres;
    TopoDS_Shape metres = BRepBuilderAPI_Transform(millimetres, downTrsf(), Standard_True).Shape();
    if (!metres.IsNull()) ShapeFix_ShapeTolerance().LimitTolerance(metres, Precision::Confusion());
    return metres;
}

namespace {
template <class Operation>
TopoDS_Shape boolean(const std::vector<TopoDS_Shape>& arguments, const std::vector<TopoDS_Shape>& tools,
                     const BooleanOptions& options) {
    const Frame frame;
    TopTools_ListOfShape argumentsMm, toolsMm;
    for (const auto& argument : arguments) argumentsMm.Append(frame(argument));
    for (const auto& tool : tools) toolsMm.Append(frame(tool));
    Operation operation;
    operation.SetArguments(argumentsMm);
    operation.SetTools(toolsMm);
    if (options.fuzzyMetres > 0.0) operation.SetFuzzyValue(frame.len(options.fuzzyMetres));
    if (options.glue != BOPAlgo_GlueOff) operation.SetGlue(options.glue);
    if (options.runParallel) operation.SetRunParallel(Standard_True);
    if (options.useOBB) operation.SetUseOBB(Standard_True);
    if (options.nonDestructive) operation.SetNonDestructive(Standard_True);
    operation.Build();
    if (!operation.IsDone() || operation.Shape().IsNull()) return TopoDS_Shape();
    return down(operation.Shape());
}
}  // namespace

TopoDS_Shape fuse(const std::vector<TopoDS_Shape>& arguments, const std::vector<TopoDS_Shape>& tools,
                  const BooleanOptions& options) {
    return boolean<BRepAlgoAPI_Fuse>(arguments, tools, options);
}
TopoDS_Shape fuse(const TopoDS_Shape& argument, const TopoDS_Shape& tool, const BooleanOptions& options) {
    return boolean<BRepAlgoAPI_Fuse>({argument}, {tool}, options);
}
TopoDS_Shape cut(const std::vector<TopoDS_Shape>& arguments, const std::vector<TopoDS_Shape>& tools,
                 const BooleanOptions& options) {
    return boolean<BRepAlgoAPI_Cut>(arguments, tools, options);
}
TopoDS_Shape cut(const TopoDS_Shape& argument, const TopoDS_Shape& tool, const BooleanOptions& options) {
    return boolean<BRepAlgoAPI_Cut>({argument}, {tool}, options);
}
TopoDS_Shape common(const std::vector<TopoDS_Shape>& arguments, const std::vector<TopoDS_Shape>& tools,
                    const BooleanOptions& options) {
    return boolean<BRepAlgoAPI_Common>(arguments, tools, options);
}
TopoDS_Shape common(const TopoDS_Shape& argument, const TopoDS_Shape& tool, const BooleanOptions& options) {
    return boolean<BRepAlgoAPI_Common>({argument}, {tool}, options);
}

}  // namespace mvb::mm

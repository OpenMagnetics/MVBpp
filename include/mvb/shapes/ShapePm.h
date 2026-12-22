#pragma once

#include "mvb/shapes/ShapeP.h"
#include <string>

namespace mvb {
namespace shapes {

class ShapePm : public ShapeP {
public:
    // The post is an exact cylinder (MakeCylinder in applyExtras), unlike ShapeP's polygon column.
    bool facetsRoundColumn() const override { return false; }
public:
    // ABT #3617: both PM subtypes cut the same openings (angle alpha, width G at the bore).
    ShapePm() = default;
protected:
    TopoDS_Shape applyExtras(const std::map<std::string, double>& dims,
                             const TopoDS_Shape& piece) const override;
};

} // namespace shapes
} // namespace mvb

#pragma once

#include "mvb/shapes/ShapeP.h"

namespace mvb {
namespace shapes {

class ShapeRM : public ShapeP {
public:
    // The post is an exact cylinder (MakeCylinder in buildPiece), unlike ShapeP's polygon column.
    bool facetsRoundColumn() const override { return false; }
public:
    TopoDS_Shape buildPiece(const MAS::CoreShape& shapeData) const override;
};

} // namespace shapes
} // namespace mvb

#pragma once

#include "mvb/shapes/ShapeBuilder.h"
#include <optional>
#include <string>

namespace mvb {
namespace shapes {

class ShapeP : public ShapeBuilder {
public:
    // The central column is build_polygon_cylinder(..., m_corePolygonSegments): faceted when segments > 0.
    bool facetsRoundColumn() const override { return m_corePolygonSegments > 0; }
    // PQ, RM and PM derive from this class for the round winding window only.
    ShapeP() = default;
    // The pot core itself (family P): its subtype says which openings the piece has (see cutPotOpenings).
    explicit ShapeP(const std::string& potSubtype) : potSubtype_(potSubtype) {}
    TopoDS_Shape applyMachining(const TopoDS_Shape& piece,
                                const MAS::Machining& machining,
                                const std::map<std::string, double>& dims) const override;
protected:
    TopoDS_Face buildProfile(const std::map<std::string, double>& dims) const override;
    TopoDS_Shape buildWindingWindow(const std::map<std::string, double>& dims) const override;
    TopoDS_Shape applyExtras(const std::map<std::string, double>& dims,
                             const TopoDS_Shape& piece) const override;

private:
    // A pot core's wire slots, outer notches, back-plate holes and centre hole (ABT #2700).
    TopoDS_Shape cutPotOpenings(const std::map<std::string, double>& dims, const TopoDS_Shape& piece) const;
    std::optional<std::string> potSubtype_;   // set for family P only
};

} // namespace shapes
} // namespace mvb

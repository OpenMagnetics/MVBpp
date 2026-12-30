#pragma once
// Moved verbatim from AlfFEM src/meshing/MasMesher.cpp (ABT #1588, step 2): namespace alffem -> mvb::mesh,
// MasMeshOptions -> MeshOptions, file-local helpers shared with AlfFEM's 2D mesher made external. No logic changed.

#include <string>
#include <vector>

#include <nlohmann/json.hpp>

#include "mvb/mesh/MeshOptions.h"
#include "mvb/NamedShape.h"

namespace mvb::mesh {

// Build the 3D tetrahedral mesh for one MAS magnetic: MVB++ buildAllNamed (real
// turns, honouring opt.polygon_segments / opt.paint_coating / opt.symmetry) ->
// gmsh C++ (air box, fragment, region tags core/winding/air + 'outer') -> .msh
// (v2.2). Pure C++; no Python. Returns the written path. Throws on failure.
std::string mesh3d_from_mas(nlohmann::json magnetic, const MeshOptions& opt);

// ABT #2701: every bobbin solid that a turn (or its coating) touches within `seat` grows by `seat` and gives up the
// volume of the turns and core it then holds, so a turn resting on the bobbin sits in a flat seat instead of on a
// line (the zero-angle air wedge along a line contact cannot be meshed). Returns the number of turns seated. Throws
// when the offset or the cut fails. The 3D mesher calls it with 1 um when the bobbin is meshed.
int seat_turns_on_bobbin(std::vector<mvb::NamedShape>& named, double seat);

}  // namespace mvb::mesh

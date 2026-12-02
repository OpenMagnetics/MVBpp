#pragma once

// DEBUG MODE ALWAYS DRAWS (Alf, 2026-12-01: "Both, in stages").
//
// A real winding can fail to become a drawing at two places: MKF cannot lay it out (its real-winding wind refuses the
// design), or MVB++ cannot draw what MKF laid out. In the product drawing both are refusals and stay refusals. The
// DEBUG drawing (mvbpp_step_generator --skip-collision-check, MVB_SKIP_COLLISION_CHECK, the bindings'
// skipCollisionCheck) exists to show what is wrong, so it must come back with something to look at: when the real
// winding cannot be laid out or drawn, it draws MKF's IDEAL layout instead (every turn a closed loop where MKF placed
// it, no connections, no leads) and says so with a finding that names the stage and, where the refusal carries one,
// its reason. That drawing is a picture of where the turns are meant to go, never a part.
//
// One function does it for every entry (the STEP tool, the Python binding, MagneticBuilder), so no entry can drift.

#include "mvb/Refusal.h"

#include <nlohmann/json.hpp>

#include <functional>
#include <optional>
#include <string>
#include <string_view>

namespace OpenMagnetics { class Magnetic; }

namespace mvb {

// Which step of the real winding refused.
enum class RealWindingStage {
    MkfLayout,   // MKF's real-winding wind: the design was never laid out
    Drawing,     // MVB++: MKF laid the winding out and it could not be drawn
};
std::string_view to_string(RealWindingStage stage);

// What the debug drawing reports when it drew the ideal layout in place of the real winding.
struct DebugFloor {
    RealWindingStage stage = RealWindingStage::MkfLayout;
    std::optional<RefusalReason> reason;   // the refusal's reason when it is a typed mvb::Refusal; a caller switches on this
    std::string message;                   // the refusal's own words, for the person reading it
};

// Draws a real winding: `draw(enriched, true)` on the magnetic MKF wound with real-winding geometry.
//
// debugDrawing false: exactly that, and whatever refuses is thrown to the caller unchanged.
// debugDrawing true:  a refusal at either stage is caught; `draw(ideal, false)` is then called on the magnetic MKF
//                     wound WITHOUT real-winding geometry, the refusal is printed to stderr as a FINDING and returned.
//                     A refusal of that second drawing is thrown: there is nothing further down to draw.
// `draw` is called once when the real winding draws and at most twice otherwise; its second argument tells it which
// winding it was handed (it must not ask for real-winding geometry when that is false).
// Returns nothing when the real winding was drawn, the floor's finding when the ideal layout was.
std::optional<DebugFloor> drawRealWindingOrDebugFloor(
    const nlohmann::json& magnetic, bool debugDrawing,
    const std::function<void(const OpenMagnetics::Magnetic& enriched, bool realWinding)>& draw);

}  // namespace mvb

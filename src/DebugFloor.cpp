#include "mvb/DebugFloor.h"

#include "mvb/Finding.h"

#include "constructive_models/Magnetic.h"
#include "mvb/Utils.h"

#include <Standard_Failure.hxx>

#include <exception>
#include <iostream>
#include <stdexcept>

namespace mvb {

std::string_view to_string(RealWindingStage stage) {
    switch (stage) {
        case RealWindingStage::MkfLayout: return "MkfLayout";
        case RealWindingStage::Drawing: return "Drawing";
    }
    throw std::logic_error("to_string(RealWindingStage): a stage without a name");
}

namespace {

// The refusal in flight, as a finding. Called from inside a catch block.
DebugFloor floorOfCurrentException(RealWindingStage stage) {
    DebugFloor floor;
    floor.stage = stage;
    try {
        throw;
    } catch (const Refusal& refusal) {
        floor.reason = refusal.reason();
        floor.message = refusal.what();
    } catch (const std::exception& e) {
        floor.message = e.what();
    } catch (const Standard_Failure& failure) {   // OCCT's exceptions are not std::exception
        floor.message = std::string("OpenCASCADE: ") + failure.GetMessageString();
    }
    return floor;
}

}  // namespace

std::optional<DebugFloor> drawRealWindingOrDebugFloor(
    const nlohmann::json& magnetic, bool debugDrawing,
    const std::function<void(const OpenMagnetics::Magnetic& enriched, bool realWinding)>& draw) {
    if (!draw) throw std::invalid_argument("drawRealWindingOrDebugFloor: no draw function");
    if (!debugDrawing) {
        draw(magnetic_autocomplete_safe(magnetic, /*useRealWindingGeometry=*/true), true);
        return std::nullopt;
    }
    std::optional<DebugFloor> floor;
    std::optional<OpenMagnetics::Magnetic> real;
    try {
        real = magnetic_autocomplete_safe(magnetic, /*useRealWindingGeometry=*/true);
    } catch (...) {
        floor = floorOfCurrentException(RealWindingStage::MkfLayout);
    }
    if (real) {
        try {
            draw(*real, true);
            return std::nullopt;
        } catch (...) {
            floor = floorOfCurrentException(RealWindingStage::Drawing);
        }
    }
    const std::string note =
        std::string("debug mode: ") +
        (floor->stage == RealWindingStage::MkfLayout ? "MKF could not lay out the real winding"
                                                      : "the real winding MKF laid out could not be drawn") +
        "; MKF's ideal layout is drawn instead, every turn a closed loop, no leads -- a picture of where the turns go, "
        "not a part; stage " + std::string(to_string(floor->stage)) + ", reason " +
        (floor->reason ? std::string(to_string(*floor->reason)) : std::string("untyped"));
    finding(FindingKind::DebugIdealLayoutDrawn, {}, "debug-floor", note, floor->reason) << floor->message;
    draw(magnetic_autocomplete_safe(magnetic), false);
    return floor;
}

}  // namespace mvb

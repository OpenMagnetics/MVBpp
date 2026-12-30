#pragma once

#include <array>
#include <optional>
#include <stdexcept>
#include <string_view>
#include <utility>

namespace mvb {

// What the enamel gate (ConductorBuilder's collision check over the finished paths) proved
// about one build. Only Certified is a proof: every pair of primitives of DISTINCT conductors
// was shown at or beyond its coated envelope, so no two conductors share volume. A consumer
// that relies on that proof (AlfFEM skips welding a winding's parallels, which cannot overlap
// when this holds) must treat every other value as "not proven". NotRun is the value a build
// starts at, so a verdict nobody set -- a throw, an early return, a path that never reached
// the gate -- is visible as such and never reads as a pass. Open to extension: a new gate
// outcome gets its own value, never a reuse of Certified.
enum class EnamelGateVerdict {
    NotRun,           // the gate did not complete in this build
    Certified,        // every distinct-conductor pair proven at/beyond its coated envelope
    SampledOnly,      // clear except BLEND-involved pairs, which are sampled, not proven
    ReportedAllowed,  // certified intrusions found and let through by MVB_ALLOW_ENAMEL
    Skipped,          // collision debug switch on (diagnosticSkipCollisionCheck,
                      // MVB_SKIP_COLLISION_CHECK: the gates run but REPORT, so nothing is
                      // certified) or the gate skipped (MVB_LEAD_NO_VALIDATE)
};

namespace detail {
inline constexpr std::array<std::pair<EnamelGateVerdict, std::string_view>, 5> kEnamelGateVerdictNames{{
    {EnamelGateVerdict::NotRun, "NotRun"},
    {EnamelGateVerdict::Certified, "Certified"},
    {EnamelGateVerdict::SampledOnly, "SampledOnly"},
    {EnamelGateVerdict::ReportedAllowed, "ReportedAllowed"},
    {EnamelGateVerdict::Skipped, "Skipped"},
}};
}  // namespace detail

// The verdict's fixed name: what crosses a process or language boundary (the STEP tool's report, a binding).
inline std::string_view to_string(EnamelGateVerdict verdict) {
    for (const auto& [value, name] : detail::kEnamelGateVerdictNames)
        if (value == verdict) return name;
    throw std::logic_error("to_string(EnamelGateVerdict): a verdict without a name");
}

// The verdict a fixed name stands for; nothing for a name that is not one.
inline std::optional<EnamelGateVerdict> enamelGateVerdictFromString(std::string_view name) {
    for (const auto& [value, known] : detail::kEnamelGateVerdictNames)
        if (known == name) return value;
    return std::nullopt;
}

}  // namespace mvb

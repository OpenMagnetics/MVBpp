#pragma once

// A FindingLog as JSON, for the report file a tool writes (mvbpp_step_generator --report, mvbpp_mesh_export --report;
// ABT #2646). A script that decides anything from a run reads that file: every name in it is a fixed enum name
// (mvb::FindingKind, mvb::RefusalReason, mvb::EnamelGateVerdict), never message text. Kept out of mvb/Finding.h so
// that reporting a finding does not pull a JSON library into every source that does.

#include "mvb/Finding.h"

#include <nlohmann/json.hpp>

#include <optional>
#include <string>

namespace mvb {

// A refusal reason's fixed name, or null where the refusal carries none.
inline nlohmann::json refusalReasonToJson(const std::optional<RefusalReason>& reason) {
    return reason ? nlohmann::json(std::string(to_string(*reason))) : nlohmann::json(nullptr);
}

// {"reason": <name or null>, "message": <words>}: a refusal as a report states it.
inline nlohmann::json refusalToJson(const std::optional<RefusalReason>& reason, const std::string& message) {
    return {{"reason", refusalReasonToJson(reason)}, {"message", message}};
}

// The keys a log adds to a report: "enamelGate" (all builds as one), "enamelGateBuilds" (each, in order),
// "findings" ([{kind, who, message, refusal}], in order) and "findingCounts" ({kind: how often}).
inline void addToReport(nlohmann::json& report, const FindingLog& log) {
    report["enamelGate"] = std::string(to_string(log.gateVerdict()));
    report["enamelGateBuilds"] = nlohmann::json::array();
    for (const EnamelGateVerdict verdict : log.gateVerdicts())
        report["enamelGateBuilds"].push_back(std::string(to_string(verdict)));
    report["findings"] = nlohmann::json::array();
    report["findingCounts"] = nlohmann::json::object();
    for (const Finding& f : log.findings()) {
        const std::string kind(to_string(f.kind));
        report["findings"].push_back(
            {{"kind", kind}, {"who", f.who}, {"message", f.message}, {"refusal", refusalReasonToJson(f.refusal)}});
        report["findingCounts"][kind] = report["findingCounts"].value(kind, 0) + 1;
    }
}

}  // namespace mvb

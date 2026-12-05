#include "mvb/Finding.h"

#include <iostream>

namespace mvb {

namespace {
// The innermost log alive on this thread; each log knows the one around it.
thread_local FindingLog* tlsInnermostLog = nullptr;
}  // namespace

FindingLog::FindingLog() : m_outer(tlsInnermostLog) { tlsInnermostLog = this; }

FindingLog::~FindingLog() {
    // Logs are scopes, so they end innermost first. One that outlived an inner log would leave a dangling entry: a
    // programming error, caught here where it is made rather than at the next finding.
    if (tlsInnermostLog == this) tlsInnermostLog = m_outer;
    else std::cerr << "[Finding] a FindingLog ended out of order; findings may be recorded in the wrong log" << std::endl;
}

std::size_t FindingLog::count(FindingKind kind) const noexcept {
    std::size_t n = 0;
    for (const auto& f : m_findings) n += f.kind == kind;
    return n;
}

std::string FindingLog::summary() const {
    if (m_findings.empty()) return "none";
    std::ostringstream text;
    bool first = true;
    for (std::size_t i = 0; i < kFindingKindCount; ++i) {
        const FindingKind kind = findingKindAt(i);
        const std::size_t n = count(kind);
        if (n == 0) continue;
        text << (first ? "" : ", ") << to_string(kind) << " x" << n;
        first = false;
    }
    return text.str();
}

EnamelGateVerdict FindingLog::gateVerdict() const noexcept {
    if (m_gateVerdicts.empty()) return EnamelGateVerdict::NotRun;
    for (const EnamelGateVerdict verdict : m_gateVerdicts)
        if (verdict != EnamelGateVerdict::Certified) return verdict;
    return EnamelGateVerdict::Certified;
}

void recordEnamelGateVerdict(EnamelGateVerdict verdict) {
    for (FindingLog* log = tlsInnermostLog; log; log = log->m_outer) log->m_gateVerdicts.push_back(verdict);
}

FindingReport::FindingReport(FindingKind kind, std::string who, std::string_view source, std::string_view note,
                             std::optional<RefusalReason> refusal)
    : m_source(source), m_note(note) {
    m_finding.kind = kind;
    m_finding.who = std::move(who);
    m_finding.refusal = refusal;
    // Numbers are written the way stderr would write them at this moment: the sites wrote straight to std::cerr before
    // there was a log, and some diagnostics raise its precision.
    m_text.flags(std::cerr.flags());
    m_text.precision(std::cerr.precision());
}

FindingReport::~FindingReport() {
    std::string text = m_text.str();
    while (!text.empty() && (text.back() == '\n' || text.back() == '\r' || text.back() == ' ')) text.pop_back();
    std::cerr << "[" << m_source << "] FINDING";
    if (!m_note.empty()) std::cerr << " (" << m_note << ")";
    std::cerr << ": " << text << std::endl;
    m_finding.message = std::move(text);
    for (FindingLog* log = tlsInnermostLog; log; log = log->m_outer) log->m_findings.push_back(m_finding);
}

}  // namespace mvb

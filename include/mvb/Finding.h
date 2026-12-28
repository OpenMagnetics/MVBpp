#pragma once

// FINDINGS, TYPED (ABT #2646, #2638).
//
// A finding is MVB++ saying that something about the drawing is not as planned and the drawing was made anyway: a
// corner MKF plans round that is drawn sharp, a lead moved off MKF's run to keep a bend, copper the debug drawing
// leaves colliding. It used to exist only as a line of text on stderr, and whoever needed to know (a test, the STEP
// tool's summary, the corpus comparison) counted the word FINDING in a log. Text is for the person reading it and
// changes wording freely; a caller decides on the KIND (Alf, 2026-11-24: "always enums, fixed").
//
// Every finding goes through one function, mvb::finding(...). It prints the line and records a mvb::Finding in every
// FindingLog alive on the thread. A caller that wants the findings of a drawing puts a FindingLog around it:
//
//     mvb::FindingLog log;
//     auto shapes = builder.buildAllNamed(...);
//     if (log.count(mvb::FindingKind::SharpCornerBendDoesNotFit) > 0) ...
//
// A log holds what was reported while it was alive, in order. A lead fan that is drawn again after a refused first
// attempt reports the first attempt's findings too, exactly as its stderr does.
//
// The log also holds the enamel gate's verdict of every JUDGED conductor build made while it was alive (a drawing can
// build its conductors more than once), so a caller reads the verdict as a value too, never off the "[gate]" line. A
// display drawing (the wire at its outer diameter, e.g. the bobbin's cutter) is not judged and leaves no verdict.

#include "mvb/EnamelGateVerdict.h"
#include "mvb/Refusal.h"

#include <array>
#include <cstddef>
#include <optional>
#include <ostream>
#include <sstream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace mvb {

enum class FindingKind {
    // A CORNER MKF PLANS ROUND IS DRAWN SHARP (Alf, 2026-11-07: "IEC where it fits, else sharp"), and why.
    SharpCornerBendDoesNotFit,       // its legs are shorter than the bend takes
    SharpCornerBendBelowWireRadius,  // MKF's bend is not above the wire's own radius: MKF planned it sharp
    SharpCornerNoBendPlanned,        // MKF published no bend radius for it
    SharpCornerBendDoesNotClear,     // the bend fits, and no placement of it clears the other copper
    SharpCornerBendNotBuildable,     // the bend fits on paper and makes no solid the kernel can hold

    // A LEAD IS DRAWN OFF MKF'S RUN SO THAT ITS BEND STAYS ROUND, or keeps MKF's run where that was not possible.
    LeadStepSlanted,                 // a short step is drawn slanted so both of its corners hold their bend
    LeadStraightMerged,              // a piece too short for its bend is drawn as one straight to its end
    LeadShortPieceKept,              // a piece too short for its bend stays: the straight would leave MKF's run
    LeadJunctionsSimplified,         // slanted steps or merged straights reach other copper and are not drawn
    LeadCornerBendReduced,           // a lead's corners take the smallest buildable bend, below MKF's

    // COPPER THE DRAWING DOES NOT PROVE CLEAR. The enamel gate, where it runs, decides.
    LeadJunctionDoesNotClear,        // a junction reaches other copper round and sharp alike
    CornersKeptWithCollision,        // no corner drawing clears: the first one is kept, with its collision witness
    LeadFanModelClearance,           // the lead fan's own clearance model reports violations on MKF's slots
    LeadFanWiderThanCoreOpening,     // the vertical fan reads wider than the core's opening, on slots all MKF's lanes
    FlatTurnsNotLevelled,            // flat turns climb evenly under their leads: the column cannot be levelled there
    RealWindingLayoutOutsideWindow,  // MKF's real-winding layout leaves its window: drawn to be seen, refused by the mesh export

    // THE DEBUG DRAWING (the collision debug switch). Each of these is a REFUSAL of the product drawing, drawn so that
    // it can be looked at and reported; what comes out is a picture, never a part.
    DebugCollisionDrawn,             // conductors, or a conductor and the bobbin, pins or core, interpenetrate
    DebugClearanceNotProven,         // a pair could not be proven clear, and is answered as not clear
    DebugConductorNotContinuous,     // a conductor's pieces do not meet end to end: the gap is drawn
    DebugLevelStepWithoutLane,       // MKF plans a level step with no lane: drawn at the crossing
    DebugSlotRampMismatch,           // a slot ramp does not land where MKF planned it
    DebugCornerDoesNotAbut,          // a mitred corner whose two sections do not abut is drawn as built
    DebugBobbinDrawnUncut,           // the bobbin could not be cut and is drawn whole
    DebugIdealLayoutDrawn,           // the real winding could not be laid out or drawn: MKF's ideal layout is drawn
};

namespace detail {
inline constexpr std::array<std::pair<FindingKind, std::string_view>, 24> kFindingKindNames{{
    {FindingKind::SharpCornerBendDoesNotFit, "SharpCornerBendDoesNotFit"},
    {FindingKind::SharpCornerBendBelowWireRadius, "SharpCornerBendBelowWireRadius"},
    {FindingKind::SharpCornerNoBendPlanned, "SharpCornerNoBendPlanned"},
    {FindingKind::SharpCornerBendDoesNotClear, "SharpCornerBendDoesNotClear"},
    {FindingKind::SharpCornerBendNotBuildable, "SharpCornerBendNotBuildable"},
    {FindingKind::LeadStepSlanted, "LeadStepSlanted"},
    {FindingKind::LeadStraightMerged, "LeadStraightMerged"},
    {FindingKind::LeadShortPieceKept, "LeadShortPieceKept"},
    {FindingKind::LeadJunctionsSimplified, "LeadJunctionsSimplified"},
    {FindingKind::LeadCornerBendReduced, "LeadCornerBendReduced"},
    {FindingKind::LeadJunctionDoesNotClear, "LeadJunctionDoesNotClear"},
    {FindingKind::CornersKeptWithCollision, "CornersKeptWithCollision"},
    {FindingKind::LeadFanModelClearance, "LeadFanModelClearance"},
    {FindingKind::LeadFanWiderThanCoreOpening, "LeadFanWiderThanCoreOpening"},
    {FindingKind::FlatTurnsNotLevelled, "FlatTurnsNotLevelled"},
    {FindingKind::RealWindingLayoutOutsideWindow, "RealWindingLayoutOutsideWindow"},
    {FindingKind::DebugCollisionDrawn, "DebugCollisionDrawn"},
    {FindingKind::DebugClearanceNotProven, "DebugClearanceNotProven"},
    {FindingKind::DebugConductorNotContinuous, "DebugConductorNotContinuous"},
    {FindingKind::DebugLevelStepWithoutLane, "DebugLevelStepWithoutLane"},
    {FindingKind::DebugSlotRampMismatch, "DebugSlotRampMismatch"},
    {FindingKind::DebugCornerDoesNotAbut, "DebugCornerDoesNotAbut"},
    {FindingKind::DebugBobbinDrawnUncut, "DebugBobbinDrawnUncut"},
    {FindingKind::DebugIdealLayoutDrawn, "DebugIdealLayoutDrawn"},
}};
}  // namespace detail

// Every kind, in declaration order (a summary iterates them; a test proves each has a name).
inline constexpr std::size_t kFindingKindCount = detail::kFindingKindNames.size();
inline FindingKind findingKindAt(std::size_t index) { return detail::kFindingKindNames.at(index).first; }

// The kind's fixed name: what crosses a process or language boundary (the STEP tool's findings file, a binding).
inline std::string_view to_string(FindingKind kind) {
    for (const auto& [value, name] : detail::kFindingKindNames)
        if (value == kind) return name;
    throw std::logic_error("to_string(FindingKind): a kind without a name");
}

// The kind a fixed name stands for; nothing for a name that is not one.
inline std::optional<FindingKind> findingKindFromString(std::string_view name) {
    for (const auto& [value, known] : detail::kFindingKindNames)
        if (known == name) return value;
    return std::nullopt;
}

// True for the kinds only the debug drawing reports: the product drawing refuses where they arise.
inline bool isDebugDrawingFinding(FindingKind kind) {
    return static_cast<int>(kind) >= static_cast<int>(FindingKind::DebugCollisionDrawn);
}

struct Finding {
    FindingKind kind = FindingKind::SharpCornerBendDoesNotFit;
    std::string who;                       // the conductor (or part) it is about; empty when it is about the drawing
    std::string message;                   // the words, for the person reading it; never parsed
    std::optional<RefusalReason> refusal;  // the reason this is refused with elsewhere, where typed: by the product
                                           // drawing (a debug-drawing finding) or by the mesh export
};

// Collects the findings reported on this thread while it is alive. Logs nest; each one alive records every finding.
class FindingLog {
  public:
    FindingLog();
    ~FindingLog();
    FindingLog(const FindingLog&) = delete;
    FindingLog& operator=(const FindingLog&) = delete;

    const std::vector<Finding>& findings() const noexcept { return m_findings; }
    bool empty() const noexcept { return m_findings.empty(); }
    std::size_t size() const noexcept { return m_findings.size(); }
    std::size_t count(FindingKind kind) const noexcept;
    // "none", or the kinds reported with how often, in declaration order: "SharpCornerBendDoesNotFit x2, ...".
    std::string summary() const;

    // The enamel gate's verdict of each judged conductor build that finished, in order. A build that threw left none,
    // and neither did a display drawing.
    const std::vector<EnamelGateVerdict>& gateVerdicts() const noexcept { return m_gateVerdicts; }
    // All of them as one: Certified only when at least one build finished and every one was certified; otherwise the
    // first verdict that is not Certified, and NotRun when no build finished.
    EnamelGateVerdict gateVerdict() const noexcept;

  private:
    friend class FindingReport;
    friend void recordEnamelGateVerdict(EnamelGateVerdict verdict);
    std::vector<Finding> m_findings;
    std::vector<EnamelGateVerdict> m_gateVerdicts;
    FindingLog* m_outer = nullptr;
};

// One finding being written. Text is streamed into it; when it goes out of scope (the end of the statement) the line
// "[<source>] FINDING: <text>" -- or "[<source>] FINDING (<note>): <text>" -- is printed to stderr and the finding is
// recorded. Made by mvb::finding(...), never kept.
class FindingReport {
  public:
    FindingReport(FindingKind kind, std::string who, std::string_view source, std::string_view note,
                  std::optional<RefusalReason> refusal);
    ~FindingReport();
    FindingReport(const FindingReport&) = delete;
    FindingReport& operator=(const FindingReport&) = delete;

    template <class T>
    FindingReport& operator<<(const T& value) {
        m_text << value;
        return *this;
    }
    FindingReport& operator<<(std::ostream& (*manipulator)(std::ostream&)) {
        m_text << manipulator;
        return *this;
    }

  private:
    Finding m_finding;
    std::string m_source, m_note;
    std::ostringstream m_text;
};

// Called by the conductor builder where it publishes a finished build's gate verdict: recorded in every log alive.
void recordEnamelGateVerdict(EnamelGateVerdict verdict);

// THE way to report a finding: `mvb::finding(kind, who) << "what is not as planned" << number << "...";`
// `who` is the conductor's (or part's) name where the site knows it. `source` is the module named in the printed
// line. `note` is the parenthesis after the word FINDING: the debug drawing says there why the line is not a refusal.
// `refusal` is the reason the product drawing refuses with at this place, for the debug-drawing kinds that have one,
// or the reason the mesh export refuses what is drawn here with.
inline FindingReport finding(FindingKind kind, std::string who = {}, std::string_view source = "ConductorBuilder",
                             std::string_view note = {}, std::optional<RefusalReason> refusal = std::nullopt) {
    return FindingReport(kind, std::move(who), source, note, refusal);
}

}  // namespace mvb

#pragma once
// Whether two wires share copper, or enamel, where a wire's section is not a circle (ABT #3794).
// A flat wire's section has an orientation, so the distance between two centrelines says nothing by itself: the bodies
// are compared as the solids are built, section by section along the path. Every stretch of wire lies inside the convex
// hull of its two end sections grown by a proven bound of how far it leaves that hull (its sag). Two stretches whose
// grown hulls are parted by a plane are clear; two whose hulls interpenetrate by more than the sag can account for
// overlap; anything else is cut in half and asked again.
#include "mvb/DisplayTube.h"

#include <cstddef>
#include <optional>
#include <string>
#include <vector>

namespace mvb {

// One wire: its pieces with the orientation of their section (displayPiecesOf), and the envelope that is judged.
struct SectionWire {
    std::vector<TubePiece> pieces;
    // The section: a width x height rectangle whose corners have cornerRadius, or (round) a circle of `radius`.
    bool round = false;
    double width = 0.0, height = 0.0, cornerRadius = 0.0, radius = 0.0;   // [m]
};

// Between the depth that is still contact (the resolution) and the depth that is always reported there has to be room: wires
// that overlap by exactly the limit are otherwise cut for ever. Half of the 1 nm grid MKF writes its coordinates on.
constexpr double kSectionClearanceBand = 0.5e-9;   // [m]

enum class SectionClearance {
    Clear,      // proven: they overlap nowhere by more than the resolution and the band
    Overlap,    // proven: they overlap by more than the resolution, at the pieces and the point named
    Undecided,  // the work allowed was used up before either was proven
};

struct SectionClearanceResult {
    SectionClearance verdict = SectionClearance::Undecided;
    // Where: the overlap, or the pair that could not be decided. Indices into `pieces`.
    size_t pieceA = 0, pieceB = 0;
    gp_XYZ at{0, 0, 0};
    double depth = 0.0;      // Overlap: how far the two hulls found interpenetrate at least [m]
    size_t comparisons = 0;  // hull pairs compared
};

// `resolution` [m]: an interpenetration up to it is contact (up to kSectionClearanceBand more may be). `allowed`: the hull pairs that may be compared.
SectionClearanceResult sectionClearance(const SectionWire& a, const SectionWire& b, double resolution, size_t allowed);

// One wire against itself. Two points closer ALONG the wire than `alongExempt` [m] are the same stretch of wire and are
// not compared; every other pair of points is, also those of one piece or of two pieces that join.
SectionClearanceResult sectionClearanceToItself(const SectionWire& wire, double alongExempt, double resolution, size_t allowed);

}  // namespace mvb

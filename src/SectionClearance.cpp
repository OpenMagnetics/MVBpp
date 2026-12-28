#include "mvb/SectionClearance.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <memory>
#include <numbers>
#include <stdexcept>

namespace mvb {
namespace {

constexpr double kPi = std::numbers::pi;

// Bounds of a piece's centreline over its whole parameter: its speed and its second, third and fourth derivatives.
struct Rates {
    double first = 0.0, second = 0.0, third = 0.0, fourth = 0.0;
};

Rates ratesOf(const Primitive& pr) {
    Rates k;
    switch (pr.kind) {
        case Primitive::SEG:
            k.first = pr.seg.a.Distance(pr.seg.b);
            return k;
        case Primitive::ARC3: {
            const double r = pr.arc.v0.Modulus(), s = std::abs(pr.arc.sweep);
            k = {r * s, r * s * s, r * s * s * s, r * s * s * s * s};
            return k;
        }
        case Primitive::SPIRAL: {
            const Spiral& sp = pr.spiral;
            const double s = std::abs(sp.az1 - sp.az0), dr = std::abs(sp.r1 - sp.r0), dy = std::abs(sp.y1 - sp.y0);
            const double r = std::max(std::abs(sp.r0), std::abs(sp.r1));
            // The largest derivatives of the radius' and of the height's share of their change, first to fourth.
            std::array<double, 4> ofR{1.0, 0.0, 0.0, 0.0}, ofY = ofR;
            if (sp.blend) {
                for (int n = 0; n < 4; ++n) ofR[n] = ofY[n] = 0.5 * std::pow(kPi, n + 1);
            } else {
                // Linear radius; the height is quadratic at most on each side of the piece's break (see breaksOf).
                ofY[0] = std::max(std::abs(spiralHeightFracRate(sp, 0.0)), std::abs(spiralHeightFracRate(sp, 1.0)));
                ofY[1] = std::abs(spiralHeightFracCurvature(sp, 0.0));
            }
            // r(t) times a unit vector turning at the rate s: Leibniz, term by term.
            const double r1 = dr * ofR[0], r2 = dr * ofR[1], r3 = dr * ofR[2], r4 = dr * ofR[3];
            k.first = r1 + r * s + dy * ofY[0];
            k.second = r2 + 2.0 * r1 * s + r * s * s + dy * ofY[1];
            k.third = r3 + 3.0 * r2 * s + 3.0 * r1 * s * s + r * s * s * s + dy * ofY[2];
            k.fourth = r4 + 4.0 * r3 * s + 6.0 * r2 * s * s + 4.0 * r1 * s * s * s + r * s * s * s * s + dy * ofY[3];
            return k;
        }
        case Primitive::BLEND: {
            const gp_XYZ d = pr.blendc.b.XYZ() - pr.blendc.a.XYZ();
            const double along = d.Dot(pr.blendc.u), across = (d - pr.blendc.u * along).Modulus();
            k.first = std::abs(along) + 0.5 * kPi * across;
            k.second = 0.5 * kPi * kPi * across;
            k.third = 0.5 * std::pow(kPi, 3) * across;
            k.fourth = 0.5 * std::pow(kPi, 4) * across;
            return k;
        }
    }
    throw std::runtime_error("sectionClearance: unsupported path piece kind");
}

// Bounds of the first three derivatives of the unit vector V / |V|, from a lower bound of |V| and upper bounds of the
// derivatives of V. With a, b, c those over |V|, they are a, b + 3 a^2 and 2 c + 18 a b + 36 a^3.
struct Turning {
    double first = 0.0, second = 0.0, third = 0.0;
};
std::optional<Turning> turningOf(double least, double v1, double v2, double v3) {
    if (!(least > 0.0)) return std::nullopt;
    const double a = v1 / least, b = v2 / least, c = v3 / least;
    return Turning{a, b + 3.0 * a * a, 2.0 * c + 18.0 * a * b + 36.0 * a * a * a};
}

// Where inside a piece its height's curvature jumps (a climb folded into the run after it): no stretch spans it.
std::vector<double> breaksOf(const Primitive& pr) {
    if (pr.kind == Primitive::SPIRAL && !pr.spiral.blend && !pr.spiral.levelOut && pr.spiral.easeIn > 0.0 && pr.spiral.easeIn < 1.0)
        return {0.0, pr.spiral.easeIn, 1.0};
    return {0.0, 1.0};
}

using Corners = std::array<gp_XYZ, 4>;

// A stretch of wire: the hull of the corners of its two end sections, grown by `grown` (the section's own rounding) and
// by its sag. A corner wedge between two pieces is one too, of no sag and no children.
struct Stretch {
    size_t piece = 0;
    double t0 = 0.0, t1 = 0.0;
    double from = 0.0, to = 0.0;   // along the wire [m]
    Corners c0, c1;
    gp_XYZ centre{0, 0, 0};
    double reach = 0.0;            // the farthest corner from the centre
    gp_XYZ along, across, up;      // the frame at the middle: candidate directions for a parting plane
    // How far the wire leaves the hull. Every point of the section moves along a curve q(t); against its chord it stands
    // off by at most |bow . n| in a direction n, bow being its offset at the middle, plus `beyond`: a curve with a
    // bounded third derivative stays that close to the parabola through its two ends and its middle.
    Corners bow{};
    double beyond = 0.0, sag = 0.0;   // sag: over all directions
    // How far the hull may bulge past the metal: a side of the stretch is a ruled face between two section edges, and it
    // and the hull both lie in the tetrahedron of its four corners, as thick as its two diagonals are apart.
    double bulge = 0.0;
    bool divisible = true;
    std::unique_ptr<Stretch> left, right;
};

class Wire {
public:
    explicit Wire(const SectionWire& w) : wire(w) {
        if (w.round ? !(w.radius > 0.0) : !(w.width > 0.0 && w.height > 0.0))
            throw std::runtime_error("sectionClearance: a wire without a section");
        if (!w.round && (w.cornerRadius < 0.0 || w.cornerRadius > 0.5 * std::min(w.width, w.height) + 1e-12))
            throw std::runtime_error("sectionClearance: the section's corner radius does not fit it");
        grown = w.round ? w.radius : w.cornerRadius;
        halfWidth = w.round ? 0.0 : std::max(0.0, 0.5 * w.width - w.cornerRadius);
        halfHeight = w.round ? 0.0 : std::max(0.0, 0.5 * w.height - w.cornerRadius);
        double at = 0.0;
        for (size_t i = 0; i < w.pieces.size(); ++i) {
            const TubePiece& piece = w.pieces[i];
            if (!w.round && !piece.oriented) throw std::runtime_error("sectionClearance: '" + piece.prim.label + "' of a flat wire has no orientation");
            rates.push_back(ratesOf(piece.prim));
            // The piece's length, from its speed at the midpoints of 64 equal steps: only the along-the-wire exemption reads it.
            double length = 0.0;
            gp_XYZ last = pathStation(piece.prim, 0.0).point;
            for (int k = 1; k <= 64; ++k) {
                const gp_XYZ next = pathStation(piece.prim, k / 64.0).point;
                length += (next - last).Modulus();
                last = next;
            }
            start.push_back(at);
            lengths.push_back(length);
            const std::vector<double> breaks = breaksOf(piece.prim);
            for (size_t k = 0; k + 1 < breaks.size(); ++k) roots.push_back(stretch(i, breaks[k], breaks[k + 1]));
            at += length;
        }
        // A corner two pieces meet at: each runs on to the plane that bisects it.
        if (!w.round)
            for (size_t i = 0; i + 1 < w.pieces.size(); ++i) addCorner(i);
    }

    std::vector<std::unique_ptr<Stretch>> roots;
    double grown = 0.0;

    void split(Stretch& s) {
        if (s.left) return;
        const double middle = 0.5 * (s.t0 + s.t1);
        s.left = stretch(s.piece, s.t0, middle);
        s.right = stretch(s.piece, middle, s.t1);
    }

    const TubePiece& pieceOf(const Stretch& s) const { return wire.pieces[s.piece]; }
    double halfWide() const { return halfWidth; }
    double halfHigh() const { return halfHeight; }

private:
    const SectionWire& wire;
    double halfWidth = 0.0, halfHeight = 0.0;
    std::vector<Rates> rates;
    std::vector<double> start, lengths;

    // The section's axes at a station, as rectProfileWire (square) or a fixed binormal (upright) lays them.
    bool frame(const TubePiece& piece, double t, const gp_XYZ& tangent, gp_XYZ& across, gp_XYZ& up) const {
        const gp_XYZ axial = piece.axialStart * (1.0 - t) + piece.axialEnd * t;
        across = tangent.Crossed(axial);
        if (across.Modulus() < 1e-9 || axial.Modulus() < 1e-9) return false;
        across.Normalize();
        up = piece.upright ? axial / axial.Modulus() : across.Crossed(tangent);
        return true;
    }

    Corners section(size_t i, double t) const {
        const PathStation s = pathStation(wire.pieces[i].prim, t);
        gp_XYZ across(0, 0, 0), up(0, 0, 0);
        if (!wire.round && !frame(wire.pieces[i], t, s.tangent, across, up))
            throw std::runtime_error("sectionClearance: '" + wire.pieces[i].prim.label + "' runs along its own section's height");
        const gp_XYZ w = across * halfWidth, h = up * halfHeight;
        return {s.point - w - h, s.point + w - h, s.point + w + h, s.point - w + h};
    }

    // The bound of the third derivative over the stretch [t0, t1] of every point q = p + u across + v up of the section.
    // Infinite where the section's frame cannot be bounded over a stretch this long.
    double thirdOf(size_t i, double t0, double t1) const {
        const TubePiece& piece = wire.pieces[i];
        const Rates& k = rates[i];
        if (wire.round) return k.third;
        const double half = 0.5 * (t1 - t0), t = 0.5 * (t0 + t1);
        const PathStation mid = pathStation(piece.prim, t);
        const gp_XYZ change = piece.axialEnd - piece.axialStart, axial = piece.axialStart + change * t;
        const double most = std::max(piece.axialStart.Modulus(), piece.axialEnd.Modulus()), twist = change.Modulus();
        // across: the direction of V = p' x axial, axial being linear in t
        const double v1 = k.second * most + k.first * twist, v2 = k.third * most + 2.0 * k.second * twist, v3 = k.fourth * most + 3.0 * k.third * twist;
        const auto across = turningOf(mid.rate.Crossed(axial).Modulus() - half * v1, v1, v2, v3);
        if (!across) return std::numeric_limits<double>::infinity();
        double up = 0.0;
        if (piece.upright) {
            const auto own = turningOf(axial.Modulus() - half * twist, twist, 0.0, 0.0);
            if (!own) return std::numeric_limits<double>::infinity();
            up = own->third;
        } else {   // up = across x tangent
            const auto tangent = turningOf(mid.rate.Modulus() - half * k.second, k.second, k.third, k.fourth);
            if (!tangent) return std::numeric_limits<double>::infinity();
            up = across->third + 3.0 * across->second * tangent->first + 3.0 * across->first * tangent->second + tangent->third;
        }
        return k.third + halfWidth * across->third + halfHeight * up;
    }

    static void bound(Stretch& s) {
        s.centre = gp_XYZ(0, 0, 0);
        for (int k = 0; k < 4; ++k) s.centre += s.c0[k] + s.c1[k];
        s.centre /= 8.0;
        s.reach = s.bulge = 0.0;
        for (int k = 0; k < 4; ++k) {
            const int m = (k + 1) % 4;
            const gp_XYZ normal = (s.c1[m] - s.c0[k]).Crossed(s.c1[k] - s.c0[m]);
            const double size = normal.Modulus();
            if (size > 0.0) s.bulge = std::max(s.bulge, std::abs((s.c0[m] - s.c0[k]).Dot(normal)) / size);
        }
        for (int k = 0; k < 4; ++k) s.reach = std::max({s.reach, (s.c0[k] - s.centre).Modulus(), (s.c1[k] - s.centre).Modulus()});
    }

    std::unique_ptr<Stretch> stretch(size_t i, double t0, double t1) const {
        auto s = std::make_unique<Stretch>();
        s->piece = i;
        s->t0 = t0;
        s->t1 = t1;
        s->from = start[i] + lengths[i] * t0;
        s->to = start[i] + lengths[i] * t1;
        s->c0 = section(i, t0);
        s->c1 = section(i, t1);
        const PathStation mid = pathStation(wire.pieces[i].prim, 0.5 * (t0 + t1));
        s->along = mid.tangent;
        if (wire.round || !frame(wire.pieces[i], 0.5 * (t0 + t1), mid.tangent, s->across, s->up)) {
            const gp_XYZ aside = std::abs(s->along.Y()) < 0.9 ? gp_XYZ(0, 1, 0) : gp_XYZ(1, 0, 0);
            s->across = s->along.Crossed(aside);
            s->across.Normalize();
            s->up = s->across.Crossed(s->along);
        }
        const Corners middle = section(i, 0.5 * (t0 + t1));
        for (int k = 0; k < 4; ++k) {
            s->bow[k] = middle[k] - (s->c0[k] + s->c1[k]) * 0.5;
            s->sag = std::max(s->sag, s->bow[k].Modulus());
        }
        // Three-point interpolation over a span L: at most L^3 / (72 sqrt(3)) of the third derivative.
        const double span = t1 - t0;
        s->beyond = span * span * span / (72.0 * std::sqrt(3.0)) * thirdOf(i, t0, t1);
        s->sag += s->beyond;
        bound(*s);
        return s;
    }

    void addCorner(size_t i) {
        const PathStation end = pathStation(wire.pieces[i].prim, 1.0), next = pathStation(wire.pieces[i + 1].prim, 0.0);
        if ((end.point - next.point).Modulus() > 1e-9) return;   // not a joint: the next piece starts elsewhere
        // The one's end section is the other's start section: nothing between them, whatever the climb does there.
        const Corners ending = section(i, 1.0), starting = section(i + 1, 0.0);
        bool shared = true;
        for (int k = 0; k < 4; ++k) shared = shared && (ending[k] - starting[k]).Modulus() <= 1e-9;
        if (shared) return;
        gp_XYZ bisector = end.tangent + next.tangent;
        const double size = bisector.Modulus();
        if (size > 2.0 * (1.0 - 1e-12)) return;   // one runs on into the other
        if (size < 1e-6)
            throw std::runtime_error("sectionClearance: the wire folds back on itself between '" + wire.pieces[i].prim.label + "' and '" +
                                     wire.pieces[i + 1].prim.label + "'");
        bisector /= size;
        const auto wedge = [&](size_t piece, double t, const PathStation& s, double at) {
            auto w = std::make_unique<Stretch>();
            w->piece = piece;
            w->t0 = w->t1 = t;
            w->from = w->to = at;
            w->c0 = w->c1 = section(piece, t);
            const double slope = bisector.Dot(s.tangent);
            for (auto& q : w->c1) q += s.tangent * (bisector.Dot(s.point - q) / slope);
            w->along = s.tangent;
            if (!frame(wire.pieces[piece], t, s.tangent, w->across, w->up)) throw std::logic_error("sectionClearance: a wedge without a frame");
            w->divisible = false;
            bound(*w);
            roots.push_back(std::move(w));
        };
        wedge(i, 1.0, end, start[i] + lengths[i]);
        wedge(i + 1, 0.0, next, start[i + 1]);
    }
};

// The widest gap between two stretches over the candidate directions, sags and rounding taken off; negative: none
// parts them, and the hulls themselves interpenetrate by `hulls` (rounding included, sags not) in every direction tried.
struct Gap {
    double proven = -std::numeric_limits<double>::infinity();
    double hulls = -std::numeric_limits<double>::infinity();
};

Gap gapBetween(const Stretch& a, const Stretch& b, double grown, double enough) {
    Gap gap;
    const auto along = [&](gp_XYZ n) {
        const double size = n.Modulus();
        if (size < 1e-12) return false;
        n /= size;
        double aLo = std::numeric_limits<double>::infinity(), aHi = -aLo, bLo = aLo, bHi = -aLo;
        for (int k = 0; k < 4; ++k) {
            const double p = n.Dot(a.c0[k] - a.centre), q = n.Dot(a.c1[k] - a.centre);
            const double r = n.Dot(b.c0[k] - a.centre), s = n.Dot(b.c1[k] - a.centre);
            aLo = std::min({aLo, p, q});
            aHi = std::max({aHi, p, q});
            bLo = std::min({bLo, r, s});
            bHi = std::max({bHi, r, s});
        }
        const double apart = std::max(bLo - aHi, aLo - bHi) - grown;
        gap.hulls = std::max(gap.hulls, apart);
        double bowA = 0.0, bowB = 0.0;
        for (int k = 0; k < 4; ++k) {
            bowA = std::max(bowA, std::abs(n.Dot(a.bow[k])));
            bowB = std::max(bowB, std::abs(n.Dot(b.bow[k])));
        }
        gap.proven = std::max(gap.proven, apart - bowA - bowB - a.beyond - b.beyond);
        return gap.proven >= enough;
    };
    if (along(gp_XYZ(0, 1, 0))) return gap;
    if (along(b.centre - a.centre)) return gap;
    const std::array<gp_XYZ, 3> fa{a.across, a.up, a.along}, fb{b.across, b.up, b.along};
    for (const auto& n : fa) if (along(n)) return gap;
    for (const auto& n : fb) if (along(n)) return gap;
    for (const auto& n : fa)
        for (const auto& m : fb)
            if (along(n.Crossed(m))) return gap;
    return gap;
}

class Search {
public:
    Search(Wire& a, Wire& b, bool same, double exempt, double resolution, size_t allowed)
        : a(a), b(b), same(same), exempt(exempt), resolution(resolution), allowed(allowed), grown(a.grown + b.grown) {}

    SectionClearanceResult run() {
        result.verdict = SectionClearance::Clear;
        for (size_t i = 0; i < a.roots.size() && !finished; ++i)
            for (size_t j = same ? i : 0; j < b.roots.size() && !finished; ++j) compare(*a.roots[i], *b.roots[j]);
        return result;
    }

private:
    Wire& a;
    Wire& b;
    bool same;
    double exempt, resolution;
    size_t allowed;
    double grown;
    bool finished = false;
    SectionClearanceResult result;

    void finish(SectionClearance verdict, const Stretch& s, const Stretch& t, double depth) {
        result.verdict = verdict;
        result.pieceA = s.piece;
        result.pieceB = t.piece;
        result.at = (s.centre + t.centre) * 0.5;
        result.depth = depth;
        finished = true;
    }

    // TURN AGAINST TURN, EXACTLY. Two pieces of constant radius about one axis, both with their section's height on it
    // (a flat coil's own turns), are boxes side by side in (radius, azimuth, height): they share volume where, at one
    // azimuth, both their heights and their radii do. Their heights are quadratic in azimuth at most, so the least
    // distance is read off, and full contact round a whole lap, whose faces no plane parts, costs one comparison.
    // Nothing for a pair that is not one.
    std::optional<double> coaxialGap(const Stretch& s, const Stretch& t, gp_XYZ& at) const {
        if (!s.divisible || !t.divisible) return std::nullopt;
        const TubePiece &p = a.pieceOf(s), &q = b.pieceOf(t);
        const auto turn = [](const TubePiece& x) {
            return x.prim.kind == Primitive::SPIRAL && !x.prim.spiral.blend && x.prim.spiral.r0 == x.prim.spiral.r1 && x.oriented && x.upright &&
                   std::hypot(x.axialStart.X(), x.axialStart.Z()) == 0.0 && std::hypot(x.axialEnd.X(), x.axialEnd.Z()) == 0.0;
        };
        if (!turn(p) || !turn(q)) return std::nullopt;
        const Spiral &u = p.prim.spiral, &v = q.prim.spiral;
        if (u.cx != v.cx || u.cz != v.cz || u.az0 == u.az1 || v.az0 == v.az1) return std::nullopt;
        const auto azimuth = [](const Spiral& h, double x) { return h.az0 + (h.az1 - h.az0) * x; };
        const auto height = [](const Spiral& h, double az) { return h.y0 + (h.y1 - h.y0) * spiralHeightFrac(h, (az - h.az0) / (h.az1 - h.az0)); };
        const auto [uLo, uHi] = std::minmax({azimuth(u, s.t0), azimuth(u, s.t1)});
        const auto [vLo, vHi] = std::minmax({azimuth(v, t.t0), azimuth(v, t.t1)});
        const double beside = std::abs(u.r0 - v.r0) - a.halfWide() - b.halfWide();
        double least = std::numeric_limits<double>::infinity();
        for (int lap = static_cast<int>(std::floor((uLo - vHi) / (2.0 * kPi))); lap <= std::ceil((uHi - vLo) / (2.0 * kPi)); ++lap) {
            if (&s == &t && lap == 0) continue;   // the wire itself
            const double shift = 2.0 * kPi * lap, lo = std::max(uLo, vLo + shift), hi = std::min(uHi, vHi + shift);
            if (!(hi - lo > 1e-12)) continue;     // they share no azimuth, or one plane of it
            const auto position = [](const Stretch& x, const Spiral& h, double az) {
                return x.from + (x.to - x.from) * (((az - h.az0) / (h.az1 - h.az0)) - x.t0) / (x.t1 - x.t0);
            };
            const double middle = 0.5 * (lo + hi);
            if (same && std::abs(position(s, u, middle) - position(t, v, middle - shift)) < exempt) continue;
            const auto apart = [&](double az) { return height(u, az) - height(v, az - shift); };
            // The difference is a parabola through three points; its extreme and its zero are where |difference| is least.
            const double d0 = apart(lo), dm = apart(middle), d1 = apart(hi);
            const double c2 = 2.0 * (d0 + d1 - 2.0 * dm), c1 = d1 - d0 - c2;   // over x in [0, 1]
            double nearest = std::min(std::abs(d0), std::abs(d1)), where = std::abs(d0) <= std::abs(d1) ? lo : hi;
            if (c2 != 0.0) {
                const double x = -0.5 * c1 / c2;
                if (x > 0.0 && x < 1.0) {
                    const double d = d0 + x * (c1 + c2 * x);
                    if (d * d0 <= 0.0) nearest = 0.0;
                    if (std::abs(d) < nearest) nearest = std::abs(d);
                    if (nearest < std::min(std::abs(d0), std::abs(d1))) where = lo + x * (hi - lo);
                }
            }
            if (d0 * d1 <= 0.0) nearest = 0.0;
            const double over = nearest - a.halfHigh() - b.halfHigh();
            const double gap = (over > 0.0 && beside > 0.0 ? std::hypot(over, beside) : std::max(over, beside)) - grown;
            if (gap < least) {
                least = gap;
                at = gp_XYZ(u.cx + 0.5 * (u.r0 + v.r0) * std::cos(where), 0.5 * (height(u, where) + height(v, where - shift)),
                            u.cz - 0.5 * (u.r0 + v.r0) * std::sin(where));
            }
        }
        return least;
    }

    void compare(Stretch& s, Stretch& t) {
        if (finished) return;
        // Along one wire: how far apart the nearest and the farthest points of the two stretches are.
        bool partlyExempt = false;
        if (same) {
            const double nearest = std::max({0.0, t.from - s.to, s.from - t.to});
            const double farthest = std::max(t.to - s.from, s.to - t.from);
            if (farthest <= exempt) return;
            partlyExempt = nearest < exempt;
        }
        if (++result.comparisons > allowed) return finish(SectionClearance::Undecided, s, t, 0.0);
        gp_XYZ at;
        if (const auto exact = coaxialGap(s, t, at)) {
            if (*exact >= -(resolution + kSectionClearanceBand)) return;
            finish(SectionClearance::Overlap, s, t, -*exact);
            result.at = at;
            return;
        }
        const double apart = (s.centre - t.centre).Modulus() - s.reach - t.reach - grown;
        if (apart - s.sag - t.sag >= -(resolution + kSectionClearanceBand)) return;
        if (&s != &t && std::isfinite(s.sag + t.sag)) {
            const Gap gap = gapBetween(s, t, grown, -(resolution + kSectionClearanceBand));
            if (gap.proven >= -(resolution + kSectionClearanceBand)) return;
            // The wire fills its hull but for the hull's bulge and the sag: hulls that share more than that share metal.
            const double depth = -gap.hulls - 2.0 * (s.sag + t.sag) - (s.bulge + t.bulge);
            if (!partlyExempt && depth > resolution) return finish(SectionClearance::Overlap, s, t, depth);
        }
        if (&s == &t) {
            if (!s.divisible) return;
            a.split(s);
            compare(*s.left, *s.left);
            compare(*s.left, *s.right);
            compare(*s.right, *s.right);
            return;
        }
        // Straddling the exemption's edge, down to a hundredth of it: the same stretch of wire.
        const double ls = s.to - s.from, lt = t.to - t.from;
        if (partlyExempt && std::max(ls, lt) < 0.01 * exempt) return;
        const bool cutFirst = s.divisible && (!t.divisible || ls >= lt);
        // Shorter than the band that parts the two verdicts and still open: cutting further says nothing.
        if (std::max(ls, lt) < kSectionClearanceBand) return finish(SectionClearance::Undecided, s, t, 0.0);
        if (cutFirst) {
            a.split(s);
            compare(*s.left, t);
            compare(*s.right, t);
        } else if (t.divisible) {
            b.split(t);
            compare(s, *t.left);
            compare(s, *t.right);
        } else if (!partlyExempt) {
            finish(SectionClearance::Undecided, s, t, 0.0);
        }
    }
};

}  // namespace

SectionClearanceResult sectionClearance(const SectionWire& a, const SectionWire& b, double resolution, size_t allowed) {
    Wire wa(a), wb(b);
    return Search(wa, wb, false, 0.0, resolution, allowed).run();
}

SectionClearanceResult sectionClearanceToItself(const SectionWire& wire, double alongExempt, double resolution, size_t allowed) {
    Wire w(wire);
    return Search(w, w, true, alongExempt, resolution, allowed).run();
}

}  // namespace mvb

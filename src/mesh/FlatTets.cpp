#include "mvb/mesh/FlatTets.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <optional>
#include <set>
#include <stdexcept>
#include <unordered_map>
namespace mvb::mesh {
namespace {
using V = std::array<double, 3>;
using T4 = std::array<std::size_t, 4>;
using F3 = std::array<std::size_t, 3>;
V sub(const V& a, const V& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
V cross(const V& a, const V& b) { return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]}; }
double dot(const V& a, const V& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
double norm(const V& a) { return std::sqrt(dot(a, a)); }
double vol6(const V& a, const V& b, const V& c, const V& d) { return dot(sub(b, a), cross(sub(c, a), sub(d, a))); }
constexpr int kFace[4][3] = {{1, 3, 2}, {0, 2, 3}, {0, 3, 1}, {0, 1, 2}};   // vol6(face, opposite node) > 0
F3 sorted(F3 f) { std::sort(f.begin(), f.end()); return f; }

}  // namespace mvb::mesh

double tet_volume(const V& a, const V& b, const V& c, const V& d) { return vol6(a, b, c, d) / 6.0; }

double tet_gamma(const V& a, const V& b, const V& c, const V& d) {
    const double v = vol6(a, b, c, d) / 6.0;
    const V ab = sub(b, a), ac = sub(c, a), ad = sub(d, a), bc = sub(c, b), bd = sub(d, b), cd = sub(d, c);
    const double area = (norm(cross(ab, ac)) + norm(cross(ab, ad)) + norm(cross(ac, ad)) + norm(cross(bc, bd))) / 2.0;
    const double p = norm(ab) * norm(cd), q = norm(ac) * norm(bd), r = norm(ad) * norm(bc);
    const double s = (p + q + r) * (p + q - r) * (p - q + r) * (-p + q + r);
    if (!(s > 0.0) || !(area > 0.0)) return 0.0;
    return 3.0 * (3.0 * v / area) * 24.0 * std::abs(v) / std::sqrt(s);
}

FlatTetRefill refill_flat_tets(TetMesh& m, double bound, double wanted, std::size_t most) {
    if (!(bound > 0.0 && bound <= wanted && wanted < 1.0)) throw std::invalid_argument("refill_flat_tets: 0 < bound <= wanted < 1 is needed");
    if (m.region.size() != m.tets.size()) throw std::invalid_argument("refill_flat_tets: one region per tet is needed");
    FlatTetRefill out;
    const std::size_t given = m.tets.size();
    std::vector<std::size_t> flat;
    for (std::size_t i = 0; i < m.tets.size(); ++i) {
        const auto& t = m.tets[i];
        if (tet_gamma(m.nodes[t[0]], m.nodes[t[1]], m.nodes[t[2]], m.nodes[t[3]]) < bound) flat.push_back(i);
    }
    out.flat = flat.size();
    if (flat.empty()) return out;
    // the tets at each node
    std::vector<std::size_t> first(m.nodes.size() + 1, 0);
    for (const auto& t : m.tets) for (auto n : t) ++first[n + 1];
    for (std::size_t n = 1; n < first.size(); ++n) first[n] += first[n - 1];
    std::vector<unsigned> at(first.back());
    { auto fill = first; for (std::size_t i = 0; i < m.tets.size(); ++i) for (auto n : m.tets[i]) at[fill[n]++] = static_cast<unsigned>(i); }
    std::unordered_map<std::size_t, std::vector<std::size_t>> more;   // tets made here, by node
    std::vector<char> gone(m.tets.size(), 0);
    const std::size_t oldNodes = m.nodes.size();
    std::vector<std::array<std::size_t, 2>> held = m.held;
    for (auto& e : held) if (e[0] > e[1]) std::swap(e[0], e[1]);
    std::sort(held.begin(), held.end());
    const auto across = [&](std::size_t t, const F3& f) -> std::optional<std::size_t> {
        const auto test = [&](std::size_t o) {
            if (o == t || gone[o]) return false;
            const auto& q = m.tets[o];
            for (auto n : f) if (std::find(q.begin(), q.end(), n) == q.end()) return false;
            return true;
        };
        if (f[0] < oldNodes) for (std::size_t k = first[f[0]]; k < first[f[0] + 1]; ++k) if (test(at[k])) return at[k];
        if (const auto it = more.find(f[0]); it != more.end()) for (auto o : it->second) if (test(o)) return o;
        return std::nullopt;
    };
    struct Hole { std::vector<std::size_t> tets; std::vector<F3> faces; double worst = -1.0; V p{}; };
    const auto holeFrom = [&](std::size_t start, const V& p, double least) -> std::optional<Hole> {
        struct Side { F3 f; std::size_t t; };
        Hole h;
        h.p = p;
        std::vector<Side> open;
        const auto take = [&](std::size_t t) {
            h.tets.push_back(t);
            const auto& q = m.tets[t];
            for (const auto& k : kFace) {
                const F3 f{q[k[0]], q[k[1]], q[k[2]]};
                const F3 s = sorted(f);
                const auto it = std::find_if(open.begin(), open.end(), [&](const Side& o) { return sorted(o.f) == s; });
                if (it != open.end()) open.erase(it); else open.push_back({f, t});
            }
        };
        take(start);
        for (;;) {
            // the side that serves the new node worst is passed first
            double worst = 2.0;
            std::size_t at = 0;
            for (std::size_t k = 0; k < open.size(); ++k) {
                const auto& f = open[k].f;
                const double g = tet_gamma(m.nodes[f[0]], m.nodes[f[1]], m.nodes[f[2]], p);
                if (g < worst) { worst = g; at = k; }
            }
            if (worst >= least) { h.worst = worst; break; }
            if (h.tets.size() >= most) return std::nullopt;
            const auto next = across(open[at].t, open[at].f);
            if (!next || m.region[*next] != m.region[start]) return std::nullopt;
            take(*next);
        }
        // nothing may be lost inside: its nodes, its held edges, its volume
        std::set<std::size_t> skin;
        std::set<std::array<std::size_t, 2>> edges;
        double inside = 0.0, filled = 0.0;
        for (const auto& s : open) {
            h.faces.push_back(s.f);
            const F3 f = sorted(s.f);
            for (auto n : f) skin.insert(n);
            edges.insert({f[0], f[1]}); edges.insert({f[0], f[2]}); edges.insert({f[1], f[2]});
            filled += vol6(m.nodes[s.f[0]], m.nodes[s.f[1]], m.nodes[s.f[2]], p);
        }
        for (auto t : h.tets) {
            const auto& q = m.tets[t];
            inside += vol6(m.nodes[q[0]], m.nodes[q[1]], m.nodes[q[2]], m.nodes[q[3]]);
            for (int a = 0; a < 4; ++a) {
                if (!skin.count(q[a])) return std::nullopt;
                for (int b = a + 1; b < 4; ++b) {
                    const std::array<std::size_t, 2> e{std::min(q[a], q[b]), std::max(q[a], q[b])};
                    if (!edges.count(e) && std::binary_search(held.begin(), held.end(), e)) return std::nullopt;
                }
            }
        }
        if (std::abs(inside - filled) > 1e-9 * std::abs(inside)) return std::nullopt;
        return h;
    };
    for (const auto start : flat) {
        if (gone[start]) continue;
        const auto q = m.tets[start];
        // where the new node may start from: the middles of the tets about the flat one
        std::vector<std::size_t> near{start};
        for (std::size_t k = 0; k < near.size() && near.size() < 40; ++k)
            for (const auto& f : kFace)
                if (const auto o = across(near[k], {m.tets[near[k]][f[0]], m.tets[near[k]][f[1]], m.tets[near[k]][f[2]]});
                    o && m.region[*o] == m.region[start] && std::find(near.begin(), near.end(), *o) == near.end())
                    near.push_back(*o);
        double size = 0.0;
        for (int a = 0; a < 4; ++a) for (int b = a + 1; b < 4; ++b) { const V d = sub(m.nodes[q[a]], m.nodes[q[b]]); size = std::max(size, std::sqrt(dot(d, d))); }
        std::optional<Hole> best;
        const auto attempt = [&](const V& p) {
            const double floor = best ? best->worst * 1.0001 : bound;
            bool better = false;
            for (double least = floor; least <= wanted * 2.0; least = std::max(least * 2.0, floor)) {
                auto h = holeFrom(start, p, least);
                if (!h) break;
                if (!best || h->worst > best->worst) { best = std::move(h); better = true; }
                least = std::max(least, best->worst);
            }
            return better;
        };
        for (const auto t : near) {
            const auto& r = m.tets[t];
            V p{};
            for (auto n : r) for (int k = 0; k < 3; ++k) p[k] += 0.25 * m.nodes[n][k];
            attempt(p);
        }
        if (best)
            for (double step = 0.2 * size; step > 0.004 * size && best->worst < wanted; step *= 0.5)
                for (bool moved = true; moved && best->worst < wanted;) {
                    moved = false;
                    for (int k = 0; k < 3; ++k) for (double s : {-step, step}) { V p = best->p; p[k] += s; moved |= attempt(p); }
                }
        if (!best) { ++out.left; continue; }
        const std::size_t node = m.nodes.size();
        m.nodes.push_back(best->p);
        const int region = m.region[start];
        for (auto t : best->tets) gone[t] = 1;
        for (const auto& f : best->faces) {
            const std::size_t id = m.tets.size();
            m.tets.push_back({f[0], f[1], f[2], node});
            m.region.push_back(region);
            gone.push_back(0);
            for (auto n : m.tets.back()) more[n].push_back(id);
        }
        ++out.refilled;
        out.worst = std::min(out.worst, best->worst);
    }
    std::size_t to = 0;
    for (std::size_t i = 0; i < m.tets.size(); ++i) {
        if (gone[i]) {
            if (i < given) out.removed.push_back(i);
            continue;
        }
        if (i >= given) {
            out.added.push_back(m.tets[i]);
            out.addedRegion.push_back(m.region[i]);
        }
        m.tets[to] = m.tets[i];
        m.region[to++] = m.region[i];
    }
    m.tets.resize(to);
    m.region.resize(to);
    return out;
}

}  // namespace mvb::mesh

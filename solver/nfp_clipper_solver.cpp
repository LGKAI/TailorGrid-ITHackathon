#include "mini_json.hpp"
#include "gls_engine.hpp"
#include "self_check.hpp"
#include "clipper2/clipper.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <mutex>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

using namespace Clipper2Lib;

constexpr double SCALE = 1000.0;        // 1 integer unit = 0.001 mm (1 micron)
constexpr double INV_SCALE = 1.0 / SCALE;
constexpr double BOUND_SAFE = 0.003;    // 3 microns inside [0, L] x [0, W]
constexpr double GAP_NFP = 1.038;       // tight safe kerf >= 1.005 mm after SimplifyPaths(0.05mm)

struct Pt {
    double x = 0.0, y = 0.0;
};

static inline Pt operator+(const Pt& a, const Pt& b) { return {a.x + b.x, a.y + b.y}; }
static inline Pt operator-(const Pt& a, const Pt& b) { return {a.x - b.x, a.y - b.y}; }
static inline Pt operator*(const Pt& a, double s) { return {a.x * s, a.y * s}; }
static inline double dot(const Pt& a, const Pt& b) { return a.x * b.x + a.y * b.y; }
static inline double cross(const Pt& a, const Pt& b) { return a.x * b.y - a.y * b.x; }
static inline double cross(const Pt& o, const Pt& a, const Pt& b) {
    return (a.x - o.x) * (b.y - o.y) - (a.y - o.y) * (b.x - o.x);
}
static inline double dist2(const Pt& a, const Pt& b) {
    double dx = a.x - b.x, dy = a.y - b.y;
    return dx * dx + dy * dy;
}
static inline Pt rotate_pt(const Pt& p, double ca, double sa) {
    return {ca * p.x - sa * p.y, sa * p.x + ca * p.y};
}

struct AABB {
    double minx = 0, maxx = 0, miny = 0, maxy = 0;
};

static double poly_area(const std::vector<Pt>& poly) {
    double s = 0.0;
    size_t n = poly.size();
    for (size_t i = 0; i < n; ++i) s += cross(poly[i], poly[(i + 1) % n]);
    return std::abs(s) * 0.5;
}

static double poly_perimeter(const std::vector<Pt>& poly) {
    double s = 0.0;
    size_t n = poly.size();
    for (size_t i = 0; i < n; ++i) s += std::sqrt(dist2(poly[i], poly[(i + 1) % n]));
    return s;
}

static double point_seg_dist(const Pt& p, const Pt& a, const Pt& b) {
    Pt v = b - a;
    double l2 = dot(v, v);
    if (l2 <= 1e-24) return std::sqrt(dist2(p, a));
    double t = std::clamp(dot(p - a, v) / l2, 0.0, 1.0);
    return std::sqrt(dist2(p, a + v * t));
}

// Strict Hausdorff-bounded vertex simplification
static std::vector<Pt> simplify_with_tol(const std::vector<Pt>& pts, double tol, double& max_dev) {
    max_dev = 0.0;
    size_t orig_n = pts.size();
    if (orig_n <= 4) return pts;
    std::vector<size_t> active(orig_n);
    std::iota(active.begin(), active.end(), 0);
    bool changed = true;
    while (changed && active.size() > 4) {
        changed = false;
        for (size_t i = 0; i < active.size() && active.size() > 4; ++i) {
            size_t m = active.size();
            size_t i_prev = active[(i + m - 1) % m];
            size_t i_next = active[(i + 1) % m];
            const Pt& A = pts[i_prev];
            const Pt& B = pts[i_next];
            double worst = 0.0;
            size_t k = (i_prev + 1) % orig_n;
            while (k != i_next) {
                double d = point_seg_dist(pts[k], A, B);
                if (d > worst) worst = d;
                if (worst > tol) break;
                k = (k + 1) % orig_n;
            }
            if (worst <= tol) {
                if (worst > max_dev) max_dev = worst;
                active.erase(active.begin() + static_cast<ptrdiff_t>(i));
                changed = true;
                break;
            }
        }
    }
    std::vector<Pt> out;
    out.reserve(active.size());
    for (size_t idx : active) out.push_back(pts[idx]);
    return out;
}

static bool point_in_tri(const Pt& p, const Pt& a, const Pt& b, const Pt& c) {
    return cross(a, b, p) >= -1e-10 && cross(b, c, p) >= -1e-10 && cross(c, a, p) >= -1e-10;
}

static std::vector<std::vector<Pt>> triangulate_ear_clip(std::vector<Pt> poly) {
    double signed_a = 0.0;
    for (size_t i = 0; i < poly.size(); ++i)
        signed_a += cross(poly[i], poly[(i + 1) % poly.size()]);
    if (signed_a < 0) std::reverse(poly.begin(), poly.end());

    std::vector<std::vector<Pt>> tris;
    std::vector<int> idx(poly.size());
    std::iota(idx.begin(), idx.end(), 0);
    int guard = static_cast<int>(poly.size() * poly.size()) + 100;
    while (idx.size() > 3 && guard-- > 0) {
        bool clipped = false;
        size_t m = idx.size();
        for (size_t i = 0; i < m; ++i) {
            int ia = idx[(i + m - 1) % m], ib = idx[i], ic = idx[(i + 1) % m];
            if (cross(poly[ia], poly[ib], poly[ic]) <= 1e-10) continue;
            bool any_in = false;
            for (size_t j = 0; j < m; ++j) {
                int ij = idx[j];
                if (ij == ia || ij == ib || ij == ic) continue;
                if (point_in_tri(poly[ij], poly[ia], poly[ib], poly[ic])) { any_in = true; break; }
            }
            if (!any_in) {
                tris.push_back({poly[ia], poly[ib], poly[ic]});
                idx.erase(idx.begin() + static_cast<ptrdiff_t>(i));
                clipped = true;
                break;
            }
        }
        if (!clipped) {
            for (size_t i = 0; i < m; ++i) {
                int ia = idx[(i + m - 1) % m], ib = idx[i], ic = idx[(i + 1) % m];
                if (cross(poly[ia], poly[ib], poly[ic]) >= -1e-5) {
                    tris.push_back({poly[ia], poly[ib], poly[ic]});
                    idx.erase(idx.begin() + static_cast<ptrdiff_t>(i));
                    clipped = true;
                    break;
                }
            }
            if (!clipped) break;
        }
    }
    if (idx.size() == 3) tris.push_back({poly[idx[0]], poly[idx[1]], poly[idx[2]]});
    return tris;
}

static bool is_convex_ccw(const std::vector<Pt>& p) {
    size_t n = p.size();
    if (n < 3) return false;
    for (size_t i = 0; i < n; ++i)
        if (cross(p[i], p[(i + 1) % n], p[(i + 2) % n]) < -1e-9) return false;
    return true;
}

static std::vector<std::vector<Pt>> convex_decompose(const std::vector<Pt>& poly) {
    if (is_convex_ccw(poly)) return {poly};
    auto parts = triangulate_ear_clip(poly);
    auto same_pt = [](const Pt& a, const Pt& b) {
        return std::abs(a.x - b.x) < 1e-7 && std::abs(a.y - b.y) < 1e-7;
    };
    bool merged = true;
    while (merged) {
        merged = false;
        for (size_t i = 0; i < parts.size() && !merged; ++i) {
            for (size_t j = i + 1; j < parts.size() && !merged; ++j) {
                const auto& A = parts[i];
                const auto& B = parts[j];
                size_t na = A.size(), nb = B.size();
                for (size_t ea = 0; ea < na && !merged; ++ea) {
                    const Pt& a1 = A[ea];
                    const Pt& a2 = A[(ea + 1) % na];
                    for (size_t eb = 0; eb < nb && !merged; ++eb) {
                        if (same_pt(a1, B[(eb + 1) % nb]) && same_pt(a2, B[eb])) {
                            std::vector<Pt> cand;
                            cand.reserve(na + nb - 2);
                            for (size_t k = 0; k < na; ++k) cand.push_back(A[(ea + 1 + k) % na]);
                            for (size_t k = 1; k + 1 < nb; ++k) cand.push_back(B[(eb + 1 + k) % nb]);
                            if (is_convex_ccw(cand)) {
                                parts[i] = std::move(cand);
                                parts.erase(parts.begin() + static_cast<ptrdiff_t>(j));
                                merged = true;
                            }
                        }
                    }
                }
            }
        }
    }
    std::vector<std::vector<Pt>> out;
    for (auto& p : parts) if (poly_area(p) >= 1e-7) out.push_back(std::move(p));
    return out;
}

static std::vector<Pt> convex_hull(std::vector<Pt> pts) {
    std::sort(pts.begin(), pts.end(), [](const Pt& a, const Pt& b) {
        return a.x < b.x || (a.x == b.x && a.y < b.y);
    });
    std::vector<Pt> h;
    for (const auto& p : pts) {
        while (h.size() >= 2 && cross(h[h.size() - 2], h.back(), p) <= 0) h.pop_back();
        h.push_back(p);
    }
    size_t lower = h.size();
    for (int i = static_cast<int>(pts.size()) - 2; i >= 0; --i) {
        while (h.size() > lower && cross(h[h.size() - 2], h.back(), pts[i]) <= 0) h.pop_back();
        h.push_back(pts[i]);
    }
    if (h.size() > 1) h.pop_back();
    return h;
}

struct MinBBoxInfo {
    double angle = 0.0;
    double area = 1.0;
    double w = 1.0, h = 1.0;
};

static MinBBoxInfo min_bbox_info(const std::vector<Pt>& pts) {
    auto hull = convex_hull(pts);
    MinBBoxInfo info;
    if (hull.size() < 2) return info;
    info.area = 1e30;
    for (size_t i = 0; i < hull.size(); ++i) {
        Pt e = hull[(i + 1) % hull.size()] - hull[i];
        double ang = -std::atan2(e.y, e.x);
        double ca = std::cos(ang), sa = std::sin(ang);
        double minx = 1e30, maxx = -1e30, miny = 1e30, maxy = -1e30;
        for (const auto& p : hull) {
            Pt r = rotate_pt(p, ca, sa);
            minx = std::min(minx, r.x); maxx = std::max(maxx, r.x);
            miny = std::min(miny, r.y); maxy = std::max(maxy, r.y);
        }
        double bw = maxx - minx, bh = maxy - miny;
        double area = bw * bh;
        if (area < info.area) {
            info.area = area;
            info.angle = ang;
            info.w = bw;
            info.h = bh;
        }
    }
    return info;
}

static std::vector<Pt> convex_minkowski_sum(const std::vector<Pt>& P, const std::vector<Pt>& Q) {
    auto reorder_bottom = [](std::vector<Pt> poly) {
        size_t pos = 0;
        for (size_t i = 1; i < poly.size(); ++i) {
            if (poly[i].y < poly[pos].y || (poly[i].y == poly[pos].y && poly[i].x < poly[pos].x)) pos = i;
        }
        std::rotate(poly.begin(), poly.begin() + static_cast<ptrdiff_t>(pos), poly.end());
        return poly;
    };
    std::vector<Pt> A = reorder_bottom(P);
    std::vector<Pt> B = reorder_bottom(Q);
    size_t na = A.size(), nb = B.size();
    A.push_back(A[0]); A.push_back(A[1]);
    B.push_back(B[0]); B.push_back(B[1]);

    std::vector<Pt> res;
    res.reserve(na + nb);
    size_t i = 0, j = 0;
    while (i < na || j < nb) {
        Pt cur = A[i] + B[j];
        if (res.empty() || dist2(res.back(), cur) > 1e-12) res.push_back(cur);
        Pt ea = A[i + 1] - A[i];
        Pt eb = B[j + 1] - B[j];
        double c = cross(ea, eb);
        if (i == na) ++j;
        else if (j == nb) ++i;
        else if (c > 1e-12) ++i;
        else if (c < -1e-12) ++j;
        else { ++i; ++j; }
    }
    if (res.size() > 1 && dist2(res.front(), res.back()) <= 1e-12) res.pop_back();
    return res;
}

static std::vector<Pt> make_circumscribed_ngon(double r, int sides) {
    double rc = r / std::cos(PI / sides);
    std::vector<Pt> pts;
    pts.reserve(sides);
    for (int i = 0; i < sides; ++i) {
        double a = i * (2.0 * PI / sides);
        pts.push_back({rc * std::cos(a), rc * std::sin(a)});
    }
    return pts;
}

static Path64 to_path64(const std::vector<Pt>& pts) {
    Path64 path;
    path.reserve(pts.size());
    for (const auto& p : pts) {
        path.emplace_back(static_cast<int64_t>(std::llround(p.x * SCALE)),
                          static_cast<int64_t>(std::llround(p.y * SCALE)));
    }
    return path;
}

struct RotatedTemplate {
    double theta = 0.0;
    double ca = 1.0, sa = 0.0;
    AABB box;
    std::vector<std::vector<Pt>> parts;
    std::vector<std::vector<Pt>> neg_parts;
};

struct PieceType {
    int type_idx = 0;
    std::string id;
    int quantity = 0;
    bool is_circle = false;
    double radius = 0.0;
    double simp_dev = 0.0;
    double area = 0.0;
    double perimeter = 0.0;
    double bound_radius = 0.0;
    // Lightweight ML geometric features
    double concavity = 0.0;     // 1 - area/hull_area
    double rect_fill = 1.0;     // area/min_bbox_area
    double elongation = 1.0;    // max(w,h) / min(w,h)
    // Point-Reflection 180-deg Closure (Kuperberg/Minkowski centrally-symmetric super-tile)
    bool has_sym_pair = false;
    double sym_pair_angle = 0.0;      // optimal Rotating-Calipers angle of P U (-P + v*)
    Pt sym_pair_delta0{0.0, 0.0};     // offset of partner at angle sym_pair_angle + pi (in frame sym_pair_angle)
    AABB sym_pair_box0;               // exact combined AABB of twin at (0,0) in frame sym_pair_angle
    Pt sym_pair_delta90{0.0, 0.0};    // same twin rotated +90 deg
    AABB sym_pair_box90;
    double sym_pair_fill = 0.0;
    std::vector<Pt> orig_vertices;
    Pt mean_center{0, 0};
    std::vector<Pt> centered_vertices;
    std::vector<std::vector<Pt>> base_parts;
    std::vector<RotatedTemplate> templates;  // 8 orientations: {0,2,4,6}=Min-BBox, {1,3,5,7}=Point-Reflection / Edge-Aligned
};

static RotatedTemplate make_template(const PieceType& pt, double theta) {
    RotatedTemplate rt;
    rt.theta = theta;
    rt.ca = std::cos(theta);
    rt.sa = std::sin(theta);
    if (pt.is_circle) {
        rt.box = {-pt.radius, pt.radius, -pt.radius, pt.radius};
        auto poly = make_circumscribed_ngon(pt.radius, 16);
        std::vector<Pt> neg;
        for (const auto& p : poly) neg.push_back({-p.x, -p.y});
        rt.parts.push_back(std::move(poly));
        rt.neg_parts.push_back(std::move(neg));
        return rt;
    }
    rt.box = {1e30, -1e30, 1e30, -1e30};
    for (const auto& p : pt.centered_vertices) {
        Pt r = rotate_pt(p, rt.ca, rt.sa);
        rt.box.minx = std::min(rt.box.minx, r.x); rt.box.maxx = std::max(rt.box.maxx, r.x);
        rt.box.miny = std::min(rt.box.miny, r.y); rt.box.maxy = std::max(rt.box.maxy, r.y);
    }
    rt.parts.resize(pt.base_parts.size());
    rt.neg_parts.resize(pt.base_parts.size());
    for (size_t k = 0; k < pt.base_parts.size(); ++k) {
        rt.parts[k].resize(pt.base_parts[k].size());
        rt.neg_parts[k].resize(pt.base_parts[k].size());
        for (size_t i = 0; i < pt.base_parts[k].size(); ++i) {
            Pt r = rotate_pt(pt.base_parts[k][i], rt.ca, rt.sa);
            rt.parts[k][i] = r;
            rt.neg_parts[k][i] = {-r.x, -r.y};
        }
    }
    return rt;
}

// ============================================================================
// POINT-REFLECTION 180-DEG CLOSURE (Kuperberg / Minkowski Centrally-Symmetric Pair)
// Finds v* on exact NFP(P, -P) and optimal global angle theta_pair* via Rotating Calipers
// minimizing the combined bounding box area of P U (-P + v*).
// ============================================================================
static void compute_point_reflection_pair(PieceType& pt) {
    // Even convex trapezoids can interlock after a half-turn. A rectangle
    // already filled to 99% cannot gain a full percentage point.
    if (pt.is_circle || pt.rect_fill >= 0.99 || pt.base_parts.empty() || pt.base_parts.size() > 14) return;
    double g_nfp = GAP_NFP + 2.0 * pt.simp_dev + 0.015;  // +15 microns safety for integer snapping
    auto pad_oct = make_circumscribed_ngon(g_nfp, 16);   // 16-gon: cuts corner inflation +8.2% -> +1.96%!

    // Mathematical identity: P overlaps (-P + v) iff x = -y + v <=> v = x + y in P (+) P!
    // Therefore exact NFP(P, -P) = P (+) P (+) B_{g_nfp} (NOT P (+) (-P)!).
    // Minkowski addition is commutative, so build each unordered pair (i <= j) only once.
    Paths64 raw_sums;
    raw_sums.reserve((pt.base_parts.size() * (pt.base_parts.size() + 1)) / 2);
    for (size_t i = 0; i < pt.base_parts.size(); ++i) {
        auto pa_inf = convex_minkowski_sum(pt.base_parts[i], pad_oct);
        for (size_t j = i; j < pt.base_parts.size(); ++j) {
            raw_sums.push_back(to_path64(convex_minkowski_sum(pa_inf, pt.base_parts[j])));
        }
    }
    // Sample the original offset boundary. A chord introduced by simplifying
    // a concavity need not be safe for points between its endpoints.
    Paths64 nfp = Union(raw_sums, FillRule::NonZero);
    if (nfp.empty()) return;

    auto hull_p = convex_hull(pt.centered_vertices);
    if (hull_p.size() < 3) return;

    double best_area = 1e30;
    double best_ang = 0.0;
    Pt best_v{0.0, 0.0};
    bool found = false;

    std::vector<Pt> comb;
    comb.reserve(hull_p.size() * 2);
    Pt forward{}, backward{};
    auto consider = [&](Pt v) {
        comb.assign(hull_p.begin(), hull_p.end());
        for (const auto& p : hull_p) comb.push_back({v.x - p.x, v.y - p.y});
        auto mb = min_bbox_info(comb);
        if (mb.area < best_area) {
            best_area = mb.area;
            best_ang = mb.angle;
            best_v = v;
            found = true;
            return true;
        }
        return false;
    };
    for (const auto& path : nfp) {
        for (size_t idx = 0; idx < path.size(); ++idx) {
            const auto& a = path[idx];
            const auto& b = path[(idx + 1) % path.size()];
            Pt v{a.x * INV_SCALE, a.y * INV_SCALE};
            Pt edge{(b.x - a.x) * INV_SCALE, (b.y - a.y) * INV_SCALE};
            // On long edges the tightest twin box can be between vertices.
            int steps = std::clamp(static_cast<int>(std::ceil(std::hypot(edge.x, edge.y) / 6.0)), 1, 24);
            for (int s = 0; s < steps; ++s) {
                if (consider(v + edge * (static_cast<double>(s) / steps))) {
                    forward = edge * (1.0 / steps);
                    backward = forward * -1.0;
                    if (s == 0) {
                        const auto& prev = path[(idx + path.size() - 1) % path.size()];
                        Pt back{(prev.x - a.x) * INV_SCALE, (prev.y - a.y) * INV_SCALE};
                        double length = std::hypot(back.x, back.y);
                        backward = back * std::min(1.0, 6.0 / std::max(length, 1e-9));
                    }
                }
            }
        }
    }
    if (!found || best_area <= 1.0) return;

    // Refine on both sides of the winning sample, staying on real NFP
    // edges (including the preceding edge when the sample is a vertex).
    const Pt anchor = best_v;
    for (int j = 1; j < 8; ++j) {
        consider(anchor + forward * (j / 8.0));
        consider(anchor + backward * (j / 8.0));
    }
    double pfill = (2.0 * pt.area) / best_area;
    if (pfill <= pt.rect_fill + 0.01) return;

    double a0 = std::fmod(best_ang, 2.0 * PI);
    if (a0 < 0) a0 += 2.0 * PI;
    double ca = std::cos(a0), sa = std::sin(a0);
    Pt d0 = rotate_pt(best_v, ca, sa);

    // Exact combined AABB over ALL original vertices of both pieces in frame a0
    AABB b0{1e30, -1e30, 1e30, -1e30};
    for (const auto& p : pt.centered_vertices) {
        Pt r1 = rotate_pt(p, ca, sa);
        Pt r2{d0.x - r1.x, d0.y - r1.y};
        b0.minx = std::min({b0.minx, r1.x, r2.x});
        b0.maxx = std::max({b0.maxx, r1.x, r2.x});
        b0.miny = std::min({b0.miny, r1.y, r2.y});
        b0.maxy = std::max({b0.maxy, r1.y, r2.y});
    }

    // Also precompute +90 deg rotated twin frame (x' = -y, y' = x)
    Pt d90{-d0.y, d0.x};
    AABB b90{-b0.maxy, -b0.miny, b0.minx, b0.maxx};

    pt.has_sym_pair = true;
    pt.sym_pair_angle = a0;
    pt.sym_pair_delta0 = d0;
    pt.sym_pair_box0 = b0;
    pt.sym_pair_delta90 = d90;
    pt.sym_pair_box90 = b90;
    pt.sym_pair_fill = pfill;
}

// ============================================================================
// EXPANDED CROSS-TYPE POINT-REFLECTION CLOSURE: P_i U (+/- P_j + v*)
// Pairs distinct concave piece types (e.g., quantity=1 or complementary curves)
// into ultra-dense rotated super-tiles!
// ============================================================================
struct CrossPair {
    int ta = 0, tb = 0;
    int ti_a0 = 0, ti_b0 = 0;      // template indices for 0-deg pair frame
    int ti_a90 = 0, ti_b90 = 0;    // template indices for +90-deg pair frame
    Pt delta0{0.0, 0.0};
    AABB box0;
    Pt delta90{0.0, 0.0};
    AABB box90;
    double fill = 0.0;
    double gain = 0.0;
};

static std::vector<CrossPair> compute_cross_type_pairs(std::vector<PieceType>& types) {
    std::vector<CrossPair> cands;
    size_t n = types.size();
    for (size_t i = 0; i < n; ++i) {
        const auto& A = types[i];
        if (A.is_circle || A.concavity < 0.04 || A.base_parts.empty() || A.base_parts.size() > 14) continue;
        auto hull_a = convex_hull(A.centered_vertices);
        if (hull_a.size() < 3) continue;

        for (size_t j = i + 1; j < n; ++j) {
            const auto& B = types[j];
            if (B.is_circle || B.concavity < 0.04 || B.base_parts.empty() || B.base_parts.size() > 14) continue;
            double ratio = std::max(A.area, B.area) / std::max(1.0, std::min(A.area, B.area));
            if (ratio > 3.5) continue;  // only pair comparable-scale pieces
            auto hull_b = convex_hull(B.centered_vertices);
            if (hull_b.size() < 3) continue;

            double g_nfp = GAP_NFP + A.simp_dev + B.simp_dev + 0.02;
            auto pad_oct = make_circumscribed_ngon(g_nfp, 12);   // 12-gon: cuts corner inflation 2.3x!

            // Elkeran-style Multi-Angle Pairwise Clustering: test 4 relative rotations {0, 90, 180, 270 deg}
            // Exact Minkowski identity: A overlaps (R(rel)*B + v) <=> v in A (+) (-R(rel)*B) (+) B_{g_nfp}
            double best_area = 1e30;
            double best_ang = 0.0;
            Pt best_v{0.0, 0.0};
            int best_rel_k = 2;  // default 180 deg
            bool found = false;

            std::vector<Pt> comb;
            comb.reserve(hull_a.size() + hull_b.size());

            // Pre-inflate A's convex parts once for all 4 relative angles!
            std::vector<std::vector<Pt>> a_inf_parts;
            a_inf_parts.reserve(A.base_parts.size());
            for (const auto& pa : A.base_parts) {
                a_inf_parts.push_back(convex_minkowski_sum(pa, pad_oct));
            }

            const double rel_cs[4][2] = {{1.0, 0.0}, {0.0, 1.0}, {-1.0, 0.0}, {0.0, -1.0}};
            for (int rel_k = 0; rel_k < 4; ++rel_k) {
                double cr = rel_cs[rel_k][0], sr = rel_cs[rel_k][1];
                std::vector<std::vector<Pt>> neg_rb_parts(B.base_parts.size());
                for (size_t k = 0; k < B.base_parts.size(); ++k) {
                    neg_rb_parts[k].reserve(B.base_parts[k].size());
                    for (const auto& p : B.base_parts[k]) {
                        Pt rp = rotate_pt(p, cr, sr);
                        neg_rb_parts[k].push_back({-rp.x, -rp.y});
                    }
                }
                Paths64 raw_sums;
                raw_sums.reserve(a_inf_parts.size() * neg_rb_parts.size());
                for (const auto& pa_inf : a_inf_parts) {
                    for (const auto& pb : neg_rb_parts) {
                        raw_sums.push_back(to_path64(convex_minkowski_sum(pa_inf, pb)));
                    }
                }
                Paths64 nfp = (raw_sums.size() == 1) ? std::move(raw_sums) : Union(raw_sums, FillRule::NonZero);
                if (nfp.empty()) continue;

                for (const auto& path : nfp) {
                    size_t stride = std::max<size_t>(1, path.size() / 36);
                    for (size_t idx = 0; idx < path.size(); idx += stride) {
                        Pt v{path[idx].x * INV_SCALE, path[idx].y * INV_SCALE};
                        comb.clear();
                        for (const auto& p : hull_a) comb.push_back(p);
                        for (const auto& p : hull_b) {
                            Pt rp = rotate_pt(p, cr, sr);
                            comb.push_back({v.x + rp.x, v.y + rp.y});
                        }
                        auto mb = min_bbox_info(comb);
                        if (mb.area < best_area) {
                            best_area = mb.area;
                            best_ang = mb.angle;
                            best_v = v;
                            best_rel_k = rel_k;
                            found = true;
                        }
                    }
                }
            }

            if (!found || best_area <= 1.0) continue;
            double pair_fill = (A.area + B.area) / best_area;
            double base_fill_a = A.has_sym_pair ? A.sym_pair_fill : A.rect_fill;
            double base_fill_b = B.has_sym_pair ? B.sym_pair_fill : B.rect_fill;
            double base_comb_area = A.area / std::max(0.05, base_fill_a) + B.area / std::max(0.05, base_fill_b);
            double base_comb_fill = (A.area + B.area) / base_comb_area;
            double gain = pair_fill - base_comb_fill;
            if (gain <= 0.025) continue;  // only keep cross-pairs that beat same-type closure!

            double a0 = std::fmod(best_ang, 2.0 * PI);
            if (a0 < 0) a0 += 2.0 * PI;
            double b0 = std::fmod(a0 + best_rel_k * (PI * 0.5), 2.0 * PI);
            double ca = std::cos(a0), sa = std::sin(a0);
            double cb = std::cos(b0), sb = std::sin(b0);
            Pt d0 = rotate_pt(best_v, ca, sa);

            AABB bx0{1e30, -1e30, 1e30, -1e30};
            for (const auto& p : A.centered_vertices) {
                Pt r = rotate_pt(p, ca, sa);
                bx0.minx = std::min(bx0.minx, r.x); bx0.maxx = std::max(bx0.maxx, r.x);
                bx0.miny = std::min(bx0.miny, r.y); bx0.maxy = std::max(bx0.maxy, r.y);
            }
            for (const auto& p : B.centered_vertices) {
                Pt r = rotate_pt(p, cb, sb);
                Pt q{d0.x + r.x, d0.y + r.y};
                bx0.minx = std::min(bx0.minx, q.x); bx0.maxx = std::max(bx0.maxx, q.x);
                bx0.miny = std::min(bx0.miny, q.y); bx0.maxy = std::max(bx0.maxy, q.y);
            }

            Pt d90{-d0.y, d0.x};
            AABB bx90{-bx0.maxy, -bx0.miny, bx0.minx, bx0.maxx};

            CrossPair cp;
            cp.ta = static_cast<int>(i);
            cp.tb = static_cast<int>(j);
            cp.delta0 = d0; cp.box0 = bx0;
            cp.delta90 = d90; cp.box90 = bx90;
            cp.fill = pair_fill;
            cp.gain = gain;
            // Store angles temporarily in ti_a0/ti_b0 via a separate list; attach templates only for selected pairs!
            double a90 = std::fmod(a0 + PI * 0.5, 2.0 * PI);
            double b90 = std::fmod(b0 + PI * 0.5, 2.0 * PI);
            cp.ti_a0 = static_cast<int>(types[i].templates.size());
            types[i].templates.push_back(make_template(types[i], a0));
            cp.ti_a90 = static_cast<int>(types[i].templates.size());
            types[i].templates.push_back(make_template(types[i], a90));
            cp.ti_b0 = static_cast<int>(types[j].templates.size());
            types[j].templates.push_back(make_template(types[j], b0));
            cp.ti_b90 = static_cast<int>(types[j].templates.size());
            types[j].templates.push_back(make_template(types[j], b90));
            cands.push_back(cp);
        }
    }

    // Greedy disjoint selection by highest fill gain
    std::sort(cands.begin(), cands.end(), [](const CrossPair& x, const CrossPair& y) { return x.gain > y.gain; });
    std::vector<bool> used(n, false);
    std::vector<CrossPair> selected;
    for (const auto& cp : cands) {
        if (!used[cp.ta] && !used[cp.tb]) {
            used[cp.ta] = used[cp.tb] = true;
            selected.push_back(cp);
        }
    }
    return selected;
}

// ============================================================================
// LIGHTWEIGHT ML PIECE PRIORITY RANKER (7 geometric features -> difficulty score)
// ============================================================================
struct MLWeights {
    double w_area = 2.50;        // large pieces MUST go first so they aren't blocked by small pieces
    double w_perim = 0.50;
    double w_concavity = 0.25;   // tie-break: concave pieces before convex of similar size
    double w_irregular = 0.20;   // tie-break: irregular/crescent pieces
    double w_elong = 0.15;
    double w_qty = 0.10;
    double w_radius = 0.25;
};

static bool load_ml_weights(const std::string& path, MLWeights& mw) {
    std::ifstream f(path, std::ios::binary);
    if (!f) return false;
    try {
        std::ostringstream ss;
        ss << f.rdbuf();
        auto j = mjson::parse(ss.str());
        if (j.has("w_area")) mw.w_area = j.at("w_area").num;
        if (j.has("w_perim")) mw.w_perim = j.at("w_perim").num;
        if (j.has("w_concavity")) mw.w_concavity = j.at("w_concavity").num;
        if (j.has("w_irregular")) mw.w_irregular = j.at("w_irregular").num;
        if (j.has("w_elong")) mw.w_elong = j.at("w_elong").num;
        if (j.has("w_qty")) mw.w_qty = j.at("w_qty").num;
        if (j.has("w_radius")) mw.w_radius = j.at("w_radius").num;
        return true;
    } catch (...) {
        return false;
    }
}

// Compute dominant edge-aligned angle distinct from Min-BBox angle (for concave interlocking!)
static double dominant_edge_angle(const std::vector<Pt>& pts, double mb_angle) {
    double best_len2 = -1.0;
    double best_ang = mb_angle + PI * 0.25;
    size_t n = pts.size();
    for (size_t i = 0; i < n; ++i) {
        Pt e = pts[(i + 1) % n] - pts[i];
        double l2 = dot(e, e);
        if (l2 <= best_len2) continue;
        double ang = -std::atan2(e.y, e.x);
        // Check angular distance from mb_angle modulo 90 deg (must be > 10 deg distinct!)
        double diff = std::fmod(std::abs(ang - mb_angle), PI * 0.5);
        diff = std::min(diff, PI * 0.5 - diff);
        if (diff > (10.0 * PI / 180.0)) {
            best_len2 = l2;
            best_ang = ang;
        }
    }
    double a = std::fmod(best_ang, 2.0 * PI);
    return (a < 0) ? (a + 2.0 * PI) : a;
}

static std::vector<int> ml_rank_piece_types(const std::vector<PieceType>& types, const MLWeights& mw) {
    double max_a = 1.0, max_p = 1.0, max_r = 1.0;
    int tot_q = 1;
    for (const auto& pt : types) {
        max_a = std::max(max_a, pt.area);
        max_p = std::max(max_p, pt.perimeter);
        max_r = std::max(max_r, pt.bound_radius);
        tot_q += pt.quantity;
    }
    std::vector<std::pair<double, int>> scored;
    scored.reserve(types.size());
    for (const auto& pt : types) {
        double f_area = pt.area / max_a;
        double f_perim = pt.perimeter / max_p;
        double f_conc = pt.concavity;
        double f_irreg = 1.0 - pt.rect_fill;
        double f_elong = std::min(1.0, std::log(std::max(1.0, pt.elongation)) / 2.5);
        double f_qty = static_cast<double>(pt.quantity) / tot_q;
        double f_rad = pt.bound_radius / max_r;
        double score = mw.w_area * f_area + mw.w_perim * f_perim + mw.w_concavity * f_conc +
                       mw.w_irregular * f_irreg + mw.w_elong * f_elong + mw.w_qty * f_qty +
                       mw.w_radius * f_rad;
        scored.push_back({score, pt.type_idx});
    }
    std::sort(scored.begin(), scored.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
    std::vector<int> ord;
    ord.reserve(types.size());
    for (const auto& kv : scored) ord.push_back(kv.second);
    return ord;
}

struct UnifiedNFP {
    Paths64 paths;
    Rect64 bounds;
};

class ClipperNFPCache {
    static constexpr size_t NUM_SHARDS = 64;
    struct Shard {
        std::mutex mtx;
        std::unordered_map<uint64_t, UnifiedNFP> map;
    };
    const std::vector<PieceType>& types;
    std::array<Shard, NUM_SHARDS> shards;
    struct MateInfo {
        bool valid = false;
        Point64 delta{0, 0};
    };
    std::unordered_map<uint32_t, MateInfo> mate_cache;
    std::mutex mate_mtx;

    static inline uint64_t make_key(int ta, int aa, int tb, int ab) {
        return (static_cast<uint64_t>(ta) << 24) | (static_cast<uint64_t>(aa) << 16) |
               (static_cast<uint64_t>(tb) << 8) | static_cast<uint64_t>(ab);
    }
    static inline size_t shard_index(uint64_t k) {
        return static_cast<size_t>((k ^ (k >> 11) ^ (k >> 23)) & (NUM_SHARDS - 1));
    }

public:
    explicit ClipperNFPCache(const std::vector<PieceType>& t) : types(t) {}

    bool get_best_180_mate(int tid, int aa, Point64& out_delta) {
        int nt = static_cast<int>(types[tid].templates.size());
        if (nt < 8 || types[tid].is_circle) return false;
        uint32_t mk = (static_cast<uint32_t>(tid) << 8) | static_cast<uint32_t>(aa);
        {
            std::lock_guard<std::mutex> lk(mate_mtx);
            auto it = mate_cache.find(mk);
            if (it != mate_cache.end()) {
                out_delta = it->second.delta;
                return it->second.valid;
            }
        }
        int ab = (aa + 4) % nt;
        const UnifiedNFP& nfp = get(tid, aa, tid, ab);
        const auto& ba = types[tid].templates[aa].box;
        const auto& bb = types[tid].templates[ab].box;
        double single_area = (ba.maxx - ba.minx) * (ba.maxy - ba.miny);
        double best_area = 1e30;
        Point64 best_v{0, 0};
        bool found = false;
        for (const auto& path : nfp.paths) {
            for (const auto& v : path) {
                double dx = v.x * INV_SCALE, dy = v.y * INV_SCALE;
                double minx = std::min(ba.minx, bb.minx + dx);
                double maxx = std::max(ba.maxx, bb.maxx + dx);
                double miny = std::min(ba.miny, bb.miny + dy);
                double maxy = std::max(ba.maxy, bb.maxy + dy);
                double area = (maxx - minx) * (maxy - miny);
                if (area < best_area) {
                    best_area = area;
                    best_v = v;
                    found = true;
                }
            }
        }
        MateInfo info;
        // Only activate mating when the 180-deg pair genuinely interlocks (saves >= 12% combined bbox area)
        info.valid = found && (best_area < 1.88 * single_area);
        info.delta = best_v;
        {
            std::lock_guard<std::mutex> lk(mate_mtx);
            mate_cache.emplace(mk, info);
        }
        out_delta = info.delta;
        return info.valid;
    }

    const UnifiedNFP& get(int ta, int aa, int tb, int ab) {
        uint64_t k = make_key(ta, aa, tb, ab);
        Shard& sh = shards[shard_index(k)];
        {
            std::lock_guard<std::mutex> lk(sh.mtx);
            auto it = sh.map.find(k);
            if (it != sh.map.end()) return it->second;
        }
        const auto& rta = types[ta].templates[aa];
        const auto& rtb = types[tb].templates[ab];
        // Tight exact NFP gap: 1.038 + exact Hausdorff dev of both pieces
        double g_nfp = GAP_NFP + types[ta].simp_dev + types[tb].simp_dev;
        auto pad_oct = make_circumscribed_ngon(g_nfp, 12);       // 12-gon: cuts corner inflation +8.2% -> +3.5%!

        Paths64 raw_sums;
        raw_sums.reserve(rta.parts.size() * rtb.neg_parts.size());
        for (const auto& pa : rta.parts) {
            auto pa_inf = convex_minkowski_sum(pa, pad_oct);
            for (const auto& neg_b : rtb.neg_parts) {
                auto m = convex_minkowski_sum(pa_inf, neg_b);
                raw_sums.push_back(to_path64(m));
            }
        }

        // Performance shortcut: single convex-convex Minkowski sum needs no Clipper2::Union!
        Paths64 unified = (raw_sums.size() == 1) ? std::move(raw_sums) : Union(raw_sums, FillRule::NonZero);
        unified = SimplifyPaths(unified, 0.05 * SCALE);
        UnifiedNFP out;
        out.bounds = GetBounds(unified);
        out.paths = std::move(unified);

        std::lock_guard<std::mutex> lk(sh.mtx);
        auto [it, _] = sh.map.emplace(k, std::move(out));
        return it->second;
    }
};

struct Placed {
    int type_idx = 0;
    int tmpl_idx = 0;
    double x = 0.0, y = 0.0;
    int64_t ix = 0, iy = 0;
    AABB world_box;
};

// Scan vertical lines through translated no-fit polygons. At each x, the
// first gap in the union of blocked y intervals is a feasible center.
// Keep the cursor for identical copies: adding pieces can only close gaps.
static bool fill_columns(const PieceType& pt, int count, double L, double W,
                         ClipperNFPCache& cache, std::vector<Placed>& placed,
                         double& xmax, double limit, std::chrono::steady_clock::time_point start) {
    using Interval = std::pair<int64_t, int64_t>;
    std::vector<Interval> blocked;
    std::vector<double> cuts;
    constexpr int64_t margin = 80; // 0.08 mm inside each free interval
    for (int ti : {0, 2, 4, 6, 1, 3, 5, 7}) {
        if (ti >= static_cast<int>(pt.templates.size())) continue;
        const auto& b = pt.templates[ti].box;
        const int64_t left = std::ceil((BOUND_SAFE - b.minx) * SCALE);
        const int64_t right = std::floor((L - BOUND_SAFE - b.maxx) * SCALE);
        const int64_t bottom = std::ceil((BOUND_SAFE - b.miny) * SCALE);
        const int64_t top = std::floor((W - BOUND_SAFE - b.maxy) * SCALE);
        if (top < bottom || left > right) continue;
        const int64_t step = std::clamp<int64_t>((b.maxx - b.minx) * SCALE / 10, 2500, 12000);
        for (int64_t x = left; x <= right; ) {
            if (std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count() >= limit)
                return false;
            blocked.clear();
            for (const auto& op : placed) {
                if (op.world_box.maxx + 2 < x * INV_SCALE + b.minx ||
                    op.world_box.minx - 2 > x * INV_SCALE + b.maxx) continue;
                const auto& nf = cache.get(op.type_idx, op.tmpl_idx, pt.type_idx, ti);
                const int64_t dx = x - op.ix;
                if (dx < nf.bounds.left || dx > nf.bounds.right) continue;
                for (const auto& path : nf.paths) {
                    if (path.empty()) continue;
                    cuts.clear();
                    auto prev = path.back();
                    for (const auto& v : path) {
                        if ((prev.x <= dx) != (v.x <= dx)) {
                            cuts.push_back(prev.y + (v.y-prev.y) * double(dx-prev.x) / (v.x-prev.x));
                        }
                        if (v.x == dx)
                            blocked.emplace_back(op.iy + std::min(prev.x == dx ? prev.y : v.y, v.y) - margin,
                                                 op.iy + std::max(prev.x == dx ? prev.y : v.y, v.y) + margin);
                        prev = v;
                    }
                    std::sort(cuts.begin(), cuts.end());
                    for (size_t k = 1; k < cuts.size(); k += 2)
                        blocked.emplace_back(op.iy + std::floor(cuts[k-1]) - margin,
                                             op.iy + std::ceil(cuts[k]) + margin);
                }
            }
            std::sort(blocked.begin(), blocked.end());
            int64_t y = bottom;
            for (const auto& gap : blocked) {
                if (gap.first > y) break;
                y = std::max(y, gap.second + 1);
            }
            if (y > top) {
                if (x == right) break;
                x = std::min(right, x + step);
                continue;
            }
            Placed p;
            p.type_idx = pt.type_idx; p.tmpl_idx = ti;
            p.ix = x; p.iy = y; p.x = x * INV_SCALE; p.y = y * INV_SCALE;
            p.world_box = {b.minx+p.x, b.maxx+p.x, b.miny+p.y, b.maxy+p.y};
            placed.push_back(p);
            xmax = std::max(xmax, p.world_box.maxx);
            if (--count == 0) return true;
        }
    }
    return false;
}

// Enhanced NFP Placement with 6 heuristics + 4-angle (cardinal) or 8-angle (45-deg) modes!
// score_mode:
//   0 = BLF-bottom (min x_max, tie y_min)
//   1 = BLF-top (min x_max, tie y_max)
//   2 = Gravity-bottom-left (min x_max + 0.04 * y_min)
//   3 = Wall-Hug (min x_max + 0.025 * min(dist_bot, dist_top) -> hugs both walls, leaves clean channel!)
//   4 = Cavity-First (rewards filling holes behind cur_xmax + hugging walls!)
//   5 = Min-X-Center (min x_center -> minimizes average overhang for interlocking!)
static bool place_one_clipper_nfp(
    const std::vector<PieceType>& types,
    ClipperNFPCache& nfp_cache,
    int tid,
    double L,
    double W,
    double cur_xmax,
    const std::vector<Placed>& placed,
    Placed& out_p,
    int score_mode,
    int angle_mode,
    double x_window_start,
    double time_limit_sec,
    std::chrono::steady_clock::time_point t_start
) {
    const PieceType& pt = types[tid];
    bool found = false;
    double best_score = 1e30;
    int64_t best_xmax_i = static_cast<int64_t>(std::ceil(L * SCALE));
    int best_ti = 0;
    int64_t best_ix = 0, best_iy = 0;

    // angle_mode: 0 = 4 Min-BBox {0,2,4,6}; 1 = all 8 {0..7}; 2 = 4 Point-Reflection/Edge {1,3,5,7}
    int nt = std::min<int>(8, static_cast<int>(pt.templates.size()));
    int ti_start = (angle_mode == 2 && nt >= 8) ? 1 : 0;
    int ti_step = (angle_mode == 1 || nt < 8) ? 1 : 2;

    // Exact-NFP 180-deg Pair-Mating Candidate: if previous placed piece is identical concave type,
    // test its precomputed interlocking 180-deg partner position directly (zero extra NFP cache entries!)
    if (!placed.empty() && placed.back().type_idx == tid && nt >= 8 && pt.concavity > 0.04) {
        const auto& prev = placed.back();
        Point64 mdelta;
        if (nfp_cache.get_best_180_mate(tid, prev.tmpl_idx, mdelta)) {
            int cti = (prev.tmpl_idx + 4) % nt;
            const auto& crt = pt.templates[cti];
            int64_t cix = prev.ix + mdelta.x;
            int64_t ciy = prev.iy + mdelta.y;
            double cx = cix * INV_SCALE, cy = ciy * INV_SCALE;
            double cminx = cx + crt.box.minx, cmaxx = cx + crt.box.maxx;
            double cminy = cy + crt.box.miny, cmaxy = cy + crt.box.maxy;
            if (cminx >= std::max(BOUND_SAFE, x_window_start) && cmaxx <= L - BOUND_SAFE &&
                cminy >= BOUND_SAFE && cmaxy <= W - BOUND_SAFE && cmaxx <= cur_xmax + 80.0) {
                bool collides = false;
                for (size_t oi = 0; oi + 1 < placed.size(); ++oi) {
                    const auto& op = placed[oi];
                    if (op.world_box.maxx + 2.0 < cminx || cmaxx + 2.0 < op.world_box.minx ||
                        op.world_box.maxy + 2.0 < cminy || cmaxy + 2.0 < op.world_box.miny) continue;
                    const UnifiedNFP& nfp = nfp_cache.get(op.type_idx, op.tmpl_idx, tid, cti);
                    Point64 rel{cix - op.ix, ciy - op.iy};
                    if (rel.x < nfp.bounds.left || rel.x > nfp.bounds.right ||
                        rel.y < nfp.bounds.top || rel.y > nfp.bounds.bottom) continue;
                    int winding = 0;
                    for (const auto& path : nfp.paths) {
                        auto pip = PointInPolygon(rel, path);
                        if (pip == PointInPolygonResult::IsOn) { collides = true; break; }
                        if (pip == PointInPolygonResult::IsInside) winding += IsPositive(path) ? 1 : -1;
                    }
                    if (collides || winding != 0) { collides = true; break; }
                }
                if (!collides) {
                    double score = cmaxx - 12.0;  // interlocking compactness bonus
                    if (score_mode == 0) score += 0.001 * cminy;
                    else if (score_mode == 1) score += 0.001 * (W - cmaxy);
                    else if (score_mode == 2) score += 0.04 * cminy;
                    else if (score_mode == 3) score += 0.025 * std::min(cminy, W - cmaxy);
                    else if (score_mode == 4) score = std::max(cur_xmax, cmaxx) + 0.35 * cmaxx + 0.015 * std::min(cminy, W - cmaxy) - 12.0;
                    else score = cx + 0.35 * cmaxx + 0.002 * cminy - 12.0;
                    found = true;
                    best_score = score;
                    best_xmax_i = static_cast<int64_t>(std::ceil(cmaxx * SCALE));
                    best_ti = cti;
                    best_ix = cix;
                    best_iy = ciy;
                }
            }
        }
    }

    for (int ti = ti_start; ti < nt; ti += ti_step) {
        if (std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count() > time_limit_sec) {
            return false;
        }
        const auto& rt = pt.templates[ti];
        double pw = rt.box.maxx - rt.box.minx;
        double ph = rt.box.maxy - rt.box.miny;
        if (ph > W - 2.0 * BOUND_SAFE || pw > L - 2.0 * BOUND_SAFE) continue;

        int64_t ixmin = static_cast<int64_t>(std::ceil((std::max(BOUND_SAFE, x_window_start) - rt.box.minx) * SCALE));
        int64_t ixmax = static_cast<int64_t>(std::floor((L - BOUND_SAFE - rt.box.maxx) * SCALE));
        int64_t iymin = static_cast<int64_t>(std::ceil((BOUND_SAFE - rt.box.miny) * SCALE));
        int64_t iymax = static_cast<int64_t>(std::floor((W - BOUND_SAFE - rt.box.maxy) * SCALE));
        if (ixmax < ixmin || iymax < iymin) continue;

        int64_t rbox_maxx = static_cast<int64_t>(std::llround(rt.box.maxx * SCALE));
        int64_t win_w = static_cast<int64_t>(std::max(850.0, pw + 350.0) * SCALE);
        int64_t win_step = static_cast<int64_t>(std::max(600.0, pw + 150.0) * SCALE);

        double rmaxx = rt.box.maxx;
        double rminy = rt.box.miny;
        double rmaxy = rt.box.maxy;
        double pad_slack = 4.0;

        bool ti_found = false;
        for (int64_t wx0 = ixmin; wx0 <= ixmax && !ti_found; wx0 += win_step) {
            if (std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count() > time_limit_sec) return false;
            if (found && wx0 + rbox_maxx > best_xmax_i + static_cast<int64_t>(pad_slack * SCALE)) break;
            int64_t wx1 = std::min(ixmax, wx0 + win_w);
            if (found) {
                int64_t cap = best_xmax_i - rbox_maxx + static_cast<int64_t>(pad_slack * SCALE);
                if (cap < wx0) break;
                wx1 = std::min(wx1, cap);
            }
            if (wx1 < wx0) break;

            Paths64 ifp;
            ifp.push_back({{wx0, iymin}, {wx1, iymin}, {wx1, iymax}, {wx0, iymax}});

            Paths64 clips;
            clips.reserve(64);
            double wx0_mm = wx0 * INV_SCALE + rt.box.minx - 3.0;
            double wx1_mm = wx1 * INV_SCALE + rt.box.maxx + 3.0;
            for (const auto& op : placed) {
                if (op.world_box.maxx < wx0_mm || op.world_box.minx > wx1_mm) continue;
                const UnifiedNFP& nfp = nfp_cache.get(op.type_idx, op.tmpl_idx, tid, ti);
                int64_t bx0 = nfp.bounds.left + op.ix;
                int64_t bx1 = nfp.bounds.right + op.ix;
                int64_t by0 = nfp.bounds.top + op.iy;
                int64_t by1 = nfp.bounds.bottom + op.iy;
                if (bx1 < wx0 || bx0 > wx1 || by1 < iymin || by0 > iymax) continue;
                for (const auto& path : nfp.paths) {
                    Path64 shifted;
                    shifted.reserve(path.size());
                    for (const auto& v : path) shifted.emplace_back(v.x + op.ix, v.y + op.iy);
                    clips.push_back(std::move(shifted));
                }
            }

            Paths64 feasible = clips.empty() ? ifp : Difference(ifp, clips, FillRule::NonZero);
            if (feasible.empty()) continue;

            for (const auto& path : feasible) {
                for (const auto& v : path) {
                    double cx = v.x * INV_SCALE;
                    double cy = v.y * INV_SCALE;
                    double right_edge = cx + rmaxx;
                    double y_bot = cy + rminy;
                    double y_top = cy + rmaxy;
                    double score = right_edge;
                    if (score_mode == 0) {
                        score += 0.001 * y_bot;
                    } else if (score_mode == 1) {
                        score += 0.001 * (W - y_top);
                    } else if (score_mode == 2) {
                        score += 0.04 * y_bot;
                    } else if (score_mode == 3) {
                        // Wall-Hug: prefer touching top or bottom fabric boundary
                        score += 0.025 * std::min(y_bot, W - y_top);
                    } else if (score_mode == 4) {
                        // Cavity-First: heavily reward fitting strictly behind cur_xmax + hugging walls!
                        double eff_x = std::max(cur_xmax, right_edge) + 0.35 * right_edge;
                        score = eff_x + 0.015 * std::min(y_bot, W - y_top);
                    } else {
                        // Min-X-Center: minimizes center of mass along x (helps slanted pieces interlock!)
                        score = cx + 0.35 * right_edge + 0.002 * y_bot;
                    }

                    if (score < best_score - 1e-6) {
                        best_score = score;
                        best_xmax_i = static_cast<int64_t>(std::ceil(right_edge * SCALE));
                        best_ti = ti;
                        best_ix = v.x;
                        best_iy = v.y;
                        found = true;
                        ti_found = true;
                    }
                }
            }
            if (ti_found) break;
        }
    }

    if (!found) return false;
    const auto& rt = pt.templates[best_ti];
    out_p.type_idx = tid;
    out_p.tmpl_idx = best_ti;
    out_p.ix = best_ix;
    out_p.iy = best_iy;
    out_p.x = best_ix * INV_SCALE;
    out_p.y = best_iy * INV_SCALE;
    out_p.world_box = {rt.box.minx + out_p.x, rt.box.maxx + out_p.x,
                       rt.box.miny + out_p.y, rt.box.maxy + out_p.y};
    return true;
}

static bool run_clipper_target_n(
    const std::vector<PieceType>& types,
    ClipperNFPCache& nfp_cache,
    const std::vector<int>& type_order,
    int target_n,
    bool interleaved,
    int score_mode,
    int angle_mode,
    double L,
    double W,
    std::vector<Placed>& out_sol,
    double& out_xmax,
    double time_limit_sec,
    std::chrono::steady_clock::time_point t_start
) {
    out_sol.clear();
    out_xmax = 0.0;

    std::vector<int> seq;
    if (interleaved) {
        for (int tid : type_order) {
            int cnt = types[tid].quantity * target_n;
            for (int c = 0; c < cnt; ++c) seq.push_back(tid);
        }
    } else {
        for (int s = 0; s < target_n; ++s) {
            for (int tid : type_order) {
                for (int q = 0; q < types[tid].quantity; ++q) seq.push_back(tid);
            }
        }
    }

    out_sol.reserve(seq.size());
    for (size_t idx = 0; idx < seq.size(); ++idx) {
        if ((idx & 7) == 0) {
            double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
            if (elapsed > time_limit_sec) return false;
        }
        Placed p;
        if (!place_one_clipper_nfp(types, nfp_cache, seq[idx], L, W, out_xmax, out_sol, p, score_mode, angle_mode, 0.0, time_limit_sec, t_start)) {
            return false;
        }
        out_xmax = std::max(out_xmax, p.world_box.maxx);
        out_sol.push_back(std::move(p));
    }
    return true;
}

static int run_clipper_tiled(
    const std::vector<PieceType>& types,
    ClipperNFPCache& nfp_cache,
    const std::vector<int>& type_order,
    int k_sets,
    bool interleaved,
    int score_mode,
    int angle_mode,
    int n_ub,
    double L,
    double W,
    std::vector<Placed>& out_sol,
    double& out_reward,
    double time_limit_sec,
    std::chrono::steady_clock::time_point t_start
) {
    out_reward = 0.0;
    if (k_sets <= 0 || k_sets > n_ub) return 0;
    std::vector<Placed> block;
    double block_xmax = 0.0;
    double block_limit = (k_sets == 1) ? (time_limit_sec * 0.85) : (time_limit_sec * 0.72);
    if (!run_clipper_target_n(types, nfp_cache, type_order, k_sets, interleaved, score_mode, angle_mode,
                              L, W, block, block_xmax, block_limit, t_start)) {
        return 0;
    }
    if (block.empty() || block_xmax > L - BOUND_SAFE) return 0;

    auto block_collides_shift = [&](int64_t idx) -> bool {
        for (const auto& a : block) {
            for (const auto& b : block) {
                int64_t bx = b.ix + idx;
                if (a.world_box.maxx + 2.0 < b.world_box.minx + idx * INV_SCALE) continue;
                if (b.world_box.maxx + idx * INV_SCALE + 2.0 < a.world_box.minx) continue;
                if (a.world_box.maxy + 2.0 < b.world_box.miny || b.world_box.maxy + 2.0 < a.world_box.miny) continue;
                const UnifiedNFP& nfp = nfp_cache.get(a.type_idx, a.tmpl_idx, b.type_idx, b.tmpl_idx);
                Point64 rel{bx - a.ix, b.iy - a.iy};
                if (rel.x < nfp.bounds.left || rel.x > nfp.bounds.right ||
                    rel.y < nfp.bounds.top || rel.y > nfp.bounds.bottom) continue;
                int winding = 0;
                for (const auto& path : nfp.paths) {
                    auto pip = PointInPolygon(rel, path);
                    if (pip == PointInPolygonResult::IsOn) return true;
                    if (pip == PointInPolygonResult::IsInside) {
                        winding += IsPositive(path) ? 1 : -1;
                    }
                }
                if (winding != 0) return true;
            }
        }
        return false;
    };

    int64_t lo = static_cast<int64_t>(block_xmax * 0.40 * SCALE);
    int64_t hi = static_cast<int64_t>((block_xmax + 3.0) * SCALE);
    for (int it = 0; it < 18; ++it) {
        int64_t mid = lo + (hi - lo) / 2;
        if (block_collides_shift(mid)) lo = mid + 1;
        else hi = mid;
    }
    int64_t pitch_i = hi + static_cast<int64_t>(0.015 * SCALE);
    double pitch = pitch_i * INV_SCALE;

    int copies = 1;
    while (block_xmax + copies * pitch <= L - BOUND_SAFE && (copies + 1) * k_sets <= n_ub) {
        copies++;
    }

    out_sol.clear();
    out_sol.reserve(block.size() * copies + 64);
    double cur_xmax = 0.0;
    for (int c = 0; c < copies; ++c) {
        int64_t sx_i = c * pitch_i;
        double sx = sx_i * INV_SCALE;
        for (const auto& bp : block) {
            Placed p = bp;
            p.ix += sx_i;
            p.x = p.ix * INV_SCALE;
            p.world_box.minx += sx;
            p.world_box.maxx += sx;
            cur_xmax = std::max(cur_xmax, p.world_box.maxx);
            out_sol.push_back(std::move(p));
        }
    }

    int sets_done = copies * k_sets;
    double tail_x = std::max(0.0, (copies - 1) * pitch - 120.0);

    // Fill remaining tail with Exact Clipper2 NFP!
    while (sets_done < n_ub) {
        size_t snap = out_sol.size();
        double snap_xmax = cur_xmax;
        bool ok = true;
        for (int tid : type_order) {
            for (int q = 0; q < types[tid].quantity; ++q) {
                double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
                if (elapsed > time_limit_sec) { ok = false; break; }
                Placed p;
                if (!place_one_clipper_nfp(types, nfp_cache, tid, L, W, cur_xmax, out_sol, p, score_mode, angle_mode, tail_x, time_limit_sec, t_start)) {
                    ok = false;
                    break;
                }
                cur_xmax = std::max(cur_xmax, p.world_box.maxx);
                out_sol.push_back(std::move(p));
            }
            if (!ok) break;
        }
        if (!ok) {
            out_sol.resize(snap);
            cur_xmax = snap_xmax;
            break;
        }
        sets_done++;
    }
    // Smooth reward for UCB1 bandit: fraction of UB achieved + bonus for tight xmax
    out_reward = static_cast<double>(sets_done) / std::max(1, n_ub) + 0.02 * (1.0 - cur_xmax / L);
    return sets_done;
}

// ============================================================================
// ELKERAN-STYLE PAIRWISE CLUSTERED SUPER-POLYGON EXACT-NFP PLACEMENT
// Places mated pairs (CrossPair & Same-Type 180-deg Point-Reflection) as 1st-class
// Exact-NFP super-polygons using ZERO extra Minkowski sums (reuses ClipperNFPCache!).
// ============================================================================
struct ClusterFrame {
    int ti_a = 0, ti_b = 0;
    int64_t dx_i = 0, dy_i = 0;
    AABB box;
};

struct ClusterTask {
    bool is_pair = false;
    int ta = 0, tb = 0;
    int num_frames = 0;
    ClusterFrame frames[2];
    double priority = 0.0;
};

static bool place_pair_clipper_nfp(
    const std::vector<PieceType>& types,
    ClipperNFPCache& nfp_cache,
    int ta,
    int tb,
    const ClusterFrame* frames,
    int num_frames,
    double L,
    double W,
    double cur_xmax,
    const std::vector<Placed>& placed,
    Placed& out_a,
    Placed& out_b,
    int score_mode,
    double x_window_start,
    double time_limit_sec,
    std::chrono::steady_clock::time_point t_start
) {
    bool found = false;
    double best_score = 1e30;
    int64_t best_xmax_i = static_cast<int64_t>(std::ceil(L * SCALE));
    int best_fi = 0;
    int64_t best_ix = 0, best_iy = 0;

    for (int fi = 0; fi < num_frames; ++fi) {
        if (std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count() > time_limit_sec) {
            return false;
        }
        const auto& fr = frames[fi];
        const auto& rta = types[ta].templates[fr.ti_a];
        const auto& rtb = types[tb].templates[fr.ti_b];
        double dx_mm = fr.dx_i * INV_SCALE;
        double dy_mm = fr.dy_i * INV_SCALE;
        AABB cbox{
            std::min(rta.box.minx, rtb.box.minx + dx_mm),
            std::max(rta.box.maxx, rtb.box.maxx + dx_mm),
            std::min(rta.box.miny, rtb.box.miny + dy_mm),
            std::max(rta.box.maxy, rtb.box.maxy + dy_mm)
        };
        double pw = cbox.maxx - cbox.minx;
        double ph = cbox.maxy - cbox.miny;
        if (ph > W - 2.0 * BOUND_SAFE || pw > L - 2.0 * BOUND_SAFE) continue;

        int64_t ixmin = static_cast<int64_t>(std::ceil((std::max(BOUND_SAFE, x_window_start) - cbox.minx) * SCALE));
        int64_t ixmax = static_cast<int64_t>(std::floor((L - BOUND_SAFE - cbox.maxx) * SCALE));
        int64_t iymin = static_cast<int64_t>(std::ceil((BOUND_SAFE - cbox.miny) * SCALE));
        int64_t iymax = static_cast<int64_t>(std::floor((W - BOUND_SAFE - cbox.maxy) * SCALE));
        if (ixmax < ixmin || iymax < iymin) continue;

        int64_t cbox_maxx_i = static_cast<int64_t>(std::llround(cbox.maxx * SCALE));
        int64_t win_w = static_cast<int64_t>(std::max(900.0, pw + 350.0) * SCALE);
        int64_t win_step = static_cast<int64_t>(std::max(650.0, pw + 150.0) * SCALE);
        double pad_slack = 4.0;

        bool fi_found = false;
        for (int64_t wx0 = ixmin; wx0 <= ixmax && !fi_found; wx0 += win_step) {
            if (std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count() > time_limit_sec) return false;
            if (found && wx0 + cbox_maxx_i > best_xmax_i + static_cast<int64_t>(pad_slack * SCALE)) break;
            int64_t wx1 = std::min(ixmax, wx0 + win_w);
            if (found) {
                int64_t cap = best_xmax_i - cbox_maxx_i + static_cast<int64_t>(pad_slack * SCALE);
                if (cap < wx0) break;
                wx1 = std::min(wx1, cap);
            }
            if (wx1 < wx0) break;

            Paths64 ifp;
            ifp.push_back({{wx0, iymin}, {wx1, iymin}, {wx1, iymax}, {wx0, iymax}});

            Paths64 clips;
            clips.reserve(96);
            double wx0_mm_a = wx0 * INV_SCALE + rta.box.minx - 3.0;
            double wx1_mm_a = wx1 * INV_SCALE + rta.box.maxx + 3.0;
            double wx0_mm_b = wx0 * INV_SCALE + dx_mm + rtb.box.minx - 3.0;
            double wx1_mm_b = wx1 * INV_SCALE + dx_mm + rtb.box.maxx + 3.0;

            for (const auto& op : placed) {
                if (!(op.world_box.maxx < wx0_mm_a || op.world_box.minx > wx1_mm_a)) {
                    const UnifiedNFP& nfp_a = nfp_cache.get(op.type_idx, op.tmpl_idx, ta, fr.ti_a);
                    int64_t bx0 = nfp_a.bounds.left + op.ix;
                    int64_t bx1 = nfp_a.bounds.right + op.ix;
                    int64_t by0 = nfp_a.bounds.top + op.iy;
                    int64_t by1 = nfp_a.bounds.bottom + op.iy;
                    if (!(bx1 < wx0 || bx0 > wx1 || by1 < iymin || by0 > iymax)) {
                        for (const auto& path : nfp_a.paths) {
                            Path64 shifted;
                            shifted.reserve(path.size());
                            for (const auto& v : path) shifted.emplace_back(v.x + op.ix, v.y + op.iy);
                            clips.push_back(std::move(shifted));
                        }
                    }
                }
                if (!(op.world_box.maxx < wx0_mm_b || op.world_box.minx > wx1_mm_b)) {
                    const UnifiedNFP& nfp_b = nfp_cache.get(op.type_idx, op.tmpl_idx, tb, fr.ti_b);
                    int64_t sbx = op.ix - fr.dx_i;
                    int64_t sby = op.iy - fr.dy_i;
                    int64_t bx0 = nfp_b.bounds.left + sbx;
                    int64_t bx1 = nfp_b.bounds.right + sbx;
                    int64_t by0 = nfp_b.bounds.top + sby;
                    int64_t by1 = nfp_b.bounds.bottom + sby;
                    if (!(bx1 < wx0 || bx0 > wx1 || by1 < iymin || by0 > iymax)) {
                        for (const auto& path : nfp_b.paths) {
                            Path64 shifted;
                            shifted.reserve(path.size());
                            for (const auto& v : path) shifted.emplace_back(v.x + sbx, v.y + sby);
                            clips.push_back(std::move(shifted));
                        }
                    }
                }
            }

            Paths64 feasible = clips.empty() ? ifp : Difference(ifp, clips, FillRule::NonZero);
            if (feasible.empty()) continue;

            for (const auto& path : feasible) {
                for (const auto& v : path) {
                    double cx = v.x * INV_SCALE;
                    double cy = v.y * INV_SCALE;
                    double right_edge = cx + cbox.maxx;
                    double y_bot = cy + cbox.miny;
                    double y_top = cy + cbox.maxy;
                    double score = right_edge;
                    if (score_mode == 0) {
                        score += 0.001 * y_bot;
                    } else if (score_mode == 1) {
                        score += 0.001 * (W - y_top);
                    } else if (score_mode == 2) {
                        score += 0.04 * y_bot;
                    } else if (score_mode == 3) {
                        score += 0.025 * std::min(y_bot, W - y_top);
                    } else if (score_mode == 4) {
                        double eff_x = std::max(cur_xmax, right_edge) + 0.35 * right_edge;
                        score = eff_x + 0.015 * std::min(y_bot, W - y_top);
                    } else {
                        score = cx + 0.35 * right_edge + 0.002 * y_bot;
                    }
                    if (score < best_score - 1e-6) {
                        best_score = score;
                        best_xmax_i = static_cast<int64_t>(std::ceil(right_edge * SCALE));
                        best_fi = fi;
                        best_ix = v.x;
                        best_iy = v.y;
                        found = true;
                        fi_found = true;
                    }
                }
            }
            if (fi_found) break;
        }
    }

    if (!found) return false;
    const auto& fr = frames[best_fi];
    const auto& rta = types[ta].templates[fr.ti_a];
    const auto& rtb = types[tb].templates[fr.ti_b];

    out_a.type_idx = ta;
    out_a.tmpl_idx = fr.ti_a;
    out_a.ix = best_ix;
    out_a.iy = best_iy;
    out_a.x = best_ix * INV_SCALE;
    out_a.y = best_iy * INV_SCALE;
    out_a.world_box = {rta.box.minx + out_a.x, rta.box.maxx + out_a.x,
                       rta.box.miny + out_a.y, rta.box.maxy + out_a.y};

    out_b.type_idx = tb;
    out_b.tmpl_idx = fr.ti_b;
    out_b.ix = best_ix + fr.dx_i;
    out_b.iy = best_iy + fr.dy_i;
    out_b.x = out_b.ix * INV_SCALE;
    out_b.y = out_b.iy * INV_SCALE;
    out_b.world_box = {rtb.box.minx + out_b.x, rtb.box.maxx + out_b.x,
                       rtb.box.miny + out_b.y, rtb.box.maxy + out_b.y};
    return true;
}

static std::vector<ClusterTask> build_cluster_tasks(
    const std::vector<PieceType>& types,
    const std::vector<CrossPair>& cross_pairs,
    ClipperNFPCache& nfp_cache,
    const std::vector<int>& type_order,
    int n_sets,
    bool shared_cache_only
) {
    std::vector<int> rem(types.size(), 0);
    for (size_t t = 0; t < types.size(); ++t) rem[t] = types[t].quantity * n_sets;

    std::vector<int> rank_pos(types.size(), 0);
    for (size_t i = 0; i < type_order.size(); ++i) rank_pos[type_order[i]] = static_cast<int>(i);

    std::vector<ClusterTask> tasks;
    if (!shared_cache_only) {
        // 1. Cross-Type Mated Pairs (Elkeran 4-angle pairwise clustering)
        for (const auto& cp : cross_pairs) {
            int pairs = std::min(rem[cp.ta], rem[cp.tb]);
            if (pairs <= 0) continue;
            ClusterTask ct;
            ct.is_pair = true;
            ct.ta = cp.ta;
            ct.tb = cp.tb;
            ct.num_frames = 2;
            ct.frames[0] = {cp.ti_a0, cp.ti_b0,
                            static_cast<int64_t>(std::llround(cp.delta0.x * SCALE)),
                            static_cast<int64_t>(std::llround(cp.delta0.y * SCALE)), cp.box0};
            ct.frames[1] = {cp.ti_a90, cp.ti_b90,
                            static_cast<int64_t>(std::llround(cp.delta90.x * SCALE)),
                            static_cast<int64_t>(std::llround(cp.delta90.y * SCALE)), cp.box90};
            ct.priority = types[cp.ta].area + types[cp.tb].area;
            for (int k = 0; k < pairs; ++k) tasks.push_back(ct);
            rem[cp.ta] -= pairs;
            rem[cp.tb] -= pairs;
        }
    }

    // 2. Same-Type 180-deg Mated Pairs:
    // If shared_cache_only=true, use {0,4} and {2,6} (100% shared with Min-BBox NFP cache, ZERO cache misses!)
    // Otherwise use Point-Reflection frames {1,5} and {3,7}.
    for (int tid : type_order) {
        const auto& pt = types[tid];
        if (pt.is_circle || pt.concavity < 0.04 || pt.templates.size() < 8 || rem[tid] < 2) continue;
        if (shared_cache_only) {
            Point64 d0, d2;
            bool ok0 = nfp_cache.get_best_180_mate(tid, 0, d0);
            bool ok2 = nfp_cache.get_best_180_mate(tid, 2, d2);
            if (!ok0 && !ok2) continue;
            int pairs = rem[tid] / 2;
            ClusterTask ct;
            ct.is_pair = true;
            ct.ta = tid;
            ct.tb = tid;
            ct.num_frames = 0;
            if (ok0) ct.frames[ct.num_frames++] = {0, 4, d0.x, d0.y, {}};
            if (ok2) ct.frames[ct.num_frames++] = {2, 6, d2.x, d2.y, {}};
            ct.priority = 2.0 * pt.area;
            for (int k = 0; k < pairs; ++k) tasks.push_back(ct);
            rem[tid] -= pairs * 2;
        } else if (pt.has_sym_pair) {
            int pairs = rem[tid] / 2;
            ClusterTask ct;
            ct.is_pair = true;
            ct.ta = tid;
            ct.tb = tid;
            ct.num_frames = 2;
            ct.frames[0] = {1, 5,
                            static_cast<int64_t>(std::llround(pt.sym_pair_delta0.x * SCALE)),
                            static_cast<int64_t>(std::llround(pt.sym_pair_delta0.y * SCALE)), pt.sym_pair_box0};
            ct.frames[1] = {3, 7,
                            static_cast<int64_t>(std::llround(pt.sym_pair_delta90.x * SCALE)),
                            static_cast<int64_t>(std::llround(pt.sym_pair_delta90.y * SCALE)), pt.sym_pair_box90};
            ct.priority = 2.0 * pt.area;
            for (int k = 0; k < pairs; ++k) tasks.push_back(ct);
            rem[tid] -= pairs * 2;
        }
    }

    // 3. Remaining single pieces (nest into cavities around clusters!)
    for (int tid : type_order) {
        for (int k = 0; k < rem[tid]; ++k) {
            ClusterTask ct;
            ct.is_pair = false;
            ct.ta = tid;
            ct.priority = types[tid].area * (1.0 + 0.05 * (static_cast<double>(types.size() - rank_pos[tid]) / std::max<size_t>(1, types.size())));
            tasks.push_back(ct);
        }
    }

    std::stable_sort(tasks.begin(), tasks.end(), [](const ClusterTask& a, const ClusterTask& b) {
        return a.priority > b.priority;
    });
    return tasks;
}

static bool run_clipper_clustered_target_n(
    const std::vector<PieceType>& types,
    const std::vector<CrossPair>& cross_pairs,
    ClipperNFPCache& nfp_cache,
    const std::vector<int>& type_order,
    int target_n,
    int score_mode,
    int angle_mode,
    bool shared_cache_only,
    double L,
    double W,
    std::vector<Placed>& out_sol,
    double& out_xmax,
    double time_limit_sec,
    std::chrono::steady_clock::time_point t_start
) {
    out_sol.clear();
    out_xmax = 0.0;
    auto tasks = build_cluster_tasks(types, cross_pairs, nfp_cache, type_order, target_n, shared_cache_only);
    out_sol.reserve(tasks.size() * 2);

    for (size_t idx = 0; idx < tasks.size(); ++idx) {
        if ((idx & 3) == 0) {
            double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
            if (elapsed > time_limit_sec) return false;
        }
        const auto& ct = tasks[idx];
        if (ct.is_pair) {
            Placed pa, pb;
            if (place_pair_clipper_nfp(types, nfp_cache, ct.ta, ct.tb, ct.frames, ct.num_frames,
                                       L, W, out_xmax, out_sol, pa, pb, score_mode, 0.0, time_limit_sec, t_start)) {
                out_xmax = std::max({out_xmax, pa.world_box.maxx, pb.world_box.maxx});
                out_sol.push_back(std::move(pa));
                out_sol.push_back(std::move(pb));
                continue;
            }
            // Graceful fallback: place the 2 members individually if pair doesn't fit tight space
            Placed p1, p2;
            if (!place_one_clipper_nfp(types, nfp_cache, ct.ta, L, W, out_xmax, out_sol, p1, score_mode, angle_mode, 0.0, time_limit_sec, t_start)) return false;
            out_xmax = std::max(out_xmax, p1.world_box.maxx);
            out_sol.push_back(std::move(p1));
            if (!place_one_clipper_nfp(types, nfp_cache, ct.tb, L, W, out_xmax, out_sol, p2, score_mode, angle_mode, 0.0, time_limit_sec, t_start)) return false;
            out_xmax = std::max(out_xmax, p2.world_box.maxx);
            out_sol.push_back(std::move(p2));
        } else {
            Placed p;
            if (!place_one_clipper_nfp(types, nfp_cache, ct.ta, L, W, out_xmax, out_sol, p, score_mode, angle_mode, 0.0, time_limit_sec, t_start)) return false;
            out_xmax = std::max(out_xmax, p.world_box.maxx);
            out_sol.push_back(std::move(p));
        }
    }
    return true;
}

static int run_clipper_clustered_tiled(
    const std::vector<PieceType>& types,
    const std::vector<CrossPair>& cross_pairs,
    ClipperNFPCache& nfp_cache,
    const std::vector<int>& type_order,
    int k_sets,
    int score_mode,
    int angle_mode,
    bool shared_cache_only,
    int n_ub,
    double L,
    double W,
    std::vector<Placed>& out_sol,
    double& out_reward,
    double time_limit_sec,
    std::chrono::steady_clock::time_point t_start
) {
    out_reward = 0.0;
    if (k_sets <= 0 || k_sets > n_ub) return 0;
    std::vector<Placed> block;
    double block_xmax = 0.0;
    double block_limit = (k_sets == 1) ? (time_limit_sec * 0.85) : (time_limit_sec * 0.72);
    if (!run_clipper_clustered_target_n(types, cross_pairs, nfp_cache, type_order, k_sets,
                                        score_mode, angle_mode, shared_cache_only, L, W, block, block_xmax, block_limit, t_start)) {
        return 0;
    }
    if (block.empty() || block_xmax > L - BOUND_SAFE) return 0;

    auto block_collides_shift = [&](int64_t idx) -> bool {
        for (const auto& a : block) {
            for (const auto& b : block) {
                int64_t bx = b.ix + idx;
                if (a.world_box.maxx + 2.0 < b.world_box.minx + idx * INV_SCALE) continue;
                if (b.world_box.maxx + idx * INV_SCALE + 2.0 < a.world_box.minx) continue;
                if (a.world_box.maxy + 2.0 < b.world_box.miny || b.world_box.maxy + 2.0 < a.world_box.miny) continue;
                const UnifiedNFP& nfp = nfp_cache.get(a.type_idx, a.tmpl_idx, b.type_idx, b.tmpl_idx);
                Point64 rel{bx - a.ix, b.iy - a.iy};
                if (rel.x < nfp.bounds.left || rel.x > nfp.bounds.right ||
                    rel.y < nfp.bounds.top || rel.y > nfp.bounds.bottom) continue;
                int winding = 0;
                for (const auto& path : nfp.paths) {
                    auto pip = PointInPolygon(rel, path);
                    if (pip == PointInPolygonResult::IsOn) return true;
                    if (pip == PointInPolygonResult::IsInside) {
                        winding += IsPositive(path) ? 1 : -1;
                    }
                }
                if (winding != 0) return true;
            }
        }
        return false;
    };

    int64_t lo = static_cast<int64_t>(block_xmax * 0.40 * SCALE);
    int64_t hi = static_cast<int64_t>((block_xmax + 3.0) * SCALE);
    for (int it = 0; it < 18; ++it) {
        int64_t mid = lo + (hi - lo) / 2;
        if (block_collides_shift(mid)) lo = mid + 1;
        else hi = mid;
    }
    int64_t pitch_i = hi + static_cast<int64_t>(0.015 * SCALE);
    double pitch = pitch_i * INV_SCALE;

    int copies = 1;
    while (block_xmax + copies * pitch <= L - BOUND_SAFE && (copies + 1) * k_sets <= n_ub) {
        copies++;
    }

    out_sol.clear();
    out_sol.reserve(block.size() * copies + 64);
    double cur_xmax = 0.0;
    for (int c = 0; c < copies; ++c) {
        int64_t sx_i = c * pitch_i;
        double sx = sx_i * INV_SCALE;
        for (const auto& bp : block) {
            Placed p = bp;
            p.ix += sx_i;
            p.x = p.ix * INV_SCALE;
            p.world_box.minx += sx;
            p.world_box.maxx += sx;
            cur_xmax = std::max(cur_xmax, p.world_box.maxx);
            out_sol.push_back(std::move(p));
        }
    }

    int sets_done = copies * k_sets;
    double tail_x = std::max(0.0, (copies - 1) * pitch - 120.0);
    auto one_set_tasks = build_cluster_tasks(types, cross_pairs, nfp_cache, type_order, 1, shared_cache_only);

    // Fill remaining tail with Clustered + Single Exact Clipper2 NFP!
    while (sets_done < n_ub) {
        size_t snap = out_sol.size();
        double snap_xmax = cur_xmax;
        bool ok = true;
        for (const auto& ct : one_set_tasks) {
            double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
            if (elapsed > time_limit_sec) { ok = false; break; }
            if (ct.is_pair) {
                Placed pa, pb;
                if (place_pair_clipper_nfp(types, nfp_cache, ct.ta, ct.tb, ct.frames, ct.num_frames,
                                           L, W, cur_xmax, out_sol, pa, pb, score_mode, tail_x, time_limit_sec, t_start)) {
                    cur_xmax = std::max({cur_xmax, pa.world_box.maxx, pb.world_box.maxx});
                    out_sol.push_back(std::move(pa));
                    out_sol.push_back(std::move(pb));
                } else {
                    Placed p1, p2;
                    if (!place_one_clipper_nfp(types, nfp_cache, ct.ta, L, W, cur_xmax, out_sol, p1, score_mode, angle_mode, tail_x, time_limit_sec, t_start)) { ok = false; break; }
                    cur_xmax = std::max(cur_xmax, p1.world_box.maxx);
                    out_sol.push_back(std::move(p1));
                    if (!place_one_clipper_nfp(types, nfp_cache, ct.tb, L, W, cur_xmax, out_sol, p2, score_mode, angle_mode, tail_x, time_limit_sec, t_start)) { ok = false; break; }
                    cur_xmax = std::max(cur_xmax, p2.world_box.maxx);
                    out_sol.push_back(std::move(p2));
                }
            } else {
                Placed p;
                if (!place_one_clipper_nfp(types, nfp_cache, ct.ta, L, W, cur_xmax, out_sol, p, score_mode, angle_mode, tail_x, time_limit_sec, t_start)) { ok = false; break; }
                cur_xmax = std::max(cur_xmax, p.world_box.maxx);
                out_sol.push_back(std::move(p));
            }
        }
        if (!ok) {
            out_sol.resize(snap);
            cur_xmax = snap_xmax;
            break;
        }
        sets_done++;
    }
    out_reward = static_cast<double>(sets_done) / std::max(1, n_ub) + 0.02 * (1.0 - cur_xmax / L);
    return sets_done;
}

// ============================================================================
// FAST ANYTIME 2D MAXRECTS FALLBACK WITH POINT-REFLECTION & CROSS-TYPE PAIRS
// Multi-heuristic (Left / ShortSide / Bottom) + randomized order refinement.
// ============================================================================
static int run_fast_aabb_fallback(
    const std::vector<PieceType>& types,
    const std::vector<CrossPair>& cross_pairs,
    const std::vector<int>& type_order,
    int n_ub,
    double L,
    double W,
    std::vector<Placed>& out_sol,
    double& out_xmax,
    std::vector<Placed>& repair_seed,
    std::chrono::steady_clock::time_point refinement_deadline
) {
    out_sol.clear();
    out_xmax = 0.0;
    const double pad = 1.04;  // strict safe AABB separation >= 1.04 mm > 1.0 mm

    struct FRect { double x, y, w, h; };
    struct PackItem { int kind; int idx; };  // kind: 0=single(tid), 1=same_pair(tid), 2=cross_pair(cp_idx)
    enum class Fit { Left, ShortSide, Bottom, Area };
    auto score = [](Fit fit, const FRect& r, double w, double h) {
        if (fit == Fit::ShortSide) return std::min(r.w - w, r.h - h);
        if (fit == Fit::Area) return r.w * r.h - w * h;
        if (fit == Fit::Bottom) return r.y + h + 0.002 * r.x;
        return r.x + w + 0.002 * r.y;
    };

    // Reordering cannot fix a padded area overflow for the same pairing
    // mode and count. Odd and even counts may have different leftovers.
    int overflow[3] = {-1, -1, -1};
    double best_missing = L * W * 0.065;
    auto try_pack_n = [&](int target_n, const std::vector<int>& ord, int pair_mode, Fit fit, bool refining, std::vector<Placed>& sol, double& xm) -> bool {
        if (overflow[pair_mode] == target_n) return false;
        sol.clear();
        xm = 0.0;
        double canvas_L = L - 2.0 * BOUND_SAFE + pad;
        double canvas_W = W - 2.0 * BOUND_SAFE + pad;
        std::vector<FRect> free_rects = {{0.0, 0.0, canvas_L, canvas_W}};
        free_rects.reserve(256);

        std::vector<int> rem(types.size(), 0);
        for (size_t t = 0; t < types.size(); ++t) rem[t] = types[t].quantity * target_n;

        std::vector<PackItem> seq;
        if (pair_mode == 2) {
            // Mode 2: Cross-Type Point-Reflection Super-Tiles first, then same-type pairs, then singles!
            for (size_t ci = 0; ci < cross_pairs.size(); ++ci) {
                const auto& cp = cross_pairs[ci];
                int k = std::min(rem[cp.ta], rem[cp.tb]);
                rem[cp.ta] -= k;
                rem[cp.tb] -= k;
                for (int c = 0; c < k; ++c) seq.push_back({2, static_cast<int>(ci)});
            }
        }
        for (int tid : ord) {
            int cnt = rem[tid];
            if (cnt <= 0) continue;
            if (pair_mode >= 1 && types[tid].has_sym_pair && types[tid].templates.size() >= 8) {
                int np = cnt / 2;
                for (int c = 0; c < np; ++c) seq.push_back({1, tid});
                if (cnt & 1) seq.push_back({0, tid});
            } else {
                for (int c = 0; c < cnt; ++c) seq.push_back({0, tid});
            }
        }
        // Quarter-turns preserve the area and short side of each box. Even
        // a perfect tiling cannot fit if the padded boxes exceed the canvas.
        std::vector<double> min_side(seq.size() + 1, 1e30);
        double required = 0.0;
        for (size_t i = seq.size(); i-- > 0; ) {
            const auto& it = seq[i];
            const AABB& box = (it.kind == 2) ? cross_pairs[it.idx].box0
                            : (it.kind == 1) ? types[it.idx].sym_pair_box0
                                             : types[it.idx].templates[0].box;
            double w = box.maxx - box.minx + pad, h = box.maxy - box.miny + pad;
            required += w * h;
            min_side[i] = std::min({w, h, min_side[i + 1]});
        }
        // For a near miss, the last few pieces may fit in concavities
        // even when their bounding boxes cannot fit.
        if (required > canvas_L * canvas_W + (refining ? best_missing : 0.0) + 1e-6) {
            if (!refining) return false;
            overflow[pair_mode] = target_n;
            return false;
        }
        sol.reserve(seq.size() * 2);

        std::vector<FRect> next_rects;
        for (size_t pos = 0; pos < seq.size(); ++pos) {
            const auto& item = seq[pos];
            if (refining && std::chrono::steady_clock::now() >= refinement_deadline) return false;
            double best_score = 1e30;
            int best_ti = -1;
            double best_x = 0.0, best_y = 0.0, best_rw = 0.0, best_rh = 0.0;

            if (item.kind == 2) {
                const auto& cp = cross_pairs[item.idx];
                const AABB pboxes[2] = {cp.box0, cp.box90};
                for (int ci = 0; ci < 2; ++ci) {
                    double rw = (pboxes[ci].maxx - pboxes[ci].minx) + pad;
                    double rh = (pboxes[ci].maxy - pboxes[ci].miny) + pad;
                    if (rh > canvas_W + 1e-9 || rw > canvas_L + 1e-9) continue;
                    for (const auto& fr : free_rects) {
                        if (rw <= fr.w + 1e-9 && rh <= fr.h + 1e-9) {
                            double sc = score(fit, fr, rw, rh);
                            if (sc < best_score) {
                                best_score = sc; best_ti = ci;
                                best_x = fr.x; best_y = fr.y; best_rw = rw; best_rh = rh;
                            }
                        }
                    }
                }
            } else if (item.kind == 1) {
                const PieceType& pt = types[item.idx];
                const AABB pboxes[2] = {pt.sym_pair_box0, pt.sym_pair_box90};
                for (int ci = 0; ci < 2; ++ci) {
                    double rw = (pboxes[ci].maxx - pboxes[ci].minx) + pad;
                    double rh = (pboxes[ci].maxy - pboxes[ci].miny) + pad;
                    if (rh > canvas_W + 1e-9 || rw > canvas_L + 1e-9) continue;
                    for (const auto& fr : free_rects) {
                        if (rw <= fr.w + 1e-9 && rh <= fr.h + 1e-9) {
                            double sc = score(fit, fr, rw, rh);
                            if (sc < best_score) {
                                best_score = sc; best_ti = ci;
                                best_x = fr.x; best_y = fr.y; best_rw = rw; best_rh = rh;
                            }
                        }
                    }
                }
            } else {
                const PieceType& pt = types[item.idx];
                int nt = std::min<int>(8, static_cast<int>(pt.templates.size()));
                int step = (nt >= 8) ? 2 : 1;
                int max_ti = (nt >= 8) ? 4 : nt;
                for (int ti = 0; ti < max_ti; ti += step) {
                    const auto& b = pt.templates[ti].box;
                    double rw = (b.maxx - b.minx) + pad;
                    double rh = (b.maxy - b.miny) + pad;
                    if (rh > canvas_W + 1e-9 || rw > canvas_L + 1e-9) continue;
                    for (const auto& fr : free_rects) {
                        if (rw <= fr.w + 1e-9 && rh <= fr.h + 1e-9) {
                            double sc = score(fit, fr, rw, rh);
                            if (sc < best_score) {
                                best_score = sc; best_ti = ti;
                                best_x = fr.x; best_y = fr.y; best_rw = rw; best_rh = rh;
                            }
                        }
                    }
                }
            }
            if (best_ti < 0) {
                if (refining && required < best_missing && !sol.empty()) {
                    best_missing = required;
                    repair_seed = sol;
                }
                return false;
            }
            required -= best_rw * best_rh;

            // Split overlapping free rectangles with double-buffered MaxRects.
            double px0 = best_x, py0 = best_y, px1 = best_x + best_rw, py1 = best_y + best_rh;
            next_rects.clear();
            next_rects.reserve(free_rects.size() + 8);
            for (const auto& r : free_rects) {
                double rx1 = r.x + r.w, ry1 = r.y + r.h;
                if (px0 >= rx1 - 1e-9 || px1 <= r.x + 1e-9 || py0 >= ry1 - 1e-9 || py1 <= r.y + 1e-9) {
                    next_rects.push_back(r);
                    continue;
                }
                if (px0 > r.x + 1e-6) next_rects.push_back({r.x, r.y, px0 - r.x, r.h});
                if (px1 < rx1 - 1e-6) next_rects.push_back({px1, r.y, rx1 - px1, r.h});
                if (py0 > r.y + 1e-6) next_rects.push_back({r.x, r.y, r.w, py0 - r.y});
                if (py1 < ry1 - 1e-6) next_rects.push_back({r.x, py1, r.w, ry1 - py1});
            }
            free_rects.swap(next_rects);
            // Splitting only shrinks free space. Drop strips too narrow
            // for every remaining item before quadratic containment tests.
            const double cutoff = min_side[pos + 1] - 1e-9;
            free_rects.erase(std::remove_if(free_rects.begin(), free_rects.end(),
                [cutoff](const FRect& r) { return r.w < cutoff || r.h < cutoff; }),
                free_rects.end());
            for (size_t i = 0; i < free_rects.size(); ++i) {
                for (size_t j = i + 1; j < free_rects.size(); ) {
                    const auto& a = free_rects[i];
                    const auto& b = free_rects[j];
                    bool b_in_a = (b.x >= a.x - 1e-9 && b.y >= a.y - 1e-9 &&
                                   b.x + b.w <= a.x + a.w + 1e-9 && b.y + b.h <= a.y + a.h + 1e-9);
                    if (b_in_a) { free_rects[j] = free_rects.back(); free_rects.pop_back(); continue; }
                    bool a_in_b = (a.x >= b.x - 1e-9 && a.y >= b.y - 1e-9 &&
                                   a.x + a.w <= b.x + b.w + 1e-9 && a.y + a.h <= b.y + b.h + 1e-9);
                    if (a_in_b) { free_rects[i] = free_rects.back(); free_rects.pop_back(); --i; break; }
                    ++j;
                }
            }

            if (item.kind == 2) {
                const auto& cp = cross_pairs[item.idx];
                int ti1 = (best_ti == 0) ? cp.ti_a0 : cp.ti_a90;
                int ti2 = (best_ti == 0) ? cp.ti_b0 : cp.ti_b90;
                const AABB& pb = (best_ti == 0) ? cp.box0 : cp.box90;
                const Pt& pd = (best_ti == 0) ? cp.delta0 : cp.delta90;
                double px_min = BOUND_SAFE + best_x;
                double py_min = BOUND_SAFE + best_y;
                int64_t ix1 = static_cast<int64_t>(std::ceil((px_min - pb.minx) * SCALE));
                int64_t iy1 = static_cast<int64_t>(std::ceil((py_min - pb.miny) * SCALE));
                int64_t ix2 = ix1 + static_cast<int64_t>(std::llround(pd.x * SCALE));
                int64_t iy2 = iy1 + static_cast<int64_t>(std::llround(pd.y * SCALE));
                int tids[2] = {cp.ta, cp.tb};
                int tis[2] = {ti1, ti2};
                int64_t ixs[2] = {ix1, ix2};
                int64_t iys[2] = {iy1, iy2};
                for (int k = 0; k < 2; ++k) {
                    const auto& rt = types[tids[k]].templates[tis[k]];
                    Placed p;
                    p.type_idx = tids[k]; p.tmpl_idx = tis[k];
                    p.ix = ixs[k]; p.iy = iys[k];
                    p.x = p.ix * INV_SCALE; p.y = p.iy * INV_SCALE;
                    p.world_box = {rt.box.minx + p.x, rt.box.maxx + p.x, rt.box.miny + p.y, rt.box.maxy + p.y};
                    if (p.world_box.minx < 0.0 || p.world_box.maxx > L - 1e-4 ||
                        p.world_box.miny < 0.0 || p.world_box.maxy > W - 1e-4) return false;
                    xm = std::max(xm, p.world_box.maxx);
                    sol.push_back(std::move(p));
                }
            } else if (item.kind == 1) {
                int tid = item.idx;
                const PieceType& pt = types[tid];
                int ti1 = (best_ti == 0) ? 1 : 3;
                int ti2 = (best_ti == 0) ? 5 : 7;
                const AABB& pb = (best_ti == 0) ? pt.sym_pair_box0 : pt.sym_pair_box90;
                const Pt& pd = (best_ti == 0) ? pt.sym_pair_delta0 : pt.sym_pair_delta90;
                double px_min = BOUND_SAFE + best_x;
                double py_min = BOUND_SAFE + best_y;
                int64_t ix1 = static_cast<int64_t>(std::ceil((px_min - pb.minx) * SCALE));
                int64_t iy1 = static_cast<int64_t>(std::ceil((py_min - pb.miny) * SCALE));
                int64_t ix2 = ix1 + static_cast<int64_t>(std::llround(pd.x * SCALE));
                int64_t iy2 = iy1 + static_cast<int64_t>(std::llround(pd.y * SCALE));
                for (int k = 0; k < 2; ++k) {
                    int ti = (k == 0) ? ti1 : ti2;
                    int64_t ix = (k == 0) ? ix1 : ix2;
                    int64_t iy = (k == 0) ? iy1 : iy2;
                    const auto& rt = pt.templates[ti];
                    Placed p;
                    p.type_idx = tid; p.tmpl_idx = ti;
                    p.ix = ix; p.iy = iy;
                    p.x = ix * INV_SCALE; p.y = iy * INV_SCALE;
                    p.world_box = {rt.box.minx + p.x, rt.box.maxx + p.x, rt.box.miny + p.y, rt.box.maxy + p.y};
                    if (p.world_box.minx < 0.0 || p.world_box.maxx > L - 1e-4 ||
                        p.world_box.miny < 0.0 || p.world_box.maxy > W - 1e-4) return false;
                    xm = std::max(xm, p.world_box.maxx);
                    sol.push_back(std::move(p));
                }
            } else {
                int tid = item.idx;
                const auto& rt = types[tid].templates[best_ti];
                Placed p;
                p.type_idx = tid; p.tmpl_idx = best_ti;
                double px_min = BOUND_SAFE + best_x;
                double py_min = BOUND_SAFE + best_y;
                p.ix = static_cast<int64_t>(std::ceil((px_min - rt.box.minx) * SCALE));
                p.iy = static_cast<int64_t>(std::ceil((py_min - rt.box.miny) * SCALE));
                p.x = p.ix * INV_SCALE; p.y = p.iy * INV_SCALE;
                p.world_box = {rt.box.minx + p.x, rt.box.maxx + p.x, rt.box.miny + p.y, rt.box.maxy + p.y};
                if (p.world_box.minx < 0.0 || p.world_box.maxx > L - 1e-4 ||
                    p.world_box.miny < 0.0 || p.world_box.maxy > W - 1e-4) return false;
                xm = std::max(xm, p.world_box.maxx);
                sol.push_back(std::move(p));
            }
        }
        return true;
    };

    std::vector<int> ord_maxside = type_order;
    std::sort(ord_maxside.begin(), ord_maxside.end(), [&](int a, int b) {
        const auto& ba = types[a].templates[0].box;
        const auto& bb = types[b].templates[0].box;
        double ma = std::max(ba.maxx - ba.minx, ba.maxy - ba.miny);
        double mb = std::max(bb.maxx - bb.minx, bb.maxy - bb.miny);
        return ma > mb;
    });

    int best_n = 0;
    std::vector<int> modes = cross_pairs.empty() ? std::vector<int>{1, 0} : std::vector<int>{2, 1, 0};
    for (int pm : modes) {
        for (const auto& ord : {type_order, ord_maxside}) {
            int lo = best_n, hi = n_ub;
            while (lo < hi) {
                int mid = lo + (hi - lo + 1) / 2;
                std::vector<Placed> tmp;
                double xm = 0.0;
                if (try_pack_n(mid, ord, pm, Fit::Left, false, tmp, xm)) {
                    lo = mid;
                    if (lo > best_n || (lo == best_n && xm < out_xmax)) {
                        best_n = lo;
                        out_sol = std::move(tmp);
                        out_xmax = xm;
                    }
                } else {
                    hi = mid - 1;
                }
            }
        }
    }
    // Small changes to piece order or fit rule can open very different free strips.
    // Probe one additional complete set and only retain completed layouts.
    std::mt19937 rng(7321);
    const Fit fits[] = {Fit::ShortSide, Fit::Bottom, Fit::Left, Fit::Area};
    for (int trial = 0; best_n < n_ub && trial < 384; ++trial) {
        if (std::all_of(modes.begin(), modes.end(),
                        [&](int m) { return overflow[m] == best_n + 1; })) break;
        if (std::chrono::steady_clock::now() >= refinement_deadline) break;
        auto order = (trial % 2 == 0) ? type_order : ord_maxside;
        if (trial >= 4 && order.size() > 1) {
            std::uniform_int_distribution<size_t> pick(0, order.size() - 1);
            for (int swap = 0; swap <= trial % 4; ++swap)
                std::swap(order[pick(rng)], order[pick(rng)]);
        }
        // Prioritize paired modes (~86% paired, ~14% single) matching origin/main's winning schedule
        int pm = (trial % 7 == 6) ? 0
               : (!cross_pairs.empty() && (trial % 3 == 0)) ? 2 : 1;
        while (best_n < n_ub && std::chrono::steady_clock::now() < refinement_deadline) {
            std::vector<Placed> candidate;
            double xmax = 0.0;
            if (!try_pack_n(best_n + 1, order, pm, fits[trial % 4], true, candidate, xmax)) break;
            ++best_n;
            repair_seed.clear();
            best_missing = L * W * 0.065;
            out_sol = std::move(candidate);
            out_xmax = xmax;
        }
    }
    return best_n;
}

// ============================================================================
// EXACT-NFP LEFT COMPACTION + TAIL REFILL (Coordinate Descent on cached NFPs)
// ============================================================================
static int compact_and_refill_nfp(
    const std::vector<PieceType>& types,
    ClipperNFPCache& nfp_cache,
    const std::vector<int>& type_order,
    int cur_n,
    int n_ub,
    double L,
    double W,
    std::vector<Placed>& sol,
    double& cur_xmax,
    double time_limit_sec,
    std::chrono::steady_clock::time_point t_start
) {
    if (sol.empty() || cur_n <= 0 || cur_n >= n_ub) return cur_n;

    double compact_deadline = (time_limit_sec >= 25.0) ? (time_limit_sec * 0.915) : (time_limit_sec * 0.955);
    for (int pass = 0; pass < 2; ++pass) {
        if (std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count() > compact_deadline) {
            break;
        }
        // Sort indices by world_box.minx ascending so leftmost pieces compact first
        std::vector<size_t> order(sol.size());
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
            return sol[a].world_box.minx < sol[b].world_box.minx;
        });

        double total_shift = 0.0;
        for (size_t oi = 0; oi < order.size(); ++oi) {
            if (std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count() > compact_deadline) break;
            size_t idx = order[oi];
            const Placed& cur = sol[idx];
            const PieceType& pt = types[cur.type_idx];
            // Keep current template only (2x faster! Completes full pass on 250+ pieces within 15s budget!)
            int cti = cur.tmpl_idx;
            int best_ti = cur.tmpl_idx;
            int64_t best_ix = cur.ix;
            int64_t best_iy = cur.iy;
            double best_maxx = cur.world_box.maxx;

            {
                const auto& rt = pt.templates[cti];
                int64_t ixmin = static_cast<int64_t>(std::ceil((BOUND_SAFE - rt.box.minx) * SCALE));
                int64_t iymin = static_cast<int64_t>(std::ceil((BOUND_SAFE - rt.box.miny) * SCALE));
                int64_t iymax = static_cast<int64_t>(std::floor((W - BOUND_SAFE - rt.box.maxy) * SCALE));
                int64_t cur_right_ix = static_cast<int64_t>(std::floor((best_maxx - rt.box.maxx) * SCALE));
                if (cur_right_ix <= ixmin + static_cast<int64_t>(0.5 * SCALE) || iymax < iymin) continue;

                int64_t wx0 = std::max(ixmin, cur_right_ix - static_cast<int64_t>(480.0 * SCALE));
                int64_t wx1 = cur_right_ix;
                if (wx1 <= wx0) continue;

                Paths64 ifp;
                ifp.push_back({{wx0, iymin}, {wx1, iymin}, {wx1, iymax}, {wx0, iymax}});

                Paths64 clips;
                clips.reserve(48);
                double wx0_mm = wx0 * INV_SCALE + rt.box.minx - 3.0;
                double wx1_mm = wx1 * INV_SCALE + rt.box.maxx + 3.0;
                for (size_t j = 0; j < sol.size(); ++j) {
                    if (j == idx) continue;
                    const auto& op = sol[j];
                    if (op.world_box.maxx < wx0_mm || op.world_box.minx > wx1_mm) continue;
                    const UnifiedNFP& nfp = nfp_cache.get(op.type_idx, op.tmpl_idx, cur.type_idx, cti);
                    int64_t bx0 = nfp.bounds.left + op.ix;
                    int64_t bx1 = nfp.bounds.right + op.ix;
                    int64_t by0 = nfp.bounds.top + op.iy;
                    int64_t by1 = nfp.bounds.bottom + op.iy;
                    if (bx1 < wx0 || bx0 > wx1 || by1 < iymin || by0 > iymax) continue;
                    for (const auto& path : nfp.paths) {
                        Path64 shifted;
                        shifted.reserve(path.size());
                        for (const auto& v : path) shifted.emplace_back(v.x + op.ix, v.y + op.iy);
                        clips.push_back(std::move(shifted));
                    }
                }

                Paths64 feasible = clips.empty() ? ifp : Difference(ifp, clips, FillRule::NonZero);
                if (feasible.empty()) continue;

                for (const auto& path : feasible) {
                    for (const auto& v : path) {
                        double cand_maxx = v.x * INV_SCALE + rt.box.maxx;
                        if (cand_maxx < best_maxx - 0.05) {
                            best_maxx = cand_maxx;
                            best_ti = cti;
                            best_ix = v.x;
                            best_iy = v.y;
                        }
                    }
                }
            }
            if (best_maxx < cur.world_box.maxx - 0.05) {
                const auto& rt = pt.templates[best_ti];
                total_shift += (cur.world_box.maxx - best_maxx);
                sol[idx].tmpl_idx = best_ti;
                sol[idx].ix = best_ix;
                sol[idx].iy = best_iy;
                sol[idx].x = best_ix * INV_SCALE;
                sol[idx].y = best_iy * INV_SCALE;
                sol[idx].world_box = {rt.box.minx + sol[idx].x, rt.box.maxx + sol[idx].x,
                                      rt.box.miny + sol[idx].y, rt.box.maxy + sol[idx].y};
            }
        }
        if (total_shift < 2.0) break;
    }

    cur_xmax = 0.0;
    for (const auto& p : sol) cur_xmax = std::max(cur_xmax, p.world_box.maxx);

    // Attempt to pack additional complete sets using FULL-FABRIC BACKFILL (tail_x = 0.0)
    // so smaller/slender pieces of set n+1 can slip into any cavity across [0, L]!
    int sets_done = cur_n;
    double refill_deadline = (time_limit_sec >= 25.0) ? (time_limit_sec * 0.945) : (time_limit_sec * 0.980);
    while (sets_done < n_ub) {
        if (std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count() > refill_deadline) {
            break;
        }
        size_t snap = sol.size();
        double snap_xmax = cur_xmax;
        bool ok = true;
        for (int tid : type_order) {
            for (int q = 0; q < types[tid].quantity; ++q) {
                if (std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count() > refill_deadline) {
                    ok = false;
                    break;
                }
                Placed p;
                if (!place_one_clipper_nfp(types, nfp_cache, tid, L, W, cur_xmax, sol, p, 4, 0, 0.0, refill_deadline, t_start)) {
                    ok = false;
                    break;
                }
                cur_xmax = std::max(cur_xmax, p.world_box.maxx);
                sol.push_back(std::move(p));
            }
            if (!ok) break;
        }
        if (!ok) {
            sol.resize(snap);
            cur_xmax = snap_xmax;
            break;
        }
        sets_done++;
    }

    // ========================================================================
    // v5: EXACT-NFP RUIN-AND-RECREATE (LNS) ON THE RIGHT TAIL!
    // Unlocks jammed right-tail boundaries by removing rightmost pieces,
    // merging them with +1 new set, and re-packing together on warm {0,2,4,6} cache!
    // ========================================================================
    const double ruin_fracs[3] = {0.20, 0.32, 0.44};
    const int ruin_modes[2] = {4, 3};  // Cavity-First, Wall-Hug
    while (sets_done < n_ub) {
        double now_el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
        if (now_el > refill_deadline - 0.15) break;

        bool gained = false;
        for (int ri = 0; ri < 3 && !gained; ++ri) {
            now_el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
            if (now_el > refill_deadline - 0.10) break;

            double ruin_w = std::max(650.0, cur_xmax * ruin_fracs[ri]);
            double cut_x = std::max(0.0, cur_xmax - ruin_w);

            std::vector<Placed> kept;
            kept.reserve(sol.size());
            std::vector<int> rem_counts(types.size(), 0);
            int removed_total = 0;
            for (const auto& p : sol) {
                if (p.world_box.maxx > cut_x) {
                    rem_counts[p.type_idx]++;
                    removed_total++;
                } else {
                    kept.push_back(p);
                }
            }
            if (removed_total < 4 || removed_total > 110) continue;

            // Merge removed tail pieces + 1 full new set!
            for (size_t t = 0; t < types.size(); ++t) rem_counts[t] += types[t].quantity;

            // Build merged piece list (largest/hardest first via type_order)
            std::vector<int> merged_seq;
            merged_seq.reserve(removed_total + 48);
            for (int tid : type_order) {
                for (int c = 0; c < rem_counts[tid]; ++c) merged_seq.push_back(tid);
            }

            double kept_xmax = 0.0;
            for (const auto& p : kept) kept_xmax = std::max(kept_xmax, p.world_box.maxx);
            double win_start = std::max(0.0, cut_x - 320.0);

            // Try 2 recreate modes: Cavity-First (4) & Wall-Hug (3)
            for (int mi = 0; mi < 2 && !gained; ++mi) {
                now_el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
                if (now_el > refill_deadline - 0.05) break;

                std::vector<Placed> trial = kept;
                trial.reserve(kept.size() + merged_seq.size());
                double t_xmax = kept_xmax;
                bool ok = true;
                for (size_t k = 0; k < merged_seq.size(); ++k) {
                    if ((k & 3) == 0 && std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count() > refill_deadline) {
                        ok = false;
                        break;
                    }
                    Placed p;
                    if (!place_one_clipper_nfp(types, nfp_cache, merged_seq[k], L, W, t_xmax, trial, p,
                                               ruin_modes[mi], 0, win_start, refill_deadline, t_start)) {
                        ok = false;
                        break;
                    }
                    t_xmax = std::max(t_xmax, p.world_box.maxx);
                    trial.push_back(std::move(p));
                }
                if (ok) {
                    sol = std::move(trial);
                    cur_xmax = t_xmax;
                    sets_done++;
                    gained = true;
                }
            }
        }
        if (!gained) break;
    }
    return sets_done;
}

static std::string read_file(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("Cannot open: " + path);
    std::ostringstream ss;
    ss << f.rdbuf();
    return ss.str();
}

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "Usage: nfp_clipper_solver <input.json> <output.json> [time_limit_sec=15.0]\n";
        return 2;
    }
    double time_limit = (argc >= 4) ? std::stod(argv[3]) : 15.0;
    auto t_start = std::chrono::steady_clock::now();

    try {
        auto in_json = mjson::parse(read_file(argv[1]));
        double L = in_json.at("L").num;
        double W = in_json.at("W").num;

        int total_pieces_in_set = 0;
        for (const auto& pv : in_json.at("pieces").arr) {
            total_pieces_in_set += static_cast<int>(std::llround(pv.at("quantity").num));
        }
        // Adaptive Hausdorff tolerance: tighter (0.22mm) on <=22 pieces/set, fast (0.30mm) on heavy sets
        double simp_tol = (total_pieces_in_set <= 22) ? 0.22 : 0.30;

        std::vector<PieceType> types;
        double set_area = 0.0;
        for (const auto& pv : in_json.at("pieces").arr) {
            PieceType pt;
            pt.type_idx = static_cast<int>(types.size());
            pt.id = pv.at("id").str;
            pt.quantity = static_cast<int>(std::llround(pv.at("quantity").num));
            if (pv.has("radius")) {
                pt.is_circle = true;
                pt.radius = pv.at("radius").num;
                pt.bound_radius = pt.radius;
                pt.area = PI * pt.radius * pt.radius;
                pt.perimeter = 2.0 * PI * pt.radius;
                pt.concavity = 0.0;
                pt.rect_fill = PI / 4.0;
                pt.elongation = 1.0;
                pt.templates.push_back(make_template(pt, 0.0));
            } else {
                pt.is_circle = false;
                for (const auto& v : pv.at("vertices").arr) {
                    pt.orig_vertices.push_back({v.arr[0].num, v.arr[1].num});
                }
                pt.area = poly_area(pt.orig_vertices);
                pt.perimeter = poly_perimeter(pt.orig_vertices);
                Pt mean{0, 0};
                for (const auto& p : pt.orig_vertices) { mean.x += p.x; mean.y += p.y; }
                mean.x /= pt.orig_vertices.size();
                mean.y /= pt.orig_vertices.size();
                pt.mean_center = mean;
                pt.centered_vertices.resize(pt.orig_vertices.size());
                pt.bound_radius = 0.0;
                for (size_t i = 0; i < pt.orig_vertices.size(); ++i) {
                    pt.centered_vertices[i] = pt.orig_vertices[i] - mean;
                    pt.bound_radius = std::max(pt.bound_radius, std::hypot(pt.centered_vertices[i].x, pt.centered_vertices[i].y));
                }

                auto hull = convex_hull(pt.centered_vertices);
                double hull_area = poly_area(hull);
                pt.concavity = (hull_area > 1e-6) ? std::max(0.0, 1.0 - pt.area / hull_area) : 0.0;
                auto mb = min_bbox_info(pt.centered_vertices);
                pt.rect_fill = std::clamp(pt.area / std::max(1.0, mb.area), 0.0, 1.0);
                pt.elongation = std::max(mb.w, mb.h) / std::max(1.0, std::min(mb.w, mb.h));

                if (hull_area > 0 && pt.area / hull_area >= (pt.orig_vertices.size() <= 32 ? 0.96 : 0.94)) {
                    auto simp = simplify_with_tol(hull, simp_tol, pt.simp_dev);
                    pt.base_parts = convex_decompose(simp);
                } else {
                    double cur_tol = simp_tol;
                    auto simp = simplify_with_tol(pt.centered_vertices, cur_tol, pt.simp_dev);
                    pt.base_parts = convex_decompose(simp);
                    // Hard cap convex sub-parts <= 14 to eliminate O(P^2) Minkowski blowup on 256-vertex polygons!
                    while (pt.base_parts.size() > 14 && cur_tol < 8.0) {
                        cur_tol *= 1.8;
                        simp = simplify_with_tol(pt.centered_vertices, cur_tol, pt.simp_dev);
                        pt.base_parts = convex_decompose(simp);
                    }
                    if (pt.base_parts.size() > 14) {
                        auto simp_h = simplify_with_tol(hull, simp_tol, pt.simp_dev);
                        pt.base_parts = convex_decompose(simp_h);
                    }
                }

                // Point-Reflection 180-deg Closure: finds optimal centrally-symmetric twin frame (theta_pair*)
                compute_point_reflection_pair(pt);

                // 8 orientations: even indices {0,2,4,6} = cardinal Min-BBox (0,90,180,270 deg);
                // odd indices {1,3,5,7} = Point-Reflection twin frame (if denser) else dominant edge-aligned angles!
                double alt_ang = pt.has_sym_pair ? pt.sym_pair_angle : dominant_edge_angle(pt.centered_vertices, mb.angle);
                for (int k = 0; k < 8; ++k) {
                    double base_a = (k % 2 == 0) ? mb.angle : alt_ang;
                    double a = std::fmod(base_a + (k / 2) * (PI * 0.5), 2.0 * PI);
                    if (a < 0) a += 2.0 * PI;
                    pt.templates.push_back(make_template(pt, a));
                }
            }
            set_area += pt.quantity * pt.area;
            types.push_back(std::move(pt));
        }

        int n_ub = (set_area > 0.0) ? static_cast<int>(std::floor((L * W) / set_area)) : 0;

        // A circle wider than the narrow fabric dimension cannot appear in any complete set.
        for (const auto& pt : types) {
            if (pt.is_circle && 2.0 * pt.radius > std::min(L, W)) n_ub = 0;
        }

        // Build diverse orderings including Lightweight ML Feature-Ranked Ordering!
        MLWeights ml_w;
        if (argc >= 5) {
            load_ml_weights(argv[4], ml_w);
        } else {
            load_ml_weights("solver/ml_weights.json", ml_w);
        }
        std::vector<int> ord_ml = ml_rank_piece_types(types, ml_w);
        std::vector<int> ord_area(types.size()), ord_perim(types.size()), ord_maxdim(types.size());
        std::iota(ord_area.begin(), ord_area.end(), 0);
        std::iota(ord_perim.begin(), ord_perim.end(), 0);
        std::iota(ord_maxdim.begin(), ord_maxdim.end(), 0);
        std::sort(ord_area.begin(), ord_area.end(), [&](int a, int b) { return types[a].area > types[b].area; });
        std::sort(ord_perim.begin(), ord_perim.end(), [&](int a, int b) { return types[a].perimeter > types[b].perimeter; });
        std::sort(ord_maxdim.begin(), ord_maxdim.end(), [&](int a, int b) { return types[a].bound_radius > types[b].bound_radius; });
        std::vector<std::vector<int>> base_orders = {ord_ml, ord_area, ord_perim, ord_maxdim};

        ClipperNFPCache nfp_cache(types);
        int best_n = 0;
        double best_xmax = 1e30;
        std::vector<Placed> best_sol;
        std::string source_of_best = "none";
        std::mutex best_mtx;

        auto update_best = [&](int got_n, double xm, std::vector<Placed>&& sol, const std::string& src) {
            std::lock_guard<std::mutex> lk(best_mtx);
            if (got_n > best_n || (got_n == best_n && got_n > 0 && xm < best_xmax)) {
                best_n = got_n;
                best_xmax = xm;
                best_sol = std::move(sol);
                source_of_best = src;
            }
        };

        // Expanded Cross-Type Point-Reflection Closure (pairs distinct concave piece types!)
        auto cross_pairs = compute_cross_type_pairs(types);

        // Seed the portfolio with MaxRects, retaining a complete fallback.
        std::vector<Placed> fb_backup_sol;
        int fb_backup_n = 0;
        double fb_backup_xmax = 1e30;
        {
            std::vector<Placed> fb_sol;
            double fb_xmax = 0.0;
            std::vector<Placed> partial;
            auto fb_deadline = t_start + std::chrono::milliseconds(static_cast<int>(std::min(1.5, time_limit * 0.32) * 1000));
            int fb_n = run_fast_aabb_fallback(types, cross_pairs, ord_area, n_ub, L, W, fb_sol, fb_xmax, partial, fb_deadline);
            if (fb_n > 0) {
                fb_backup_sol = fb_sol;
                fb_backup_n = fb_n;
                fb_backup_xmax = fb_xmax;
                update_best(fb_n, fb_xmax, std::move(fb_sol), "maxrects");
            }
            // Reconstruct exact deficits rather than assuming a partial pair
            // represents a full set. Never publish an unfinished repair.
            if (!partial.empty()) {
                std::vector<int> missing(types.size());
                for (const auto& pt : types) missing[pt.type_idx] = (fb_n + 1) * pt.quantity;
                double xmax = 0;
                for (const auto& p : partial) {
                    --missing[p.type_idx];
                    xmax = std::max(xmax, p.world_box.maxx);
                }
                const double limit = std::min(time_limit * 0.70, 3.5);
                bool ok = true;
                for (int tid : ord_area) {
                    if (missing[tid] > 0 && !fill_columns(types[tid], missing[tid], L, W,
                            nfp_cache, partial, xmax, limit, t_start)) {
                        ok = false;
                        break;
                    }
                }
                if (ok) update_best(fb_n + 1, xmax, std::move(partial), "maxrects_repair");
            }
        }

        // Online UCB1 Multi-Armed Bandit over (k_sets, score_mode, angle_mode, base_order) arms!
        // k_sets == -1 means DIRECT NON-PERIODIC FULL-LAYOUT NFP (target = best_n + 1, solves low-UB tiling gap!)
        // angle_mode: 0 = 4 Min-BBox {0,2,4,6}, 1 = all 8 {0..7}, 2 = 4 Point-Reflection/Edge {1,3,5,7}
        struct Arm {
            int k_sets;
            bool interleaved;
            int score_mode;
            int angle_mode;
            int ord_id;
            int cluster_mode = 0; // 0 = single, 1 = shared-{0,2,4,6}-cache clustered, 2 = full CrossPair+PointRef clustered
            int pulls = 0;
            double sum_reward = 0.0;
        };
        // CRITICAL CACHE HYGIENE:
        // All top arms share the EXACT SAME {0,2,4,6} Min-BBox NFP cache (0% cache pollution!),
        // matching v2's speed AND adding zero-miss Clustered Exact-NFP right in the hot loop!
        std::vector<Arm> arms = {
            {2, true, 0, 0, 1, 0}, // Area-order BLF-bottom k=2 (Min-BBox)
            {3, true, 0, 0, 1, 0}, // Area-order BLF-bottom k=3 (Min-BBox)
            {4, true, 0, 0, 1, 0}, // Area-order BLF-bottom k=4 (Min-BBox)
            {2, true, 0, 0, 0, 1}, // Zero-Miss Clustered Exact-NFP k=2 BLF ({0,4}/{2,6} cache!)
            {3, true, 4, 0, 0, 1}, // Zero-Miss Clustered Exact-NFP k=3 Cavity-First ({0,4}/{2,6} cache!)
            {1, false, 0, 0, 1, 0},// Fast k=1 safety baseline
            {3, true, 3, 0, 0, 0}, // ML-order Wall-Hug k=3
            {3, true, 4, 0, 0, 0}, // ML-order Cavity-First k=3
            {3, true, 2, 0, 0, 0}, // ML-order Gravity-BL k=3
            {3, true, 5, 0, 1, 0}, // Area-order Min-X-Center k=3
            {2, true, 1, 0, 2, 0}, // Perim-order BLF-top k=2
            {4, true, 1, 0, 3, 0}, // MaxDim-order BLF-top k=4
        };
        bool long_budget = (time_limit >= 25.0);
        // Full CrossPair + Point-Reflection Clustered Exact-NFP & Direct NFP:
        // Appended AFTER the shared-{0,2,4,6} core arms so 15s budgets NEVER starve v2's winning arms!
        if (long_budget) {
            arms.push_back({2, true, 0, 2, 0, 2});  // Full Elkeran CrossPair+SymPair Clustered Exact-NFP k=2
            arms.push_back({3, true, 4, 2, 0, 2});  // Full Elkeran CrossPair+SymPair Clustered Exact-NFP k=3
            if (n_ub <= 16 && n_ub >= 2) {
                arms.push_back({-1, true, 0, 0, 0, 1});  // Direct full-layout Clustered Exact-NFP BLF
                arms.push_back({-1, true, 4, 0, 1, 0});  // Direct full-layout Min-BBox Cavity-First
            }
        }
        if ((total_pieces_in_set <= 16 || (long_budget && total_pieces_in_set <= 24)) && n_ub >= 6) {
            arms.push_back({5, true, 0, 0, 0, 0});   // Large periodic tile k=5
            arms.push_back({6, true, 4, 0, 1, 0});   // Large periodic tile k=6 Cavity-First
        }
        if (total_pieces_in_set <= 28 || long_budget) {
            arms.push_back({2, true, 0, 1, 0, 0});   // 8-angle Point-Reflection/Edge-Aligned ML-order BLF
            arms.push_back({3, true, 4, 1, 0, 0});   // 8-angle Point-Reflection/Edge-Aligned ML-order Cavity-First
            if (long_budget) {
                arms.push_back({3, true, 3, 1, 1, 0});  // 8-angle Area-order Wall-Hug
                arms.push_back({4, true, 0, 0, 0, 1});  // Zero-Miss Clustered Exact-NFP k=4
            }
        }
        std::mutex ucb_mtx;
        int total_pulls = 0;

        auto select_arm = [&]() -> int {
            std::lock_guard<std::mutex> lk(ucb_mtx);
            for (size_t i = 0; i < arms.size(); ++i) {
                if (arms[i].pulls == 0) {
                    arms[i].pulls = 1;  // reserve immediately so parallel threads explore distinct arms first
                    total_pulls++;
                    return static_cast<int>(i);
                }
            }
            int best_a = 0;
            double best_ucb = -1e30;
            double log_t = std::log(static_cast<double>(total_pulls + 1));
            for (size_t i = 0; i < arms.size(); ++i) {
                double mean = arms[i].sum_reward / std::max(1, arms[i].pulls);
                double ucb = mean + 0.12 * std::sqrt(log_t / std::max(1, arms[i].pulls));
                if (ucb > best_ucb) { best_ucb = ucb; best_a = static_cast<int>(i); }
            }
            arms[best_a].pulls++;
            total_pulls++;
            return best_a;
        };

        auto report_arm = [&](int ai, double reward) {
            std::lock_guard<std::mutex> lk(ucb_mtx);
            arms[ai].sum_reward += reward;
        };

        unsigned int hw = std::max(1u, std::thread::hardware_concurrency());
        size_t total_threads = std::min(static_cast<size_t>(hw), static_cast<size_t>(6));
        size_t gls_threads = (total_threads >= 2) ? (total_threads / 2) : 0;
        size_t nfp_threads = std::max<size_t>(1, total_threads - gls_threads);

        // True Parallel Portfolio (Phase 3): run GLS 24-angle/Periodic-Cylinder engine concurrently with Exact-NFP!
        // Reserve a final window for Exact-NFP compaction
        // and Stage-2 Warm-Start GLS on long budgets (>= 25s).
        double stage1_gls_budget = long_budget ? (time_limit - std::min(10.0, time_limit * 0.14)) : (time_limit * 0.91);
        // Leave the fast seed time to compact even on short interactive runs.
        double ucb_stop_sec = long_budget ? (stage1_gls_budget * 0.90) : (time_limit * 0.72);
        double ucb_tile_sec = long_budget ? (stage1_gls_budget * 0.95) : (time_limit * 0.78);

        gls_engine::SolveResult gls_res;
        std::thread gls_coord;
        const bool fast_seed = time_limit <= 3.0 && best_n * set_area >= 0.70 * L * W;
        if (best_n < n_ub && gls_threads > 0 && !fast_seed) {
            gls_coord = std::thread([&]() {
                gls_res = gls_engine::solve_from_json(in_json, stage1_gls_budget, gls_threads, t_start);
            });
        }

        std::vector<std::thread> threads;
        const size_t workers = (best_n < n_ub && !fast_seed) ? nfp_threads : 0;
        for (size_t wi = 0; wi < workers; ++wi) {
            threads.emplace_back([&, wi]() {
                std::mt19937_64 rng(20261208ULL + wi * 9973ULL);
                while (true) {
                    double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
                    if (elapsed > ucb_stop_sec) break;
                    int ai = select_arm();
                    Arm cfg;
                    int pull_num = 0;
                    {
                        std::lock_guard<std::mutex> lk(ucb_mtx);
                        cfg = arms[ai];
                        pull_num = arms[ai].pulls;
                    }
                    std::vector<int> ord = base_orders[cfg.ord_id];
                    // On subsequent pulls of a winning UCB1 arm, perturb piece ordering slightly (Iterated Greedy!)
                    if (pull_num > 1 && ord.size() > 2) {
                        int swaps = 1 + static_cast<int>(rng() % 2);
                        for (int s = 0; s < swaps; ++s) {
                            std::swap(ord[rng() % ord.size()], ord[rng() % ord.size()]);
                        }
                    }
                    std::vector<Placed> sol;
                    double reward = 0.0;
                    int got = 0;
                    std::string arm_src = "nfp_tiled";
                    if (cfg.k_sets == -1) {
                        // Direct Non-Periodic Full-Layout NFP targeting best_n + 1 (capped per pull!)
                        int cur_b = 0;
                        { std::lock_guard<std::mutex> lk(best_mtx); cur_b = best_n; }
                        int target = std::min(n_ub, std::max(1, cur_b + 1));
                        double xm = 0.0;
                        double direct_cap = std::min(ucb_tile_sec, elapsed + 5.0);
                        bool ok = (cfg.cluster_mode > 0)
                            ? run_clipper_clustered_target_n(types, cross_pairs, nfp_cache, ord, target,
                                                             cfg.score_mode, cfg.angle_mode, (cfg.cluster_mode == 1),
                                                             L, W, sol, xm, direct_cap, t_start)
                            : run_clipper_target_n(types, nfp_cache, ord, target, cfg.interleaved, cfg.score_mode,
                                                   cfg.angle_mode, L, W, sol, xm, direct_cap, t_start);
                        if (ok) {
                            got = target;
                            arm_src = (cfg.cluster_mode > 0) ? "direct_clustered" : "direct_nfp";
                            reward = static_cast<double>(got) / std::max(1, n_ub) + 0.03 * (1.0 - xm / L);
                        } else {
                            reward = 0.0;
                        }
                    } else if (cfg.cluster_mode > 0) {
                        int k_sets = std::min(n_ub, cfg.k_sets);
                        got = run_clipper_clustered_tiled(types, cross_pairs, nfp_cache, ord, k_sets,
                                                          cfg.score_mode, cfg.angle_mode, (cfg.cluster_mode == 1),
                                                          n_ub, L, W, sol, reward, ucb_tile_sec, t_start);
                        arm_src = "nfp_clustered";
                    } else {
                        int k_sets = std::min(n_ub, cfg.k_sets);
                        got = run_clipper_tiled(types, nfp_cache, ord, k_sets, cfg.interleaved, cfg.score_mode,
                                                cfg.angle_mode, n_ub, L, W, sol, reward, ucb_tile_sec, t_start);
                    }
                    report_arm(ai, reward);
                    double xm = 0.0;
                    for (const auto& p : sol) xm = std::max(xm, p.world_box.maxx);
                    update_best(got, xm, std::move(sol), arm_src);
                }
            });
        }
        for (auto& th : threads) th.join();

        // Polish Stage A: Exact-NFP Left Compaction + Full-Fabric Backfill on best_sol (uses warm NFP cache!)
        // In short runs avoid a full sweep when another complete set would
        // require very high utilization. This is a heuristic, not a bound.
        const bool stop_early = fast_seed && (best_n + 1.0) * set_area >= 0.85 * L * W;
        if (!stop_early && best_n > 0 && best_n < n_ub) {
            double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
            if (elapsed < time_limit * 0.95) {
                std::vector<Placed> polished = best_sol;
                double p_xmax = best_xmax;
                int p_n = compact_and_refill_nfp(types, nfp_cache, ord_ml, best_n, n_ub, L, W,
                                                 polished, p_xmax, time_limit, t_start);
                update_best(p_n, p_xmax, std::move(polished), "compaction");
            }
        }

        if (gls_coord.joinable()) gls_coord.join();

        bool use_gls = (gls_res.best_n > best_n) ||
                       (gls_res.best_n == best_n && gls_res.best_n > 0 && gls_res.best_xmax < best_xmax);

        // Polish Stage B (0.89 -> 0.98): Dedicated Warm-Start Stage-2 Global GLS Compaction on ALL threads
        // to squeeze +1 extra set into tight layouts (e.g., set_000700 / 800 / 900)!
        if (!gls_res.types.empty()) {
            double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
            int cur_top_n = use_gls ? gls_res.best_n : best_n;
            if (cur_top_n > 0 && cur_top_n < n_ub && elapsed < time_limit * 0.94) {
                std::vector<gls_engine::ExtPlacement> ext;
                if (use_gls) {
                    ext.reserve(gls_res.best_sol.size());
                    for (const auto& pl : gls_res.best_sol) {
                        ext.push_back({pl.type_idx, pl.x, pl.y, pl.theta});
                    }
                    if (gls_engine::warm_start_push_more(gls_res, ext, gls_res.best_n, gls_res.best_xmax, L, W, time_limit, total_threads, t_start)) {
                        best_n = gls_res.best_n;
                        best_xmax = gls_res.best_xmax;
                        source_of_best = "gls_stage2_push";
                    }
                } else {
                    ext.reserve(best_sol.size());
                    for (const auto& pl : best_sol) {
                        const auto& pt = types[pl.type_idx];
                        double th = pt.is_circle ? 0.0 : pt.templates[pl.tmpl_idx].theta;
                        ext.push_back({pl.type_idx, pl.x, pl.y, th});
                    }
                    if (gls_engine::warm_start_push_more(gls_res, ext, best_n, best_xmax, L, W, time_limit, total_threads, t_start)) {
                        use_gls = true;
                        best_n = gls_res.best_n;
                        best_xmax = gls_res.best_xmax;
                        source_of_best = "nfp_warm_gls";
                    }
                }
            }
        }

        // Helper: Internal Exact Geometric Self-Check on exact output vertices (zero n=0 risk!)
        auto check_nfp_sol = [&](const std::vector<Placed>& sol, int expected_n) -> bool {
            if (expected_n <= 0 || sol.empty()) return true;
            std::vector<int> counts(types.size(), 0);
            std::vector<self_check::Shape> shapes;
            shapes.reserve(sol.size());
            for (const auto& pl : sol) {
                const auto& pt = types[pl.type_idx];
                const auto& rt = pt.templates[pl.tmpl_idx];
                counts[pl.type_idx]++;
                self_check::Shape sh;
                sh.is_circle = pt.is_circle;
                if (pt.is_circle) {
                    sh.radius = pt.radius;
                    sh.center = {pl.x, pl.y};
                    sh.minx = pl.x - pt.radius; sh.maxx = pl.x + pt.radius;
                    sh.miny = pl.y - pt.radius; sh.maxy = pl.y + pt.radius;
                } else {
                    sh.vertices.reserve(pt.centered_vertices.size());
                    sh.minx = sh.miny = 1e30; sh.maxx = sh.maxy = -1e30;
                    for (const auto& cv : pt.centered_vertices) {
                        double vx = pl.x + rt.ca * cv.x - rt.sa * cv.y;
                        double vy = pl.y + rt.sa * cv.x + rt.ca * cv.y;
                        sh.vertices.push_back({vx, vy});
                        sh.minx = std::min(sh.minx, vx); sh.maxx = std::max(sh.maxx, vx);
                        sh.miny = std::min(sh.miny, vy); sh.maxy = std::max(sh.maxy, vy);
                    }
                }
                shapes.push_back(std::move(sh));
            }
            for (size_t t = 0; t < types.size(); ++t) {
                if (counts[t] != types[t].quantity * expected_n) return false;
            }
            auto chk = self_check::verify_layout(shapes, L, W);
            if (!chk.valid) std::cerr << "[SelfCheck] Rejected NFP candidate: " << chk.first_error << "\n";
            return chk.valid;
        };

        auto check_gls_sol = [&](const gls_engine::SolveResult& gres) -> bool {
            if (gres.best_n <= 0 || gres.best_sol.empty()) return true;
            std::vector<int> counts(gres.types.size(), 0);
            std::vector<self_check::Shape> shapes;
            shapes.reserve(gres.best_sol.size());
            for (const auto& pl : gres.best_sol) {
                const auto& pt = gres.types[pl.type_idx];
                counts[pl.type_idx]++;
                self_check::Shape sh;
                sh.is_circle = pt.is_circle;
                if (pt.is_circle) {
                    sh.radius = pt.radius;
                    sh.center = {pl.x, pl.y};
                    sh.minx = pl.x - pt.radius; sh.maxx = pl.x + pt.radius;
                    sh.miny = pl.y - pt.radius; sh.maxy = pl.y + pt.radius;
                } else {
                    double ca = std::cos(pl.theta), sa = std::sin(pl.theta);
                    sh.vertices.reserve(pt.centered_vertices.size());
                    sh.minx = sh.miny = 1e30; sh.maxx = sh.maxy = -1e30;
                    for (const auto& cv : pt.centered_vertices) {
                        double vx = pl.x + ca * cv.x - sa * cv.y;
                        double vy = pl.y + sa * cv.x + ca * cv.y;
                        sh.vertices.push_back({vx, vy});
                        sh.minx = std::min(sh.minx, vx); sh.maxx = std::max(sh.maxx, vx);
                        sh.miny = std::min(sh.miny, vy); sh.maxy = std::max(sh.maxy, vy);
                    }
                }
                shapes.push_back(std::move(sh));
            }
            for (size_t t = 0; t < gres.types.size(); ++t) {
                if (counts[t] != gres.types[t].quantity * gres.best_n) return false;
            }
            auto chk = self_check::verify_layout(shapes, L, W);
            if (!chk.valid) std::cerr << "[SelfCheck] Rejected GLS candidate: " << chk.first_error << "\n";
            return chk.valid;
        };

        // Rank all valid candidates by exact self-check before writing JSON (eliminates n=0 from edge-case bugs!)
        int nfp_n = best_n;
        double nfp_xmax = best_xmax;
        std::string nfp_src = source_of_best;

        bool gls_ok = (gls_res.best_n > 0) && check_gls_sol(gls_res);
        bool nfp_ok = (nfp_n > 0) && check_nfp_sol(best_sol, nfp_n);

        use_gls = false;
        if (gls_ok && (!nfp_ok || gls_res.best_n > nfp_n || (gls_res.best_n == nfp_n && gls_res.best_xmax < nfp_xmax))) {
            use_gls = true;
            best_n = gls_res.best_n;
            best_xmax = gls_res.best_xmax;
            if (source_of_best != "nfp_warm_gls" && source_of_best != "gls_stage2_push") source_of_best = "gls";
        } else if (nfp_ok) {
            use_gls = false;
            best_n = nfp_n;
            best_xmax = nfp_xmax;
            source_of_best = nfp_src;
        } else if (fb_backup_n > 0 && check_nfp_sol(fb_backup_sol, fb_backup_n)) {
            use_gls = false;
            best_n = fb_backup_n;
            best_xmax = fb_backup_xmax;
            best_sol = std::move(fb_backup_sol);
            source_of_best = "maxrects_safe_fallback";
        } else {
            use_gls = false;
            best_n = 0;
            best_sol.clear();
            source_of_best = "empty";
        }

        if (use_gls) {
            gls_engine::write_solution_json(argv[2], gls_res);
        } else {
            // Output JSON with 10 decimal digits
            std::vector<int> type_seen(types.size(), 0);
            std::ofstream out(argv[2]);
            out << std::fixed << std::setprecision(10);
            out << "{\"placements\": [\n";
            for (size_t i = 0; i < best_sol.size(); ++i) {
                const auto& pl = best_sol[i];
                const auto& pt = types[pl.type_idx];
                const auto& rt = pt.templates[pl.tmpl_idx];
                int sid = (type_seen[pl.type_idx] / pt.quantity) + 1;
                type_seen[pl.type_idx]++;
                if (i > 0) out << ",\n";
                out << "  {\"set_id\": " << sid << ", \"piece_id\": \"" << pt.id << "\", ";
                if (pt.is_circle) {
                    out << "\"center\": [" << pl.x << ", " << pl.y << "]}";
                } else {
                    out << "\"vertices\": [";
                    for (size_t k = 0; k < pt.centered_vertices.size(); ++k) {
                        if (k > 0) out << ",";
                        double vx = pl.x + rt.ca * pt.centered_vertices[k].x - rt.sa * pt.centered_vertices[k].y;
                        double vy = pl.y + rt.sa * pt.centered_vertices[k].x + rt.ca * pt.centered_vertices[k].y;
                        out << "[" << vx << "," << vy << "]";
                    }
                    out << "]}";
                }
            }
            out << "\n]}\n";
            out.close();
        }

        double total_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
        double util = (best_n * set_area) / (L * W);
        std::cerr << "Clipper2-NFP-ML Solved n=" << best_n << " / ub=" << n_ub
                  << " | util=" << std::fixed << std::setprecision(2) << (util * 100.0) << "%"
                  << " | source=" << source_of_best
                  << " | time=" << std::setprecision(3) << total_sec << "s\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "Clipper2-NFP-ML error: " << e.what() << "\n";
        return 1;
    }
}

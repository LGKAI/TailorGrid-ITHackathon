#pragma once
#include "mini_json.hpp"

#include <algorithm>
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

namespace gls_engine {

constexpr double PI = 3.1415926535897932384626433832795;
constexpr double BOUND_SAFE = 0.002;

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
    inline bool overlaps_shifted(double ax, double ay, const AABB& o, double bx, double by, double pad) const {
        return !(maxx + ax + pad < o.minx + bx || o.maxx + bx + pad < minx + ax ||
                 maxy + ay + pad < o.miny + by || o.maxy + by + pad < miny + ay);
    }
};

struct ConvexPoly {
    std::vector<Pt> v;
    std::vector<Pt> normals;
    AABB box;
    std::vector<double> n_min, n_max;

    void finalize() {
        size_t n = v.size();
        normals.resize(n);
        n_min.resize(n);
        n_max.resize(n);
        box.minx = box.miny = std::numeric_limits<double>::infinity();
        box.maxx = box.maxy = -std::numeric_limits<double>::infinity();
        for (size_t i = 0; i < n; ++i) {
            box.minx = std::min(box.minx, v[i].x);
            box.maxx = std::max(box.maxx, v[i].x);
            box.miny = std::min(box.miny, v[i].y);
            box.maxy = std::max(box.maxy, v[i].y);
            Pt e = v[(i + 1) % n] - v[i];
            double len = std::hypot(e.x, e.y);
            normals[i] = (len > 1e-12) ? Pt{e.y / len, -e.x / len} : Pt{0.0, 0.0};
        }
        for (size_t i = 0; i < n; ++i) {
            double mn = 1e30, mx = -1e30;
            for (const auto& p : v) {
                double d = dot(p, normals[i]);
                if (d < mn) mn = d;
                if (d > mx) mx = d;
            }
            n_min[i] = mn;
            n_max[i] = mx;
        }
    }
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
    for (size_t i = 0; i < n; ++i) {
        if (cross(p[i], p[(i + 1) % n], p[(i + 2) % n]) < -1e-9) return false;
    }
    return true;
}

static std::vector<ConvexPoly> convex_decompose(const std::vector<Pt>& poly) {
    if (is_convex_ccw(poly)) {
        ConvexPoly cp;
        cp.v = poly;
        cp.finalize();
        return {cp};
    }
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
    std::vector<ConvexPoly> out;
    for (auto& p : parts) {
        if (poly_area(p) < 1e-7) continue;
        ConvexPoly cp;
        cp.v = std::move(p);
        cp.finalize();
        out.push_back(std::move(cp));
    }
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

static std::pair<double, double> min_bbox_angle_and_area(const std::vector<Pt>& pts) {
    auto hull = convex_hull(pts);
    if (hull.size() < 2) return {0.0, 1.0};
    double best_area = 1e30, best_ang = 0.0;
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
        double area = (maxx - minx) * (maxy - miny);
        if (area < best_area) { best_area = area; best_ang = ang; }
    }
    return {best_ang, best_area};
}

static inline Pt closest_pt_on_seg(const Pt& p, const Pt& a, const Pt& b) {
    Pt v = b - a;
    double l2 = dot(v, v);
    if (l2 <= 1e-24) return a;
    double t = std::clamp(dot(p - a, v) / l2, 0.0, 1.0);
    return a + v * t;
}

static double convex_penetration_shifted(
    const ConvexPoly& A, double ax, double ay,
    const ConvexPoly& B, double bx, double by,
    double g, Pt& mtv, bool need_mtv
) {
    if (!A.box.overlaps_shifted(ax, ay, B.box, bx, by, g)) return 0.0;

    double dx = ax - bx, dy = ay - by;
    double max_sep = -1e30;
    Pt best_axis{1.0, 0.0};

    for (size_t i = 0; i < A.normals.size(); ++i) {
        const Pt& n = A.normals[i];
        if (n.x == 0.0 && n.y == 0.0) continue;
        double shift = dx * n.x + dy * n.y;
        double amin = A.n_min[i] + shift;
        double amax = A.n_max[i] + shift;
        double bmin = 1e30, bmax = -1e30;
        for (const auto& v : B.v) {
            double d = dot(v, n);
            if (d < bmin) bmin = d;
            if (d > bmax) bmax = d;
        }
        double s1 = amin - bmax;
        double s2 = bmin - amax;
        if (s1 >= g || s2 >= g) return 0.0;
        double s = (s1 > s2) ? s1 : s2;
        if (s > max_sep) {
            max_sep = s;
            if (need_mtv) best_axis = (s1 > s2) ? n : Pt{-n.x, -n.y};
        }
    }

    for (size_t i = 0; i < B.normals.size(); ++i) {
        const Pt& n = B.normals[i];
        if (n.x == 0.0 && n.y == 0.0) continue;
        double shift = dx * n.x + dy * n.y;
        double bmin = B.n_min[i];
        double bmax = B.n_max[i];
        double amin = 1e30, amax = -1e30;
        for (const auto& v : A.v) {
            double d = dot(v, n) + shift;
            if (d < amin) amin = d;
            if (d > amax) amax = d;
        }
        double s1 = amin - bmax;
        double s2 = bmin - amax;
        if (s1 >= g || s2 >= g) return 0.0;
        double s = (s1 > s2) ? s1 : s2;
        if (s > max_sep) {
            max_sep = s;
            if (need_mtv) best_axis = (s1 > s2) ? n : Pt{-n.x, -n.y};
        }
    }

    if (max_sep <= 0.0) {
        if (need_mtv) mtv = best_axis;
        return g - max_sep;
    }

    double min_d2 = 1e30;
    Pt best_pa{}, best_pb{};
    size_t na = A.v.size(), nb = B.v.size();
    for (size_t i = 0; i < na; ++i) {
        Pt pa = {A.v[i].x + dx, A.v[i].y + dy};
        for (size_t j = 0; j < nb; ++j) {
            Pt q = closest_pt_on_seg(pa, B.v[j], B.v[(j + 1) % nb]);
            double d2 = dist2(pa, q);
            if (d2 < min_d2) { min_d2 = d2; best_pa = pa; best_pb = q; }
        }
    }
    for (size_t j = 0; j < nb; ++j) {
        Pt pb = {B.v[j].x - dx, B.v[j].y - dy};
        for (size_t i = 0; i < na; ++i) {
            Pt q = closest_pt_on_seg(pb, A.v[i], A.v[(i + 1) % na]);
            double d2 = dist2(pb, q);
            if (d2 < min_d2) { min_d2 = d2; best_pa = {q.x + dx, q.y + dy}; best_pb = B.v[j]; }
        }
    }
    if (min_d2 >= g * g) return 0.0;
    double d = std::sqrt(min_d2);
    if (need_mtv) {
        if (d > 1e-12) mtv = {(best_pa.x - best_pb.x) / d, (best_pa.y - best_pb.y) / d};
        else mtv = best_axis;
    }
    return g - d;
}

static double circle_convex_penetration_shifted(
    double cx, double cy, double r,
    const ConvexPoly& P, double px, double py,
    double g, Pt& mtv_c, bool need_mtv
) {
    double req = r + g;
    double lx = cx - px, ly = cy - py;
    if (lx + req < P.box.minx || lx - req > P.box.maxx ||
        ly + req < P.box.miny || ly - req > P.box.maxy) {
        return 0.0;
    }
    Pt c{lx, ly};
    bool inside = true;
    double min_edge_depth = 1e30;
    Pt best_n{1.0, 0.0};
    size_t n = P.v.size();
    for (size_t i = 0; i < n; ++i) {
        double sd = dot(c - P.v[i], P.normals[i]);
        if (sd > 0.0) { inside = false; break; }
        if (-sd < min_edge_depth) { min_edge_depth = -sd; best_n = P.normals[i]; }
    }
    if (inside) {
        if (need_mtv) mtv_c = best_n;
        return req + min_edge_depth;
    }
    double min_d2 = 1e30;
    Pt best_q{};
    for (size_t i = 0; i < n; ++i) {
        Pt q = closest_pt_on_seg(c, P.v[i], P.v[(i + 1) % n]);
        double d2 = dist2(c, q);
        if (d2 < min_d2) { min_d2 = d2; best_q = q; }
    }
    if (min_d2 >= req * req) return 0.0;
    double d = std::sqrt(min_d2);
    if (need_mtv) {
        if (d > 1e-12) mtv_c = {(lx - best_q.x) / d, (ly - best_q.y) / d};
        else mtv_c = best_n;
    }
    return req - d;
}

struct RotatedTemplate {
    double theta = 0.0;
    double ca = 1.0, sa = 0.0;
    AABB box;
    AABB part_box;
    std::vector<ConvexPoly> parts;
};

// Mated Pair (2 copies of the same piece type locked together in optimal contact)
struct MatedPair {
    bool valid = false;
    int type_idx = 0;
    double single_fill = 0.0;
    double pair_fill = 0.0;
    // Relative pose of copy 1 (at (0,0,0)) and copy 2 (at (dx, dy, rel_theta))
    double rel_dx = 0.0, rel_dy = 0.0, rel_theta = 0.0;
    // Precomputed rotated pair templates (each stores both sub-piece transforms + combined box)
    struct PairOrient {
        double rot = 0.0;
        AABB box;
        // Offset & angle of copy 1 and copy 2 relative to pair anchor (0,0)
        Pt off1{0, 0}, off2{0, 0};
        double th1 = 0.0, th2 = 0.0;
        RotatedTemplate rt1, rt2;
    };
    std::vector<PairOrient> orients;
};

struct PieceType {
    int type_idx = 0;
    std::string id;
    int quantity = 0;
    bool is_circle = false;
    double radius = 0.0;
    double bound_radius = 0.0;
    double simp_dev = 0.0;
    double area = 0.0;
    double perimeter = 0.0;
    double min_bbox_fill = 1.0;
    std::vector<Pt> orig_vertices;
    Pt mean_center{0, 0};
    std::vector<Pt> centered_vertices;
    std::vector<ConvexPoly> base_parts;
    std::vector<RotatedTemplate> templates;
    MatedPair mated;
};

static RotatedTemplate make_template(const PieceType& pt, double theta) {
    RotatedTemplate rt;
    rt.theta = theta;
    rt.ca = std::cos(theta);
    rt.sa = std::sin(theta);
    if (pt.is_circle) {
        rt.box = {-pt.radius, pt.radius, -pt.radius, pt.radius};
        rt.part_box = rt.box;
        return rt;
    }
    rt.box = {1e30, -1e30, 1e30, -1e30};
    for (const auto& p : pt.centered_vertices) {
        Pt r = rotate_pt(p, rt.ca, rt.sa);
        rt.box.minx = std::min(rt.box.minx, r.x); rt.box.maxx = std::max(rt.box.maxx, r.x);
        rt.box.miny = std::min(rt.box.miny, r.y); rt.box.maxy = std::max(rt.box.maxy, r.y);
    }
    rt.part_box = {1e30, -1e30, 1e30, -1e30};
    rt.parts.resize(pt.base_parts.size());
    for (size_t k = 0; k < pt.base_parts.size(); ++k) {
        rt.parts[k].v.resize(pt.base_parts[k].v.size());
        for (size_t i = 0; i < pt.base_parts[k].v.size(); ++i) {
            rt.parts[k].v[i] = rotate_pt(pt.base_parts[k].v[i], rt.ca, rt.sa);
        }
        rt.parts[k].finalize();
        rt.part_box.minx = std::min(rt.part_box.minx, rt.parts[k].box.minx);
        rt.part_box.maxx = std::max(rt.part_box.maxx, rt.parts[k].box.maxx);
        rt.part_box.miny = std::min(rt.part_box.miny, rt.parts[k].box.miny);
        rt.part_box.maxy = std::max(rt.part_box.maxy, rt.parts[k].box.maxy);
    }
    return rt;
}

struct Placed {
    int type_idx = 0;
    int tmpl_idx = 0;
    double x = 0.0, y = 0.0;
    double theta = 0.0;
    AABB world_box;
    RotatedTemplate custom_tmpl;
};

static inline const RotatedTemplate& get_tmpl(const std::vector<PieceType>& types, const Placed& p) {
    return (p.tmpl_idx >= 0) ? types[p.type_idx].templates[p.tmpl_idx] : p.custom_tmpl;
}

static double placed_penetration(
    const PieceType& ta, const RotatedTemplate& rta, double ax, double ay,
    const PieceType& tb, const RotatedTemplate& rtb, double bx, double by,
    Pt& mtv_a, bool need_mtv, double* out_overlap_x = nullptr
) {
    double g = 1.002 + ta.simp_dev + tb.simp_dev;
    double dx = ax - bx, dy = ay - by;
    double br = ta.bound_radius + tb.bound_radius + g;
    if (dx * dx + dy * dy >= br * br) return 0.0;
    if (!rta.part_box.overlaps_shifted(ax, ay, rtb.part_box, bx, by, g)) return 0.0;

    if (ta.is_circle && tb.is_circle) {
        double d2 = dx * dx + dy * dy;
        double req = ta.radius + tb.radius + g;
        if (d2 >= req * req) return 0.0;
        double d = std::sqrt(d2);
        if (need_mtv) mtv_a = (d > 1e-12) ? Pt{dx / d, dy / d} : Pt{1.0, 0.0};
        if (out_overlap_x) {
            double rem = req * req - dy * dy;
            *out_overlap_x = (rem > 0) ? (bx + std::sqrt(rem) - ax) : (req - d);
        }
        return req - d;
    }
    if (ta.is_circle && !tb.is_circle) {
        double max_p = 0.0;
        Pt best_m{0, 0};
        for (const auto& bp : rtb.parts) {
            Pt m;
            double p = circle_convex_penetration_shifted(ax, ay, ta.radius, bp, bx, by, g, m, need_mtv);
            if (p > max_p) {
                max_p = p; best_m = m;
                if (out_overlap_x) *out_overlap_x = (bx + bp.box.maxx + g + ta.radius) - ax;
                if (!need_mtv) return p;
            }
        }
        mtv_a = best_m;
        return max_p;
    }
    if (!ta.is_circle && tb.is_circle) {
        double max_p = 0.0;
        Pt best_m{0, 0};
        for (const auto& ap : rta.parts) {
            Pt m;
            double p = circle_convex_penetration_shifted(bx, by, tb.radius, ap, ax, ay, g, m, need_mtv);
            if (p > max_p) {
                max_p = p; best_m = {-m.x, -m.y};
                if (out_overlap_x) *out_overlap_x = (bx + tb.radius + g) - (ax + ap.box.minx);
                if (!need_mtv) return p;
            }
        }
        mtv_a = best_m;
        return max_p;
    }
    double max_p = 0.0;
    Pt best_m{0, 0};
    for (const auto& ap : rta.parts) {
        for (const auto& bp : rtb.parts) {
            Pt m;
            double p = convex_penetration_shifted(ap, ax, ay, bp, bx, by, g, m, need_mtv);
            if (p > max_p) {
                max_p = p;
                best_m = m;
                if (out_overlap_x) *out_overlap_x = (bx + bp.box.maxx + g) - (ax + ap.box.minx);
                if (!need_mtv) return p;
            }
        }
    }
    mtv_a = best_m;
    return max_p;
}

// Breakthrough A1: Pre-compute optimal Pair-Mating for non-rectangular pieces
static MatedPair compute_mated_pair(const PieceType& pt) {
    MatedPair mp;
    mp.type_idx = pt.type_idx;
    mp.single_fill = pt.min_bbox_fill;
    if (pt.is_circle || pt.min_bbox_fill > 0.89) return mp;

    RotatedTemplate rt0 = make_template(pt, 0.0);
    double best_fill = pt.min_bbox_fill;
    double best_dx = 0, best_dy = 0, best_rel_th = PI;
    double best_pair_ang = 0.0;
    Pt dummy;

    // Test key relative orientations: 180 deg (head-to-tail), 0 deg (spoon-stack), and 90/270
    std::vector<double> rel_angles = {PI, 0.0, PI * 0.5, PI * 1.5};
    for (double rth : rel_angles) {
        RotatedTemplate rt2 = make_template(pt, rth);
        double r_hi_base = 2.0 * pt.bound_radius + 3.0;
        for (int a = 0; a < 24; ++a) {
            double phi = a * (2.0 * PI / 24.0);
            double ux = std::cos(phi), uy = std::sin(phi);
            double lo = 0.0, hi = r_hi_base;
            // Ensure hi is collision-free
            if (placed_penetration(pt, rt0, 0.0, 0.0, pt, rt2, hi * ux, hi * uy, dummy, false) > 0.0) continue;
            for (int it = 0; it < 13; ++it) {
                double mid = 0.5 * (lo + hi);
                if (placed_penetration(pt, rt0, 0.0, 0.0, pt, rt2, mid * ux, mid * uy, dummy, false) > 0.0) lo = mid;
                else hi = mid;
            }
            double dx = hi * ux, dy = hi * uy;
            // Build combined vertex cloud to evaluate minimum-area bounding box fill
            std::vector<Pt> cloud;
            cloud.reserve(pt.centered_vertices.size() * 2);
            for (const auto& v : pt.centered_vertices) cloud.push_back(v);
            double c2 = std::cos(rth), s2 = std::sin(rth);
            for (const auto& v : pt.centered_vertices) {
                Pt rv = rotate_pt(v, c2, s2);
                cloud.push_back({rv.x + dx, rv.y + dy});
            }
            auto [pang, barea] = min_bbox_angle_and_area(cloud);
            double fill = (2.0 * pt.area) / std::max(1.0, barea);
            if (fill > best_fill + 1e-4) {
                best_fill = fill;
                best_dx = dx;
                best_dy = dy;
                best_rel_th = rth;
                best_pair_ang = pang;
            }
        }
    }

    if (best_fill > pt.min_bbox_fill + 0.035) {
        mp.valid = true;
        mp.pair_fill = best_fill;
        mp.rel_dx = best_dx;
        mp.rel_dy = best_dy;
        mp.rel_theta = best_rel_th;
        // Precompute 8 rotated pair orientations aligned to best_pair_ang
        for (int k = 0; k < 8; ++k) {
            double rot = std::fmod(best_pair_ang + k * (PI / 4.0), 2.0 * PI);
            if (rot < 0) rot += 2.0 * PI;
            double ca = std::cos(rot), sa = std::sin(rot);
            MatedPair::PairOrient po;
            po.rot = rot;
            po.th1 = rot;
            po.th2 = std::fmod(rot + best_rel_th, 2.0 * PI);
            po.rt1 = make_template(pt, po.th1);
            po.rt2 = make_template(pt, po.th2);
            Pt r2 = rotate_pt({best_dx, best_dy}, ca, sa);
            // Center the pair anchor at midpoint of the two piece centers
            po.off1 = {-0.5 * r2.x, -0.5 * r2.y};
            po.off2 = {0.5 * r2.x, 0.5 * r2.y};
            po.box.minx = std::min(po.rt1.box.minx + po.off1.x, po.rt2.box.minx + po.off2.x);
            po.box.maxx = std::max(po.rt1.box.maxx + po.off1.x, po.rt2.box.maxx + po.off2.x);
            po.box.miny = std::min(po.rt1.box.miny + po.off1.y, po.rt2.box.miny + po.off2.y);
            po.box.maxy = std::max(po.rt1.box.maxy + po.off1.y, po.rt2.box.maxy + po.off2.y);
            mp.orients.push_back(std::move(po));
        }
    }
    return mp;
}

struct SpatialGrid {
    double cell = 140.0;
    int nx = 0, ny = 0;
    std::vector<std::vector<int>> cells;
    std::vector<int> stamp;
    int cur_stamp = 1;

    void init(double L_max, double W, double cell_sz = 140.0) {
        cell = cell_sz;
        nx = std::max(1, static_cast<int>(std::ceil(L_max / cell)) + 2);
        ny = std::max(1, static_cast<int>(std::ceil(W / cell)) + 2);
        cells.assign(static_cast<size_t>(nx * ny), {});
    }

    void cell_range(double minx, double maxx, double miny, double maxy, double pad,
                    int& x0, int& x1, int& y0, int& y1) const {
        x0 = std::clamp(static_cast<int>(std::floor((minx - pad) / cell)), 0, nx - 1);
        x1 = std::clamp(static_cast<int>(std::floor((maxx + pad) / cell)), 0, nx - 1);
        y0 = std::clamp(static_cast<int>(std::floor((miny - pad) / cell)), 0, ny - 1);
        y1 = std::clamp(static_cast<int>(std::floor((maxy + pad) / cell)), 0, ny - 1);
    }

    void insert(int id, const AABB& b) {
        int x0, x1, y0, y1;
        cell_range(b.minx, b.maxx, b.miny, b.maxy, 0.0, x0, x1, y0, y1);
        for (int gx = x0; gx <= x1; ++gx)
            for (int gy = y0; gy <= y1; ++gy)
                cells[static_cast<size_t>(gy * nx + gx)].push_back(id);
    }

    void remove(int id, const AABB& b) {
        int x0, x1, y0, y1;
        cell_range(b.minx, b.maxx, b.miny, b.maxy, 0.0, x0, x1, y0, y1);
        for (int gx = x0; gx <= x1; ++gx) {
            for (int gy = y0; gy <= y1; ++gy) {
                auto& vec = cells[static_cast<size_t>(gy * nx + gx)];
                for (size_t k = 0; k < vec.size(); ++k) {
                    if (vec[k] == id) { vec[k] = vec.back(); vec.pop_back(); break; }
                }
            }
        }
    }

    void query(double minx, double maxx, double miny, double maxy, double pad,
               int max_id, std::vector<int>& out) {
        out.clear();
        if (static_cast<int>(stamp.size()) < max_id + 1) stamp.assign(max_id + 1, 0);
        int s = ++cur_stamp;
        if (s == std::numeric_limits<int>::max()) {
            std::fill(stamp.begin(), stamp.end(), 0);
            s = cur_stamp = 1;
        }
        int x0, x1, y0, y1;
        cell_range(minx, maxx, miny, maxy, pad, x0, x1, y0, y1);
        for (int gx = x0; gx <= x1; ++gx) {
            for (int gy = y0; gy <= y1; ++gy) {
                for (int id : cells[static_cast<size_t>(gy * nx + gx)]) {
                    if (stamp[id] != s) { stamp[id] = s; out.push_back(id); }
                }
            }
        }
    }
};

// Place a Mated Pair (2 pieces at once) via Contact-Slide BLF, dissolving into 2 Placed pieces
static bool place_mated_pair_blf(
    const std::vector<PieceType>& types,
    int tid,
    double strip_L,
    double W,
    const std::vector<Placed>& placed,
    SpatialGrid& grid,
    std::vector<int>& neighbors,
    Placed& out_p1,
    Placed& out_p2,
    int y_density = 18,
    double x_search_start = 0.0
) {
    const PieceType& pt = types[tid];
    if (!pt.mated.valid) return false;
    bool found = false;
    double best_score = 1e30;
    int best_oi = 0;
    double best_x = 0.0, best_y = 0.0;
    Pt dummy;

    auto pair_collides = [&](const MatedPair::PairOrient& po, double cx, double cy, double& jump_x) -> bool {
        jump_x = 0.0;
        double pad = 1.003 + 2.0 * pt.simp_dev + 0.5;
        grid.query(po.box.minx + cx, po.box.maxx + cx,
                   po.box.miny + cy, po.box.maxy + cy, pad,
                   static_cast<int>(placed.size()), neighbors);
        double x1 = cx + po.off1.x, y1 = cy + po.off1.y;
        double x2 = cx + po.off2.x, y2 = cy + po.off2.y;
        for (int id : neighbors) {
            const auto& op = placed[id];
            const auto& tb = types[op.type_idx];
            const auto& rtb = get_tmpl(types, op);
            double ox = 0.0;
            if (placed_penetration(pt, po.rt1, x1, y1, tb, rtb, op.x, op.y, dummy, false, &ox) > 0.0) {
                jump_x = ox;
                return true;
            }
            if (placed_penetration(pt, po.rt2, x2, y2, tb, rtb, op.x, op.y, dummy, false, &ox) > 0.0) {
                jump_x = ox;
                return true;
            }
        }
        return false;
    };

    for (size_t oi = 0; oi < pt.mated.orients.size(); ++oi) {
        const auto& po = pt.mated.orients[oi];
        double pw = po.box.maxx - po.box.minx;
        double ph = po.box.maxy - po.box.miny;
        if (ph > W - 2.0 * BOUND_SAFE || pw > strip_L - 2.0 * BOUND_SAFE) continue;

        double ymin = BOUND_SAFE - po.box.miny;
        double ymax = W - BOUND_SAFE - po.box.maxy;
        double xmin = BOUND_SAFE - po.box.minx;
        double xmax_allowed = strip_L - BOUND_SAFE - po.box.maxx;
        double x_step = std::max(16.0, std::min(45.0, pw * 0.22));
        double x_init = std::max(xmin, x_search_start - po.box.minx);

        int ny = std::max(6, std::min(y_density, static_cast<int>(std::ceil((ymax - ymin) / std::max(28.0, ph * 0.35))) + 1));
        for (int ky = 0; ky <= ny; ++ky) {
            double yc = (ny == 0) ? ymin : (ymin + (ymax - ymin) * (static_cast<double>(ky) / ny));
            double x_cap = xmax_allowed;
            if (found) {
                double max_useful_x = best_score - po.box.maxx;
                if (max_useful_x < xmin) continue;
                x_cap = std::min(x_cap, max_useful_x);
            }
            double xp = std::min(x_init, x_cap);
            double last_bad = xmin;
            while (xp <= x_cap + 1e-6) {
                double x_try = std::min(xp, x_cap);
                double jx = 0.0;
                if (!pair_collides(po, x_try, yc, jx)) {
                    double lo = last_bad, hi = x_try, tmp;
                    if (hi > lo + 0.4) {
                        if (!pair_collides(po, lo, yc, tmp)) hi = lo;
                        else {
                            for (int it = 0; it < 8; ++it) {
                                double mid = 0.5 * (lo + hi);
                                if (!pair_collides(po, mid, yc, tmp)) hi = mid;
                                else lo = mid;
                            }
                        }
                    }
                    double cx = hi, cy = yc;
                    // Slide down + left
                    double y_lo = std::max(ymin, cy - 35.0), y_hi = cy;
                    if (y_hi > y_lo + 0.4) {
                        if (!pair_collides(po, cx, y_lo, tmp)) y_hi = y_lo;
                        else {
                            for (int it = 0; it < 6; ++it) {
                                double mid = 0.5 * (y_lo + y_hi);
                                if (!pair_collides(po, cx, mid, tmp)) y_hi = mid;
                                else y_lo = mid;
                            }
                        }
                    }
                    cy = y_hi;
                    double x_lo2 = std::max(xmin, cx - 30.0), x_hi2 = cx;
                    if (x_hi2 > x_lo2 + 0.4) {
                        if (!pair_collides(po, x_lo2, cy, tmp)) x_hi2 = x_lo2;
                        else {
                            for (int it = 0; it < 6; ++it) {
                                double mid = 0.5 * (x_lo2 + x_hi2);
                                if (!pair_collides(po, mid, cy, tmp)) x_hi2 = mid;
                                else x_lo2 = mid;
                            }
                        }
                    }
                    cx = x_hi2;
                    double score = (cx + po.box.maxx) + 0.0005 * (cy + po.box.miny);
                    if (score < best_score) {
                        best_score = score;
                        best_oi = static_cast<int>(oi);
                        best_x = cx;
                        best_y = cy;
                        found = true;
                    }
                    break;
                }
                if (x_try >= x_cap) break;
                last_bad = x_try;
                xp = x_try + std::max(x_step, 0.55 * jx);
            }
        }
    }

    if (!found) return false;
    const auto& po = pt.mated.orients[best_oi];
    out_p1.type_idx = tid; out_p1.tmpl_idx = -1;
    out_p1.x = best_x + po.off1.x; out_p1.y = best_y + po.off1.y;
    out_p1.theta = po.th1; out_p1.custom_tmpl = po.rt1;
    out_p1.world_box = {po.rt1.box.minx + out_p1.x, po.rt1.box.maxx + out_p1.x,
                        po.rt1.box.miny + out_p1.y, po.rt1.box.maxy + out_p1.y};

    out_p2.type_idx = tid; out_p2.tmpl_idx = -1;
    out_p2.x = best_x + po.off2.x; out_p2.y = best_y + po.off2.y;
    out_p2.theta = po.th2; out_p2.custom_tmpl = po.rt2;
    out_p2.world_box = {po.rt2.box.minx + out_p2.x, po.rt2.box.maxx + out_p2.x,
                        po.rt2.box.miny + out_p2.y, po.rt2.box.maxy + out_p2.y};
    return true;
}

static bool place_one_contact_blf(
    const std::vector<PieceType>& types,
    int tid,
    double strip_L,
    double W,
    const std::vector<Placed>& placed,
    SpatialGrid& grid,
    std::vector<int>& neighbors,
    Placed& out_p,
    int y_density = 22,
    double x_search_start = 0.0
) {
    const PieceType& pt = types[tid];
    bool found = false;
    double best_score = 1e30;
    int best_ti = 0;
    double best_x = 0.0, best_y = 0.0;
    Pt dummy;

    auto collides_jump = [&](const RotatedTemplate& rt, double cx, double cy, double& jump_x) -> bool {
        jump_x = 0.0;
        double pad = 1.003 + 2.0 * pt.simp_dev + 0.5;
        grid.query(rt.box.minx + cx, rt.box.maxx + cx,
                   rt.box.miny + cy, rt.box.maxy + cy, pad,
                   static_cast<int>(placed.size()), neighbors);
        for (int id : neighbors) {
            const auto& op = placed[id];
            double ox = 0.0;
            if (placed_penetration(pt, rt, cx, cy, types[op.type_idx], get_tmpl(types, op), op.x, op.y, dummy, false, &ox) > 0.0) {
                jump_x = ox;
                return true;
            }
        }
        return false;
    };

    auto collides = [&](const RotatedTemplate& rt, double cx, double cy) -> bool {
        double tmp;
        return collides_jump(rt, cx, cy, tmp);
    };

    std::vector<double> contact_y;
    contact_y.reserve(64);
    for (const auto& op : placed) {
        contact_y.push_back(op.world_box.maxy + 1.05);
        contact_y.push_back(op.world_box.miny - 1.05);
    }
    std::sort(contact_y.begin(), contact_y.end());
    std::vector<double> dedup_y;
    for (double yv : contact_y) {
        if (dedup_y.empty() || yv - dedup_y.back() > 14.0) dedup_y.push_back(yv);
    }

    size_t ti_step = (pt.templates.size() >= 16) ? 2 : 1;
    for (size_t ti = 0; ti < pt.templates.size(); ti += ti_step) {
        const auto& rt = pt.templates[ti];
        double pw = rt.box.maxx - rt.box.minx;
        double ph = rt.box.maxy - rt.box.miny;
        if (ph > W - 2.0 * BOUND_SAFE || pw > strip_L - 2.0 * BOUND_SAFE) continue;

        double ymin = BOUND_SAFE - rt.box.miny;
        double ymax = W - BOUND_SAFE - rt.box.maxy;
        double xmin = BOUND_SAFE - rt.box.minx;
        double xmax_allowed = strip_L - BOUND_SAFE - rt.box.maxx;

        std::vector<double> y_cands;
        y_cands.reserve(y_density + dedup_y.size() + 4);
        y_cands.push_back(ymin);
        if (ymax > ymin + 1e-6) y_cands.push_back(ymax);
        for (int ky = 1; ky < y_density; ++ky)
            y_cands.push_back(ymin + (ymax - ymin) * (static_cast<double>(ky) / y_density));
        for (double ey : dedup_y) {
            double y_bot = ey - rt.box.miny;
            if (y_bot > ymin + 2.0 && y_bot < ymax - 2.0) y_cands.push_back(y_bot);
        }
        std::sort(y_cands.begin(), y_cands.end());
        double min_y_gap = std::max(14.0, (ymax - ymin) / std::max(12, y_density + 4));
        std::vector<double> yc_final;
        for (double yv : y_cands) {
            if (yc_final.empty() || yv - yc_final.back() >= min_y_gap) yc_final.push_back(yv);
        }
        if (ymax > ymin + 1e-6 && (yc_final.empty() || ymax - yc_final.back() > 1.0)) yc_final.push_back(ymax);

        double x_step = std::max(14.0, std::min(40.0, pw * 0.22));
        double x_init = std::max(xmin, x_search_start - rt.box.minx);

        for (double yc : yc_final) {
            double x_cap = xmax_allowed;
            if (found) {
                double max_useful_x = best_score - rt.box.maxx;
                if (max_useful_x < xmin) continue;
                x_cap = std::min(x_cap, max_useful_x);
            }

            double xp = std::min(x_init, x_cap);
            double last_bad = xmin;
            while (xp <= x_cap + 1e-6) {
                double x_try = std::min(xp, x_cap);
                double jx = 0.0;
                if (!collides_jump(rt, x_try, yc, jx)) {
                    double lo = last_bad, hi = x_try;
                    if (hi > lo + 0.3) {
                        if (!collides(rt, lo, yc)) hi = lo;
                        else {
                            for (int it = 0; it < 8; ++it) {
                                double mid = 0.5 * (lo + hi);
                                if (!collides(rt, mid, yc)) hi = mid;
                                else lo = mid;
                            }
                        }
                    }
                    double cx = hi, cy = yc;
                    for (int pass = 0; pass < 3; ++pass) {
                        bool moved = false;
                        const double dirs[4][2] = {{-1.0, -0.5}, {-1.0, 0.5}, {0.0, -1.0}, {-1.0, 0.0}};
                        double step = (pass == 0) ? 24.0 : (pass == 1 ? 8.0 : 2.0);
                        for (int d = 0; d < 4; ++d) {
                            double nx = std::clamp(cx + dirs[d][0] * step, xmin, xmax_allowed);
                            double ny = std::clamp(cy + dirs[d][1] * step, ymin, ymax);
                            if (std::abs(nx - cx) < 0.05 && std::abs(ny - cy) < 0.05) continue;
                            if (!collides(rt, nx, ny)) {
                                while (true) {
                                    cx = nx; cy = ny; moved = true;
                                    double nx2 = std::clamp(cx + dirs[d][0] * step, xmin, xmax_allowed);
                                    double ny2 = std::clamp(cy + dirs[d][1] * step, ymin, ymax);
                                    if ((std::abs(nx2 - cx) < 0.05 && std::abs(ny2 - cy) < 0.05) || collides(rt, nx2, ny2)) break;
                                    nx = nx2; ny = ny2;
                                }
                            } else {
                                double tlo = 0.0, thi = 1.0;
                                for (int it = 0; it < 5; ++it) {
                                    double tm = 0.5 * (tlo + thi);
                                    if (!collides(rt, cx + (nx - cx) * tm, cy + (ny - cy) * tm)) tlo = tm;
                                    else thi = tm;
                                }
                                if (tlo > 0.05) { cx += (nx - cx) * tlo; cy += (ny - cy) * tlo; moved = true; }
                            }
                        }
                        if (!moved) break;
                    }
                    double score = (cx + rt.box.maxx) + 0.0005 * (cy + rt.box.miny);
                    if (score < best_score) {
                        best_score = score;
                        best_ti = static_cast<int>(ti);
                        best_x = cx;
                        best_y = cy;
                        found = true;
                    }
                    break;
                }
                if (x_try >= x_cap) break;
                last_bad = x_try;
                xp = x_try + std::max(x_step, 0.55 * jx);
            }
        }
    }

    if (!found) return false;
    const auto& rt = pt.templates[best_ti];
    out_p.type_idx = tid;
    out_p.tmpl_idx = best_ti;
    out_p.x = best_x;
    out_p.y = best_y;
    out_p.theta = rt.theta;
    out_p.world_box = {rt.box.minx + best_x, rt.box.maxx + best_x,
                       rt.box.miny + best_y, rt.box.maxy + best_y};
    return true;
}

// Breakthrough v7: Periodic Cylinder Separation with GLS + Simulated Annealing + Ruin & Recreate (LNS)
static bool cylinder_gls_separate(
    const std::vector<PieceType>& types,
    std::vector<Placed>& placed,
    double P,
    double W,
    double time_limit_sec,
    std::chrono::steady_clock::time_point t_start,
    std::mt19937_64& rng
) {
    int N = static_cast<int>(placed.size());
    if (N <= 1) return true;

    auto wrap_x = [&](double x) -> double {
        x = std::fmod(x, P);
        if (x < 0.0) x += P;
        return x;
    };
    auto clamp_y = [&](const RotatedTemplate& rt, double& y) {
        double ymin = BOUND_SAFE - rt.box.miny;
        double ymax = W - BOUND_SAFE - rt.box.maxy;
        y = (ymax < ymin) ? 0.5 * (ymin + ymax) : std::clamp(y, ymin, ymax);
    };

    for (int i = 0; i < N; ++i) {
        const auto& rt = get_tmpl(types, placed[i]);
        placed[i].x = wrap_x(placed[i].x);
        clamp_y(rt, placed[i].y);
    }

    auto cyl_pen = [&](const PieceType& ta, const RotatedTemplate& rta, double ax, double ay,
                       const PieceType& tb, const RotatedTemplate& rtb, double bx, double by,
                       Pt& mtv_a, bool need_mtv) -> double {
        double g = 1.002 + ta.simp_dev + tb.simp_dev;
        double br = ta.bound_radius + tb.bound_radius + g;
        if (std::abs(ay - by) >= br) return 0.0;
        double best_p = 0.0;
        Pt best_m{0, 0};
        for (int s = -1; s <= 1; ++s) {
            double bxs = bx + s * P;
            if (std::abs(ax - bxs) >= br) continue;
            Pt m;
            double p = placed_penetration(ta, rta, ax, ay, tb, rtb, bxs, by, m, need_mtv);
            if (p > best_p) {
                best_p = p;
                best_m = m;
                if (!need_mtv) return p;
            }
        }
        mtv_a = best_m;
        return best_p;
    };

    std::vector<double> w_mat(static_cast<size_t>(N * N), 1.0);
    std::vector<uint8_t> active(N, 1);

    auto eval_piece = [&](int idx, const PieceType& pt, const RotatedTemplate& rt,
                          double cx, double cy, double& raw_pen, Pt& push_vec, int ignore = -1) -> double {
        double wc = 0.0;
        raw_pen = 0.0;
        push_vec = {0.0, 0.0};
        for (int j = 0; j < N; ++j) {
            if (!active[j] || j == idx || j == ignore) continue;
            Pt mtv;
            const auto& op = placed[j];
            double p = cyl_pen(pt, rt, cx, cy, types[op.type_idx], get_tmpl(types, op), op.x, op.y, mtv, true);
            if (p > 0.0) {
                double w = w_mat[static_cast<size_t>(idx * N + j)];
                wc += w * p * p;
                raw_pen += p;
                push_vec.x += mtv.x * p;
                push_vec.y += mtv.y * p;
            }
        }
        return wc;
    };

    std::vector<double> piece_pen(N, 0.0);
    auto recompute_all = [&]() -> double {
        double tot = 0.0;
        for (int i = 0; i < N; ++i) {
            if (!active[i]) { piece_pen[i] = 0.0; continue; }
            double rp = 0.0;
            Pt pv;
            eval_piece(i, types[placed[i].type_idx], get_tmpl(types, placed[i]), placed[i].x, placed[i].y, rp, pv);
            piece_pen[i] = rp;
            tot += rp;
        }
        return tot;
    };

    // Global coarse-to-fine pocket finder for 1 piece on the cylinder (used by Ruin&Recreate + unjamming)
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    auto best_pocket_for_piece = [&](int idx, int n_grid_x, int n_grid_y, int angle_stride,
                                     double& out_x, double& out_y, int& out_ti, double& out_rp) {
        const PieceType& pt = types[idx >= 0 ? placed[idx].type_idx : 0];
        int nt = static_cast<int>(pt.templates.size());
        double best_wc = 1e30;
        out_rp = 1e30;
        out_ti = 0;
        out_x = placed[idx].x;
        out_y = placed[idx].y;

        double jitter_x = u01(rng) * (P / n_grid_x);
        for (int ti = 0; ti < nt; ti += angle_stride) {
            const auto& rt = pt.templates[ti];
            double ymin = BOUND_SAFE - rt.box.miny;
            double ymax = W - BOUND_SAFE - rt.box.maxy;
            if (ymax < ymin) continue;
            for (int gx = 0; gx < n_grid_x; ++gx) {
                double cx = wrap_x((gx + 0.5) * (P / n_grid_x) + jitter_x);
                for (int gy = 0; gy < n_grid_y; ++gy) {
                    double cy = ymin + (ymax - ymin) * ((gy + 0.5) / n_grid_y);
                    double rp = 0.0;
                    Pt pv;
                    double wc = eval_piece(idx, pt, rt, cx, cy, rp, pv);
                    if (wc < best_wc - 1e-9 || (rp <= 1e-12 && out_rp > 1e-12)) {
                        best_wc = wc; out_rp = rp; out_x = cx; out_y = cy; out_ti = ti;
                        if (rp <= 1e-12) return;
                    }
                }
            }
        }
        // Refine best pocket with 3-scale Pattern Search + adjacent 15-deg angles
        double px = out_x, py = out_y;
        int pti = out_ti;
        for (double step : {28.0, 8.0, 2.2}) {
            const auto& rt = pt.templates[pti];
            const double dxy[4][2] = {{step, 0}, {-step, 0}, {0, step}, {0, -step}};
            for (int d = 0; d < 4; ++d) {
                double nx = wrap_x(px + dxy[d][0]), ny = py + dxy[d][1];
                clamp_y(rt, ny);
                double rp = 0.0;
                Pt pv;
                double wc = eval_piece(idx, pt, rt, nx, ny, rp, pv);
                if (wc < best_wc - 1e-9 || (rp <= 1e-12 && out_rp > 1e-12)) {
                    best_wc = wc; out_rp = rp; out_x = px = nx; out_y = py = ny;
                    if (rp <= 1e-12) return;
                }
            }
            if (!pt.is_circle && nt >= 4 && step <= 9.0) {
                for (int dt : {-1, 1}) {
                    int nti = (pti + dt + nt) % nt;
                    const auto& nrt = pt.templates[nti];
                    double ny = py;
                    clamp_y(nrt, ny);
                    double rp = 0.0;
                    Pt pv;
                    double wc = eval_piece(idx, pt, nrt, px, ny, rp, pv);
                    if (wc < best_wc - 1e-9 || (rp <= 1e-12 && out_rp > 1e-12)) {
                        best_wc = wc; out_rp = rp; out_x = px; out_y = py = ny; out_ti = pti = nti;
                        if (rp <= 1e-12) return;
                    }
                }
            }
        }
    };

    double init_pen = recompute_all();
    if (init_pen <= 1e-12) return true;

    double best_ever_pen = init_pen;
    int stall_iters = 0;
    int no_imp = 0;
    int weight_updates = 0;
    double sa_temp = 15.0;

    for (int iter = 0; iter < 120000; ++iter) {
        if ((iter & 3) == 0) {
            double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
            if (elapsed > time_limit_sec) break;
        }
        if ((iter & 31) == 0) {
            double tot = recompute_all();
            if (tot <= 1e-12) return true;
            if (tot < best_ever_pen - 1e-4) {
                best_ever_pen = tot;
                stall_iters = 0;
            } else {
                stall_iters += 32;
            }
            sa_temp = std::max(0.5, sa_temp * 0.985);

            // LARGE NEIGHBORHOOD SEARCH (Ruin & Recreate) whenever jammed!
            if (stall_iters >= 160) {
                stall_iters = 0;
                // Pick worst colliding piece as ruin center
                int seed_i = -1;
                double worst_p = 0.0;
                for (int i = 0; i < N; ++i) {
                    if (piece_pen[i] > worst_p) { worst_p = piece_pen[i]; seed_i = i; }
                }
                if (seed_i >= 0) {
                    // Find K nearest pieces on cylinder (both colliding & non-colliding!)
                    std::vector<std::pair<double, int>> dists;
                    dists.reserve(N);
                    for (int j = 0; j < N; ++j) {
                        double dx = std::abs(placed[j].x - placed[seed_i].x);
                        dx = std::min(dx, P - dx);
                        double dy = placed[j].y - placed[seed_i].y;
                        dists.push_back({dx * dx + dy * dy, j});
                    }
                    std::sort(dists.begin(), dists.end());
                    int K = std::min(N, 5 + static_cast<int>(rng() % 5));  // Ruin 5..9 pieces!
                    std::vector<int> ruined;
                    ruined.reserve(K);
                    for (int k = 0; k < K; ++k) {
                        int idx = dists[k].second;
                        ruined.push_back(idx);
                        active[idx] = 0;
                    }
                    // Recreate largest pieces first (with slight randomness) into best global pockets
                    std::sort(ruined.begin(), ruined.end(), [&](int a, int b) {
                        return types[placed[a].type_idx].area > types[placed[b].type_idx].area;
                    });
                    if ((rng() & 1) && ruined.size() >= 3) {
                        std::swap(ruined[0], ruined[1]);
                    }
                    for (int idx : ruined) {
                        double bx, by, brp;
                        int bti;
                        int nt = static_cast<int>(types[placed[idx].type_idx].templates.size());
                        int a_stride = (nt >= 24) ? 3 : 1;
                        best_pocket_for_piece(idx, 10, 8, a_stride, bx, by, bti, brp);
                        placed[idx].x = bx;
                        placed[idx].y = by;
                        placed[idx].tmpl_idx = bti;
                        placed[idx].theta = types[placed[idx].type_idx].templates[bti].theta;
                        active[idx] = 1;
                    }
                    sa_temp = 12.0;  // reheat SA slightly after Ruin&Recreate
                    if (recompute_all() <= 1e-12) return true;
                }
            }
        }

        std::vector<int> bad;
        for (int i = 0; i < N; ++i)
            if (piece_pen[i] > 1e-9) bad.push_back(i);
        if (bad.empty()) {
            if (recompute_all() <= 1e-12) return true;
            continue;
        }

        int i = bad[rng() % bad.size()];
        const PieceType& pt = types[placed[i].type_idx];
        const auto& cur_rt = get_tmpl(types, placed[i]);

        double cur_rp = 0.0;
        Pt push_vec{0, 0};
        double cur_wc = eval_piece(i, pt, cur_rt, placed[i].x, placed[i].y, cur_rp, push_vec);
        piece_pen[i] = cur_rp;
        if (cur_rp <= 1e-12) continue;

        double best_wc = cur_wc, best_rp = cur_rp;
        double best_x = placed[i].x, best_y = placed[i].y;
        int best_ti = placed[i].tmpl_idx;
        bool best_custom_flag = false;
        RotatedTemplate best_custom;
        bool improved = false;

        // Also track best slightly-worse move for Simulated Annealing unjamming
        double sa_wc = 1e30, sa_rp = 1e30, sa_x = best_x, sa_y = best_y;
        int sa_ti = best_ti;
        bool has_sa_cand = false;

        auto try_rt = [&](const RotatedTemplate& rt, int ti_flag, double nx, double ny) {
            nx = wrap_x(nx);
            clamp_y(rt, ny);
            double rp = 0.0;
            Pt pv;
            double wc = eval_piece(i, pt, rt, nx, ny, rp, pv);
            if (wc < best_wc - 1e-9 || (rp <= 1e-12 && best_rp > 1e-12)) {
                best_wc = wc; best_rp = rp; best_x = nx; best_y = ny;
                if (ti_flag >= 0) { best_ti = ti_flag; best_custom_flag = false; }
                else { best_ti = -1; best_custom_flag = true; best_custom = rt; }
                improved = true;
            } else if (ti_flag >= 0 && wc < sa_wc && (std::abs(nx - placed[i].x) > 3.0 || std::abs(ny - placed[i].y) > 3.0)) {
                sa_wc = wc; sa_rp = rp; sa_x = nx; sa_y = ny; sa_ti = ti_flag; has_sa_cand = true;
            }
        };

        int nt = static_cast<int>(pt.templates.size());
        int cur_ti = (placed[i].tmpl_idx >= 0) ? placed[i].tmpl_idx : 0;
        double plen = std::hypot(push_vec.x, push_vec.y);
        if (plen > 1e-9) {
            Pt perp{-push_vec.y, push_vec.x};
            for (double m : {0.4, 0.9, 1.6, 2.8})
                try_rt(cur_rt, placed[i].tmpl_idx, placed[i].x + push_vec.x * m, placed[i].y + push_vec.y * m);
            for (double m : {-0.9, 0.9})
                try_rt(cur_rt, placed[i].tmpl_idx, placed[i].x + push_vec.x * 0.6 + perp.x * m,
                       placed[i].y + push_vec.y * 0.6 + perp.y * m);
        }

        if (!pt.is_circle && nt >= 2) {
            int flip_ti = (cur_ti + nt / 2) % nt;
            try_rt(pt.templates[flip_ti], flip_ti, placed[i].x, placed[i].y);
            if (plen > 1e-9) try_rt(pt.templates[flip_ti], flip_ti, placed[i].x + push_vec.x, placed[i].y + push_vec.y);
        }

        // Fast Zero-Allocation Pattern Search on (x, y) + adjacent 15-deg discrete orientations!
        {
            double px = best_x, py = best_y;
            int pti = best_custom_flag ? -1 : best_ti;
            const RotatedTemplate* prt_ptr = best_custom_flag ? &best_custom : (best_ti >= 0 ? &pt.templates[best_ti] : &cur_rt);
            for (double step_xy : {24.0, 7.0, 2.0}) {
                const double dxy[4][2] = {{step_xy, 0}, {-step_xy, 0}, {0, step_xy}, {0, -step_xy}};
                for (int d = 0; d < 4; ++d) {
                    double nx = wrap_x(px + dxy[d][0]), ny = py + dxy[d][1];
                    clamp_y(*prt_ptr, ny);
                    double rp = 0.0;
                    Pt pv;
                    double wc = eval_piece(i, pt, *prt_ptr, nx, ny, rp, pv);
                    if (wc < best_wc - 1e-9 || (rp <= 1e-12 && best_rp > 1e-12)) {
                        best_wc = wc; best_rp = rp; best_x = px = nx; best_y = py = ny;
                        if (pti >= 0) { best_ti = pti; best_custom_flag = false; }
                        else { best_ti = -1; best_custom_flag = true; best_custom = *prt_ptr; }
                        improved = true;
                    }
                }
                if (!pt.is_circle && nt >= 4 && step_xy <= 8.0 && pti >= 0) {
                    for (int dt : {-1, 1}) {
                        int nti = (pti + dt + nt) % nt;
                        const auto& nrt = pt.templates[nti];
                        double ny = py;
                        clamp_y(nrt, ny);
                        double rp = 0.0;
                        Pt pv;
                        double wc = eval_piece(i, pt, nrt, px, ny, rp, pv);
                        if (wc < best_wc - 1e-9 || (rp <= 1e-12 && best_rp > 1e-12)) {
                            best_wc = wc; best_rp = rp; best_x = px; best_y = py = ny;
                            pti = nti; prt_ptr = &nrt;
                            best_ti = nti; best_custom_flag = false;
                            improved = true;
                        }
                    }
                }
                if (best_rp <= 1e-12) break;
            }
            if (!pt.is_circle && best_rp > 1e-12 && best_rp < 3.5 && (iter & 7) == 0) {
                double pth = best_custom_flag ? best_custom.theta : (best_ti >= 0 ? pt.templates[best_ti].theta : placed[i].theta);
                for (double dang : {-0.03, 0.03}) {
                    RotatedTemplate crt = make_template(pt, pth + dang);
                    double ny = best_y;
                    clamp_y(crt, ny);
                    double rp = 0.0;
                    Pt pv;
                    double wc = eval_piece(i, pt, crt, best_x, ny, rp, pv);
                    if (wc < best_wc - 1e-9 || (rp <= 1e-12 && best_rp > 1e-12)) {
                        best_wc = wc; best_rp = rp; best_y = ny;
                        best_ti = -1; best_custom_flag = true; best_custom = std::move(crt);
                        improved = true;
                    }
                }
            }
        }

        // Global pocket probe if still colliding
        if (best_rp > 1e-9 && (!improved || (iter % 5 == 0))) {
            double bx, by, brp;
            int bti;
            int a_stride = (nt >= 24) ? 4 : 1;
            best_pocket_for_piece(i, 7, 6, a_stride, bx, by, bti, brp);
            try_rt(pt.templates[bti], bti, bx, by);
        }

        // Simulated Annealing fallback when strictly greedy fails
        if (!improved && has_sa_cand) {
            double delta = sa_wc - cur_wc;
            if (delta < 0.0 || u01(rng) < std::exp(-delta / std::max(0.1, sa_temp))) {
                best_x = sa_x; best_y = sa_y; best_ti = sa_ti; best_rp = sa_rp;
                best_custom_flag = false;
                improved = true;
            }
        }

        if (improved) {
            placed[i].x = best_x;
            placed[i].y = best_y;
            if (best_custom_flag) {
                placed[i].tmpl_idx = -1;
                placed[i].theta = best_custom.theta;
                placed[i].custom_tmpl = std::move(best_custom);
            } else {
                placed[i].tmpl_idx = best_ti;
                placed[i].theta = pt.templates[best_ti].theta;
            }
            piece_pen[i] = best_rp;
            for (int j = 0; j < N; ++j) {
                if (j == i) continue;
                Pt m;
                double p = cyl_pen(types[placed[j].type_idx], get_tmpl(types, placed[j]), placed[j].x, placed[j].y,
                                   pt, get_tmpl(types, placed[i]), best_x, best_y, m, false);
                if (p > 0.0 || piece_pen[j] > 0.0) {
                    double rp = 0.0;
                    Pt pv;
                    eval_piece(j, types[placed[j].type_idx], get_tmpl(types, placed[j]), placed[j].x, placed[j].y, rp, pv);
                    piece_pen[j] = rp;
                }
            }
            no_imp = 0;
        } else {
            no_imp++;
            if (no_imp >= 5) {
                for (int j2 = 0; j2 < N; ++j2) {
                    if (j2 == i) continue;
                    Pt m;
                    double p = cyl_pen(pt, cur_rt, placed[i].x, placed[i].y,
                                       types[placed[j2].type_idx], get_tmpl(types, placed[j2]),
                                       placed[j2].x, placed[j2].y, m, false);
                    if (p > 0.0) {
                        w_mat[static_cast<size_t>(i * N + j2)] += 1.0;
                        w_mat[static_cast<size_t>(j2 * N + i)] += 1.0;
                    }
                }
                weight_updates++;
                if (weight_updates % 20 == 0) {
                    for (double& w : w_mat) if (w > 1.0) w = std::max(1.0, w * 0.90);
                }
                no_imp = 0;
            }
        }
    }
    return recompute_all() <= 1e-12;
}

// Helper: pack k_sets into a block using optional Pair-Mating + Contact-Slide BLF
static bool pack_block_with_mating(
    const std::vector<PieceType>& types,
    const std::vector<int>& type_order,
    int k_sets,
    bool use_mating,
    double strip_L,
    double W,
    std::vector<Placed>& block,
    double& out_xmax,
    double time_limit_sec,
    std::chrono::steady_clock::time_point t_start
) {
    block.clear();
    SpatialGrid bgrid;
    bgrid.init(strip_L + 400.0, W, 140.0);
    std::vector<int> neighbors;
    neighbors.reserve(64);
    out_xmax = 0.0;

    for (int tid : type_order) {
        int rem = types[tid].quantity * k_sets;
        if (use_mating && types[tid].mated.valid) {
            while (rem >= 2) {
                double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
                if (elapsed > time_limit_sec) return false;
                Placed p1, p2;
                if (place_mated_pair_blf(types, tid, strip_L, W, block, bgrid, neighbors, p1, p2, 18, 0.0)) {
                    out_xmax = std::max(out_xmax, std::max(p1.world_box.maxx, p2.world_box.maxx));
                    int id1 = static_cast<int>(block.size());
                    bgrid.insert(id1, p1.world_box);
                    block.push_back(std::move(p1));
                    int id2 = static_cast<int>(block.size());
                    bgrid.insert(id2, p2.world_box);
                    block.push_back(std::move(p2));
                    rem -= 2;
                } else {
                    break;  // fallback to single placement for remaining pieces
                }
            }
        }
        while (rem > 0) {
            double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
            if (elapsed > time_limit_sec) return false;
            Placed p;
            if (!place_one_contact_blf(types, tid, strip_L, W, block, bgrid, neighbors, p, 20, 0.0)) return false;
            out_xmax = std::max(out_xmax, p.world_box.maxx);
            int id = static_cast<int>(block.size());
            bgrid.insert(id, p.world_box);
            block.push_back(std::move(p));
            rem--;
        }
    }
    return true;
}

static int periodic_cylinder_worker(
    const std::vector<PieceType>& types,
    const std::vector<int>& type_order,
    const std::vector<int>& one_set_order,
    int k_sets,
    bool use_mating,
    int n_ub,
    double L,
    double W,
    double max_piece_w,
    double set_area,
    std::vector<Placed>& out_sol,
    double time_limit_sec,
    std::chrono::steady_clock::time_point t_start,
    uint64_t seed
) {
    if (k_sets <= 0 || k_sets > n_ub) return 0;
    std::mt19937_64 rng(seed);

    std::vector<Placed> block;
    double block_xmax = 0.0;
    if (!pack_block_with_mating(types, type_order, k_sets, use_mating, L, W, block, block_xmax, time_limit_sec * 0.45, t_start)) {
        return 0;
    }

    Pt dummy;
    auto block_collides_shift = [&](const std::vector<Placed>& blk, double dx) -> bool {
        for (const auto& a : blk) {
            const auto& ta = types[a.type_idx];
            const auto& rta = get_tmpl(types, a);
            for (const auto& b : blk) {
                if (placed_penetration(ta, rta, a.x, a.y, types[b.type_idx], get_tmpl(types, b), b.x + dx, b.y, dummy, false) > 0.0)
                    return true;
            }
        }
        return false;
    };

    double lo = std::max(max_piece_w + 5.0, block_xmax * 0.40);
    double hi = std::max(lo + 5.0, block_xmax + 2.0);
    for (int it = 0; it < 16; ++it) {
        double mid = 0.5 * (lo + hi);
        if (block_collides_shift(block, mid)) lo = mid;
        else hi = mid;
    }
    double best_P = hi;
    std::vector<Placed> best_blk = block;

    double P_ideal = (k_sets * set_area) / W;
    double min_valid_P = std::max(P_ideal * 1.01, max_piece_w + 5.0);
    double shrink_rate = 0.045;

    while (best_P > min_valid_P) {
        double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
        if (elapsed > time_limit_sec * 0.88) break;
        double target_P = std::max(min_valid_P, best_P * (1.0 - shrink_rate));
        if (best_P - target_P < 1.0) break;

        std::vector<Placed> trial = best_blk;
        double sx = target_P / best_P;
        for (auto& p : trial) p.x *= sx;

        double rem_t = time_limit_sec * 0.90 - elapsed;
        double slice = elapsed + std::min(rem_t, std::max(0.6, rem_t * 0.45));
        if (cylinder_gls_separate(types, trial, target_P, W, slice, t_start, rng)) {
            best_P = target_P;
            best_blk = std::move(trial);
            shrink_rate = std::min(0.06, shrink_rate * 1.15);
        } else {
            shrink_rate *= 0.55;
            if (shrink_rate < 0.004) break;
        }
    }

    // Optimal seam cut to minimize unrolled span
    double best_span = 1e30, best_shift = 0.0;
    for (int s = 0; s < 48; ++s) {
        double x0 = best_P * (static_cast<double>(s) / 48.0);
        double mn = 1e30, mx = -1e30;
        for (const auto& p : best_blk) {
            const auto& rt = get_tmpl(types, p);
            double nx = std::fmod(p.x - x0 + best_P, best_P);
            mn = std::min(mn, nx + rt.box.minx);
            mx = std::max(mx, nx + rt.box.maxx);
        }
        if (mx - mn < best_span) { best_span = mx - mn; best_shift = x0; }
    }

    double mn_x = 1e30, mx_x = -1e30;
    for (auto& p : best_blk) {
        const auto& rt = get_tmpl(types, p);
        p.x = std::fmod(p.x - best_shift + best_P, best_P);
        mn_x = std::min(mn_x, p.x + rt.box.minx);
        mx_x = std::max(mx_x, p.x + rt.box.maxx);
    }
    double offset_left = BOUND_SAFE - mn_x;
    for (auto& p : best_blk) {
        const auto& rt = get_tmpl(types, p);
        p.x += offset_left;
        p.world_box = {p.x + rt.box.minx, p.x + rt.box.maxx, p.y + rt.box.miny, p.y + rt.box.maxy};
    }
    double final_blk_xmax = mx_x + offset_left;
    if (final_blk_xmax > L - BOUND_SAFE) return 0;

    int copies = 1;
    while (final_blk_xmax + copies * best_P <= L - BOUND_SAFE && (copies + 1) * k_sets <= n_ub) {
        copies++;
    }

    out_sol.clear();
    out_sol.reserve(best_blk.size() * copies + one_set_order.size() * 4);
    SpatialGrid grid;
    grid.init(L + 200.0, W, 140.0);
    for (int c = 0; c < copies; ++c) {
        double sx = c * best_P;
        for (const auto& bp : best_blk) {
            Placed p = bp;
            p.x += sx;
            p.world_box.minx += sx;
            p.world_box.maxx += sx;
            int id = static_cast<int>(out_sol.size());
            grid.insert(id, p.world_box);
            out_sol.push_back(std::move(p));
        }
    }

    int sets_done = copies * k_sets;
    std::vector<int> neighbors;
    neighbors.reserve(64);
    double tail_x_hint = std::max(0.0, (copies - 1) * best_P - 150.0);
    double tail_deadline = time_limit_sec;

    while (sets_done < n_ub) {
        size_t snap = out_sol.size();
        bool ok = true;
        for (int tid : one_set_order) {
            double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
            if (elapsed > tail_deadline) { ok = false; break; }
            Placed p;
            if (!place_one_contact_blf(types, tid, L, W, out_sol, grid, neighbors, p, 20, tail_x_hint)) {
                if (types[tid].area < 0.10 * set_area) {
                    if (!place_one_contact_blf(types, tid, L, W, out_sol, grid, neighbors, p, 14, 0.0)) { ok = false; break; }
                } else { ok = false; break; }
            }
            int id = static_cast<int>(out_sol.size());
            grid.insert(id, p.world_box);
            out_sol.push_back(std::move(p));
        }
        if (!ok) {
            while (out_sol.size() > snap) {
                int id = static_cast<int>(out_sol.size()) - 1;
                grid.remove(id, out_sol.back().world_box);
                out_sol.pop_back();
            }
            break;
        }
        sets_done++;
    }
    return sets_done;
}

static bool append_one_set_overflow(
    const std::vector<PieceType>& types,
    const std::vector<int>& one_set_order,
    const std::vector<Placed>& base_sol,
    double L,
    double W,
    std::vector<Placed>& out_sol,
    double& out_xmax,
    double time_limit_sec,
    std::chrono::steady_clock::time_point t_start
) {
    double strip_L = L * 1.25;
    out_sol = base_sol;
    SpatialGrid grid;
    grid.init(strip_L + 200.0, W, 140.0);
    out_xmax = 0.0;
    for (int i = 0; i < static_cast<int>(out_sol.size()); ++i) {
        grid.insert(i, out_sol[i].world_box);
        out_xmax = std::max(out_xmax, out_sol[i].world_box.maxx);
    }
    std::vector<int> neighbors;
    neighbors.reserve(64);
    double x_hint = std::max(0.0, out_xmax - 600.0);
    for (int tid : one_set_order) {
        double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
        if (elapsed > time_limit_sec) return false;
        Placed p;
        if (!place_one_contact_blf(types, tid, strip_L, W, out_sol, grid, neighbors, p, 18, x_hint)) {
            if (!place_one_contact_blf(types, tid, strip_L, W, out_sol, grid, neighbors, p, 14, 0.0)) return false;
        }
        out_xmax = std::max(out_xmax, p.world_box.maxx);
        int id = static_cast<int>(out_sol.size());
        grid.insert(id, p.world_box);
        out_sol.push_back(std::move(p));
    }
    return true;
}

static bool global_gls_compact(
    const std::vector<PieceType>& types,
    std::vector<Placed>& placed,
    double L,
    double W,
    double cur_xmax,
    double time_limit_sec,
    std::chrono::steady_clock::time_point t_start,
    uint64_t seed,
    std::atomic<bool>& stop_flag
) {
    int N = static_cast<int>(placed.size());
    if (N == 0) return true;
    std::mt19937_64 rng(seed);

    auto clamp_xy = [&](const RotatedTemplate& rt, double& x, double& y) {
        double xmin = BOUND_SAFE - rt.box.minx;
        double xmax = L - BOUND_SAFE - rt.box.maxx;
        double ymin = BOUND_SAFE - rt.box.miny;
        double ymax = W - BOUND_SAFE - rt.box.maxy;
        x = (xmax < xmin) ? 0.5 * (xmin + xmax) : std::clamp(x, xmin, xmax);
        y = (ymax < ymin) ? 0.5 * (ymin + ymax) : std::clamp(y, ymin, ymax);
    };

    double scale_x = (cur_xmax > L) ? ((L - 2.0 * BOUND_SAFE) / cur_xmax) : 1.0;
    SpatialGrid grid;
    grid.init(L + 200.0, W, 140.0);
    for (int i = 0; i < N; ++i) {
        const auto& rt = get_tmpl(types, placed[i]);
        placed[i].x *= scale_x;
        clamp_xy(rt, placed[i].x, placed[i].y);
        placed[i].world_box = {rt.box.minx + placed[i].x, rt.box.maxx + placed[i].x,
                               rt.box.miny + placed[i].y, rt.box.maxy + placed[i].y};
        grid.insert(i, placed[i].world_box);
    }

    std::unordered_map<uint64_t, double> weights;
    weights.reserve(static_cast<size_t>(N * 4));
    auto pair_key = [](int a, int b) -> uint64_t {
        if (a > b) std::swap(a, b);
        return (static_cast<uint64_t>(a) << 20) | static_cast<uint64_t>(b);
    };
    auto get_w = [&](int a, int b) -> double {
        auto it = weights.find(pair_key(a, b));
        return it == weights.end() ? 1.0 : it->second;
    };

    std::vector<int> neighbors;
    neighbors.reserve(64);

    auto eval_piece = [&](int idx, const PieceType& pt, const RotatedTemplate& rt,
                          double cx, double cy, double& raw_pen, Pt& push_vec) -> double {
        double w_cost = 0.0;
        raw_pen = 0.0;
        push_vec = {0.0, 0.0};
        double pad = 1.003 + 2.0 * pt.simp_dev + 0.5;
        grid.query(rt.box.minx + cx, rt.box.maxx + cx,
                   rt.box.miny + cy, rt.box.maxy + cy, pad, N, neighbors);
        for (int j : neighbors) {
            if (j == idx) continue;
            Pt mtv;
            const auto& op = placed[j];
            double p = placed_penetration(pt, rt, cx, cy, types[op.type_idx], get_tmpl(types, op), op.x, op.y, mtv, true);
            if (p > 0.0) {
                double w = get_w(idx, j);
                w_cost += w * p * p;
                raw_pen += p;
                push_vec.x += mtv.x * p;
                push_vec.y += mtv.y * p;
            }
        }
        return w_cost;
    };

    std::vector<double> piece_raw_pen(N, 0.0);
    auto recompute_all = [&]() -> double {
        double tot = 0.0;
        for (int i = 0; i < N; ++i) {
            double rp = 0.0;
            Pt pv;
            eval_piece(i, types[placed[i].type_idx], get_tmpl(types, placed[i]), placed[i].x, placed[i].y, rp, pv);
            piece_raw_pen[i] = rp;
            tot += rp;
        }
        return tot;
    };

    if (recompute_all() <= 1e-12) return true;

    std::uniform_real_distribution<double> u01(0.0, 1.0);
    int no_improve = 0;
    int weight_updates = 0;

    for (int iter = 0; iter < 60000; ++iter) {
        if ((iter & 3) == 0) {
            if (stop_flag.load(std::memory_order_relaxed)) return false;
            double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
            if (elapsed > time_limit_sec) break;
        }
        if ((iter & 63) == 0) {
            if (recompute_all() <= 1e-12) return true;
        }

        std::vector<int> bad;
        for (int i = 0; i < N; ++i)
            if (piece_raw_pen[i] > 1e-9) bad.push_back(i);
        if (bad.empty()) {
            if (recompute_all() <= 1e-12) return true;
            continue;
        }

        int i = bad[rng() % bad.size()];
        const PieceType& pt = types[placed[i].type_idx];
        const auto& cur_rt = get_tmpl(types, placed[i]);

        double cur_rp = 0.0;
        Pt push_vec{0, 0};
        double cur_wc = eval_piece(i, pt, cur_rt, placed[i].x, placed[i].y, cur_rp, push_vec);
        piece_raw_pen[i] = cur_rp;
        if (cur_rp <= 1e-12) continue;

        double best_wc = cur_wc, best_rp = cur_rp;
        double best_x = placed[i].x, best_y = placed[i].y;
        int best_ti = placed[i].tmpl_idx;
        bool best_is_custom = false;
        RotatedTemplate best_custom;
        bool improved = false;

        auto try_rt = [&](const RotatedTemplate& rt, int ti_flag, double nx, double ny) {
            clamp_xy(rt, nx, ny);
            double rp = 0.0;
            Pt pv;
            double wc = eval_piece(i, pt, rt, nx, ny, rp, pv);
            if (wc < best_wc - 1e-9 || (rp <= 1e-12 && best_rp > 1e-12)) {
                best_wc = wc; best_rp = rp; best_x = nx; best_y = ny;
                if (ti_flag >= 0) { best_ti = ti_flag; best_is_custom = false; }
                else { best_ti = -1; best_is_custom = true; best_custom = rt; }
                improved = true;
            }
        };

        int nt = static_cast<int>(pt.templates.size());
        double plen = std::hypot(push_vec.x, push_vec.y);
        if (plen > 1e-9) {
            Pt perp{-push_vec.y, push_vec.x};
            for (double m : {0.5, 1.0, 1.8, 3.0})
                try_rt(cur_rt, placed[i].tmpl_idx, placed[i].x + push_vec.x * m, placed[i].y + push_vec.y * m);
            for (double m : {-0.8, 0.8})
                try_rt(cur_rt, placed[i].tmpl_idx, placed[i].x + push_vec.x * 0.6 + perp.x * m, placed[i].y + push_vec.y * 0.6 + perp.y * m);
        }
        // In-place cardinal (+90, +180, +270 deg) + fine (+/- 15 deg) rotations to escape angular jams!
        if (!pt.is_circle && nt >= 4 && best_rp > 1e-12) {
            int base_ti = (placed[i].tmpl_idx >= 0) ? placed[i].tmpl_idx : 0;
            int step90 = std::max(1, nt / 4);
            for (int r = 1; r <= 3; ++r) {
                int rti = (base_ti + r * step90) % nt;
                try_rt(pt.templates[rti], rti, placed[i].x, placed[i].y);
                if (plen > 1e-9) {
                    try_rt(pt.templates[rti], rti, placed[i].x + push_vec.x, placed[i].y + push_vec.y);
                }
            }
            if (nt >= 12 && best_rp > 1e-12) {
                for (int dti : {-1, 1}) {
                    int rti = (base_ti + dti + nt) % nt;
                    try_rt(pt.templates[rti], rti, placed[i].x, placed[i].y);
                }
            }
        }
        // Pattern search along x, y
        {
            double px = best_x, py = best_y;
            const RotatedTemplate& prt = best_is_custom ? best_custom : (best_ti >= 0 ? pt.templates[best_ti] : cur_rt);
            int pti = best_is_custom ? -1 : best_ti;
            for (double step : {18.0, 5.0, 1.5}) {
                const double dxy[4][2] = {{step, 0}, {-step, 0}, {0, step}, {0, -step}};
                for (int d = 0; d < 4; ++d) {
                    double nx = px + dxy[d][0], ny = py + dxy[d][1];
                    clamp_xy(prt, nx, ny);
                    double rp = 0.0;
                    Pt pv;
                    double wc = eval_piece(i, pt, prt, nx, ny, rp, pv);
                    if (wc < best_wc - 1e-9 || (rp <= 1e-12 && best_rp > 1e-12)) {
                        best_wc = wc; best_rp = rp; best_x = px = nx; best_y = py = ny;
                        if (pti >= 0) { best_ti = pti; best_is_custom = false; }
                        else { best_ti = -1; best_is_custom = true; best_custom = prt; }
                        improved = true;
                    }
                }
                if (best_rp <= 1e-12) break;
            }
        }
        // Egeblad-inspired 1D Horizontal & Vertical Line Scan: jump out of jammed pockets along row/col!
        if (!improved && (iter % 2 == 0)) {
            const RotatedTemplate& srt = cur_rt;
            int sti = placed[i].tmpl_idx;
            double xmin = BOUND_SAFE - srt.box.minx;
            double xmax = L - BOUND_SAFE - srt.box.maxx;
            double ymin = BOUND_SAFE - srt.box.miny;
            double ymax = W - BOUND_SAFE - srt.box.maxy;
            if (xmax > xmin) {
                double dx_step = (xmax - xmin) / 14.0;
                double offset = u01(rng) * dx_step;
                for (int s = 0; s < 14; ++s) {
                    try_rt(srt, sti, xmin + offset + s * dx_step, placed[i].y);
                    if (best_rp <= 1e-12) break;
                }
            }
            if (best_rp > 1e-12 && ymax > ymin) {
                double dy_step = (ymax - ymin) / 7.0;
                double offset = u01(rng) * dy_step;
                for (int s = 0; s < 7; ++s) {
                    try_rt(srt, sti, placed[i].x, ymin + offset + s * dy_step);
                    if (best_rp <= 1e-12) break;
                }
            }
        }
        // Imamichi/Umetani Swap Move: when stuck, try swapping piece i with another piece j!
        if (!improved && no_improve >= 2 && N >= 2) {
            bool swapped = false;
            for (int tries = 0; tries < 6; ++tries) {
                int j = static_cast<int>(rng() % N);
                if (j == i || placed[j].type_idx == placed[i].type_idx) continue;
                const PieceType& ptj = types[placed[j].type_idx];
                const auto& rtj = get_tmpl(types, placed[j]);
                double old_j_rp = 0.0;
                Pt dummy_pv;
                double old_j_wc = eval_piece(j, ptj, rtj, placed[j].x, placed[j].y, old_j_rp, dummy_pv);
                double old_sum = cur_wc + old_j_wc;

                double nix = placed[j].x, niy = placed[j].y;
                double njx = placed[i].x, njy = placed[i].y;
                clamp_xy(cur_rt, nix, niy);
                clamp_xy(rtj, njx, njy);

                // Temporarily swap in grid to evaluate exact pair cost
                AABB old_bi = placed[i].world_box, old_bj = placed[j].world_box;
                double old_ix = placed[i].x, old_iy = placed[i].y;
                double old_jx = placed[j].x, old_jy = placed[j].y;

                grid.remove(i, old_bi);
                grid.remove(j, old_bj);
                placed[i].x = nix; placed[i].y = niy;
                placed[i].world_box = {cur_rt.box.minx + nix, cur_rt.box.maxx + nix, cur_rt.box.miny + niy, cur_rt.box.maxy + niy};
                placed[j].x = njx; placed[j].y = njy;
                placed[j].world_box = {rtj.box.minx + njx, rtj.box.maxx + njx, rtj.box.miny + njy, rtj.box.maxy + njy};
                grid.insert(i, placed[i].world_box);
                grid.insert(j, placed[j].world_box);

                double new_i_rp = 0.0, new_j_rp = 0.0;
                double new_i_wc = eval_piece(i, pt, cur_rt, nix, niy, new_i_rp, dummy_pv);
                double new_j_wc = eval_piece(j, ptj, rtj, njx, njy, new_j_rp, dummy_pv);
                if (new_i_wc + new_j_wc < old_sum - 1e-6) {
                    piece_raw_pen[i] = new_i_rp;
                    piece_raw_pen[j] = new_j_rp;
                    no_improve = 0;
                    swapped = true;
                    break;
                } else {
                    // Revert swap
                    grid.remove(i, placed[i].world_box);
                    grid.remove(j, placed[j].world_box);
                    placed[i].x = old_ix; placed[i].y = old_iy; placed[i].world_box = old_bi;
                    placed[j].x = old_jx; placed[j].y = old_jy; placed[j].world_box = old_bj;
                    grid.insert(i, old_bi);
                    grid.insert(j, old_bj);
                }
            }
            if (swapped) continue;
        }
        if (!improved && (iter % 3 == 0)) {
            for (int k = 0; k < 10; ++k) {
                int ti = static_cast<int>(rng() % nt);
                try_rt(pt.templates[ti], ti, u01(rng) * L, u01(rng) * W);
            }
        }

        if (improved) {
            double pad = 1.003 + 2.0 * pt.simp_dev + 0.5;
            grid.query(placed[i].world_box.minx, placed[i].world_box.maxx,
                       placed[i].world_box.miny, placed[i].world_box.maxy, pad, N, neighbors);
            std::vector<int> affected = neighbors;

            grid.remove(i, placed[i].world_box);
            placed[i].x = best_x;
            placed[i].y = best_y;
            if (best_is_custom) {
                placed[i].tmpl_idx = -1;
                placed[i].theta = best_custom.theta;
                placed[i].custom_tmpl = std::move(best_custom);
            } else {
                placed[i].tmpl_idx = best_ti;
                placed[i].theta = pt.templates[best_ti].theta;
            }
            const auto& nrt = get_tmpl(types, placed[i]);
            placed[i].world_box = {nrt.box.minx + best_x, nrt.box.maxx + best_x,
                                   nrt.box.miny + best_y, nrt.box.maxy + best_y};
            grid.insert(i, placed[i].world_box);
            piece_raw_pen[i] = best_rp;

            grid.query(placed[i].world_box.minx, placed[i].world_box.maxx,
                       placed[i].world_box.miny, placed[i].world_box.maxy, pad, N, neighbors);
            affected.insert(affected.end(), neighbors.begin(), neighbors.end());
            std::sort(affected.begin(), affected.end());
            affected.erase(std::unique(affected.begin(), affected.end()), affected.end());
            for (int j : affected) {
                if (j == i) continue;
                double rp = 0.0;
                Pt pv;
                eval_piece(j, types[placed[j].type_idx], get_tmpl(types, placed[j]), placed[j].x, placed[j].y, rp, pv);
                piece_raw_pen[j] = rp;
            }
            no_improve = 0;
        } else {
            no_improve++;
            if (no_improve >= 8) {
                double pad = 1.003 + 2.0 * pt.simp_dev + 0.5;
                grid.query(placed[i].world_box.minx, placed[i].world_box.maxx,
                           placed[i].world_box.miny, placed[i].world_box.maxy, pad, N, neighbors);
                for (int j2 : neighbors) {
                    if (j2 == i) continue;
                    Pt m;
                    const auto& op = placed[j2];
                    double p = placed_penetration(pt, cur_rt, placed[i].x, placed[i].y,
                                                  types[op.type_idx], get_tmpl(types, op), op.x, op.y, m, false);
                    if (p > 0.0) weights[pair_key(i, j2)] += 1.0;
                }
                weight_updates++;
                if (weight_updates % 30 == 0) {
                    for (auto& kv : weights) if (kv.second > 1.0) kv.second = std::max(1.0, kv.second * 0.92);
                }
                no_improve = 0;
            }
        }
    }
    return recompute_all() <= 1e-12;
}

static std::string read_file(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("Cannot open: " + path);
    std::ostringstream ss;
    ss << f.rdbuf();
    return ss.str();
}


struct SolveResult {
    int best_n = 0;
    int n_ub = 0;
    double set_area = 0.0;
    double best_xmax = 1e30;
    std::vector<PieceType> types;
    std::vector<Placed> best_sol;
};

inline SolveResult solve_from_json(
    const mjson::Value& in_json,
    double time_limit,
    size_t max_threads,
    std::chrono::steady_clock::time_point t_start
) {
    SolveResult res;
    double L = in_json.at("L").num;
    double W = in_json.at("W").num;

    double max_piece_w = 0.0;
    for (const auto& pv : in_json.at("pieces").arr) {
        PieceType pt;
        pt.type_idx = static_cast<int>(res.types.size());
        pt.id = pv.at("id").str;
        pt.quantity = static_cast<int>(std::llround(pv.at("quantity").num));
        if (pv.has("radius")) {
            pt.is_circle = true;
            pt.radius = pv.at("radius").num;
            pt.bound_radius = pt.radius;
            pt.area = PI * pt.radius * pt.radius;
            pt.perimeter = 2.0 * PI * pt.radius;
            pt.min_bbox_fill = PI / 4.0;
            pt.templates.push_back(make_template(pt, 0.0));
            max_piece_w = std::max(max_piece_w, 2.0 * pt.radius);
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
            auto simp = simplify_with_tol(pt.centered_vertices, 0.10, pt.simp_dev);
            pt.base_parts = convex_decompose(simp);

            auto [a0, barea] = min_bbox_angle_and_area(pt.centered_vertices);
            pt.min_bbox_fill = pt.area / std::max(1.0, barea);
            for (int k = 0; k < 24; ++k) {
                double a = std::fmod(a0 + k * (PI / 12.0), 2.0 * PI);
                if (a < 0) a += 2.0 * PI;
                auto tmpl = make_template(pt, a);
                max_piece_w = std::max(max_piece_w, tmpl.box.maxx - tmpl.box.minx);
                pt.templates.push_back(std::move(tmpl));
            }
            pt.mated = compute_mated_pair(pt);
        }
        res.set_area += pt.quantity * pt.area;
        res.types.push_back(std::move(pt));
    }

    auto& types = res.types;
    int n_ub = (res.set_area > 0.0) ? static_cast<int>(std::floor((L * W) / res.set_area)) : 0;
    res.n_ub = n_ub;
    double ideal_pitch_1 = (res.set_area > 0.0) ? (res.set_area / W) : L;

    std::vector<int> one_set_order;
    std::vector<int> type_order_area(types.size()), type_order_perim(types.size());
    std::iota(type_order_area.begin(), type_order_area.end(), 0);
    std::iota(type_order_perim.begin(), type_order_perim.end(), 0);
    std::sort(type_order_area.begin(), type_order_area.end(), [&](int a, int b) {
        return types[a].area > types[b].area;
    });
    std::sort(type_order_perim.begin(), type_order_perim.end(), [&](int a, int b) {
        return types[a].perimeter > types[b].perimeter;
    });
    for (int tid : type_order_area) {
        for (int q = 0; q < types[tid].quantity; ++q) one_set_order.push_back(tid);
    }

    int k_main = std::max(1, static_cast<int>(std::ceil((max_piece_w * 1.10) / std::max(1.0, ideal_pitch_1))));
    k_main = std::min(k_main, std::max(1, std::min(n_ub, 4)));

    struct WorkerConfig { int k_sets; bool use_mating; bool use_perim_order; uint64_t seed; };
    std::vector<WorkerConfig> configs;
    configs.push_back({k_main, true, false, 1001ULL});
    configs.push_back({k_main, false, false, 2002ULL});
    configs.push_back({k_main, true, true, 3003ULL});
    configs.push_back({std::min(n_ub, k_main + 1), true, false, 4004ULL});
    if (k_main > 1) configs.push_back({k_main - 1, true, false, 5005ULL});
    if (k_main + 2 <= n_ub && k_main + 2 <= 6) configs.push_back({k_main + 2, true, false, 6006ULL});

    size_t num_workers = std::min(configs.size(), std::max<size_t>(1, max_threads));
    std::mutex best_mtx;
    double stage1_limit = time_limit * 0.72;
    std::vector<std::thread> threads;
    for (size_t wi = 0; wi < num_workers; ++wi) {
        threads.emplace_back([&, wi]() {
            const auto& cfg = configs[wi];
            const auto& tord = cfg.use_perim_order ? type_order_perim : type_order_area;
            std::vector<Placed> sol;
            int got = periodic_cylinder_worker(types, tord, one_set_order, cfg.k_sets, cfg.use_mating,
                                               n_ub, L, W, max_piece_w, res.set_area, sol, stage1_limit, t_start, cfg.seed);
            double xm = 0.0;
            for (const auto& p : sol) xm = std::max(xm, p.world_box.maxx);
            std::lock_guard<std::mutex> lk(best_mtx);
            if (got > res.best_n || (got == res.best_n && got > 0 && xm < res.best_xmax)) {
                res.best_n = got;
                res.best_xmax = xm;
                res.best_sol = std::move(sol);
            }
        });
    }
    for (auto& th : threads) th.join();

    // Stage 2: Parallel Global GLS Compaction to push best_n + 1, best_n + 2, ...
    while (res.best_n < n_ub) {
        double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
        if (elapsed > time_limit * 0.90) break;

        int target_n = res.best_n + 1;
        std::vector<Placed> cand;
        double xmax = 0.0;
        if (!append_one_set_overflow(types, one_set_order, res.best_sol, L, W, cand, xmax,
                                     std::min(time_limit * 0.92, elapsed + 1.2), t_start)) {
            break;
        }
        if (xmax <= L + 1e-9) {
            res.best_n = target_n;
            res.best_xmax = xmax;
            res.best_sol = std::move(cand);
            continue;
        }
        if (xmax <= L * 1.18) {
            double now_el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
            double gls_deadline = std::min(time_limit * 0.95, now_el + std::max(1.5, (time_limit - now_el) * 0.80));
            std::atomic<bool> found_flag{false};
            std::vector<Placed> win_sol;
            std::mutex win_mtx;
            size_t g_threads = std::min<size_t>(std::max<size_t>(1, max_threads), 4);
            std::vector<std::thread> gts;
            for (size_t gi = 0; gi < g_threads; ++gi) {
                gts.emplace_back([&, gi]() {
                    std::vector<Placed> local = cand;
                    if (global_gls_compact(types, local, L, W, xmax, gls_deadline, t_start,
                                           90001ULL + gi * 7919ULL + target_n * 131ULL, found_flag)) {
                        if (!found_flag.exchange(true)) {
                            std::lock_guard<std::mutex> lk(win_mtx);
                            win_sol = std::move(local);
                        }
                    }
                });
            }
            for (auto& th : gts) th.join();
            if (found_flag.load()) {
                double wxm = 0.0;
                for (const auto& p : win_sol) wxm = std::max(wxm, p.world_box.maxx);
                res.best_n = target_n;
                res.best_xmax = wxm;
                res.best_sol = std::move(win_sol);
                continue;
            }
        }
        break;
    }
    return res;
}

struct ExtPlacement {
    int type_idx = 0;
    double x = 0.0;
    double y = 0.0;
    double theta = 0.0;
};

// Warm-Start Stage-2 Global GLS Compaction directly from an external valid solution (e.g., Exact-NFP!)
// Reuses res.types already built by solve_from_json to avoid rebuilding templates.
inline bool warm_start_push_more(
    SolveResult& res,
    const std::vector<ExtPlacement>& ext_sol,
    int ext_n,
    double ext_xmax,
    double L,
    double W,
    double time_limit,
    size_t max_threads,
    std::chrono::steady_clock::time_point t_start
) {
    if (res.types.empty() || ext_sol.empty() || ext_n <= 0 || ext_n >= res.n_ub) return false;
    auto& types = res.types;

    std::vector<int> type_order_area(types.size());
    std::iota(type_order_area.begin(), type_order_area.end(), 0);
    std::sort(type_order_area.begin(), type_order_area.end(), [&](int a, int b) {
        return types[a].area > types[b].area;
    });
    std::vector<int> one_set_order;
    for (int tid : type_order_area) {
        for (int q = 0; q < types[tid].quantity; ++q) one_set_order.push_back(tid);
    }

    // Convert external placements into gls_engine::Placed using exact angles
    std::vector<Placed> cur_sol;
    cur_sol.reserve(ext_sol.size());
    for (const auto& ep : ext_sol) {
        const auto& pt = types[ep.type_idx];
        Placed p;
        p.type_idx = ep.type_idx;
        p.x = ep.x;
        p.y = ep.y;
        p.theta = ep.theta;
        if (pt.is_circle) {
            p.tmpl_idx = 0;
            p.theta = 0.0;
        } else {
            int match_ti = -1;
            for (size_t ti = 0; ti < pt.templates.size(); ++ti) {
                double diff = std::abs(std::fmod(ep.theta - pt.templates[ti].theta + 3.0 * PI, 2.0 * PI) - PI);
                if (diff < 1e-6) { match_ti = static_cast<int>(ti); break; }
            }
            if (match_ti >= 0) {
                p.tmpl_idx = match_ti;
            } else {
                p.tmpl_idx = -1;
                p.custom_tmpl = make_template(pt, ep.theta);
            }
        }
        const auto& rt = get_tmpl(types, p);
        p.world_box = {rt.box.minx + p.x, rt.box.maxx + p.x,
                       rt.box.miny + p.y, rt.box.maxy + p.y};
        cur_sol.push_back(std::move(p));
    }

    int cur_n = ext_n;
    double cur_xmax = ext_xmax;
    bool improved = false;

    while (cur_n < res.n_ub) {
        double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
        if (elapsed > time_limit * 0.94) break;

        int target_n = cur_n + 1;
        // Build Cavity-Seeded n+1 layout directly inside [0, L] x [0, W] (minimum-overlap insertion!)
        // Works even for low-UB sets (UB=6..12) where append_one_set_overflow exceeds 1.32*L!
        auto build_cavity_seed = [&](uint64_t seed_val) -> std::vector<Placed> {
            std::mt19937_64 rng(seed_val);
            std::uniform_real_distribution<double> u01(0.0, 1.0);
            std::vector<Placed> seeded = cur_sol;
            // Gentle uniform X-squeeze (0.96) to distribute breathing room across [0, L]
            for (auto& p : seeded) {
                const auto& rt = get_tmpl(types, p);
                double nx = std::clamp(p.x * 0.96, BOUND_SAFE - rt.box.minx, L - BOUND_SAFE - rt.box.maxx);
                p.x = nx;
                p.world_box = {rt.box.minx + p.x, rt.box.maxx + p.x, rt.box.miny + p.y, rt.box.maxy + p.y};
            }
            for (int tid : one_set_order) {
                const auto& pt = types[tid];
                int nt = static_cast<int>(pt.templates.size());
                double best_pen = 1e30;
                double bx = L * 0.85, by = W * 0.5;
                int bti = 0;
                for (int s = 0; s < 20; ++s) {
                    int ti = pt.is_circle ? 0 : static_cast<int>(rng() % nt);
                    const auto& rt = pt.templates[ti];
                    double xmin = BOUND_SAFE - rt.box.minx;
                    double xmax_i = L - BOUND_SAFE - rt.box.maxx;
                    double ymin = BOUND_SAFE - rt.box.miny;
                    double ymax_i = W - BOUND_SAFE - rt.box.maxy;
                    if (xmax_i < xmin || ymax_i < ymin) continue;
                    // Bias half the samples toward the right half (where compaction frees cavities)
                    double fx = (s < 10) ? (0.45 + 0.55 * u01(rng)) : u01(rng);
                    double cx = xmin + fx * (xmax_i - xmin);
                    double cy = ymin + u01(rng) * (ymax_i - ymin);
                    double pen = 0.0;
                    double pad = 1.003 + 2.0 * pt.simp_dev + 0.5;
                    double cminx = rt.box.minx + cx - pad, cmaxx = rt.box.maxx + cx + pad;
                    double cminy = rt.box.miny + cy - pad, cmaxy = rt.box.maxy + cy + pad;
                    for (const auto& op : seeded) {
                        if (op.world_box.maxx < cminx || op.world_box.minx > cmaxx ||
                            op.world_box.maxy < cminy || op.world_box.miny > cmaxy) continue;
                        Pt dummy_mtv;
                        pen += placed_penetration(pt, rt, cx, cy, types[op.type_idx], get_tmpl(types, op), op.x, op.y, dummy_mtv, false);
                        if (pen >= best_pen) break;
                    }
                    if (pen < best_pen) {
                        best_pen = pen;
                        bx = cx; by = cy; bti = ti;
                        if (best_pen <= 1e-12) break;
                    }
                }
                const auto& rt = pt.templates[bti];
                Placed np;
                np.type_idx = tid;
                np.tmpl_idx = bti;
                np.theta = rt.theta;
                np.x = bx; np.y = by;
                np.world_box = {rt.box.minx + bx, rt.box.maxx + bx, rt.box.miny + by, rt.box.maxy + by};
                seeded.push_back(std::move(np));
            }
            return seeded;
        };

        std::vector<Placed> cand;
        double xmax = 0.0;
        bool has_overflow = append_one_set_overflow(types, one_set_order, cur_sol, L, W, cand, xmax,
                                                    std::min(time_limit * 0.95, elapsed + 0.7), t_start);
        if (has_overflow && xmax <= L + 1e-9) {
            cur_n = target_n;
            cur_xmax = xmax;
            cur_sol = std::move(cand);
            improved = true;
            continue;
        }

        // Prepare squeezed overflow layout if available
        std::vector<Placed> squeezed;
        if (has_overflow && xmax <= L * 1.45) {
            double scale_x = (L - 10.0) / std::max(L, xmax);
            squeezed = cand;
            for (auto& p : squeezed) {
                const auto& rt = get_tmpl(types, p);
                double nx = std::clamp(p.x * scale_x, BOUND_SAFE - rt.box.minx, L - BOUND_SAFE - rt.box.maxx);
                p.x = nx;
                p.world_box = {rt.box.minx + p.x, rt.box.maxx + p.x, rt.box.miny + p.y, rt.box.maxy + p.y};
            }
        }

        double now_el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
        double gls_deadline = std::min(time_limit * 0.98, now_el + std::max(0.8, (time_limit - now_el) * 0.88));
        std::atomic<bool> found_flag{false};
        std::vector<Placed> win_sol;
        std::mutex win_mtx;
        size_t g_threads = std::min<size_t>(std::max<size_t>(1, max_threads), 4);
        std::vector<std::thread> gts;
        for (size_t gi = 0; gi < g_threads; ++gi) {
            gts.emplace_back([&, gi]() {
                // Mix Cavity-Seeded n+1 (even threads or when overflow too wide) with Squeezed Overflow!
                std::vector<Placed> local = ((gi % 2 == 0) || squeezed.empty())
                    ? build_cavity_seed(99103ULL + gi * 13337ULL + target_n * 97ULL)
                    : squeezed;
                if (global_gls_compact(types, local, L, W, L, gls_deadline, t_start,
                                       77701ULL + gi * 7919ULL + target_n * 131ULL, found_flag)) {
                    if (!found_flag.exchange(true)) {
                        std::lock_guard<std::mutex> lk(win_mtx);
                        win_sol = std::move(local);
                    }
                }
            });
        }
        for (auto& th : gts) th.join();
        if (found_flag.load()) {
            double wxm = 0.0;
            for (const auto& p : win_sol) wxm = std::max(wxm, p.world_box.maxx);
            cur_n = target_n;
            cur_xmax = wxm;
            cur_sol = std::move(win_sol);
            improved = true;
            continue;
        }
        break;
    }

    if (improved) {
        res.best_n = cur_n;
        res.best_xmax = cur_xmax;
        res.best_sol = std::move(cur_sol);
    }
    return improved;
}

inline void write_solution_json(const std::string& path, const SolveResult& res) {
    std::vector<int> type_seen(res.types.size(), 0);
    std::ofstream out(path);
    out << std::fixed << std::setprecision(10);
    out << "{\"placements\": [\n";
    for (size_t i = 0; i < res.best_sol.size(); ++i) {
        const auto& pl = res.best_sol[i];
        const auto& pt = res.types[pl.type_idx];
        int sid = (type_seen[pl.type_idx] / pt.quantity) + 1;
        type_seen[pl.type_idx]++;
        if (i > 0) out << ",\n";
        out << "  {\"set_id\": " << sid << ", \"piece_id\": \"" << pt.id << "\", ";
        if (pt.is_circle) {
            out << "\"center\": [" << pl.x << ", " << pl.y << "]}";
        } else {
            double ca = std::cos(pl.theta), sa = std::sin(pl.theta);
            out << "\"vertices\": [";
            for (size_t k = 0; k < pt.centered_vertices.size(); ++k) {
                if (k > 0) out << ",";
                double vx = pl.x + ca * pt.centered_vertices[k].x - sa * pt.centered_vertices[k].y;
                double vy = pl.y + sa * pt.centered_vertices[k].x + ca * pt.centered_vertices[k].y;
                out << "[" << vx << "," << vy << "]";
            }
            out << "]}";
        }
    }
    out << "\n]}\n";
    out.close();
}

}  // namespace gls_engine

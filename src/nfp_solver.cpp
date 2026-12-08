#include "mini_json.hpp"

#include <algorithm>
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

static double min_bbox_angle(const std::vector<Pt>& pts) {
    auto hull = convex_hull(pts);
    if (hull.size() < 2) return 0.0;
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
    return best_ang;
}

// ============================================================================
// EXACT CONVEX MINKOWSKI SUM + OUTWARD OFFSET (ZERO EXTERNAL DEPENDENCIES!)
// ============================================================================

// Inflate a convex CCW polygon outward by radius r using an 8-gon Minkowski sum (exact & strictly enclosing!)
static ConvexPoly convex_minkowski_sum(const std::vector<Pt>& P, const std::vector<Pt>& Q) {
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

    ConvexPoly res;
    res.v.reserve(na + nb);
    size_t i = 0, j = 0;
    while (i < na || j < nb) {
        Pt cur = A[i] + B[j];
        if (res.v.empty() || dist2(res.v.back(), cur) > 1e-12) res.v.push_back(cur);
        Pt ea = A[i + 1] - A[i];
        Pt eb = B[j + 1] - B[j];
        double c = cross(ea, eb);
        if (i == na) { ++j; }
        else if (j == nb) { ++i; }
        else if (c > 1e-12) { ++i; }
        else if (c < -1e-12) { ++j; }
        else { ++i; ++j; }
    }
    if (res.v.size() > 1 && dist2(res.v.front(), res.v.back()) <= 1e-12) res.v.pop_back();
    res.finalize();
    return res;
}

static std::vector<Pt> make_regular_circumscribed_ngon(double r, int sides) {
    double rc = r / std::cos(PI / sides);
    std::vector<Pt> pts;
    pts.reserve(sides);
    for (int i = 0; i < sides; ++i) {
        double a = i * (2.0 * PI / sides);
        pts.push_back({rc * std::cos(a), rc * std::sin(a)});
    }
    return pts;
}

static inline Pt closest_pt_on_seg(const Pt& p, const Pt& a, const Pt& b) {
    Pt v = b - a;
    double l2 = dot(v, v);
    if (l2 <= 1e-24) return a;
    double t = std::clamp(dot(p - a, v) / l2, 0.0, 1.0);
    return a + v * t;
}

static bool convex_collides_shifted(
    const ConvexPoly& A, double ax, double ay,
    const ConvexPoly& B, double bx, double by,
    double g
) {
    if (!A.box.overlaps_shifted(ax, ay, B.box, bx, by, g)) return false;
    double dx = ax - bx, dy = ay - by;
    double max_sep = -1e30;

    for (size_t i = 0; i < A.normals.size(); ++i) {
        const Pt& n = A.normals[i];
        if (n.x == 0.0 && n.y == 0.0) continue;
        double shift = dx * n.x + dy * n.y;
        double amin = A.n_min[i] + shift, amax = A.n_max[i] + shift;
        double bmin = 1e30, bmax = -1e30;
        for (const auto& v : B.v) {
            double d = dot(v, n);
            if (d < bmin) bmin = d;
            if (d > bmax) bmax = d;
        }
        double s1 = amin - bmax, s2 = bmin - amax;
        if (s1 >= g || s2 >= g) return false;
        max_sep = std::max(max_sep, std::max(s1, s2));
    }
    for (size_t i = 0; i < B.normals.size(); ++i) {
        const Pt& n = B.normals[i];
        if (n.x == 0.0 && n.y == 0.0) continue;
        double shift = dx * n.x + dy * n.y;
        double bmin = B.n_min[i], bmax = B.n_max[i];
        double amin = 1e30, amax = -1e30;
        for (const auto& v : A.v) {
            double d = dot(v, n) + shift;
            if (d < amin) amin = d;
            if (d > amax) amax = d;
        }
        double s1 = amin - bmax, s2 = bmin - amax;
        if (s1 >= g || s2 >= g) return false;
        max_sep = std::max(max_sep, std::max(s1, s2));
    }
    if (max_sep <= 0.0) return true;

    double g2 = g * g;
    size_t na = A.v.size(), nb = B.v.size();
    for (size_t i = 0; i < na; ++i) {
        Pt pa = {A.v[i].x + dx, A.v[i].y + dy};
        for (size_t j = 0; j < nb; ++j) {
            Pt q = closest_pt_on_seg(pa, B.v[j], B.v[(j + 1) % nb]);
            if (dist2(pa, q) < g2) return true;
        }
    }
    for (size_t j = 0; j < nb; ++j) {
        Pt pb = {B.v[j].x - dx, B.v[j].y - dy};
        for (size_t i = 0; i < na; ++i) {
            Pt q = closest_pt_on_seg(pb, A.v[i], A.v[(i + 1) % na]);
            if (dist2(pb, q) < g2) return true;
        }
    }
    return false;
}

static bool circle_convex_collides_shifted(double cx, double cy, double r, const ConvexPoly& P, double px, double py, double g) {
    double req = r + g;
    double lx = cx - px, ly = cy - py;
    if (lx + req < P.box.minx || lx - req > P.box.maxx ||
        ly + req < P.box.miny || ly - req > P.box.maxy) return false;
    Pt c{lx, ly};
    bool inside = true;
    size_t n = P.v.size();
    for (size_t i = 0; i < n; ++i) {
        if (dot(c - P.v[i], P.normals[i]) > 0.0) { inside = false; break; }
    }
    if (inside) return true;
    double req2 = req * req;
    for (size_t i = 0; i < n; ++i) {
        Pt q = closest_pt_on_seg(c, P.v[i], P.v[(i + 1) % n]);
        if (dist2(c, q) < req2) return true;
    }
    return false;
}

struct RotatedTemplate {
    double theta = 0.0;
    double ca = 1.0, sa = 0.0;
    AABB box;
    AABB part_box;
    std::vector<ConvexPoly> parts;
    std::vector<std::vector<Pt>> neg_parts;  // reflected parts (-P) for fast Minkowski NFP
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
    std::vector<Pt> orig_vertices;
    Pt mean_center{0, 0};
    std::vector<Pt> centered_vertices;
    std::vector<ConvexPoly> base_parts;
    std::vector<RotatedTemplate> templates;
};

static RotatedTemplate make_template(const PieceType& pt, double theta) {
    RotatedTemplate rt;
    rt.theta = theta;
    rt.ca = std::cos(theta);
    rt.sa = std::sin(theta);
    if (pt.is_circle) {
        rt.box = {-pt.radius, pt.radius, -pt.radius, pt.radius};
        rt.part_box = rt.box;
        ConvexPoly cp;
        cp.v = make_regular_circumscribed_ngon(pt.radius, 12);
        cp.finalize();
        rt.parts.push_back(cp);
        std::vector<Pt> neg;
        for (const auto& p : cp.v) neg.push_back({-p.x, -p.y});
        rt.neg_parts.push_back(std::move(neg));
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
    rt.neg_parts.resize(pt.base_parts.size());
    for (size_t k = 0; k < pt.base_parts.size(); ++k) {
        rt.parts[k].v.resize(pt.base_parts[k].v.size());
        rt.neg_parts[k].resize(pt.base_parts[k].v.size());
        for (size_t i = 0; i < pt.base_parts[k].v.size(); ++i) {
            Pt r = rotate_pt(pt.base_parts[k].v[i], rt.ca, rt.sa);
            rt.parts[k].v[i] = r;
            rt.neg_parts[k][i] = {-r.x, -r.y};
        }
        rt.parts[k].finalize();
        rt.part_box.minx = std::min(rt.part_box.minx, rt.parts[k].box.minx);
        rt.part_box.maxx = std::max(rt.part_box.maxx, rt.parts[k].box.maxx);
        rt.part_box.miny = std::min(rt.part_box.miny, rt.parts[k].box.miny);
        rt.part_box.maxy = std::max(rt.part_box.maxy, rt.parts[k].box.maxy);
    }
    return rt;
}

static bool pieces_collide(
    const PieceType& ta, const RotatedTemplate& rta, double ax, double ay,
    const PieceType& tb, const RotatedTemplate& rtb, double bx, double by
) {
    double g = 1.002 + ta.simp_dev + tb.simp_dev;
    double dx = ax - bx, dy = ay - by;
    double br = ta.bound_radius + tb.bound_radius + g;
    if (dx * dx + dy * dy >= br * br) return false;
    if (!rta.part_box.overlaps_shifted(ax, ay, rtb.part_box, bx, by, g)) return false;

    if (ta.is_circle && tb.is_circle) {
        double req = ta.radius + tb.radius + g;
        return dx * dx + dy * dy < req * req;
    }
    if (ta.is_circle) {
        for (const auto& bp : rtb.parts)
            if (circle_convex_collides_shifted(ax, ay, ta.radius, bp, bx, by, g)) return true;
        return false;
    }
    if (tb.is_circle) {
        for (const auto& ap : rta.parts)
            if (circle_convex_collides_shifted(bx, by, tb.radius, ap, ax, ay, g)) return true;
        return false;
    }
    for (const auto& ap : rta.parts) {
        for (const auto& bp : rtb.parts) {
            if (convex_collides_shifted(ap, ax, ay, bp, bx, by, g)) return true;
        }
    }
    return false;
}

// Cached Exact NFP between stationary (typeA, angA) and orbiting (typeB, angB)
struct NFPData {
    AABB box;
    std::vector<ConvexPoly> parts;  // union of convex Minkowski sums (already inflated by g_nfp!)
};

class NFPCache {
    const std::vector<PieceType>& types;
    std::unordered_map<uint64_t, NFPData> cache;
    std::mutex mtx;

    static uint64_t make_key(int ta, int aa, int tb, int ab) {
        return (static_cast<uint64_t>(ta) << 24) | (static_cast<uint64_t>(aa) << 16) |
               (static_cast<uint64_t>(tb) << 8) | static_cast<uint64_t>(ab);
    }

public:
    explicit NFPCache(const std::vector<PieceType>& t) : types(t) {}

    const NFPData& get(int ta, int aa, int tb, int ab) {
        uint64_t k = make_key(ta, aa, tb, ab);
        {
            std::lock_guard<std::mutex> lk(mtx);
            auto it = cache.find(k);
            if (it != cache.end()) return it->second;
        }
        // Compute outside lock
        NFPData data;
        data.box = {1e30, -1e30, 1e30, -1e30};
        const auto& rta = types[ta].templates[aa];
        const auto& rtb = types[tb].templates[ab];
        double g_nfp = 1.005 + types[ta].simp_dev + types[tb].simp_dev;
        auto pad_hex = make_regular_circumscribed_ngon(g_nfp, 4);

        for (const auto& pa : rta.parts) {
            ConvexPoly pa_inf = convex_minkowski_sum(pa.v, pad_hex);
            for (const auto& neg_b : rtb.neg_parts) {
                ConvexPoly m = convex_minkowski_sum(pa_inf.v, neg_b);
                data.box.minx = std::min(data.box.minx, m.box.minx);
                data.box.maxx = std::max(data.box.maxx, m.box.maxx);
                data.box.miny = std::min(data.box.miny, m.box.miny);
                data.box.maxy = std::max(data.box.maxy, m.box.maxy);
                data.parts.push_back(std::move(m));
            }
        }

        std::lock_guard<std::mutex> lk(mtx);
        auto [it, inserted] = cache.emplace(k, std::move(data));
        return it->second;
    }
};

struct Placed {
    int type_idx = 0;
    int tmpl_idx = 0;
    double x = 0.0, y = 0.0;
    AABB world_box;
};

struct SpatialGrid {
    double cell = 150.0;
    int nx = 0, ny = 0;
    std::vector<std::vector<int>> cells;
    std::vector<int> stamp;
    int cur_stamp = 1;

    void init(double L_max, double W, double cell_sz = 150.0) {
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

static inline bool seg_seg_intersect_pt(const Pt& a, const Pt& b, const Pt& c, const Pt& d, Pt& out) {
    Pt r = b - a, s = d - c;
    double rxs = cross(r, s);
    if (std::abs(rxs) < 1e-12) return false;
    Pt qp = c - a;
    double t = cross(qp, s) / rxs;
    double u = cross(qp, r) / rxs;
    if (t >= -1e-9 && t <= 1.0 + 1e-9 && u >= -1e-9 && u <= 1.0 + 1e-9) {
        out = {a.x + t * r.x, a.y + t * r.y};
        return true;
    }
    return false;
}

// ============================================================================
// EXACT NFP VERTEX PLACEMENT ENGINE (Zero Grid Error, Exact Contact Points!)
// ============================================================================
// score_mode: 0 = pure BLF (min x_max, tie y_min), 1 = BLF-top (min x_max, tie y_max), 2 = min(x_max + 0.05*y)
static bool place_one_exact_nfp(
    const std::vector<PieceType>& types,
    NFPCache& nfp_cache,
    int tid,
    double L,
    double W,
    const std::vector<Placed>& placed,
    SpatialGrid& grid,
    std::vector<int>& neighbors,
    Placed& out_p,
    int score_mode,
    double time_limit_sec,
    std::chrono::steady_clock::time_point t_start
) {
    const PieceType& pt = types[tid];
    bool found = false;
    double best_score = 1e30;
    double best_xmax_bound = L + 1.0;
    int best_ti = 0;
    double best_x = 0.0, best_y = 0.0;

    auto collides_at = [&](const RotatedTemplate& rt, double cx, double cy) -> bool {
        double pad = 1.003 + 2.0 * pt.simp_dev + 0.5;
        grid.query(rt.box.minx + cx, rt.box.maxx + cx,
                   rt.box.miny + cy, rt.box.maxy + cy, pad,
                   static_cast<int>(placed.size()), neighbors);
        for (int id : neighbors) {
            const auto& op = placed[id];
            if (pieces_collide(pt, rt, cx, cy, types[op.type_idx], types[op.type_idx].templates[op.tmpl_idx], op.x, op.y))
                return true;
        }
        return false;
    };

    auto eval_cand = [&](int ti, const RotatedTemplate& rt, double cx, double cy,
                         double xmin, double xmax_allow, double ymin, double ymax) {
        if (cx < xmin - 1e-6 || cx > xmax_allow + 1e-6 || cy < ymin - 1e-6 || cy > ymax + 1e-6) return;
        cx = std::clamp(cx, xmin, xmax_allow);
        cy = std::clamp(cy, ymin, ymax);
        double right_edge = cx + rt.box.maxx;
        double score = right_edge;
        if (score_mode == 0) score += 0.001 * (cy + rt.box.miny);
        else if (score_mode == 1) score += 0.001 * (W - (cy + rt.box.maxy));
        else score += 0.03 * (cy + rt.box.miny);
        if (score >= best_score - 1e-6) return;
        if (!collides_at(rt, cx, cy)) {
            best_score = score;
            best_xmax_bound = (score_mode == 2) ? (best_score + 0.0) : (best_score + 2.0);
            best_ti = ti;
            best_x = cx;
            best_y = cy;
            found = true;
        }
    };

    // Pre-sort placed indices by world_box.minx so we can prune right-side pieces early!
    std::vector<int> p_idx(placed.size());
    std::iota(p_idx.begin(), p_idx.end(), 0);
    std::sort(p_idx.begin(), p_idx.end(), [&](int a, int b) {
        return placed[a].world_box.minx < placed[b].world_box.minx;
    });

    for (int ti = 0; ti < static_cast<int>(pt.templates.size()); ++ti) {
        const auto& rt = pt.templates[ti];
        double pw = rt.box.maxx - rt.box.minx;
        double ph = rt.box.maxy - rt.box.miny;
        if (ph > W - 2.0 * BOUND_SAFE || pw > L - 2.0 * BOUND_SAFE) continue;

        double xmin = BOUND_SAFE - rt.box.minx;
        double xmax_allow = L - BOUND_SAFE - rt.box.maxx;
        double ymin = BOUND_SAFE - rt.box.miny;
        double ymax = W - BOUND_SAFE - rt.box.maxy;

        // 1) IFP corners (bottom-left and top-left)
        eval_cand(ti, rt, xmin, ymin, xmin, xmax_allow, ymin, ymax);
        eval_cand(ti, rt, xmin, ymax, xmin, xmax_allow, ymin, ymax);
        if (found && best_x <= xmin + 1e-4 && score_mode == 0 && best_y <= ymin + 1e-4) continue;

        // Collect shifted NFP references for pieces that could beat best_xmax_bound
        struct ShiftedNFP {
            int pid;
            double ox, oy;
            const NFPData* nfp;
            AABB wbox;
        };
        std::vector<ShiftedNFP> active_nfps;
        active_nfps.reserve(placed.size());

        for (int pid : p_idx) {
            const auto& op = placed[pid];
            if (found && op.world_box.minx - pw - 5.0 > best_xmax_bound) break;
            const NFPData& nfp = nfp_cache.get(op.type_idx, op.tmpl_idx, tid, ti);
            AABB wb{nfp.box.minx + op.x, nfp.box.maxx + op.x, nfp.box.miny + op.y, nfp.box.maxy + op.y};
            if (wb.minx > xmax_allow + 1.0 || wb.maxx < xmin - 1.0 || wb.miny > ymax + 1.0 || wb.maxy < ymin - 1.0) continue;
            if (found && wb.minx + rt.box.maxx > best_xmax_bound) continue;
            active_nfps.push_back({pid, op.x, op.y, &nfp, wb});
        }

        // 2) All NFP vertices & NFP-Wall intersections (bottom/top/left walls)
        for (const auto& sn : active_nfps) {
            if (found && sn.wbox.minx + rt.box.maxx > best_xmax_bound) continue;
            for (const auto& cp : sn.nfp->parts) {
                double c_minx = cp.box.minx + sn.ox;
                if (found && c_minx + rt.box.maxx > best_xmax_bound) continue;
                size_t nv = cp.v.size();
                for (size_t k = 0; k < nv; ++k) {
                    Pt p1 = {cp.v[k].x + sn.ox, cp.v[k].y + sn.oy};
                    eval_cand(ti, rt, p1.x, p1.y, xmin, xmax_allow, ymin, ymax);

                    Pt p2 = {cp.v[(k + 1) % nv].x + sn.ox, cp.v[(k + 1) % nv].y + sn.oy};
                    // Intersect edge (p1, p2) with horizontal walls y = ymin and y = ymax
                    double dy = p2.y - p1.y;
                    if (std::abs(dy) > 1e-12) {
                        for (double yw : {ymin, ymax}) {
                            if ((p1.y <= yw && p2.y >= yw) || (p2.y <= yw && p1.y >= yw)) {
                                double t = (yw - p1.y) / dy;
                                eval_cand(ti, rt, p1.x + t * (p2.x - p1.x), yw, xmin, xmax_allow, ymin, ymax);
                            }
                        }
                    }
                    // Intersect edge (p1, p2) with left wall x = xmin
                    double dx = p2.x - p1.x;
                    if (std::abs(dx) > 1e-12 && ((p1.x <= xmin && p2.x >= xmin) || (p2.x <= xmin && p1.x >= xmin))) {
                        double t = (xmin - p1.x) / dx;
                        eval_cand(ti, rt, xmin, p1.y + t * (p2.y - p1.y), xmin, xmax_allow, ymin, ymax);
                    }
                }
            }
        }

        // 3) Pairwise NFP-NFP edge intersections (exact 2-piece simultaneous contact!)
        // Sort active_nfps by wbox.minx so we can break as soon as sa.wbox.minx > best_xmax_bound!
        std::sort(active_nfps.begin(), active_nfps.end(), [](const ShiftedNFP& a, const ShiftedNFP& b) {
            return a.wbox.minx < b.wbox.minx;
        });
        for (size_t i = 0; i < active_nfps.size(); ++i) {
            if ((i & 7) == 0) {
                double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
                if (el > time_limit_sec) return false;
            }
            const auto& sa = active_nfps[i];
            if (found && sa.wbox.minx + rt.box.maxx > best_xmax_bound) break;
            for (size_t j = i + 1; j < active_nfps.size(); ++j) {
                const auto& sb = active_nfps[j];
                if (sb.wbox.minx > sa.wbox.maxx) break;  // sorted by minx -> no more overlaps with sa!
                if (sa.wbox.maxy < sb.wbox.miny || sb.wbox.maxy < sa.wbox.miny) continue;
                double inter_minx = std::max(sa.wbox.minx, sb.wbox.minx);
                if (found && inter_minx + rt.box.maxx > best_xmax_bound) continue;

                for (const auto& ca : sa.nfp->parts) {
                    AABB ba{ca.box.minx + sa.ox, ca.box.maxx + sa.ox, ca.box.miny + sa.oy, ca.box.maxy + sa.oy};
                    if (ba.maxx < sb.wbox.minx || sb.wbox.maxx < ba.minx ||
                        ba.maxy < sb.wbox.miny || sb.wbox.maxy < ba.miny) continue;
                    for (const auto& cb : sb.nfp->parts) {
                        AABB bb{cb.box.minx + sb.ox, cb.box.maxx + sb.ox, cb.box.miny + sb.oy, cb.box.maxy + sb.oy};
                        if (ba.maxx < bb.minx || bb.maxx < ba.minx ||
                            ba.maxy < bb.miny || bb.maxy < ba.miny) continue;
                        if (found && std::max(ba.minx, bb.minx) + rt.box.maxx > best_xmax_bound) continue;

                        size_t na = ca.v.size(), nb = cb.v.size();
                        for (size_t ea = 0; ea < na; ++ea) {
                            Pt a1 = {ca.v[ea].x + sa.ox, ca.v[ea].y + sa.oy};
                            Pt a2 = {ca.v[(ea + 1) % na].x + sa.ox, ca.v[(ea + 1) % na].y + sa.oy};
                            double ax0 = std::min(a1.x, a2.x), ax1 = std::max(a1.x, a2.x);
                            double ay0 = std::min(a1.y, a2.y), ay1 = std::max(a1.y, a2.y);
                            if (ax1 < bb.minx || ax0 > bb.maxx || ay1 < bb.miny || ay0 > bb.maxy) continue;
                            if (found && ax0 + rt.box.maxx > best_xmax_bound) continue;

                            for (size_t eb = 0; eb < nb; ++eb) {
                                Pt b1 = {cb.v[eb].x + sb.ox, cb.v[eb].y + sb.oy};
                                Pt b2 = {cb.v[(eb + 1) % nb].x + sb.ox, cb.v[(eb + 1) % nb].y + sb.oy};
                                if (ax1 < std::min(b1.x, b2.x) || ax0 > std::max(b1.x, b2.x) ||
                                    ay1 < std::min(b1.y, b2.y) || ay0 > std::max(b1.y, b2.y)) continue;
                                Pt ip;
                                if (seg_seg_intersect_pt(a1, a2, b1, b2, ip)) {
                                    eval_cand(ti, rt, ip.x, ip.y, xmin, xmax_allow, ymin, ymax);
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    if (!found) return false;
    const auto& rt = pt.templates[best_ti];
    out_p.type_idx = tid;
    out_p.tmpl_idx = best_ti;
    out_p.x = best_x;
    out_p.y = best_y;
    out_p.world_box = {rt.box.minx + best_x, rt.box.maxx + best_x,
                       rt.box.miny + best_y, rt.box.maxy + best_y};
    return true;
}

// Run full-sheet Exact NFP-BLF for a fixed target_n with given type ordering & score mode
static bool run_nfp_target_n(
    const std::vector<PieceType>& types,
    NFPCache& nfp_cache,
    const std::vector<int>& type_order,
    int target_n,
    bool interleaved,
    int score_mode,
    double L,
    double W,
    std::vector<Placed>& out_sol,
    double& out_xmax,
    double time_limit_sec,
    std::chrono::steady_clock::time_point t_start
) {
    out_sol.clear();
    SpatialGrid grid;
    grid.init(L + 200.0, W, 150.0);
    std::vector<int> neighbors;
    neighbors.reserve(64);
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
        if ((idx & 3) == 0) {
            double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
            if (elapsed > time_limit_sec) return false;
        }
        Placed p;
        if (!place_one_exact_nfp(types, nfp_cache, seq[idx], L, W, out_sol, grid, neighbors, p, score_mode, time_limit_sec, t_start)) {
            return false;
        }
        out_xmax = std::max(out_xmax, p.world_box.maxx);
        int id = static_cast<int>(out_sol.size());
        grid.insert(id, p.world_box);
        out_sol.push_back(std::move(p));
    }
    return true;
}

// Fast incremental set-by-set Exact NFP-BLF (guarantees immediate strong valid baseline!)
static int run_nfp_incremental(
    const std::vector<PieceType>& types,
    NFPCache& nfp_cache,
    const std::vector<int>& type_order,
    int n_ub,
    int score_mode,
    double L,
    double W,
    std::vector<Placed>& out_sol,
    double time_limit_sec,
    std::chrono::steady_clock::time_point t_start
) {
    out_sol.clear();
    SpatialGrid grid;
    grid.init(L + 200.0, W, 150.0);
    std::vector<int> neighbors;
    neighbors.reserve(64);

    int sets_done = 0;
    for (int s = 0; s < n_ub; ++s) {
        size_t snap = out_sol.size();
        bool ok = true;
        for (int tid : type_order) {
            for (int q = 0; q < types[tid].quantity; ++q) {
                double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
                if (elapsed > time_limit_sec) { ok = false; break; }
                Placed p;
                if (!place_one_exact_nfp(types, nfp_cache, tid, L, W, out_sol, grid, neighbors, p, score_mode, time_limit_sec, t_start)) {
                    ok = false;
                    break;
                }
                int id = static_cast<int>(out_sol.size());
                grid.insert(id, p.world_box);
                out_sol.push_back(std::move(p));
            }
            if (!ok) break;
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

static std::string read_file(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("Cannot open: " + path);
    std::ostringstream ss;
    ss << f.rdbuf();
    return ss.str();
}

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "Usage: nfp_solver <input.json> <output.json> [time_limit_sec=15.0]\n";
        return 2;
    }
    double time_limit = (argc >= 4) ? std::stod(argv[3]) : 15.0;
    auto t_start = std::chrono::steady_clock::now();

    try {
        auto in_json = mjson::parse(read_file(argv[1]));
        double L = in_json.at("L").num;
        double W = in_json.at("W").num;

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

                // Use convex hull directly if piece is >94% convex (1 part instead of 4+ -> 16x faster NFP!)
                auto hull = convex_hull(pt.centered_vertices);
                double hull_area = poly_area(hull);
                if (hull_area > 0 && pt.area / hull_area >= 0.94) {
                    auto simp = simplify_with_tol(hull, 0.35, pt.simp_dev);
                    pt.base_parts = convex_decompose(simp);
                } else {
                    auto simp = simplify_with_tol(pt.centered_vertices, 0.35, pt.simp_dev);
                    pt.base_parts = convex_decompose(simp);
                }

                // 4 principal orientations aligned to min-bbox: 0, 90, 180, 270 deg
                double a0 = min_bbox_angle(pt.centered_vertices);
                for (int k = 0; k < 4; ++k) {
                    double a = std::fmod(a0 + k * (PI * 0.5), 2.0 * PI);
                    if (a < 0) a += 2.0 * PI;
                    pt.templates.push_back(make_template(pt, a));
                }
            }
            set_area += pt.quantity * pt.area;
            types.push_back(std::move(pt));
        }

        int n_ub = (set_area > 0.0) ? static_cast<int>(std::floor((L * W) / set_area)) : 0;

        std::vector<int> ord_area(types.size()), ord_perim(types.size()), ord_maxdim(types.size());
        std::iota(ord_area.begin(), ord_area.end(), 0);
        std::iota(ord_perim.begin(), ord_perim.end(), 0);
        std::iota(ord_maxdim.begin(), ord_maxdim.end(), 0);
        std::sort(ord_area.begin(), ord_area.end(), [&](int a, int b) { return types[a].area > types[b].area; });
        std::sort(ord_perim.begin(), ord_perim.end(), [&](int a, int b) { return types[a].perimeter > types[b].perimeter; });
        std::sort(ord_maxdim.begin(), ord_maxdim.end(), [&](int a, int b) { return types[a].bound_radius > types[b].bound_radius; });

        NFPCache nfp_cache(types);
        int best_n = 0;
        double best_xmax = 1e30;
        std::vector<Placed> best_sol;
        std::mutex best_mtx;

        // Multi-threaded Exact NFP portfolio:
        // Thread 0: Incremental Set-by-Set (Area desc, BLF-bottom)
        // Thread 1: Incremental Set-by-Set (Perim desc, BLF-bottom)
        // Thread 2..5: Interleaved Binary/Upward Search on target_n with diverse orderings & score modes!
        unsigned int hw = std::max(1u, std::thread::hardware_concurrency());
        size_t n_threads = std::min(static_cast<size_t>(hw), static_cast<size_t>(6));

        auto update_best = [&](int got_n, double xm, std::vector<Placed>&& sol) {
            std::lock_guard<std::mutex> lk(best_mtx);
            if (got_n > best_n || (got_n == best_n && got_n > 0 && xm < best_xmax)) {
                best_n = got_n;
                best_xmax = xm;
                best_sol = std::move(sol);
            }
        };

        std::vector<std::thread> threads;
        for (size_t wi = 0; wi < n_threads; ++wi) {
            threads.emplace_back([&, wi]() {
                if (wi == 0) {
                    std::vector<Placed> sol;
                    int got = run_nfp_incremental(types, nfp_cache, ord_area, n_ub, 0, L, W, sol, time_limit * 0.92, t_start);
                    double xm = 0.0;
                    for (const auto& p : sol) xm = std::max(xm, p.world_box.maxx);
                    update_best(got, xm, std::move(sol));
                } else {
                    const auto& ord = (wi == 1) ? ord_area : ((wi == 2) ? ord_perim : ((wi == 3) ? ord_maxdim : ord_area));
                    int smode = (wi == 1) ? 0 : ((wi == 2) ? 0 : ((wi == 3) ? 1 : 2));
                    // Binary search target_n with Interleaved Exact NFP-BLF!
                    int lo = std::max(1, static_cast<int>(n_ub * 0.65));
                    int hi = n_ub;
                    std::mt19937_64 rng(777ULL + wi * 1337ULL);
                    std::vector<int> cur_ord = ord;
                    if (wi >= 4) {
                        // Perturbed ordering: keep top 2 largest, shuffle mid pieces
                        if (cur_ord.size() > 3) std::shuffle(cur_ord.begin() + 1, cur_ord.end(), rng);
                    }
                    while (lo <= hi) {
                        double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
                        if (elapsed > time_limit * 0.94) break;
                        int mid = lo + (hi - lo) / 2;
                        {
                            std::lock_guard<std::mutex> lk(best_mtx);
                            if (mid <= best_n) { lo = best_n + 1; continue; }
                        }
                        std::vector<Placed> sol;
                        double xm = 0.0;
                        if (run_nfp_target_n(types, nfp_cache, cur_ord, mid, true, smode, L, W, sol, xm, time_limit * 0.95, t_start)) {
                            update_best(mid, xm, std::move(sol));
                            lo = mid + 1;
                        } else {
                            hi = mid - 1;
                        }
                    }
                    // If time remains, try randomized orderings at best_n + 1!
                    while (true) {
                        double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
                        if (elapsed > time_limit * 0.92) break;
                        int target = 0;
                        {
                            std::lock_guard<std::mutex> lk(best_mtx);
                            target = best_n + 1;
                        }
                        if (target > n_ub) break;
                        std::vector<int> r_ord = ord_area;
                        if (r_ord.size() > 2) {
                            size_t a = rng() % r_ord.size();
                            size_t b = rng() % r_ord.size();
                            std::swap(r_ord[a], r_ord[b]);
                        }
                        std::vector<Placed> sol;
                        double xm = 0.0;
                        if (run_nfp_target_n(types, nfp_cache, r_ord, target, true, static_cast<int>(rng() % 3), L, W, sol, xm, time_limit * 0.95, t_start)) {
                            update_best(target, xm, std::move(sol));
                        }
                    }
                }
            });
        }
        for (auto& th : threads) th.join();

        // Output JSON with >= 10 decimal digits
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

        double total_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
        double util = (best_n * set_area) / (L * W);
        std::cerr << "NFP Solved n=" << best_n << " / ub=" << n_ub
                  << " | util=" << std::fixed << std::setprecision(2) << (util * 100.0) << "%"
                  << " | time=" << std::setprecision(3) << total_sec << "s\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "NFP Solver error: " << e.what() << "\n";
        return 1;
    }
}

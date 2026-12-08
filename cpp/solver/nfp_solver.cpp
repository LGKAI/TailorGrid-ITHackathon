#include "../common/mini_json.hpp"
#include "clipper2/clipper.h"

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

using namespace Clipper2Lib;

constexpr double SCALE = 1000.0;        // 1 integer unit = 0.001 mm (1 micron)
constexpr double INV_SCALE = 1.0 / SCALE;
constexpr double BOUND_SAFE = 0.003;    // 3 microns inside [0, L] x [0, W]
constexpr double GAP_NFP = 1.038;       // tight safe kerf >= 1.005 mm after SimplifyPaths(0.025mm)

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
    std::vector<Pt> orig_vertices;
    Pt mean_center{0, 0};
    std::vector<Pt> centered_vertices;
    std::vector<std::vector<Pt>> base_parts;
    std::vector<RotatedTemplate> templates;  // 8 orientations: 0, 45, 90, 135, 180, 225, 270, 315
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
    const std::vector<PieceType>& types;
    std::unordered_map<uint64_t, UnifiedNFP> cache;
    std::mutex mtx;

    static uint64_t make_key(int ta, int aa, int tb, int ab) {
        return (static_cast<uint64_t>(ta) << 24) | (static_cast<uint64_t>(aa) << 16) |
               (static_cast<uint64_t>(tb) << 8) | static_cast<uint64_t>(ab);
    }

public:
    explicit ClipperNFPCache(const std::vector<PieceType>& t) : types(t) {}

    const UnifiedNFP& get(int ta, int aa, int tb, int ab) {
        uint64_t k = make_key(ta, aa, tb, ab);
        {
            std::lock_guard<std::mutex> lk(mtx);
            auto it = cache.find(k);
            if (it != cache.end()) return it->second;
        }
        const auto& rta = types[ta].templates[aa];
        const auto& rtb = types[tb].templates[ab];
        // Tight exact NFP gap: 1.038 + exact Hausdorff dev of both pieces
        double g_nfp = GAP_NFP + types[ta].simp_dev + types[tb].simp_dev;
        auto pad_oct = make_circumscribed_ngon(g_nfp, 8);

        Paths64 raw_sums;
        raw_sums.reserve(rta.parts.size() * rtb.neg_parts.size());
        for (const auto& pa : rta.parts) {
            auto pa_inf = convex_minkowski_sum(pa, pad_oct);
            for (const auto& neg_b : rtb.neg_parts) {
                auto m = convex_minkowski_sum(pa_inf, neg_b);
                raw_sums.push_back(to_path64(m));
            }
        }

        Paths64 unified = Union(raw_sums, FillRule::NonZero);
        unified = SimplifyPaths(unified, 0.05 * SCALE);
        UnifiedNFP out;
        out.bounds = GetBounds(unified);
        out.paths = std::move(unified);

        std::lock_guard<std::mutex> lk(mtx);
        auto [it, _] = cache.emplace(k, std::move(out));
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
    bool use_8_angles,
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

    int nt = static_cast<int>(pt.templates.size());
    int ti_step = (use_8_angles || nt < 8) ? 1 : 2;  // stride 2 = {0, 90, 180, 270}, stride 1 = all 8 (45 deg)

    for (int ti = 0; ti < nt; ti += ti_step) {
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
    bool use_8_angles,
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
        if (!place_one_clipper_nfp(types, nfp_cache, seq[idx], L, W, out_xmax, out_sol, p, score_mode, use_8_angles, 0.0, time_limit_sec, t_start)) {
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
    bool use_8_angles,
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
    if (!run_clipper_target_n(types, nfp_cache, type_order, k_sets, interleaved, score_mode, use_8_angles,
                              L, W, block, block_xmax, time_limit_sec * 0.72, t_start)) {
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
    int64_t pitch_i = hi + static_cast<int64_t>(0.04 * SCALE);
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
                if (!place_one_clipper_nfp(types, nfp_cache, tid, L, W, cur_xmax, out_sol, p, score_mode, use_8_angles, tail_x, time_limit_sec, t_start)) {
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

                if (hull_area > 0 && pt.area / hull_area >= 0.94) {
                    auto simp = simplify_with_tol(hull, simp_tol, pt.simp_dev);
                    pt.base_parts = convex_decompose(simp);
                } else {
                    auto simp = simplify_with_tol(pt.centered_vertices, simp_tol, pt.simp_dev);
                    pt.base_parts = convex_decompose(simp);
                }

                // 8 orientations aligned to min-bbox (0, 45, 90, 135, 180, 225, 270, 315 deg)
                for (int k = 0; k < 8; ++k) {
                    double a = std::fmod(mb.angle + k * (PI * 0.25), 2.0 * PI);
                    if (a < 0) a += 2.0 * PI;
                    pt.templates.push_back(make_template(pt, a));
                }
            }
            set_area += pt.quantity * pt.area;
            types.push_back(std::move(pt));
        }

        int n_ub = (set_area > 0.0) ? static_cast<int>(std::floor((L * W) / set_area)) : 0;

        // Build diverse orderings including Lightweight ML Feature-Ranked Ordering!
        MLWeights ml_w;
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
        std::mutex best_mtx;

        auto update_best = [&](int got_n, double xm, std::vector<Placed>&& sol) {
            std::lock_guard<std::mutex> lk(best_mtx);
            if (got_n > best_n || (got_n == best_n && got_n > 0 && xm < best_xmax)) {
                best_n = got_n;
                best_xmax = xm;
                best_sol = std::move(sol);
            }
        };

        // Online UCB1 Multi-Armed Bandit over (k_sets, score_mode, use_8_angles, base_order) arms!
        struct Arm {
            int k_sets;
            bool interleaved;
            int score_mode;
            bool use_8_angles;
            int ord_id;
            int pulls = 0;
            double sum_reward = 0.0;
        };
        std::vector<Arm> arms = {
            {2, true, 0, false, 1},  // Area-order BLF-bottom k=2
            {3, true, 0, false, 1},  // Area-order BLF-bottom k=3
            {4, true, 0, false, 1},  // Area-order BLF-bottom k=4
            {1, false, 0, false, 1}, // Fast k=1 safety baseline
            {3, true, 3, false, 0},  // ML-order Wall-Hug k=3
            {3, true, 4, false, 0},  // ML-order Cavity-First k=3
            {2, true, 1, false, 2},  // Perim-order BLF-top k=2
            {4, true, 1, false, 3},  // MaxDim-order BLF-top k=4
        };
        if (total_pieces_in_set <= 18) {
            arms.push_back({2, true, 0, true, 0});  // 8-angles (45 deg) on compact sets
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
        size_t n_threads = std::min(static_cast<size_t>(hw), static_cast<size_t>(6));

        std::vector<std::thread> threads;
        for (size_t wi = 0; wi < n_threads; ++wi) {
            threads.emplace_back([&, wi]() {
                std::mt19937_64 rng(20261208ULL + wi * 9973ULL);
                while (true) {
                    double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
                    if (elapsed > time_limit * 0.90) break;
                    int ai = select_arm();
                    Arm cfg;
                    int pull_num = 0;
                    {
                        std::lock_guard<std::mutex> lk(ucb_mtx);
                        cfg = arms[ai];
                        pull_num = arms[ai].pulls;
                    }
                    int k_sets = std::min(n_ub, cfg.k_sets);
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
                    int got = run_clipper_tiled(types, nfp_cache, ord, k_sets, cfg.interleaved, cfg.score_mode,
                                                cfg.use_8_angles, n_ub, L, W, sol, reward, time_limit * 0.94, t_start);
                    report_arm(ai, reward);
                    double xm = 0.0;
                    for (const auto& p : sol) xm = std::max(xm, p.world_box.maxx);
                    update_best(got, xm, std::move(sol));
                }
            });
        }
        for (auto& th : threads) th.join();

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

        double total_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
        double util = (best_n * set_area) / (L * W);
        std::cerr << "Clipper2-NFP-ML Solved n=" << best_n << " / ub=" << n_ub
                  << " | util=" << std::fixed << std::setprecision(2) << (util * 100.0) << "%"
                  << " | time=" << std::setprecision(3) << total_sec << "s\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "Clipper2-NFP-ML error: " << e.what() << "\n";
        return 1;
    }
}

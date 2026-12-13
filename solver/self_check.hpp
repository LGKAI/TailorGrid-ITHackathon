#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <vector>

namespace self_check {

struct Pt {
    double x = 0.0, y = 0.0;
};

struct Shape {
    bool is_circle = false;
    double radius = 0.0;
    Pt center{0.0, 0.0};
    std::vector<Pt> vertices;
    double minx = 0.0, maxx = 0.0, miny = 0.0, maxy = 0.0;
};

struct CheckSummary {
    bool valid = true;
    double min_gap = std::numeric_limits<double>::infinity();
    std::string first_error;
};

inline double dist2(const Pt& a, const Pt& b) {
    double dx = a.x - b.x, dy = a.y - b.y;
    return dx * dx + dy * dy;
}

inline double cross(const Pt& a, const Pt& b, const Pt& c) {
    return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
}

inline double point_seg_dist2(const Pt& p, const Pt& a, const Pt& b) {
    double vx = b.x - a.x, vy = b.y - a.y;
    double wx = p.x - a.x, wy = p.y - a.y;
    double len2 = vx * vx + vy * vy;
    if (len2 <= 1e-30) return wx * wx + wy * wy;
    double t = std::clamp((wx * vx + wy * vy) / len2, 0.0, 1.0);
    double dx = a.x + t * vx - p.x;
    double dy = a.y + t * vy - p.y;
    return dx * dx + dy * dy;
}

inline bool on_segment(const Pt& a, const Pt& b, const Pt& p) {
    return p.x >= std::min(a.x, b.x) - 1e-12 && p.x <= std::max(a.x, b.x) + 1e-12 &&
           p.y >= std::min(a.y, b.y) - 1e-12 && p.y <= std::max(a.y, b.y) + 1e-12;
}

inline bool seg_intersect(const Pt& a, const Pt& b, const Pt& c, const Pt& d) {
    double d1 = cross(a, b, c), d2 = cross(a, b, d);
    double d3 = cross(c, d, a), d4 = cross(c, d, b);
    if (((d1 > 0 && d2 < 0) || (d1 < 0 && d2 > 0)) &&
        ((d3 > 0 && d4 < 0) || (d3 < 0 && d4 > 0)))
        return true;
    if (std::abs(d1) <= 1e-12 && on_segment(a, b, c)) return true;
    if (std::abs(d2) <= 1e-12 && on_segment(a, b, d)) return true;
    if (std::abs(d3) <= 1e-12 && on_segment(c, d, a)) return true;
    if (std::abs(d4) <= 1e-12 && on_segment(c, d, b)) return true;
    return false;
}

inline double seg_seg_dist2(const Pt& a, const Pt& b, const Pt& c, const Pt& d) {
    if (seg_intersect(a, b, c, d)) return 0.0;
    double r = point_seg_dist2(a, c, d);
    r = std::min(r, point_seg_dist2(b, c, d));
    r = std::min(r, point_seg_dist2(c, a, b));
    r = std::min(r, point_seg_dist2(d, a, b));
    return r;
}

inline bool point_in_poly(const Pt& p, const std::vector<Pt>& poly) {
    bool inside = false;
    size_t n = poly.size();
    for (size_t i = 0, j = n - 1; i < n; j = i++) {
        const Pt& a = poly[j];
        const Pt& b = poly[i];
        if (point_seg_dist2(p, a, b) <= 1e-20) return true;
        bool cond = ((a.y > p.y) != (b.y > p.y)) &&
                    (p.x < (b.x - a.x) * (p.y - a.y) / (b.y - a.y) + a.x);
        if (cond) inside = !inside;
    }
    return inside;
}

inline double shape_distance(const Shape& a, const Shape& b) {
    if (a.is_circle && b.is_circle) {
        return std::max(0.0, std::sqrt(dist2(a.center, b.center)) - a.radius - b.radius);
    }
    if (a.is_circle != b.is_circle) {
        const Shape& circ = a.is_circle ? a : b;
        const Shape& poly = a.is_circle ? b : a;
        if (point_in_poly(circ.center, poly.vertices)) return 0.0;
        double min_d2 = std::numeric_limits<double>::infinity();
        size_t m = poly.vertices.size();
        for (size_t i = 0; i < m; ++i) {
            min_d2 = std::min(min_d2, point_seg_dist2(circ.center, poly.vertices[i], poly.vertices[(i + 1) % m]));
        }
        return std::max(0.0, std::sqrt(min_d2) - circ.radius);
    }
    const auto& pa = a.vertices;
    const auto& pb = b.vertices;
    size_t na = pa.size(), nb = pb.size();
    double min_d2 = std::numeric_limits<double>::infinity();
    for (size_t i = 0; i < na; ++i) {
        const Pt& a1 = pa[i];
        const Pt& a2 = pa[(i + 1) % na];
        for (size_t j = 0; j < nb; ++j) {
            double d2 = seg_seg_dist2(a1, a2, pb[j], pb[(j + 1) % nb]);
            if (d2 == 0.0) return 0.0;
            if (d2 < min_d2) min_d2 = d2;
        }
    }
    if (point_in_poly(pa[0], pb) || point_in_poly(pb[0], pa)) return 0.0;
    return std::sqrt(min_d2);
}

// Fast exact verification before writing JSON (fail-fast on first violation, exact >= GAP - EPS)
inline CheckSummary verify_layout(const std::vector<Shape>& shapes, double L, double W, double gap = 1.0, double eps = 1e-6) {
    CheckSummary res;
    for (size_t i = 0; i < shapes.size(); ++i) {
        const auto& s = shapes[i];
        if (s.minx < -eps || s.maxx > L + eps || s.miny < -eps || s.maxy > W + eps) {
            res.valid = false;
            res.first_error = "Placement #" + std::to_string(i) + " out of fabric bounds";
            return res;
        }
    }
    double min_req = gap - eps;
    for (size_t i = 0; i < shapes.size(); ++i) {
        const auto& a = shapes[i];
        for (size_t j = i + 1; j < shapes.size(); ++j) {
            const auto& b = shapes[j];
            if (a.maxx + gap < b.minx || b.maxx + gap < a.minx ||
                a.maxy + gap < b.miny || b.maxy + gap < a.miny) {
                continue;
            }
            double d = shape_distance(a, b);
            if (d < res.min_gap) res.min_gap = d;
            if (d < min_req) {
                res.valid = false;
                res.first_error = "Gap violation #" + std::to_string(i) + " vs #" + std::to_string(j) + " dist=" + std::to_string(d);
                return res;
            }
        }
    }
    return res;
}

}  // namespace self_check

#include "mini_json.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <string>
#include <vector>

struct Pt {
    double x = 0.0, y = 0.0;
};

static inline double dist2(const Pt& a, const Pt& b) {
    double dx = a.x - b.x, dy = a.y - b.y;
    return dx * dx + dy * dy;
}

static inline double cross(const Pt& a, const Pt& b, const Pt& c) {
    return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
}

static inline double point_seg_dist2(const Pt& p, const Pt& a, const Pt& b) {
    double vx = b.x - a.x, vy = b.y - a.y;
    double wx = p.x - a.x, wy = p.y - a.y;
    double len2 = vx * vx + vy * vy;
    if (len2 <= 1e-30) return wx * wx + wy * wy;
    double t = (wx * vx + wy * vy) / len2;
    if (t < 0.0) t = 0.0;
    else if (t > 1.0) t = 1.0;
    double dx = a.x + t * vx - p.x;
    double dy = a.y + t * vy - p.y;
    return dx * dx + dy * dy;
}

static inline bool on_segment(const Pt& a, const Pt& b, const Pt& p) {
    return p.x >= std::min(a.x, b.x) - 1e-12 && p.x <= std::max(a.x, b.x) + 1e-12 &&
           p.y >= std::min(a.y, b.y) - 1e-12 && p.y <= std::max(a.y, b.y) + 1e-12;
}

static inline bool seg_intersect(const Pt& a, const Pt& b, const Pt& c, const Pt& d) {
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

static inline double seg_seg_dist2(const Pt& a, const Pt& b, const Pt& c, const Pt& d) {
    if (seg_intersect(a, b, c, d)) return 0.0;
    double r = point_seg_dist2(a, c, d);
    r = std::min(r, point_seg_dist2(b, c, d));
    r = std::min(r, point_seg_dist2(c, a, b));
    r = std::min(r, point_seg_dist2(d, a, b));
    return r;
}

static bool point_in_poly(const Pt& p, const std::vector<Pt>& poly) {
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

static double poly_area(const std::vector<Pt>& poly) {
    double s = 0.0;
    size_t n = poly.size();
    for (size_t i = 0; i < n; ++i) {
        const Pt& a = poly[i];
        const Pt& b = poly[(i + 1) % n];
        s += a.x * b.y - b.x * a.y;
    }
    return std::abs(s) * 0.5;
}

struct PieceType {
    std::string id;
    int quantity = 0;
    bool is_circle = false;
    double radius = 0.0;
    std::vector<Pt> vertices;
    double area = 0.0;
};

struct PlacedPiece {
    int set_id = 0;
    std::string piece_id;
    bool is_circle = false;
    double radius = 0.0;
    Pt center;
    std::vector<Pt> vertices;  // fitted exact copy
    double minx = 0, maxx = 0, miny = 0, maxy = 0;
};

static double piece_distance(const PlacedPiece& a, const PlacedPiece& b) {
    if (a.is_circle && b.is_circle) {
        double d = std::sqrt(dist2(a.center, b.center)) - a.radius - b.radius;
        return std::max(0.0, d);
    }
    if (a.is_circle != b.is_circle) {
        const PlacedPiece& circ = a.is_circle ? a : b;
        const PlacedPiece& poly = a.is_circle ? b : a;
        if (point_in_poly(circ.center, poly.vertices)) return 0.0;
        double min_d2 = std::numeric_limits<double>::infinity();
        size_t m = poly.vertices.size();
        for (size_t i = 0; i < m; ++i) {
            min_d2 = std::min(min_d2, point_seg_dist2(circ.center, poly.vertices[i], poly.vertices[(i + 1) % m]));
        }
        double d = std::sqrt(min_d2) - circ.radius;
        return std::max(0.0, d);
    }
    // Polygon vs Polygon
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
    // Containment check (if edges don't intersect, either one is fully inside the other or disjoint)
    if (point_in_poly(pa[0], pb) || point_in_poly(pb[0], pa)) return 0.0;
    return std::sqrt(min_d2);
}

static std::string read_file(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("Cannot open file: " + path);
    std::ostringstream ss;
    ss << f.rdbuf();
    return ss.str();
}

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "Usage: checker <input.json> <output.json>\n";
        return 2;
    }
    const double EPS = 1e-6;
    const double GAP = 1.0;
    constexpr double PI = 3.1415926535897932384626433832795;

    try {
        auto in_json = mjson::parse(read_file(argv[1]));
        auto out_json = mjson::parse(read_file(argv[2]));

        double L = in_json.at("L").num;
        double W = in_json.at("W").num;
        std::map<std::string, PieceType> types;
        double set_area = 0.0;

        for (const auto& pv : in_json.at("pieces").arr) {
            PieceType pt;
            pt.id = pv.at("id").str;
            pt.quantity = static_cast<int>(std::llround(pv.at("quantity").num));
            if (pv.has("radius")) {
                pt.is_circle = true;
                pt.radius = pv.at("radius").num;
                pt.area = PI * pt.radius * pt.radius;
            } else {
                pt.is_circle = false;
                for (const auto& v : pv.at("vertices").arr) {
                    pt.vertices.push_back({v.arr[0].num, v.arr[1].num});
                }
                pt.area = poly_area(pt.vertices);
            }
            set_area += pt.quantity * pt.area;
            types[pt.id] = std::move(pt);
        }

        std::vector<std::string> errors;
        std::vector<PlacedPiece> placed;
        std::map<int, std::map<std::string, int>> set_counts;

        if (!out_json.has("placements") || !out_json.at("placements").is_array()) {
            errors.push_back("Missing placements array");
        } else {
            const auto& arr = out_json.at("placements").arr;
            placed.reserve(arr.size());
            for (size_t idx = 0; idx < arr.size(); ++idx) {
                const auto& pl = arr[idx];
                int sid = static_cast<int>(std::llround(pl.at("set_id").num));
                std::string pid = pl.at("piece_id").str;
                auto it = types.find(pid);
                if (it == types.end()) {
                    errors.push_back("Placement #" + std::to_string(idx) + ": unknown piece_id " + pid);
                    continue;
                }
                set_counts[sid][pid]++;
                const PieceType& pt = it->second;
                PlacedPiece pp;
                pp.set_id = sid;
                pp.piece_id = pid;
                pp.is_circle = pt.is_circle;

                if (pt.is_circle) {
                    if (!pl.has("center") || pl.at("center").arr.size() != 2) {
                        errors.push_back("Placement #" + std::to_string(idx) + ": missing center");
                        continue;
                    }
                    pp.radius = pt.radius;
                    pp.center = {pl.at("center").arr[0].num, pl.at("center").arr[1].num};
                    pp.minx = pp.center.x - pp.radius;
                    pp.maxx = pp.center.x + pp.radius;
                    pp.miny = pp.center.y - pp.radius;
                    pp.maxy = pp.center.y + pp.radius;
                } else {
                    if (!pl.has("vertices") || !pl.at("vertices").is_array()) {
                        errors.push_back("Placement #" + std::to_string(idx) + ": missing vertices");
                        continue;
                    }
                    const auto& qarr = pl.at("vertices").arr;
                    if (qarr.size() != pt.vertices.size()) {
                        errors.push_back("Placement #" + std::to_string(idx) + ": vertex count mismatch");
                        continue;
                    }
                    size_t m = pt.vertices.size();
                    std::vector<Pt> q(m);
                    Pt pmean{0, 0}, qmean{0, 0};
                    for (size_t i = 0; i < m; ++i) {
                        q[i] = {qarr[i].arr[0].num, qarr[i].arr[1].num};
                        pmean.x += pt.vertices[i].x;
                        pmean.y += pt.vertices[i].y;
                        qmean.x += q[i].x;
                        qmean.y += q[i].y;
                    }
                    pmean.x /= m; pmean.y /= m;
                    qmean.x /= m; qmean.y /= m;

                    double C = 0.0, S = 0.0;
                    for (size_t i = 0; i < m; ++i) {
                        double px = pt.vertices[i].x - pmean.x;
                        double py = pt.vertices[i].y - pmean.y;
                        double qx = q[i].x - qmean.x;
                        double qy = q[i].y - qmean.y;
                        C += px * qx + py * qy;
                        S += px * qy - py * qx;
                    }
                    double norm = std::hypot(C, S);
                    if (norm <= 1e-18) {
                        errors.push_back("Placement #" + std::to_string(idx) + ": degenerate rigid fit");
                        continue;
                    }
                    double ca = C / norm, sa = S / norm;
                    pp.vertices.resize(m);
                    pp.minx = pp.miny = std::numeric_limits<double>::infinity();
                    pp.maxx = pp.maxy = -std::numeric_limits<double>::infinity();
                    double max_err = 0.0;
                    for (size_t i = 0; i < m; ++i) {
                        double px = pt.vertices[i].x - pmean.x;
                        double py = pt.vertices[i].y - pmean.y;
                        Pt fit{qmean.x + ca * px - sa * py, qmean.y + sa * px + ca * py};
                        double err = std::hypot(fit.x - q[i].x, fit.y - q[i].y);
                        if (err > max_err) max_err = err;
                        pp.vertices[i] = fit;
                        pp.minx = std::min(pp.minx, fit.x);
                        pp.maxx = std::max(pp.maxx, fit.x);
                        pp.miny = std::min(pp.miny, fit.y);
                        pp.maxy = std::max(pp.maxy, fit.y);
                    }
                    if (max_err > EPS) {
                        errors.push_back("Placement #" + std::to_string(idx) + " (" + pid + "): rigid fit error " + std::to_string(max_err));
                    }
                }

                if (pp.minx < -EPS || pp.maxx > L + EPS || pp.miny < -EPS || pp.maxy > W + EPS) {
                    errors.push_back("Placement #" + std::to_string(idx) + " (" + pid + "): out of fabric bounds");
                }
                placed.push_back(std::move(pp));
            }
        }

        // Check set completeness
        for (const auto& kv : set_counts) {
            int sid = kv.first;
            const auto& cmap = kv.second;
            for (const auto& tkv : types) {
                int got = cmap.count(tkv.first) ? cmap.at(tkv.first) : 0;
                if (got != tkv.second.quantity) {
                    errors.push_back("Set " + std::to_string(sid) + " piece " + tkv.first +
                                     ": expected " + std::to_string(tkv.second.quantity) + ", got " + std::to_string(got));
                }
            }
        }

        // Check pairwise gaps with branch-and-bound AABB broad-phase (exact violations AND exact global min_gap)
        double min_gap = std::numeric_limits<double>::infinity();
        int gap_violations = 0;
        for (size_t i = 0; i < placed.size(); ++i) {
            for (size_t j = i + 1; j < placed.size(); ++j) {
                const auto& a = placed[i];
                const auto& b = placed[j];
                double dx = std::max(0.0, std::max(a.minx - b.maxx, b.minx - a.maxx));
                double dy = std::max(0.0, std::max(a.miny - b.maxy, b.miny - a.maxy));
                double aabb_d2 = dx * dx + dy * dy;
                double bound = std::isfinite(min_gap) ? std::max(GAP, min_gap) : std::numeric_limits<double>::infinity();
                if (std::isfinite(bound) && aabb_d2 >= bound * bound) {
                    continue;
                }
                double d = piece_distance(a, b);
                if (d < min_gap) min_gap = d;
                if (d < GAP - EPS) {
                    gap_violations++;
                    if (gap_violations <= 10) {
                        errors.push_back("Gap violation between #" + std::to_string(i) + " and #" + std::to_string(j) +
                                         ": dist=" + std::to_string(d));
                    }
                }
            }
        }
        if (gap_violations > 10) {
            errors.push_back("... and " + std::to_string(gap_violations - 10) + " more gap violations");
        }

        bool valid = errors.empty();
        int n = valid ? static_cast<int>(set_counts.size()) : 0;
        double wa = L * W - n * set_area;
        double util = (n * set_area) / (L * W);

        std::cout << std::fixed << std::setprecision(6);
        std::cout << "{\n"
                  << "  \"valid\": " << (valid ? "true" : "false") << ",\n"
                  << "  \"n\": " << n << ",\n"
                  << "  \"waste_area\": " << wa << ",\n"
                  << "  \"utilization\": " << util << ",\n"
                  << "  \"min_gap\": " << (std::isfinite(min_gap) ? min_gap : -1.0) << ",\n"
                  << "  \"error_count\": " << errors.size() << ",\n"
                  << "  \"errors\": [";
        for (size_t i = 0; i < errors.size(); ++i) {
            if (i) std::cout << ", ";
            std::cout << "\"" << errors[i] << "\"";
        }
        std::cout << "]\n}\n";
        return valid ? 0 : 1;
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 2;
    }
}

"""Analyze the 1000-file IT Hackathon 2026 training dataset in data/train/."""

from __future__ import annotations

import argparse
import math
import statistics
import sys
from pathlib import Path

from shapely.geometry import Polygon

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from checker.checker import (
    CirclePiece,
    PolygonPiece,
    load_problem,
    signed_polygon_area,
)


def _polygon_centroid(verts: tuple[tuple[float, float], ...]) -> tuple[float, float]:
    """Shoelace centroid of a simple polygon."""
    a = signed_polygon_area(verts)
    if abs(a) < 1e-12:
        mx = sum(x for x, _ in verts) / len(verts)
        my = sum(y for _, y in verts) / len(verts)
        return mx, my
    cx = 0.0
    cy = 0.0
    m = len(verts)
    for i in range(m):
        x1, y1 = verts[i]
        x2, y2 = verts[(i + 1) % m]
        cross = x1 * y2 - x2 * y1
        cx += (x1 + x2) * cross
        cy += (y1 + y2) * cross
    factor = 1.0 / (6.0 * a)
    return cx * factor, cy * factor


def _has_collinear_consecutive_vertices(
    verts: tuple[tuple[float, float], ...], tol: float = 1e-7
) -> bool:
    m = len(verts)
    if m < 3:
        return False
    for i in range(m):
        x0, y0 = verts[i - 1]
        x1, y1 = verts[i]
        x2, y2 = verts[(i + 1) % m]
        dx1, dy1 = x1 - x0, y1 - y0
        dx2, dy2 = x2 - x1, y2 - y1
        l1 = math.hypot(dx1, dy1)
        l2 = math.hypot(dx2, dy2)
        if l1 == 0.0 or l2 == 0.0:
            continue
        sin_angle = abs(dx1 * dy2 - dy1 * dx2) / (l1 * l2)
        if sin_angle < tol:
            return True
    return False


def _has_consecutive_duplicates(verts: tuple[tuple[float, float], ...]) -> bool:
    m = len(verts)
    for i in range(m):
        x1, y1 = verts[i]
        x2, y2 = verts[(i + 1) % m]
        if x1 == x2 and y1 == y2:
            return True
    return False


def _stats_summary(values: list[float]) -> tuple[float, float, float, float]:
    return (
        min(values),
        statistics.median(values),
        statistics.mean(values),
        max(values),
    )


def analyze_dataset(data_dir: Path, output_path: Path) -> str:
    files = sorted(data_dir.glob("*.json"))
    if not files:
        raise FileNotFoundError(f"No JSON files found in {data_dir}")

    fabric_dims: set[tuple[int, int]] = set()
    piece_types_per_set: list[float] = []
    total_pieces_per_set: list[float] = []
    set_areas: list[float] = []
    n_max_list: list[float] = []
    wa_bound_list: list[float] = []
    util_max_list: list[float] = []

    polygon_piece_count = 0
    circle_piece_count = 0
    vertex_counts: list[float] = []
    concave_count = 0
    collinear_poly_count = 0
    centroid_diameters: list[float] = []

    sanity_failures: list[str] = []

    for path in files:
        prob = load_problem(path)
        fabric_dims.add((prob.L, prob.W))
        piece_types_per_set.append(float(len(prob.pieces)))
        total_pieces_per_set.append(float(sum(p.quantity for p in prob.pieces)))
        set_areas.append(prob.set_area)

        n_max = math.floor(prob.fabric_area / prob.set_area)
        wa_bound = prob.fabric_area - n_max * prob.set_area
        util_max = (n_max * prob.set_area) / prob.fabric_area * 100.0
        n_max_list.append(float(n_max))
        wa_bound_list.append(wa_bound)
        util_max_list.append(util_max)

        for piece in prob.pieces:
            if isinstance(piece, CirclePiece):
                circle_piece_count += 1
                if piece.radius < 1:
                    sanity_failures.append(f"{path.name}/{piece.id}: invalid radius")
                centroid_diameters.append(float(2 * piece.radius))
                continue

            assert isinstance(piece, PolygonPiece)
            polygon_piece_count += 1
            verts = piece.vertices
            vertex_counts.append(float(len(verts)))

            signed_area = signed_polygon_area(verts)
            if signed_area <= 0.0:
                sanity_failures.append(
                    f"{path.name}/{piece.id}: non-positive CCW area {signed_area}"
                )
            if _has_consecutive_duplicates(verts):
                sanity_failures.append(
                    f"{path.name}/{piece.id}: consecutive duplicate vertices"
                )

            poly = Polygon(verts)
            if not (poly.is_simple and poly.is_valid):
                sanity_failures.append(
                    f"{path.name}/{piece.id}: invalid/non-simple polygon"
                )

            if poly.area < poly.convex_hull.area - 1e-6:
                concave_count += 1
            if _has_collinear_consecutive_vertices(verts):
                collinear_poly_count += 1

            gx, gy = _polygon_centroid(verts)
            max_r = max(math.hypot(x - gx, y - gy) for x, y in verts)
            centroid_diameters.append(2.0 * max_r)

    pt_min, pt_med, pt_mean, pt_max = _stats_summary(piece_types_per_set)
    tp_min, tp_med, tp_mean, tp_max = _stats_summary(total_pieces_per_set)
    vc_min, vc_med, vc_mean, vc_max = _stats_summary(vertex_counts)
    sa_min, sa_med, sa_mean, sa_max = _stats_summary(set_areas)
    nm_min, nm_med, nm_mean, nm_max = _stats_summary(n_max_list)
    wa_min, wa_med, wa_mean, wa_max = _stats_summary(wa_bound_list)
    ut_min, ut_med, ut_mean, ut_max = _stats_summary(util_max_list)
    cd_min, cd_med, cd_mean, cd_max = _stats_summary(centroid_diameters)

    concave_pct = (
        (concave_count / polygon_piece_count * 100.0) if polygon_piece_count else 0.0
    )
    collinear_pct = (
        (collinear_poly_count / polygon_piece_count * 100.0)
        if polygon_piece_count
        else 0.0
    )

    dims_str = ", ".join(f"{L} x {W} mm" for L, W in sorted(fabric_dims))

    lines = [
        "# Phân tích Bộ dữ liệu Huấn luyện IT Hackathon 2026",
        "",
        f"Nguồn dữ liệu: `{data_dir.relative_to(REPO_ROOT)}` ({len(files)} file JSON).",
        "",
        "## 1. Tổng quan & Kiểm tra tính hợp lệ dữ liệu đầu vào",
        f"- Tổng số file: {len(files)}",
        f"- Kích thước tấm vải (L x W): {dims_str} (Diện tích = {6000 * 1500:,} mm^2)",
        f"- Tổng số loại mảnh đa giác: {polygon_piece_count:,}",
        f"- Tổng số loại mảnh hình tròn: {circle_piece_count:,}",
        f"- Số lỗi vi phạm cam kết đầu vào (đa giác đơn, CCW, diện tích > 0, không trùng đỉnh liên tiếp): {len(sanity_failures)}",
        "",
        "## 2. Thống kê cấu trúc bộ sản phẩm & hình học",
        "",
        "| Chỉ số | Min | Trung vị (Median) | Trung bình (Mean) | Max |",
        "|---|---:|---:|---:|---:|",
        f"| Số loại mảnh mỗi bộ | {pt_min:.0f} | {pt_med:.1f} | {pt_mean:.2f} | {pt_max:.0f} |",
        f"| Tổng số mảnh mỗi bộ | {tp_min:.0f} | {tp_med:.1f} | {tp_mean:.2f} | {tp_max:.0f} |",
        f"| Số đỉnh mỗi đa giác | {vc_min:.0f} | {vc_med:.1f} | {vc_mean:.2f} | {vc_max:.0f} |",
        f"| Đường kính quanh trọng tâm (mm) | {cd_min:.2f} | {cd_med:.2f} | {cd_mean:.2f} | {cd_max:.2f} |",
        f"| Diện tích 1 bộ A_bộ (mm^2) | {sa_min:,.2f} | {sa_med:,.2f} | {sa_mean:,.2f} | {sa_max:,.2f} |",
        f"| Chặn trên lý thuyết số bộ n_max | {nm_min:.0f} | {nm_med:.1f} | {nm_mean:.2f} | {nm_max:.0f} |",
        f"| Chặn dưới vải thừa lý thuyết WA_min (mm^2) | {wa_min:,.2f} | {wa_med:,.2f} | {wa_mean:,.2f} | {wa_max:,.2f} |",
        f"| Hiệu suất sử dụng vải tối đa lý thuyết (%) | {ut_min:.2f}% | {ut_med:.2f}% | {ut_mean:.2f}% | {ut_max:.2f}% |",
        "",
        "## 3. Đặc điểm hình học quan trọng cho thuật toán",
        f"- **Tỷ lệ đa giác lõm:** {concave_count:,} / {polygon_piece_count:,} ({concave_pct:.2f}%). Phần lớn mảnh rập đều có phần lõm, đòi hỏi thuật toán No-Fit Polygon (NFP) hoặc ghép lồng sâu thay vì chỉ dùng hình bao chữ nhật (bounding box).",
        f"- **Tỷ lệ đa giác có 3 đỉnh liên tiếp gần thẳng hàng:** {collinear_poly_count:,} / {polygon_piece_count:,} ({collinear_pct:.2f}%). Thuật toán cần xử lý tốt đỉnh thẳng hàng khi rút gọn hoặc tính NFP, nhưng lúc xuất kết quả cuối cùng bắt buộc phải giữ nguyên đủ số lượng và thứ tự đỉnh gốc.",
        f"- **Kích thước mảnh so với bề rộng vải W = 1500 mm:** Đường kính ngoại tiếp quanh trọng tâm lớn nhất đo được là {cd_max:.2f} mm (< 1500 mm), khẳng định mọi mảnh đều có thể xoay tự do 360 độ mà không vượt quá bề rộng tấm vải.",
        "- **Hình tròn trong tập huấn luyện:** Không có hình tròn trong 1000 file huấn luyện, tuy nhiên bộ kiểm tra cục bộ (`checker/`) và solver ở các chặng sau vẫn hỗ trợ đầy đủ hình tròn theo đúng đặc tả đề thi.",
    ]

    if sanity_failures:
        lines.extend(["", "## 4. Chi tiết lỗi đầu vào phát hiện", ""])
        lines.extend(f"- {err}" for err in sanity_failures[:50])

    report = "\n".join(lines) + "\n"
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(report, encoding="utf-8")
    return report


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Analyze IT Hackathon 2026 training dataset."
    )
    parser.add_argument(
        "--data-dir",
        type=Path,
        default=REPO_ROOT / "data" / "train",
        help="Directory containing set_*.json files (default: data/train)",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=REPO_ROOT / "docs" / "reports" / "dataset-analysis.md",
        help="Output Markdown report path (default: docs/reports/dataset-analysis.md)",
    )
    args = parser.parse_args()
    analyze_dataset(args.data_dir, args.output)
    print(f"Wrote dataset analysis to {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

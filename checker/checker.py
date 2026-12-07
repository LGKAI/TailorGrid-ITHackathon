"""Exact local geometric checker for IT Hackathon 2026 fabric cutting layouts.

Follows the official problem specification in:
`02 - Đề thi IT Hackathon 2026.docx.pdf` (pages 1-4).
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, Sequence

from shapely import STRtree, box
from shapely.geometry import Point, Polygon

EPS: float = 1e-6
GAP: float = 1.0
WA_TIE_EPS: float = 0.01


@dataclass(frozen=True)
class PolygonPiece:
    id: str
    quantity: int
    vertices: tuple[tuple[float, float], ...]
    area: float


@dataclass(frozen=True)
class CirclePiece:
    id: str
    quantity: int
    radius: int
    area: float


Piece = PolygonPiece | CirclePiece


@dataclass(frozen=True)
class Problem:
    L: int
    W: int
    pieces: tuple[Piece, ...]
    pieces_by_id: dict[str, Piece]
    set_area: float
    fabric_area: float


@dataclass(frozen=True)
class CheckResult:
    valid: bool
    n: int
    wa: float
    utilization: float
    set_area: float
    fabric_area: float
    errors: list[str]

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def _is_int(value: Any) -> bool:
    return isinstance(value, int) and not isinstance(value, bool)


def _is_finite_number(value: Any) -> bool:
    return (
        isinstance(value, (int, float))
        and not isinstance(value, bool)
        and math.isfinite(float(value))
    )


def _parse_point(pt: Any, label: str) -> tuple[float, float]:
    if not isinstance(pt, (list, tuple)) or len(pt) != 2:
        raise ValueError(f"{label} must be a [x, y] pair")
    x, y = pt[0], pt[1]
    if not (_is_finite_number(x) and _is_finite_number(y)):
        raise ValueError(f"{label} coordinates must be finite numbers")
    return (float(x), float(y))


def signed_polygon_area(vertices: Sequence[tuple[float, float]]) -> float:
    """Compute signed area via the shoelace formula (positive for CCW)."""
    m = len(vertices)
    if m < 3:
        return 0.0
    total = 0.0
    for i in range(m):
        x1, y1 = vertices[i]
        x2, y2 = vertices[(i + 1) % m]
        total += x1 * y2 - x2 * y1
    return 0.5 * total


def polygon_area(vertices: Sequence[tuple[float, float]]) -> float:
    """Compute unsigned polygon area."""
    return abs(signed_polygon_area(vertices))


def circle_area(radius: float) -> float:
    """Compute circle area."""
    return math.pi * float(radius) * float(radius)


def load_problem(source: str | Path | dict[str, Any]) -> Problem:
    """Load and validate a problem definition from a JSON path or dict."""
    if isinstance(source, (str, Path)):
        with open(source, "r", encoding="utf-8") as f:
            data = json.load(f)
    elif isinstance(source, dict):
        data = source
    else:
        raise TypeError("problem source must be a file path or dict")

    if not isinstance(data, dict):
        raise ValueError("problem JSON root must be an object")

    L = data.get("L")
    W = data.get("W")
    if not (_is_int(L) and L > 0):
        raise ValueError("L must be a positive integer")
    if not (_is_int(W) and W > 0):
        raise ValueError("W must be a positive integer")

    raw_pieces = data.get("pieces")
    if not isinstance(raw_pieces, list) or len(raw_pieces) == 0:
        raise ValueError("pieces must be a non-empty list")

    pieces: list[Piece] = []
    pieces_by_id: dict[str, Piece] = {}
    set_area = 0.0

    for idx, raw in enumerate(raw_pieces):
        if not isinstance(raw, dict):
            raise ValueError(f"pieces[{idx}] must be an object")
        pid = raw.get("id")
        if not isinstance(pid, str) or not pid:
            raise ValueError(f"pieces[{idx}].id must be a non-empty string")
        if pid in pieces_by_id:
            raise ValueError(f"duplicate piece id: {pid!r}")

        qty = raw.get("quantity")
        if not (_is_int(qty) and qty >= 1):
            raise ValueError(f"pieces[{idx}].quantity must be an integer >= 1")

        has_vertices = "vertices" in raw and raw["vertices"] is not None
        has_radius = "radius" in raw and raw["radius"] is not None
        if has_vertices == has_radius:
            raise ValueError(
                f"piece {pid!r} must specify exactly one of 'vertices' or 'radius'"
            )

        if has_vertices:
            raw_verts = raw["vertices"]
            if not isinstance(raw_verts, list) or len(raw_verts) < 3:
                raise ValueError(f"piece {pid!r} must have at least 3 vertices")
            verts = tuple(
                _parse_point(v, f"piece {pid!r} vertex {vi}")
                for vi, v in enumerate(raw_verts)
            )
            area = polygon_area(verts)
            piece: Piece = PolygonPiece(
                id=pid, quantity=qty, vertices=verts, area=area
            )
        else:
            radius = raw["radius"]
            if not (_is_int(radius) and radius >= 1):
                raise ValueError(f"piece {pid!r} radius must be an integer >= 1")
            area = circle_area(radius)
            piece = CirclePiece(id=pid, quantity=qty, radius=radius, area=area)

        pieces.append(piece)
        pieces_by_id[pid] = piece
        set_area += qty * area

    return Problem(
        L=L,
        W=W,
        pieces=tuple(pieces),
        pieces_by_id=pieces_by_id,
        set_area=set_area,
        fabric_area=float(L * W),
    )


def fit_rigid_transform(
    input_verts: Sequence[tuple[float, float]],
    submitted_verts: Sequence[tuple[float, float]],
) -> tuple[list[tuple[float, float]], float]:
    """Find best-fit rigid motion (rotation + translation, NO reflection).

    Uses vertex-mean complex Procrustes matching as specified by the prompt:
      p_mean = mean(p_i), q_mean = mean(q_i)
      p_c = p_i - p_mean, q_c = q_i - q_mean
      S = sum(conj(p_c) * q_c)
      r = S / |S| (or 1 if |S| <= 1e-15)
      fitted_q_i = q_mean + r * p_c
    Returns (fitted_vertices, max_euclidean_deviation).
    """
    m = len(input_verts)
    if len(submitted_verts) != m:
        raise ValueError(
            f"vertex count mismatch: expected {m}, got {len(submitted_verts)}"
        )
    if m == 0:
        return [], 0.0

    p = [complex(x, y) for x, y in input_verts]
    q = [complex(x, y) for x, y in submitted_verts]

    p_mean = sum(p) / m
    q_mean = sum(q) / m

    p_c = [z - p_mean for z in p]
    q_c = [z - q_mean for z in q]

    s = sum(pc.conjugate() * qc for pc, qc in zip(p_c, q_c))
    s_abs = abs(s)
    r = (s / s_abs) if s_abs > 1e-15 else (1.0 + 0j)

    fitted = [q_mean + r * pc for pc in p_c]
    max_err = max(abs(qi - fi) for qi, fi in zip(q, fitted))
    return [(z.real, z.imag) for z in fitted], max_err


@dataclass
class _PlacedGeometry:
    placement_idx: int
    set_id: int
    piece_id: str
    is_circle: bool
    poly: Polygon | None = None
    center: tuple[float, float] | None = None
    point: Point | None = None
    radius: float = 0.0


def _pair_distance(a: _PlacedGeometry, b: _PlacedGeometry) -> float:
    if a.is_circle and b.is_circle:
        assert a.center is not None and b.center is not None
        return math.hypot(a.center[0] - b.center[0], a.center[1] - b.center[1]) - (
            a.radius + b.radius
        )
    if not a.is_circle and not b.is_circle:
        assert a.poly is not None and b.poly is not None
        return float(a.poly.distance(b.poly))
    if a.is_circle:
        assert a.point is not None and b.poly is not None
        return float(b.poly.distance(a.point)) - a.radius
    assert b.point is not None and a.poly is not None
    return float(a.poly.distance(b.point)) - b.radius


def _load_solution_dict(source: str | Path | dict[str, Any]) -> dict[str, Any]:
    if isinstance(source, (str, Path)):
        with open(source, "r", encoding="utf-8") as f:
            data = json.load(f)
    elif isinstance(source, dict):
        data = source
    else:
        raise TypeError("solution source must be a file path or dict")
    if not isinstance(data, dict):
        raise ValueError("solution JSON root must be an object")
    return data


def check_solution(
    problem_source: str | Path | dict[str, Any] | Problem,
    solution_source: str | Path | dict[str, Any],
) -> CheckResult:
    """Validate a candidate solution against all rules of the official checker."""
    problem = (
        problem_source
        if isinstance(problem_source, Problem)
        else load_problem(problem_source)
    )
    sol = _load_solution_dict(solution_source)

    placements = sol.get("placements")
    if not isinstance(placements, list):
        return CheckResult(
            valid=False,
            n=0,
            wa=problem.fabric_area,
            utilization=0.0,
            set_area=problem.set_area,
            fabric_area=problem.fabric_area,
            errors=["Solution must contain a 'placements' list"],
        )

    if len(placements) == 0:
        return CheckResult(
            valid=True,
            n=0,
            wa=problem.fabric_area,
            utilization=0.0,
            set_area=problem.set_area,
            fabric_area=problem.fabric_area,
            errors=[],
        )

    errors: list[str] = []
    geometries: list[_PlacedGeometry] = []
    expanded_boxes: list[Any] = []
    set_counts: dict[int, Counter[str]] = defaultdict(Counter)

    L = float(problem.L)
    W = float(problem.W)

    for idx, item in enumerate(placements):
        if not isinstance(item, dict):
            errors.append(f"Placement {idx}: entry must be an object")
            continue

        set_id = item.get("set_id")
        if not _is_int(set_id):
            errors.append(f"Placement {idx}: set_id must be an integer")
            continue

        piece_id = item.get("piece_id")
        if not isinstance(piece_id, str) or piece_id not in problem.pieces_by_id:
            errors.append(f"Placement {idx}: unknown piece_id {piece_id!r}")
            continue

        set_counts[set_id][piece_id] += 1
        piece = problem.pieces_by_id[piece_id]

        if isinstance(piece, PolygonPiece):
            if "center" in item and item["center"] is not None:
                errors.append(
                    f"Placement {idx} (set_id={set_id}, piece_id={piece_id!r}): "
                    "polygon piece must not specify 'center'"
                )
                continue

            raw_verts = item.get("vertices")
            if not isinstance(raw_verts, list):
                errors.append(
                    f"Placement {idx} (set_id={set_id}, piece_id={piece_id!r}): "
                    "polygon piece must specify 'vertices' list"
                )
                continue

            if len(raw_verts) != len(piece.vertices):
                errors.append(
                    f"Placement {idx} (set_id={set_id}, piece_id={piece_id!r}): "
                    f"expected {len(piece.vertices)} vertices, got {len(raw_verts)}"
                )
                continue

            try:
                sub_verts = [
                    _parse_point(v, f"Placement {idx} vertex {vi}")
                    for vi, v in enumerate(raw_verts)
                ]
            except ValueError as exc:
                errors.append(str(exc))
                continue

            fitted_verts, max_err = fit_rigid_transform(piece.vertices, sub_verts)
            if max_err > EPS:
                errors.append(
                    f"Placement {idx} (set_id={set_id}, piece_id={piece_id!r}): "
                    f"rigid transform mismatch {max_err:.9g} > {EPS}"
                )

            # In-fabric check on the exact fitted polygon
            oob = False
            for vi, (fx, fy) in enumerate(fitted_verts):
                if fx < -EPS or fx > L + EPS or fy < -EPS or fy > W + EPS:
                    errors.append(
                        f"Placement {idx} (set_id={set_id}, piece_id={piece_id!r}): "
                        f"vertex {vi} ({fx:.9g}, {fy:.9g}) outside [0, {problem.L}] x [0, {problem.W}]"
                    )
                    oob = True
                    break
            _ = oob

            poly = Polygon(fitted_verts)
            minx, miny, maxx, maxy = poly.bounds
            geometries.append(
                _PlacedGeometry(
                    placement_idx=idx,
                    set_id=set_id,
                    piece_id=piece_id,
                    is_circle=False,
                    poly=poly,
                )
            )
            expanded_boxes.append(
                box(minx - GAP, miny - GAP, maxx + GAP, maxy + GAP)
            )

        else:
            # CirclePiece
            if "vertices" in item and item["vertices"] is not None:
                errors.append(
                    f"Placement {idx} (set_id={set_id}, piece_id={piece_id!r}): "
                    "circle piece must not specify 'vertices'"
                )
                continue

            if "center" not in item:
                errors.append(
                    f"Placement {idx} (set_id={set_id}, piece_id={piece_id!r}): "
                    "circle piece must specify 'center'"
                )
                continue

            try:
                cx, cy = _parse_point(item["center"], f"Placement {idx} center")
            except ValueError as exc:
                errors.append(str(exc))
                continue

            r = float(piece.radius)
            if (
                cx - r < -EPS
                or cx + r > L + EPS
                or cy - r < -EPS
                or cy + r > W + EPS
            ):
                errors.append(
                    f"Placement {idx} (set_id={set_id}, piece_id={piece_id!r}): "
                    f"circle center=({cx:.9g}, {cy:.9g}) r={piece.radius} outside fabric"
                )

            geometries.append(
                _PlacedGeometry(
                    placement_idx=idx,
                    set_id=set_id,
                    piece_id=piece_id,
                    is_circle=True,
                    center=(cx, cy),
                    point=Point(cx, cy),
                    radius=r,
                )
            )
            expanded_boxes.append(
                box(cx - r - GAP, cy - r - GAP, cx + r + GAP, cy + r + GAP)
            )

    # Exact kerf gap check across all pairs using STRtree spatial pruning
    if len(geometries) >= 2:
        tree = STRtree(expanded_boxes)
        for i in range(len(geometries)):
            candidates = tree.query(expanded_boxes[i])
            gi = geometries[i]
            for j in candidates:
                j_int = int(j)
                if j_int <= i:
                    continue
                gj = geometries[j_int]
                dist = _pair_distance(gi, gj)
                if dist < GAP - EPS:
                    errors.append(
                        f"Kerf gap violation between placement {gi.placement_idx} "
                        f"(set_id={gi.set_id}, piece_id={gi.piece_id!r}) and "
                        f"placement {gj.placement_idx} "
                        f"(set_id={gj.set_id}, piece_id={gj.piece_id!r}): "
                        f"distance={dist:.9g} < {GAP - EPS}"
                    )

    # Complete-set check
    for set_id in sorted(set_counts):
        counts = set_counts[set_id]
        for piece in problem.pieces:
            got = counts.get(piece.id, 0)
            if got != piece.quantity:
                errors.append(
                    f"Set {set_id}: piece {piece.id!r} expected quantity "
                    f"{piece.quantity}, got {got}"
                )

    if errors:
        return CheckResult(
            valid=False,
            n=0,
            wa=problem.fabric_area,
            utilization=0.0,
            set_area=problem.set_area,
            fabric_area=problem.fabric_area,
            errors=errors,
        )

    n = len(set_counts)
    wa = problem.fabric_area - n * problem.set_area
    utilization = (
        (n * problem.set_area) / problem.fabric_area
        if problem.fabric_area > 0
        else 0.0
    )
    return CheckResult(
        valid=True,
        n=n,
        wa=wa,
        utilization=utilization,
        set_area=problem.set_area,
        fabric_area=problem.fabric_area,
        errors=[],
    )


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Exact local checker for IT Hackathon 2026 fabric cutting layouts."
    )
    parser.add_argument("input_json", help="Path to problem input JSON file")
    parser.add_argument("output_json", help="Path to candidate solution JSON file")
    args = parser.parse_args(argv)

    result = check_solution(args.input_json, args.output_json)
    print(json.dumps(result.to_dict(), indent=2, ensure_ascii=False))
    return 0 if result.valid else 1


if __name__ == "__main__":
    sys.exit(main())

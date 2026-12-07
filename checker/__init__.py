"""Exact local geometric checker for IT Hackathon 2026 fabric cutting layouts."""

from checker.checker import (
    EPS,
    GAP,
    WA_TIE_EPS,
    CheckResult,
    CirclePiece,
    PolygonPiece,
    Problem,
    check_solution,
    circle_area,
    fit_rigid_transform,
    load_problem,
    polygon_area,
    signed_polygon_area,
)

__all__ = [
    "EPS",
    "GAP",
    "WA_TIE_EPS",
    "CheckResult",
    "CirclePiece",
    "PolygonPiece",
    "Problem",
    "check_solution",
    "circle_area",
    "fit_rigid_transform",
    "load_problem",
    "polygon_area",
    "signed_polygon_area",
]

import json
import math
from pathlib import Path

import pytest

from checker.checker import EPS, GAP, check_solution, load_problem

TESTS_DIR = Path(__file__).resolve().parent
SAMPLE_INPUT_PATH = TESTS_DIR / "sample_input.json"


def _shift_verts(verts, dx, dy):
    return [[x + dx, y + dy] for x, y in verts]


def test_empty_placements_valid():
    problem = load_problem(SAMPLE_INPUT_PATH)
    res = check_solution(problem, {"placements": []})
    assert res.valid is True
    assert res.n == 0
    assert res.wa == pytest.approx(6000 * 1500)
    assert res.utilization == 0.0
    assert res.errors == []


def test_official_prompt_n1_example():
    problem = load_problem(SAMPLE_INPUT_PATH)
    sol = {
        "placements": [
            {
                "set_id": 1,
                "piece_id": "R1",
                "vertices": [[0, 0], [60, 0], [60, 80], [0, 80]],
            },
            {
                "set_id": 1,
                "piece_id": "R1",
                "vertices": [[180, 0], [180, 60], [100, 60], [100, 0]],
            },
            {"set_id": 1, "piece_id": "C1", "center": [260, 50]},
        ]
    }
    res = check_solution(problem, sol)
    expected_set_area = 2 * (60 * 80) + math.pi * 50 * 50
    assert res.valid is True
    assert res.n == 1
    assert res.set_area == pytest.approx(expected_set_area)
    assert res.wa == pytest.approx(6000 * 1500 - expected_set_area)
    assert res.utilization == pytest.approx(expected_set_area / (6000 * 1500))
    assert res.errors == []


def test_official_prompt_n2_example():
    problem = load_problem(SAMPLE_INPUT_PATH)
    sol = {
        "placements": [
            {
                "set_id": 1,
                "piece_id": "R1",
                "vertices": [[0, 0], [60, 0], [60, 80], [0, 80]],
            },
            {
                "set_id": 1,
                "piece_id": "R1",
                "vertices": [[180, 0], [180, 60], [100, 60], [100, 0]],
            },
            {"set_id": 1, "piece_id": "C1", "center": [260, 50]},
            {
                "set_id": 2,
                "piece_id": "R1",
                "vertices": [[400, 0], [460, 0], [460, 80], [400, 80]],
            },
            {
                "set_id": 2,
                "piece_id": "R1",
                "vertices": [[580, 0], [580, 60], [500, 60], [500, 0]],
            },
            {"set_id": 2, "piece_id": "C1", "center": [660, 50]},
        ]
    }
    res = check_solution(problem, sol)
    expected_set_area = 2 * (60 * 80) + math.pi * 50 * 50
    assert res.valid is True
    assert res.n == 2
    assert res.wa == pytest.approx(6000 * 1500 - 2 * expected_set_area)
    assert res.errors == []


def test_mirror_reflection_rejected():
    # Asymmetric L-shape so reflection is NOT a rotation
    problem = {
        "L": 500,
        "W": 500,
        "pieces": [
            {
                "id": "L1",
                "quantity": 1,
                "vertices": [[0, 0], [40, 0], [40, 10], [10, 10], [10, 60], [0, 60]],
            }
        ],
    }
    # Mirror across x-axis shifted into fabric: y -> -y + 100 (and reverse order? test both same & reversed)
    mirrored = [[0, 100], [40, 100], [40, 90], [10, 90], [10, 40], [0, 40]]
    res = check_solution(
        problem, {"placements": [{"set_id": 1, "piece_id": "L1", "vertices": mirrored}]}
    )
    assert res.valid is False
    assert res.n == 0
    assert res.wa == 500 * 500
    assert any("rigid transform mismatch" in e for e in res.errors)


def test_scaled_polygon_rejected():
    problem = {
        "L": 500,
        "W": 500,
        "pieces": [
            {"id": "P", "quantity": 1, "vertices": [[0, 0], [50, 0], [50, 50], [0, 50]]}
        ],
    }
    scaled = [[x * 1.001, y * 1.001] for x, y in [[0, 0], [50, 0], [50, 50], [0, 50]]]
    res = check_solution(
        problem, {"placements": [{"set_id": 1, "piece_id": "P", "vertices": scaled}]}
    )
    assert res.valid is False
    assert any("rigid transform mismatch" in e for e in res.errors)


def test_missing_or_permuted_vertex_rejected():
    problem = {
        "L": 500,
        "W": 500,
        "pieces": [
            {"id": "P", "quantity": 1, "vertices": [[0, 0], [60, 0], [60, 80], [0, 80]]}
        ],
    }
    # Missing vertex
    res_missing = check_solution(
        problem,
        {
            "placements": [
                {"set_id": 1, "piece_id": "P", "vertices": [[0, 0], [60, 0], [60, 80]]}
            ]
        },
    )
    assert res_missing.valid is False
    assert any("expected 4 vertices" in e for e in res_missing.errors)

    # Permuted vertex order (reversed / CW instead of CCW)
    res_perm = check_solution(
        problem,
        {
            "placements": [
                {
                    "set_id": 1,
                    "piece_id": "P",
                    "vertices": [[0, 0], [0, 80], [60, 80], [60, 0]],
                }
            ]
        },
    )
    assert res_perm.valid is False
    assert any("rigid transform mismatch" in e for e in res_perm.errors)


def test_polygon_boundary_tolerance():
    problem = {
        "L": 100,
        "W": 100,
        "pieces": [
            {"id": "P", "quantity": 1, "vertices": [[0, 0], [50, 0], [50, 50], [0, 50]]}
        ],
    }
    # Touching boundary exactly at L=100, W=100 -> valid
    res_touch = check_solution(
        problem,
        {
            "placements": [
                {
                    "set_id": 1,
                    "piece_id": "P",
                    "vertices": [[50, 50], [100, 50], [100, 100], [50, 100]],
                }
            ]
        },
    )
    assert res_touch.valid is True

    # Out of bounds by 2 * EPS -> invalid
    res_oob_neg = check_solution(
        problem,
        {
            "placements": [
                {
                    "set_id": 1,
                    "piece_id": "P",
                    "vertices": _shift_verts(
                        [[0, 0], [50, 0], [50, 50], [0, 50]], -2 * EPS, 0.0
                    ),
                }
            ]
        },
    )
    assert res_oob_neg.valid is False
    assert any("outside" in e for e in res_oob_neg.errors)

    res_oob_pos = check_solution(
        problem,
        {
            "placements": [
                {
                    "set_id": 1,
                    "piece_id": "P",
                    "vertices": _shift_verts(
                        [[0, 0], [50, 0], [50, 50], [0, 50]], 50 + 2 * EPS, 0.0
                    ),
                }
            ]
        },
    )
    assert res_oob_pos.valid is False
    assert any("outside" in e for e in res_oob_pos.errors)


def test_circle_boundary_tolerance():
    problem = {
        "L": 100,
        "W": 100,
        "pieces": [{"id": "C", "quantity": 1, "radius": 20}],
    }
    # Touching (0, 0) corner exactly
    assert (
        check_solution(
            problem, {"placements": [{"set_id": 1, "piece_id": "C", "center": [20, 20]}]}
        ).valid
        is True
    )
    # Out of bounds by 2 * EPS
    res_oob = check_solution(
        problem,
        {
            "placements": [
                {"set_id": 1, "piece_id": "C", "center": [80 + 2 * EPS, 50]}
            ]
        },
    )
    assert res_oob.valid is False
    assert any("outside fabric" in e for e in res_oob.errors)


def test_kerf_gap_all_three_pair_types():
    # 1) Polygon - Polygon
    p_prob = {
        "L": 500,
        "W": 500,
        "pieces": [
            {"id": "S", "quantity": 2, "vertices": [[0, 0], [20, 0], [20, 20], [0, 20]]}
        ],
    }
    sq = [[0, 0], [20, 0], [20, 20], [0, 20]]
    # Exact 1.0 gap -> valid
    assert (
        check_solution(
            p_prob,
            {
                "placements": [
                    {"set_id": 1, "piece_id": "S", "vertices": sq},
                    {"set_id": 1, "piece_id": "S", "vertices": _shift_verts(sq, 21.0, 0)},
                ]
            },
        ).valid
        is True
    )
    # 1.0 - 0.5*EPS (within EPS) -> valid
    assert (
        check_solution(
            p_prob,
            {
                "placements": [
                    {"set_id": 1, "piece_id": "S", "vertices": sq},
                    {
                        "set_id": 1,
                        "piece_id": "S",
                        "vertices": _shift_verts(sq, 21.0 - 0.5 * EPS, 0),
                    },
                ]
            },
        ).valid
        is True
    )
    # 1.0 - 2*EPS -> invalid
    assert (
        check_solution(
            p_prob,
            {
                "placements": [
                    {"set_id": 1, "piece_id": "S", "vertices": sq},
                    {
                        "set_id": 1,
                        "piece_id": "S",
                        "vertices": _shift_verts(sq, 21.0 - 2 * EPS, 0),
                    },
                ]
            },
        ).valid
        is False
    )

    # 2) Polygon - Circle
    pc_prob = {
        "L": 500,
        "W": 500,
        "pieces": [
            {"id": "S", "quantity": 1, "vertices": sq},
            {"id": "C", "quantity": 1, "radius": 10},
        ],
    }
    # S has x in [0, 20]; C has r=10 so center x=31 => gap = (31 - 10) - 20 = 1.0
    assert (
        check_solution(
            pc_prob,
            {
                "placements": [
                    {"set_id": 1, "piece_id": "S", "vertices": sq},
                    {"set_id": 1, "piece_id": "C", "center": [31.0, 10.0]},
                ]
            },
        ).valid
        is True
    )
    assert (
        check_solution(
            pc_prob,
            {
                "placements": [
                    {"set_id": 1, "piece_id": "S", "vertices": sq},
                    {"set_id": 1, "piece_id": "C", "center": [31.0 - 0.5 * EPS, 10.0]},
                ]
            },
        ).valid
        is True
    )
    assert (
        check_solution(
            pc_prob,
            {
                "placements": [
                    {"set_id": 1, "piece_id": "S", "vertices": sq},
                    {"set_id": 1, "piece_id": "C", "center": [31.0 - 2 * EPS, 10.0]},
                ]
            },
        ).valid
        is False
    )

    # 3) Circle - Circle
    cc_prob = {
        "L": 500,
        "W": 500,
        "pieces": [{"id": "C", "quantity": 2, "radius": 10}],
    }
    # r1 + r2 + GAP = 21.0
    assert (
        check_solution(
            cc_prob,
            {
                "placements": [
                    {"set_id": 1, "piece_id": "C", "center": [20.0, 20.0]},
                    {"set_id": 1, "piece_id": "C", "center": [41.0, 20.0]},
                ]
            },
        ).valid
        is True
    )
    assert (
        check_solution(
            cc_prob,
            {
                "placements": [
                    {"set_id": 1, "piece_id": "C", "center": [20.0, 20.0]},
                    {"set_id": 1, "piece_id": "C", "center": [41.0 - 0.5 * EPS, 20.0]},
                ]
            },
        ).valid
        is True
    )
    assert (
        check_solution(
            cc_prob,
            {
                "placements": [
                    {"set_id": 1, "piece_id": "C", "center": [20.0, 20.0]},
                    {"set_id": 1, "piece_id": "C", "center": [41.0 - 2 * EPS, 20.0]},
                ]
            },
        ).valid
        is False
    )


def test_concave_l_shape_nesting_valid_and_invalid():
    l_verts = [[0, 0], [50, 0], [50, 10], [10, 10], [10, 50], [0, 50]]
    small_verts = [[0, 0], [20, 0], [20, 20], [0, 20]]
    problem = {
        "L": 200,
        "W": 200,
        "pieces": [
            {"id": "L", "quantity": 1, "vertices": l_verts},
            {"id": "B", "quantity": 1, "vertices": small_verts},
        ],
    }
    # Inside concavity: x >= 11, y >= 11 -> exact 1.0 gap from inner walls x=10 and y=10
    res_valid = check_solution(
        problem,
        {
            "placements": [
                {"set_id": 1, "piece_id": "L", "vertices": l_verts},
                {"set_id": 1, "piece_id": "B", "vertices": _shift_verts(small_verts, 11, 11)},
            ]
        },
    )
    assert res_valid.valid is True

    # Too close to inner wall (x=10.5 -> gap 0.5 < 1.0)
    res_close = check_solution(
        problem,
        {
            "placements": [
                {"set_id": 1, "piece_id": "L", "vertices": l_verts},
                {"set_id": 1, "piece_id": "B", "vertices": _shift_verts(small_verts, 10.5, 11)},
            ]
        },
    )
    assert res_close.valid is False
    assert any("Kerf gap violation" in e for e in res_close.errors)


def test_incomplete_set_invalidates_entire_solution():
    problem = load_problem(SAMPLE_INPUT_PATH)
    sol = {
        "placements": [
            # Set 1 complete
            {
                "set_id": 1,
                "piece_id": "R1",
                "vertices": [[0, 0], [60, 0], [60, 80], [0, 80]],
            },
            {
                "set_id": 1,
                "piece_id": "R1",
                "vertices": [[180, 0], [180, 60], [100, 60], [100, 0]],
            },
            {"set_id": 1, "piece_id": "C1", "center": [260, 50]},
            # Set 2 missing C1
            {
                "set_id": 2,
                "piece_id": "R1",
                "vertices": [[400, 0], [460, 0], [460, 80], [400, 80]],
            },
            {
                "set_id": 2,
                "piece_id": "R1",
                "vertices": [[580, 0], [580, 60], [500, 60], [500, 0]],
            },
        ]
    }
    res = check_solution(problem, sol)
    assert res.valid is False
    assert res.n == 0
    assert res.wa == pytest.approx(6000 * 1500)
    assert any("Set 2" in e and "C1" in e for e in res.errors)


def test_polygon_inside_polygon_rejected():
    outer = [[0, 0], [100, 0], [100, 100], [0, 100]]
    inner = [[20, 20], [40, 20], [40, 40], [20, 40]]
    problem = {
        "L": 200,
        "W": 200,
        "pieces": [
            {"id": "OUT", "quantity": 1, "vertices": outer},
            {"id": "IN", "quantity": 1, "vertices": inner},
        ],
    }
    res = check_solution(
        problem,
        {
            "placements": [
                {"set_id": 1, "piece_id": "OUT", "vertices": outer},
                {"set_id": 1, "piece_id": "IN", "vertices": inner},
            ]
        },
    )
    assert res.valid is False
    assert any("Kerf gap violation" in e for e in res.errors)

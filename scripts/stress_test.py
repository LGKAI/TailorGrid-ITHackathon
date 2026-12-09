"""Synthetic stress test suite for TailorGrid solver & both checkers.

Covers edge cases absent from data/train/:
1. 256-vertex concave gear/star polygons (max spec vertex count).
2. Mixed circles (radius) + concave L-shaped polygons.
3. Long slender pieces near W = 1500 mm (1460 mm x 55 mm).
4. Impossible piece (circle radius 800 mm -> diameter 1600 > 1500, must return valid n = 0).
"""

import json
import math
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
SUFFIX = ".exe" if os.name == "nt" else ""
SOLVER = REPO / "build" / f"nfp_clipper_solver{SUFFIX}"
CPP_CHECKER = REPO / "build" / f"checker{SUFFIX}"


def make_concave_gear(n_verts: int, r_outer: float, r_inner: float):
    pts = []
    for i in range(n_verts):
        ang = 2.0 * math.pi * i / n_verts
        r = r_outer if (i % 2 == 0) else r_inner
        pts.append([round(r * math.cos(ang), 4), round(r * math.sin(ang), 4)])
    return pts


def make_l_shape(w: float, h: float, t: float):
    return [[0.0, 0.0], [w, 0.0], [w, t], [t, t], [t, h], [0.0, h]]


def build_stress_cases():
    return {
        "stress_256_vertices": {
            "L": 6000,
            "W": 1500,
            "pieces": [
                {"id": "gear_256", "quantity": 2, "vertices": make_concave_gear(256, 220.0, 155.0)},
                {"id": "star_128", "quantity": 2, "vertices": make_concave_gear(128, 160.0, 105.0)},
                {"id": "l_brace", "quantity": 2, "vertices": make_l_shape(240.0, 200.0, 65.0)},
            ],
        },
        "stress_circles_mixed": {
            "L": 6000,
            "W": 1500,
            "pieces": [
                {"id": "disc_lg", "quantity": 2, "radius": 130},
                {"id": "disc_md", "quantity": 3, "radius": 85},
                {"id": "disc_sm", "quantity": 4, "radius": 45},
                {"id": "l_hook", "quantity": 2, "vertices": make_l_shape(260.0, 210.0, 70.0)},
            ],
        },
        "stress_long_slender": {
            "L": 6000,
            "W": 1500,
            "pieces": [
                {"id": "bar_1460", "quantity": 2, "vertices": [[0.0, 0.0], [1460.0, 0.0], [1460.0, 55.0], [0.0, 55.0]]},
                {"id": "l_notch", "quantity": 3, "vertices": make_l_shape(320.0, 180.0, 60.0)},
                {"id": "pin_circ", "quantity": 4, "radius": 35},
            ],
        },
        "stress_impossible": {
            "L": 6000,
            "W": 1500,
            "pieces": [
                {"id": "giant_disc", "quantity": 1, "radius": 800},
            ],
        },
    }


def main() -> int:
    cases = build_stress_cases()
    all_ok = True
    print(f"{'Case':<22} {'C++':<5} {'Py':<5} {'n':<4} {'Util%':<7} {'MinGap':<8} {'Time(s)':<7}")
    print("-" * 66)

    with tempfile.TemporaryDirectory() as td:
        for name, data in cases.items():
            in_p = Path(td) / f"{name}.in.json"
            out_p = Path(td) / f"{name}.out.json"
            in_p.write_text(json.dumps(data), encoding="utf-8")

            budget = 5.0 if name != "stress_impossible" else 2.0
            t0 = time.perf_counter()
            sr = subprocess.run([str(SOLVER), str(in_p), str(out_p), str(budget)], capture_output=True, text=True)
            dt = time.perf_counter() - t0
            if sr.returncode != 0 or not out_p.exists():
                print(f"{name:<22} ERR   ERR   0    0.0%    -        {dt:.2f}s | {sr.stderr.strip()}")
                all_ok = False
                continue

            cr = subprocess.run([str(CPP_CHECKER), str(in_p), str(out_p)], capture_output=True, text=True)
            cchk = json.loads(cr.stdout)

            pr = subprocess.run(
                [sys.executable, "-m", "checker.checker", str(in_p), str(out_p)],
                capture_output=True, text=True, cwd=str(REPO),
            )
            if not pr.stdout.strip():
                print(f"{name:<22} {'OK' if cchk['valid'] else 'FAIL':<5} ERR   {cchk['n']:<4d} | Py stderr: {pr.stderr.strip()}")
                all_ok = False
                continue
            pchk = json.loads(pr.stdout)

            ok_cpp = bool(cchk["valid"])
            ok_py = bool(pchk["valid"])
            n = int(cchk["n"])
            expect_pos = (name != "stress_impossible")
            case_pass = ok_cpp and ok_py and (n > 0 if expect_pos else n == 0)
            if not case_pass:
                all_ok = False

            print(
                f"{name:<22} {'OK' if ok_cpp else 'FAIL':<5} {'OK' if ok_py else 'FAIL':<5} "
                f"{n:<4d} {cchk['utilization']*100:5.1f}%  {cchk['min_gap']:7.4f}  {dt:6.2f}s"
            )
            if not case_pass:
                print("   C++ errors:", cchk.get("errors", [])[:2])
                print("   Py  errors:", pchk.get("errors", [])[:2])

    print("-" * 66)
    print("STRESS SUITE:", "ALL PASSED!" if all_ok else "FAILED!")
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())

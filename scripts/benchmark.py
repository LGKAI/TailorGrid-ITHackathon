import argparse
import csv
import glob
import json
import math
import os
import subprocess
import sys
import tempfile
import time


def poly_area(pts):
    s = 0.0
    n = len(pts)
    for i in range(n):
        x1, y1 = pts[i]
        x2, y2 = pts[(i + 1) % n]
        s += x1 * y2 - x2 * y1
    return abs(s) * 0.5


def compute_ub(in_path):
    d = json.load(open(in_path, encoding="utf-8"))
    L, W = d["L"], d["W"]
    area_set = 0.0
    for p in d["pieces"]:
        if "radius" in p:
            a = math.pi * p["radius"] ** 2
        else:
            a = poly_area(p["vertices"])
        area_set += p["quantity"] * a
    return int((L * W) // area_set), area_set, L, W


def render_svg(in_path, out_path, svg_path):
    din = json.load(open(in_path, encoding="utf-8"))
    dout = json.load(open(out_path, encoding="utf-8"))
    L, W = din["L"], din["W"]
    radii = {p["id"]: p.get("radius", 0) for p in din["pieces"]}
    colors = [
        "#3b82f6", "#ef4444", "#10b981", "#f59e0b", "#8b5cf6", "#ec4899",
        "#06b6d4", "#84cc16", "#f97316", "#6366f1", "#14b8a6", "#e11d48",
        "#0ea5e9", "#a855f7", "#22c55e", "#eab308",
    ]
    pid_color = {p["id"]: colors[i % len(colors)] for i, p in enumerate(din["pieces"])}
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="-20 -20 {L + 40} {W + 40}" width="1200" height="{int(1200 * W / L)}">',
        f'<rect x="0" y="0" width="{L}" height="{W}" fill="#f8fafc" stroke="#0f172a" stroke-width="4"/>',
    ]
    for pl in dout.get("placements", []):
        col = pid_color.get(pl["piece_id"], "#64748b")
        if "center" in pl:
            cx, cy = pl["center"]
            r = radii[pl["piece_id"]]
            lines.append(f'<circle cx="{cx:.3f}" cy="{W - cy:.3f}" r="{r}" fill="{col}" fill-opacity="0.65" stroke="#0f172a" stroke-width="1"/>')
        else:
            pts = " ".join(f"{x:.3f},{W - y:.3f}" for x, y in pl["vertices"])
            lines.append(f'<polygon points="{pts}" fill="{col}" fill-opacity="0.65" stroke="#0f172a" stroke-width="1"/>')
    lines.append("</svg>")
    with open(svg_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--suite", choices=["val100", "worst20"], help="Replay a Quality v7 file list")
    ap.add_argument("--count", type=int, help="Limit selected files (default: entire suite or 20 samples)")
    ap.add_argument("--time", type=float, default=5.0, help="Time limit per test (sec)")
    ap.add_argument("--stride", type=int, help="Stride through train files (default: 50)")
    ap.add_argument("--svg", type=str, default="", help="Optional SVG output path for first test")
    ap.add_argument("--solver", type=str, default="", help="Optional custom solver executable path")
    args = ap.parse_args()

    repo = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    build_dir = os.path.join(repo, "build")
    suffix = ".exe" if os.name == "nt" else ""
    solver = args.solver or os.path.join(build_dir, f"nfp_clipper_solver{suffix}")
    checker = os.path.join(build_dir, f"checker{suffix}")
    files = sorted(glob.glob(os.path.join(repo, "data", "train", "*.json")))
    if args.count is not None and args.count < 1:
        ap.error("--count must be positive")
    if args.suite:
        if args.stride is not None:
            ap.error("--suite uses a fixed list and cannot be combined with --stride")
        manifest = {"val100": "val100_15s.csv", "worst20": "worst20_30s.csv"}[args.suite]
        by_name = {os.path.basename(path): path for path in files}
        with open(os.path.join(repo, "bench", "kaggle_quality_v7", manifest), encoding="utf-8-sig", newline="") as f:
            selected = [by_name[row["file"]] for row in csv.DictReader(f)][:args.count]
    else:
        if args.stride is not None and args.stride < 1:
            ap.error("--stride must be positive")
        selected = files[::args.stride or 50][:args.count or 20]
    if not selected:
        ap.error("No input files selected")

    valid_cnt = 0
    total_n = 0
    total_ub = 0
    total_util = 0.0
    total_time = 0.0
    total_wa = 0.0

    print(f"Benchmarking {len(selected)} files (time_limit={args.time}s each)...")
    print(f"{'File':<16} {'Valid':<6} {'n / UB':<10} {'n/UB':<7} {'Util%':<7} {'MinGap':<8} {'Time(s)':<7}")
    print("-" * 68)

    with tempfile.TemporaryDirectory() as td:
        for idx, fp in enumerate(selected):
            name = os.path.basename(fp)
            out_path = os.path.join(td, name + ".out.json")
            ub, area_set, L, W = compute_ub(fp)

            t0 = time.perf_counter()
            sr = subprocess.run([solver, fp, out_path, str(args.time)], capture_output=True, text=True)
            dt = time.perf_counter() - t0

            if sr.returncode != 0 or not os.path.exists(out_path):
                print(f"{name:<16} ERR    0 / {ub:<6} 0.0%    0.0%    -        {dt:.2f}s | {sr.stderr.strip()}")
                total_wa += L * W
                total_ub += ub
                total_time += dt
                continue

            cr = subprocess.run([checker, fp, out_path], capture_output=True, text=True)
            chk = json.loads(cr.stdout)
            ok = chk["valid"]
            n = chk["n"]
            util = chk["utilization"] * 100.0
            mg = chk["min_gap"]

            if ok:
                valid_cnt += 1
            total_n += n
            total_ub += ub
            total_util += util
            total_time += dt
            total_wa += chk["waste_area"]

            print(f"{name:<16} {'OK' if ok else 'FAIL':<6} {n:>2d} / {ub:<4d} {100.0 * n / max(1, ub):5.1f}%  {util:5.1f}%  {mg:7.4f}  {dt:6.2f}s", flush=True)
            if not ok:
                print("   Errors:", chk["errors"][:3])
            if idx == 0 and args.svg and ok:
                render_svg(fp, out_path, args.svg)
                print(f"   Saved SVG preview -> {args.svg}")

    m = len(selected)
    print("-" * 68)
    print(f"Summary ({m} files): Valid={valid_cnt}/{m} | Sets={total_n} | Avg n/UB={100.0 * total_n / max(1, total_ub):.1f}% "
          f"| Avg Util={total_util / m:.2f}% | Avg Time={total_time / m:.2f}s | Total WA={total_wa:,.0f} mm2")


if __name__ == "__main__":
    main()

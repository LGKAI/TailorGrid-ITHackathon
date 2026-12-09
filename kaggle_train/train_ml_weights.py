"""Offline training of TailorGrid 7-feature MLWeights on Kaggle CPU.

Trains on a stratified subset of set_000000..set_000699 and evaluates strictly
on held-out validation files from set_000700..set_000999 (overfit check).
Exports best ml_weights.json to /kaggle/working/ml_weights.json.
"""

import concurrent.futures
import glob
import json
import math
import os
import random
import subprocess
import tempfile
import time
from pathlib import Path

WORK = Path("/kaggle/working")
REPO = WORK / "TailorGrid-ITHackathon"
DATA_REPO = WORK / "ITHackathon"
CLIPPER_DIR = WORK / "Clipper2"

BASE_WEIGHTS = {
    "w_area": 2.50,
    "w_perim": 0.50,
    "w_concavity": 0.25,
    "w_irregular": 0.20,
    "w_elong": 0.15,
    "w_qty": 0.10,
    "w_radius": 0.25,
}


def run(cmd, cwd=None):
    print(f"$ {cmd}", flush=True)
    subprocess.run(cmd, shell=True, check=True, cwd=cwd)


def setup_and_build():
    if not REPO.exists():
        run(f"git clone --depth 1 https://github.com/LGKAI/TailorGrid-ITHackathon.git {REPO}")
    if not (REPO / "data" / "train").exists() or len(list((REPO / "data" / "train").glob("*.json"))) < 100:
        if not DATA_REPO.exists():
            run(f"git clone --depth 1 https://github.com/miqua2308/ITHackathon.git {DATA_REPO}")
    if not CLIPPER_DIR.exists():
        run(f"git clone https://github.com/AngusJohnson/Clipper2.git {CLIPPER_DIR}")
        run("git checkout 21ebba05db8894f0c7217ad35ea518080f324946", cwd=CLIPPER_DIR)

    build_dir = WORK / "build"
    build_dir.mkdir(exist_ok=True)
    c2_inc = CLIPPER_DIR / "CPP" / "Clipper2Lib" / "include"
    c2_src = CLIPPER_DIR / "CPP" / "Clipper2Lib" / "src"

    objs = []
    for name in ["clipper.engine.cpp", "clipper.offset.cpp", "clipper.rectclip.cpp", "clipper.triangulation.cpp"]:
        obj = build_dir / (name + ".o")
        if not obj.exists():
            run(f'g++ -O3 -std=c++17 -I"{c2_inc}" -c "{c2_src / name}" -o "{obj}"')
        objs.append(str(obj))

    solver_bin = build_dir / "nfp_clipper_solver"
    checker_bin = build_dir / "checker"
    run(f'g++ -O3 -std=c++17 -pthread -I"{c2_inc}" "{REPO / "solver" / "nfp_clipper_solver.cpp"}" '
        + " ".join(f'"{o}"' for o in objs) + f' -o "{solver_bin}"')
    run(f'g++ -O3 -std=c++17 "{REPO / "solver" / "checker.cpp"}" -o "{checker_bin}"')
    return solver_bin, checker_bin


def find_data_files():
    for d in [REPO / "data" / "train", DATA_REPO / "data" / "train", DATA_REPO / "train"]:
        if d.exists():
            files = sorted(glob.glob(str(d / "set_*.json")))
            if len(files) >= 100:
                return files
    raise RuntimeError("Could not locate data/train/set_*.json")


def eval_one(args):
    solver_bin, checker_bin, fp, weights_path, budget_s = args
    with tempfile.NamedTemporaryFile(suffix=".json", delete=False) as tf:
        out_path = tf.name
    try:
        sr = subprocess.run(
            [str(solver_bin), fp, out_path, str(budget_s), str(weights_path)],
            capture_output=True, text=True, timeout=budget_s + 20,
        )
        if sr.returncode != 0 or not os.path.exists(out_path):
            return 0.0, False
        cr = subprocess.run([str(checker_bin), fp, out_path], capture_output=True, text=True, timeout=30)
        chk = json.loads(cr.stdout)
        return (chk["utilization"] if chk["valid"] else 0.0), bool(chk["valid"])
    except Exception:
        return 0.0, False
    finally:
        if os.path.exists(out_path):
            os.remove(out_path)


def evaluate_weights(solver_bin, checker_bin, files, weights, budget_s=4.0, workers=2):
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False, encoding="utf-8") as wf:
        json.dump(weights, wf)
        wpath = wf.name
    try:
        tasks = [(solver_bin, checker_bin, fp, wpath, budget_s) for fp in files]
        utils = []
        valid_cnt = 0
        with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
            for u, ok in ex.map(eval_one, tasks):
                utils.append(u)
                if ok:
                    valid_cnt += 1
        return (sum(utils) / max(1, len(utils))), valid_cnt
    finally:
        if os.path.exists(wpath):
            os.remove(wpath)


def perturb(w, rng, scale=0.35):
    nw = dict(w)
    keys = list(nw.keys())
    k1 = rng.choice(keys)
    nw[k1] = max(0.0, round(nw[k1] * math.exp(rng.gauss(0.0, scale)) + rng.gauss(0.0, 0.05), 4))
    if rng.random() < 0.5:
        k2 = rng.choice(keys)
        nw[k2] = max(0.0, round(nw[k2] * math.exp(rng.gauss(0.0, scale * 0.6)), 4))
    return nw


def main():
    t0 = time.time()
    solver_bin, checker_bin = setup_and_build()
    all_files = find_data_files()
    print(f"Found {len(all_files)} dataset files.", flush=True)

    # Strict train/val split: train from [0..699], held-out val from [700..999]
    train_pool = all_files[:700]
    val_pool = all_files[700:]
    train_subset = train_pool[::28][:25]   # 25 stratified train files
    val_subset = val_pool[::12][:25]       # 25 held-out validation files

    rng = random.Random(20261209)
    best_w = dict(BASE_WEIGHTS)
    base_train, v0 = evaluate_weights(solver_bin, checker_bin, train_subset, best_w, budget_s=5.0, workers=2)
    best_train = base_train
    print(f"[Baseline] train_util={base_train*100:.2f}% (valid={v0}/{len(train_subset)})", flush=True)

    history = [{"step": 0, "train_util": base_train, "weights": dict(best_w)}]
    n_iters = 20
    for it in range(1, n_iters + 1):
        scale = 0.40 * (1.0 - 0.6 * it / n_iters)
        cand_w = perturb(best_w, rng, scale=scale)
        u, vc = evaluate_weights(solver_bin, checker_bin, train_subset, cand_w, budget_s=5.0, workers=2)
        improved = u > best_train + 1e-5 and vc == len(train_subset)
        print(f"[Iter {it:02d}/{n_iters}] cand_util={u*100:.2f}% best={best_train*100:.2f}% "
              f"{'IMPROVED!' if improved else ''}", flush=True)
        if improved:
            best_train = u
            best_w = cand_w
        history.append({"step": it, "train_util": u, "accepted": improved, "weights": cand_w})

    # Held-out validation check (overfit guard!)
    base_val, bv = evaluate_weights(solver_bin, checker_bin, val_subset, BASE_WEIGHTS, budget_s=8.0, workers=2)
    tuned_val, tv = evaluate_weights(solver_bin, checker_bin, val_subset, best_w, budget_s=8.0, workers=2)
    print(f"[Held-out Val 25 files @ 8s] baseline={base_val*100:.2f}% ({bv}/25) vs tuned={tuned_val*100:.2f}% ({tv}/25)", flush=True)

    final_w = best_w if (tuned_val >= base_val and tv == len(val_subset)) else BASE_WEIGHTS
    (WORK / "ml_weights.json").write_text(json.dumps(final_w, indent=2), encoding="utf-8")
    summary = {
        "elapsed_s": round(time.time() - t0, 1),
        "base_train_util": base_train,
        "best_train_util": best_train,
        "base_val_util": base_val,
        "tuned_val_util": tuned_val,
        "selected_tuned": (final_w is best_w),
        "final_weights": final_w,
        "history": history,
    }
    (WORK / "training_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("Saved /kaggle/working/ml_weights.json and training_summary.json", flush=True)


if __name__ == "__main__":
    main()

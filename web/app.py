"""TailorGrid Web Demo & Interactive SVG Cutting Layout Viewer.

Zero external dependencies (Python stdlib). Connects directly to the C++17
solver (build/nfp_clipper_solver) and exact vector checker (build/checker).
Run: uv run --locked python web/app.py
"""

from __future__ import annotations

import json
import os
import subprocess
import tempfile
import time
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
WEB_DIR = Path(__file__).resolve().parent
DATA_DIR = REPO / "data" / "train"
SUFFIX = ".exe" if os.name == "nt" else ""
SOLVER_BIN = REPO / "build" / f"nfp_clipper_solver{SUFFIX}"
CHECKER_BIN = REPO / "build" / f"checker{SUFFIX}"


class TailorGridHandler(BaseHTTPRequestHandler):
    def _send_json(self, status: int, payload: dict) -> None:
        raw = json.dumps(payload).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(raw)))
        self.end_headers()
        self.wfile.write(raw)

    def do_GET(self) -> None:
        if self.path in ("/", "/index.html"):
            html = (WEB_DIR / "index.html").read_bytes()
            self.send_response(200)
            self.send_header("Content-Type", "text/html; charset=utf-8")
            self.send_header("Content-Length", str(len(html)))
            self.end_headers()
            self.wfile.write(html)
            return

        if self.path == "/api/samples":
            samples = []
            if DATA_DIR.exists():
                all_files = sorted(p.name for p in DATA_DIR.glob("set_*.json"))
                samples = all_files[::50][:20]
            self._send_json(200, {"samples": samples, "solver_ready": SOLVER_BIN.exists()})
            return

        self.send_error(404, "Not found")

    def do_POST(self) -> None:
        if self.path != "/api/solve":
            self.send_error(404, "Not found")
            return

        try:
            length = int(self.headers.get("Content-Length", "0"))
            body = json.loads(self.rfile.read(length).decode("utf-8"))
            budget = float(body.get("time_limit", 10.0))
            budget = max(1.0, min(115.0, budget))

            if not SOLVER_BIN.exists() or not CHECKER_BIN.exists():
                self._send_json(500, {"error": "Solver binaries not found in build/. Compile C++ first."})
                return

            with tempfile.TemporaryDirectory() as td:
                td_p = Path(td)
                if "input_json" in body and body["input_json"]:
                    in_data = body["input_json"]
                    in_path = td_p / "uploaded.json"
                    in_path.write_text(json.dumps(in_data), encoding="utf-8")
                else:
                    sample_name = Path(str(body.get("sample", "set_000000.json"))).name
                    in_path = DATA_DIR / sample_name
                    if not in_path.exists():
                        self._send_json(400, {"error": f"Sample not found: {sample_name}"})
                        return
                    in_data = json.loads(in_path.read_text(encoding="utf-8"))

                out_path = td_p / "placements.json"
                t0 = time.perf_counter()
                sr = subprocess.run(
                    [str(SOLVER_BIN), str(in_path), str(out_path), str(budget)],
                    capture_output=True, text=True, timeout=budget + 30,
                )
                elapsed = time.perf_counter() - t0
                if sr.returncode != 0 or not out_path.exists():
                    self._send_json(500, {"error": sr.stderr or "Solver failed"})
                    return

                cr = subprocess.run(
                    [str(CHECKER_BIN), str(in_path), str(out_path)],
                    capture_output=True, text=True, timeout=30,
                )
                chk = json.loads(cr.stdout)
                out_data = json.loads(out_path.read_text(encoding="utf-8"))

            self._send_json(200, {
                "input": in_data,
                "output": out_data,
                "checker": chk,
                "solver_log": sr.stderr.strip(),
                "elapsed_s": round(elapsed, 3),
            })
        except Exception as exc:
            self._send_json(500, {"error": str(exc)})


def main() -> None:
    port = int(os.environ.get("PORT", "8080"))
    server = ThreadingHTTPServer(("127.0.0.1", port), TailorGridHandler)
    print(f"TailorGrid Web Demo running at http://127.0.0.1:{port}", flush=True)
    server.serve_forever()


if __name__ == "__main__":
    main()

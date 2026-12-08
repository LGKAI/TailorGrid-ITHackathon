# TailorGrid - IT Hackathon 2026

TailorGrid tối ưu sơ đồ cắt vải 2D để xếp được nhiều bộ rập hoàn chỉnh nhất có thể. Hiện có solver C++17, checker và công cụ benchmark. Giao diện web và API đang ở giai đoạn thiết kế.

## Cấu trúc thư mục

```text
TailorGrid-ITHackathon/
├── README.md
├── pyproject.toml             # Cấu hình Python và pytest
├── uv.lock                    # Phiên bản thư viện Python
├── solver/
│   ├── nfp_clipper_solver.cpp # Solver chính dùng Clipper2
│   ├── solver.cpp             # Solver bổ trợ
│   ├── checker.cpp            # Checker C++ dùng khi benchmark
│   └── mini_json.hpp           # Bộ đọc JSON dùng chung cho mã C++
├── checker/                   # Checker Python và các ca kiểm thử
├── backend/                   # Thiết kế API
├── frontend/                  # Thiết kế giao diện và trình xem SVG
├── scripts/                   # Benchmark và phân tích dữ liệu
├── data/train/                # 1.000 tệp JSON huấn luyện
└── docs/                      # Đề thi, thể lệ, biểu mẫu và báo cáo
```

Tài liệu dự án gồm [hướng dẫn chuẩn bị](docs/hackathon-preparation.md), [phân tích dữ liệu](docs/dataset-analysis.md) và [báo cáo kỹ thuật solver](docs/solver-technical-report.md).

## Cài đặt và biên dịch trên Windows

Cần Git, Python 3.11 trở lên, `uv` và trình biên dịch `g++` hỗ trợ C++17, ví dụ MinGW-w64. Chạy các lệnh sau trong PowerShell từ thư mục gốc. Lệnh clone Clipper2 chỉ cần chạy ở lần thiết lập đầu tiên.

```powershell
uv sync --locked
git clone --depth 1 https://github.com/AngusJohnson/Clipper2.git third_party/Clipper2
New-Item -ItemType Directory -Force build | Out-Null

$clipper = 'third_party/Clipper2/CPP/Clipper2Lib'
g++ -O3 -std=c++17 -pthread -I "$clipper/include" `
    solver/nfp_clipper_solver.cpp `
    "$clipper/src/clipper.engine.cpp" "$clipper/src/clipper.offset.cpp" `
    "$clipper/src/clipper.rectclip.cpp" "$clipper/src/clipper.triangulation.cpp" `
    -o build/nfp_clipper_solver.exe

g++ -O3 -std=c++17 solver/checker.cpp -o build/checker.exe
```

Git bỏ qua thư mục môi trường `.venv/`, thư viện tải về trong `third_party/` và kết quả sinh ra trong `build/`.

## Chạy solver và kiểm tra kết quả

```powershell
./build/nfp_clipper_solver.exe data/train/set_000000.json build/placements.json 10.0
./build/checker.exe data/train/set_000000.json build/placements.json
uv run --locked python -m checker.checker data/train/set_000000.json build/placements.json
```

Tham số cuối của solver là ngân sách tìm kiếm tính bằng giây. Kết quả `build/placements.json` chứa tọa độ các mảnh đã đặt. Hai checker cục bộ kiểm tra tính hợp lệ và báo số bộ hoàn chỉnh cùng diện tích vải thừa.

## Kiểm thử và benchmark

```powershell
uv run --locked pytest -q
uv run --locked python scripts/benchmark.py --count 3 --stride 100 --time 10.0 --svg build/preview.svg
uv run --locked python scripts/analyze_dataset.py
```

Benchmark chạy solver và checker C++ đã biên dịch trong `build/`. Tùy chọn `--svg` lưu sơ đồ của ca đầu tiên nếu kết quả hợp lệ. Script phân tích dữ liệu ghi báo cáo vào `docs/dataset-analysis.md`.

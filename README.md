# TailorGrid — IT Hackathon 2026

Bài thi của đội **Cơm Gà**: xếp nhiều bộ rập hoàn chỉnh nhất trên tấm vải 6000 × 1500 mm, cho phép xoay, không lật, giữ khe cắt tối thiểu 1 mm.

Hiện có solver C++17, checker Python/C++, benchmark và xuất SVG tĩnh. Chưa có API hoặc giao diện web.

## Cấu trúc

```text
solver/          # Hai solver, checker C++ và parser JSON dùng chung
checker/         # Checker Python và tests/
scripts/         # Benchmark, phân tích dữ liệu
data/train/      # 1.000 tệp JSON huấn luyện
docs/            # Hồ sơ, đề thi, thể lệ và báo cáo; giữ tên gốc
build/           # Binary, dependency và kết quả chạy; không commit
```

## Cài đặt và build

Cần Git, Python >= 3.11, uv, CMake >= 3.20 và MinGW-w64 (`g++`, `mingw32-make`) trong PATH. Chạy PowerShell tại thư mục gốc repo:

```powershell
uv sync --locked
cmake -S . -B build -G "MinGW Makefiles" -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release --parallel 4
```

CMake tự tải Clipper2 2.0.1 ở commit `21ebba05db8894f0c7217ad35ea518080f324946` vào `build/_deps/`. Cài đặt lần đầu cần mạng; solver chạy cục bộ. Clipper2 sử dụng [Boost Software License 1.0](https://github.com/AngusJohnson/Clipper2/blob/21ebba05db8894f0c7217ad35ea518080f324946/LICENSE).

## Chạy và kiểm tra

```powershell
./build/nfp_clipper_solver.exe data/train/set_000000.json build/placements.json 10
./build/checker.exe data/train/set_000000.json build/placements.json
uv run --locked python -m checker.checker data/train/set_000000.json build/placements.json
```

Đối số solver: `input.json output.json [thời_gian_giây]`, mặc định 15 giây. Solver bổ trợ là `./build/solver.exe`, dùng cùng đối số. Hai checker do đội tự viết; kết quả chính thức phụ thuộc checker của BTC.

## Kiểm thử và xem SVG

```powershell
uv run --locked pytest -q
uv run --locked python scripts/benchmark.py --count 3 --stride 100 --time 10 --svg build/preview.svg
uv run --locked python scripts/analyze_dataset.py
```

Mở `build/preview.svg` trong trình duyệt để xem sơ đồ. Script phân tích ghi vào [docs/dataset-analysis.md](docs/dataset-analysis.md). Xem thêm [chuẩn bị cuộc thi](docs/hackathon-preparation.md) và [báo cáo solver](docs/solver-technical-report.md).

Hồ sơ đội đã điền được giữ cục bộ và bỏ qua trong Git. Mục B3 hiện ghi chưa lập trình nên cần cập nhật trước khi nộp. Theo thể lệ, phần mã chuẩn bị trước và việc sử dụng AI cần được khai báo nếu dùng cho vòng chung kết.

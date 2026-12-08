# TailorGrid — IT Hackathon 2026

Đội **Cơm Gà** phát triển chương trình xếp rập 2D lên vải `6000 × 1500 mm`, tối đa hóa số bộ hoàn chỉnh và giảm vải thừa. Mảnh được xoay, không lật, cách nhau ít nhất `1 mm`.

Đây là kho chuẩn bị cho **vòng sơ loại**. Hiện chạy được bằng dòng lệnh: solver C++17, hai checker cục bộ, benchmark và xuất SVG. API và web mới ở mức kế hoạch.

## Tình trạng bài thi

Đọc [rà soát hồ sơ và tiến độ](docs/reports/submission-review.md) trước khi hoàn thiện bản nộp: B3 trong hồ sơ đăng ký hiện ghi chưa lập trình, trong khi mã nguồn đã có; số liệu dữ liệu thực tế khác mô tả trong đề. [Tài liệu gốc](docs/competition/) được giữ nguyên nội dung. Hồ sơ đã điền được lưu riêng tại `docs/team/`, không đưa lên Git.

## Cấu trúc

```text
cpp/
  solver/                  # nfp_solver.cpp chính; baseline_solver.cpp bổ trợ
  checker/main.cpp         # Checker C++ dùng cho benchmark
  common/mini_json.hpp     # Parser JSON dùng chung
checker/                   # Checker Python/Shapely, chạy bằng python -m
apps/
  api/                     # Kế hoạch API, chưa có dịch vụ chạy được
  web/                     # Kế hoạch web, chưa có ứng dụng chạy được
tests/checker/             # Kiểm thử và JSON ví dụ có hình tròn
scripts/                   # Benchmark và phân tích dữ liệu
data/train/                # 1.000 đầu vào huấn luyện
docs/
  competition/             # Đề, thể lệ, mẫu đăng ký nguyên bản
  team/                    # Hồ sơ đã điền cục bộ (bị Git bỏ qua)
  guides/                  # Hướng dẫn chuẩn bị
  reports/                 # Phân tích, báo cáo kỹ thuật, rà soát bài nộp
build/                     # Binary, dependency CMake (tự sinh, bỏ qua Git)
outputs/                   # JSON, SVG và log chạy thử (tự sinh, bỏ qua Git)
```

Tên thư mục dùng tiếng Anh chữ thường; tên nhiều từ dùng `kebab-case`, mã Python/C++ dùng `snake_case`. Mã C++ tập trung ở `cpp/`; các checker Python giữ package `checker` để chạy trực tiếp từ gốc repo.

## Cài đặt và build trên Windows

Cần Git, Python >= 3.11, [uv](https://docs.astral.sh/uv/getting-started/installation/), CMake >= 3.20 và MinGW-w64 (`g++`, `mingw32-make`) trong `PATH`. Chạy **PowerShell tại gốc repo**:

```powershell
git clone https://github.com/LGKAI/TailorGrid-ITHackathon.git
cd TailorGrid-ITHackathon
uv sync --locked
cmake -S . -B build -G "MinGW Makefiles" -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release --parallel 4
New-Item -ItemType Directory -Force outputs | Out-Null
```

CMake tải Clipper2 vào `build/_deps/`, cố định commit `21ebba05db8894f0c7217ad35ea518080f324946` (2.0.1). Cài đặt và cấu hình lần đầu cần mạng; chương trình solver chạy cục bộ, không cần mạng. Không cần clone thủ công vào `third_party/`.

Nếu đã có `build/` dùng generator khác, chọn một thư mục build mới và truyền `--solver` phù hợp khi benchmark. Với Visual Studio, bỏ `-G "MinGW Makefiles"` và vẫn build bằng `--config Release`.

## Chạy một bài và kiểm tra

```powershell
./build/nfp_clipper_solver.exe data/train/set_000000.json outputs/placements.json 10.0
./build/checker.exe data/train/set_000000.json outputs/placements.json
uv run --locked python -m checker.checker data/train/set_000000.json outputs/placements.json
```

Đối số: `input.json output.json [ngân_sách_giây]`, mặc định 15 giây. JSON đầu ra chứa `placements`, giữ đủ đỉnh gốc theo đúng thứ tự; hình tròn ghi `center`. Hai checker là công cụ đội tự viết; kết quả chính thức phụ thuộc checker của BTC. Python trả `wa`, C++ trả `waste_area`.

Thử solver bổ trợ bằng `./build/solver.exe` với cùng đối số. Ngân sách tìm kiếm không thay thế việc đo thời gian toàn tiến trình; nên chừa dư so với trần 120 giây của đề. Solver dùng heuristic góc hữu hạn, chưa bảo đảm tối ưu toàn cục.

## Kiểm thử, benchmark và SVG

```powershell
uv run --locked pytest -q
uv run --locked python scripts/benchmark.py --count 3 --stride 100 --time 10 --svg outputs/preview.svg
uv run --locked python scripts/benchmark.py --count 3 --stride 100 --time 10 --solver build/solver.exe
uv run --locked python scripts/analyze_dataset.py
```

Mở `outputs/preview.svg` trong trình duyệt để xem sơ đồ. Benchmark dùng checker C++; nên kiểm tra thêm các JSON quan trọng bằng checker Python. `n/UB` là tỷ lệ so với cận diện tích, không chứng minh đạt nghiệm tối ưu. Phân tích dữ liệu ghi lại `docs/reports/dataset-analysis.md`.

## Linux/macOS

Cần trình biên dịch C++17 và các công cụ tương tự. Từ gốc repo:

```sh
uv sync --locked
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 4
mkdir -p outputs
./build/nfp_clipper_solver data/train/set_000000.json outputs/placements.json 10
uv run --locked python -m checker.checker data/train/set_000000.json outputs/placements.json
uv run --locked pytest -q
```

Lệnh Windows đã được kiểm chứng trong đợt rà soát; Linux/macOS chưa được chạy tại máy này.

## Tài liệu

- [Bản đồ tài liệu](docs/README.md) và [chuẩn bị cuộc thi](docs/guides/hackathon-preparation.md).
- [Phân tích dữ liệu](docs/reports/dataset-analysis.md), [báo cáo solver](docs/reports/solver-technical-report.md).
- [Khai báo AI, mã có sẵn và tài nguyên](docs/reports/resource-declaration.md), [nguồn và giấy phép bên thứ ba](THIRD_PARTY_NOTICES.md).

Theo Điều 9–12 của thể lệ trong repo, vòng chung kết yêu cầu repo mới sau công bố đề, khai báo phần chuẩn bị trước và AI, README, slide tối đa 12 trang, video tối đa 3 phút, tag lúc hết giờ. Đây là yêu cầu cho vòng chung kết, không phải danh sách tài liệu bắt buộc của sơ loại.

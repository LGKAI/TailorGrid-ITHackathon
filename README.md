# TailorGrid — IT Hackathon 2026

Đội **Cơm Gà** xây dựng chương trình xếp nhiều bộ rập hoàn chỉnh nhất lên tấm vải 6000 × 1500 mm. Mảnh được xoay, không lật, giữ khoảng cách ít nhất 1 mm. Mục tiêu là giảm diện tích vải thừa `WA = L × W − n × A_bộ`.

Hiện có solver C++17 kết hợp NFP/Clipper2, GLS và MaxRects, hai checker cục bộ, công cụ benchmark, stress test và web demo xem sơ đồ SVG.

## Cấu trúc thư mục

```text
TailorGrid-ITHackathon/
├── CMakeLists.txt                    # Build ba chương trình C++ và tải Clipper2
├── pyproject.toml                   # Dependency Python và cấu hình pytest
├── uv.lock                          # Khóa phiên bản dependency Python
├── .gitignore
├── README.md
├── solver/
│   ├── nfp_clipper_solver.cpp       # Solver chính kết hợp nhiều hướng tìm kiếm
│   ├── solver.cpp                   # Điểm vào CLI của solver GLS bổ trợ
│   ├── gls_engine.hpp               # Thuật toán GLS dùng chung
│   ├── checker.cpp                  # Checker C++, đo cả min_gap toàn cục
│   └── mini_json.hpp                # Parser JSON dùng chung
├── checker/
│   ├── __init__.py
│   ├── checker.py                   # Checker Python/Shapely
│   └── tests/
│       ├── sample_input.json        # Ví dụ có đa giác và hình tròn
│       └── test_checker.py          # Unit test cho checker
├── scripts/
│   ├── benchmark.py                 # Đo solver trên các ca được chọn, xuất SVG
│   ├── stress_test.py               # Ca 256 đỉnh, hình tròn, mảnh dài, không vừa
│   └── analyze_dataset.py           # Phân tích toàn bộ dữ liệu huấn luyện
├── web/
│   ├── app.py                       # HTTP server Python, gọi solver và checker
│   └── index.html                   # Giao diện chọn JSON và xem/tải kết quả
├── kaggle_train/
│   ├── kernel-metadata.json         # Cấu hình script Kaggle
│   └── train_ml_weights.py          # Huấn luyện trọng số xếp hạng mảnh offline
├── data/
│   ├── README.md
│   └── train/
│       └── set_000000.json … set_000999.json
├── docs/
│   ├── 01 - Hồ sơ đăng ký IT Hackathon.doc
│   ├── 02 - Đề thi IT Hackathon 2026.docx
│   ├── 03 - Thể lệ IT Hackathon.docx
│   ├── dataset-analysis.md
│   ├── hackathon-preparation.md
│   └── solver-technical-report.md
├── build/                           # Sinh cục bộ, Git bỏ qua
│   ├── _deps/                       # Clipper2 do CMake tải và biên dịch
│   ├── CMakeFiles/                   # Cache và tệp phục vụ build
│   ├── nfp_clipper_solver.exe        # Solver chính trên Windows
│   ├── solver.exe                   # Solver bổ trợ trên Windows
│   └── checker.exe                  # Checker C++ trên Windows
└── .venv/                           # Môi trường Python cục bộ, Git bỏ qua
```

`build/` còn chứa các tệp cấu hình CMake và kết quả JSON/SVG khi chạy. Cache tải gói Python có thể nằm trong `build/uv-cache/` ở máy đã dùng cache này. Hồ sơ đăng ký đã điền của đội được lưu tại `docs/01 - Hồ sơ đăng ký IT hackathon - Cơm Gà.docx`.

## Cài đặt và build trên Windows

Cần Git, Python >= 3.11, uv, CMake >= 3.20 và MinGW-w64 với `g++`, `mingw32-make` trong `PATH`. Chạy PowerShell tại thư mục gốc dự án.

```powershell
uv sync --locked
cmake -S . -B build -G "MinGW Makefiles" -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release --parallel 4
```

CMake tự tải Clipper2 2.0.1 ở commit `21ebba05db8894f0c7217ad35ea518080f324946` vào `build/_deps/`. Cài đặt lần đầu cần mạng. Solver xử lý dữ liệu cục bộ khi chạy. Giấy phép Clipper2 nằm trong bản dependency tải về. [Boost Software License 1.0](https://github.com/AngusJohnson/Clipper2/blob/21ebba05db8894f0c7217ad35ea518080f324946/LICENSE).

Trên Linux/macOS, dùng trình biên dịch C++17 và bỏ `-G "MinGW Makefiles"`. Binary không có đuôi `.exe`. Các hướng dẫn đã được kiểm chứng trên Windows.

## Chạy một đầu vào

```powershell
./build/nfp_clipper_solver.exe data/train/set_000000.json build/placements.json 5
./build/checker.exe data/train/set_000000.json build/placements.json
uv run --locked python -m checker.checker data/train/set_000000.json build/placements.json
```

Đối số solver là `input.json output.json [ngân_sách_giây] [file_trọng_số.json]`. Ngân sách CLI mặc định là 15 giây. Khi có trọng số đã huấn luyện, truyền đường dẫn ở đối số cuối hoặc đặt tại `solver/ml_weights.json`. Khi thiếu tệp này, solver dùng trọng số có sẵn trong mã.

Solver bổ trợ chạy bằng `./build/solver.exe input.json output.json 5`. Đầu ra chứa `placements`, giữ nguyên số lượng và thứ tự đỉnh của đa giác gốc. Hai checker cục bộ kiểm tra lời giải và trả số bộ, vải thừa, tỷ lệ sử dụng cùng danh sách lỗi. Python dùng trường `wa`, C++ dùng `waste_area`. Kết quả chính thức do checker BTC quyết định.

Ngân sách là thời gian dành cho tìm kiếm. Thời gian toàn tiến trình có thể cao hơn và kết quả tìm kiếm đa luồng có thể dao động giữa các lần chạy.

## Web demo

```powershell
uv run --locked python web/app.py
```

Mở http://127.0.0.1:8080, chọn dữ liệu mẫu hoặc tải JSON, chỉnh ngân sách rồi bấm **Chạy Solver**. Giao diện mặc định 2 giây để chạy thử nhanh và cho tải JSON lời giải hoặc SVG. Có thể tăng ngân sách để tìm thêm phương án. Thời gian thực tế có thể vượt ngân sách tìm kiếm. Server dùng thư viện chuẩn Python, gọi binary trong `build/`. Dừng bằng **Ctrl+C**. Có thể đổi cổng bằng biến môi trường `PORT`.

## Kiểm thử và benchmark

```powershell
uv run --locked pytest -q
uv run --locked python scripts/stress_test.py
uv run --locked python scripts/benchmark.py --count 10 --stride 100 --time 5 --svg build/preview.svg
```

Benchmark trên chọn 10 ca `000000`, `000100`, …, `000900`. Mở `build/preview.svg` để xem sơ đồ ca đầu. Benchmark dùng checker C++, stress test dùng cả hai checker. `n/UB` là tỷ lệ so với cận diện tích và không chứng minh đạt nghiệm tối ưu. Có thể chọn solver bổ trợ bằng `--solver build/solver.exe`.

Để chạy solver trên toàn bộ 1.000 ca, dùng `--count 1000 --stride 1`. Với ngân sách 5 giây/ca, lượt này mất khoảng 83 phút cộng thời gian kiểm tra và khởi động tiến trình.

```powershell
uv run --locked python scripts/analyze_dataset.py
```

Lệnh phân tích ghi lại `docs/dataset-analysis.md` từ dữ liệu đầu vào, không chạy benchmark solver.

## Huấn luyện trọng số trên Kaggle

`kaggle_train/train_ml_weights.py` dành cho môi trường Kaggle CPU có bật Internet. Script mang theo một bản mã nguồn C++ nhúng, tải dữ liệu và Clipper2, rồi xuất `ml_weights.json` cùng `training_summary.json` vào `/kaggle/working/`. Bản nhúng là ảnh chụp mã nguồn tại thời điểm tạo script, có thể khác solver hiện tại. Repo chưa có trọng số đã huấn luyện để nạp mặc định.

## Tài liệu cuộc thi

Đề bài, thể lệ và mẫu đăng ký nằm trong `docs/`. Báo cáo kỹ thuật lưu số liệu của các đợt thử trước, cần đối chiếu phiên bản và ngân sách chạy khi so sánh. Mã chuẩn bị trước và việc sử dụng AI cần được khai báo theo yêu cầu BTC khi dùng cho vòng chung kết.

- [Chuẩn bị cuộc thi](docs/hackathon-preparation.md)
- [Phân tích dữ liệu](docs/dataset-analysis.md)
- [Báo cáo kỹ thuật solver](docs/solver-technical-report.md)

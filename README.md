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
│   ├── nfp_clipper_solver.cpp       # Solver chính (Quality v7: MaxRects + NFP + GLS)
│   ├── solver.cpp                   # Điểm vào CLI của solver GLS bổ trợ
│   ├── gls_engine.hpp               # Thuật toán GLS 24 góc dùng chung
│   ├── self_check.hpp               # Tự kiểm duyệt hình học nội bộ trước khi xuất JSON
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
│   └── index.html                   # Giao diện chọn JSON, xem SVG và ước tính ROI
├── bench/
│   ├── full1000_2s.csv              # Đánh giá đủ 1.000 ca công khai (2s/ca, 2 checker)
│   ├── scanline.csv                 # Ba lượt đo bản quét lát cắt trên 120 tệp
│   ├── paired_1s.csv                # So sánh v7 và bản mới trên cùng máy Windows
│   └── kaggle_quality_v7/           # Nhật ký benchmark 100 ca held-out và 20 ca khó
├── data/
│   ├── README.md
│   └── train/
│       └── set_000000.json … set_000999.json
├── docs/
│   ├── 01 - Hồ sơ đăng ký IT Hackathon.doc
│   ├── Hồ sơ đăng ký IT hackathon - Cơm Gà.docx
│   ├── 02 - Đề thi IT Hackathon 2026.docx
│   ├── 03 - Thể lệ IT Hackathon.docx
│   ├── dataset-analysis.md
│   ├── hackathon-preparation.md
│   ├── solver-improvement-directions.md
│   └── solver-technical-report.md
├── build/                           # Sinh cục bộ, Git bỏ qua
│   ├── _deps/                       # Clipper2 do CMake tải và biên dịch
│   ├── CMakeFiles/                   # Cache và tệp phục vụ build
│   ├── nfp_clipper_solver.exe        # Solver chính trên Windows
│   ├── solver.exe                   # Solver bổ trợ trên Windows
│   └── checker.exe                  # Checker C++ trên Windows
└── .venv/                           # Môi trường Python cục bộ, Git bỏ qua
```

`build/` còn chứa các tệp cấu hình CMake và kết quả JSON/SVG khi chạy thử.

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

Mở http://127.0.0.1:8080, chọn dữ liệu mẫu hoặc tải JSON, chọn động cơ thuật toán (Portfolio hoặc GLS), chỉnh ngân sách rồi bấm **Chạy Solver**. Giao diện mặc định 10 giây và cho tải JSON lời giải, SVG hoặc báo cáo CSV cùng ước tính tiết kiệm vải (ROI). Thời gian thực tế có thể vượt ngân sách tìm kiếm. Server dùng thư viện chuẩn Python, gọi binary trong `build/`. Dừng bằng **Ctrl+C**. Có thể đổi cổng bằng biến môi trường `PORT`.

## Kiểm thử và benchmark

Trên Windows, bản nâng cấp **Spoon-Stack Strip 0° + Quét lát cắt NFP song song + Nén X+Y đa chiến lược song song** đạt **81,02% trên val100** (`1.911` bộ, tổng WA `170.814.356 mm²`, trung bình `1,25s/ca`, `0` ca tụt) và **76,12% trên worst20** (`170` bộ, trung bình `1,33s/ca`) ở ngân sách 2 giây/ca. Ở lượt chạy trước đó trên **đủ 1.000/1.000 ca công khai** (`2s/ca`, chạy song song 2 tiến trình × tối đa 6 luồng trong 12,31 phút, kiểm chứng chéo bằng cả checker C++ và Python/Shapely), solver đạt **1.000/1.000 hợp lệ (`0` ca lỗi, `0` ca `n = 0`)**, tổng **18.708 bộ** (`+290` bộ so với bản `49a7bce`), hiệu suất trung bình **80,61%** (trung vị **80,93%**, biên độ **67,98%–89,99%**, `597/1.000` ca đạt ≥ 80%, tổng WA **1.745.474.275 mm²**, `min_gap` nhỏ nhất `1,0088 mm`), thời gian trung bình **1,05 giây/ca** (trung vị **0,92 giây**, P95 **2,23 giây**, tối đa **2,46 giây**); riêng **880 ca chưa từng dùng khi tinh chỉnh (`unseen880`)** đạt **80,67%** (trung vị **80,95%**, `16.629` bộ). Xem [nhật ký 1.000 ca](bench/full1000_2s.csv), [nhật ký 120 ca](bench/scanline.csv) và [hồ sơ Cơm Gà](<docs/Hồ sơ đăng ký IT hackathon - Cơm Gà.docx>). Đây là số liệu trên dữ liệu công khai. Để chạy lại, dùng lệnh sau và thay `val100` bằng `worst20` khi cần.

```powershell
uv run --locked python scripts/benchmark.py --suite val100 --time 2
```

```powershell
uv run --locked pytest -q
uv run --locked python scripts/stress_test.py
uv run --locked python scripts/benchmark.py --count 10 --stride 100 --time 5 --svg build/preview.svg
```

Benchmark trên chọn 10 ca `000000`, `000100`, …, `000900`. Mở `build/preview.svg` để xem sơ đồ ca đầu. Benchmark dùng checker C++, stress test dùng cả hai checker. `n/UB` là tỷ lệ so với cận diện tích và không chứng minh đạt nghiệm tối ưu. Có thể chọn solver bổ trợ bằng `--solver build/solver.exe`.

Để đo trên đúng danh sách tệp trong báo cáo Quality v7, chạy hai lệnh sau từ thư mục gốc. Thay `--time` để so sánh các phiên bản ở cùng ngân sách.

```powershell
uv run --locked python scripts/benchmark.py --suite val100 --time 15
uv run --locked python scripts/benchmark.py --suite worst20 --time 30
```

`val100` gồm 100 tệp có chỉ số từ 700 đến 997, bước 3. `worst20` gồm 20 ca có hiệu suất thấp của bản cơ sở v2. Cả hai danh sách lấy từ các CSV trong `bench/kaggle_quality_v7/`. Solver chỉ nhận JSON đầu vào. Mặc định khi không truyền tham số, benchmark lấy mỗi 50 tệp một lần như danh sách mẫu trên web. Dữ liệu chấm ẩn do BTC quản lý.

Trong [lượt đối chứng Windows](bench/paired_1s.csv), nhóm chạy v7 (`9bea665`) và bản cải tiến (`c1a963f`) lần lượt trên từng tệp, đổi thứ tự sau mỗi ca. Cả hai dùng bản Release, trọng số mặc định và `--time 1`. Thời gian tính cả khởi động và ghi JSON, chưa tính checker C++. Các cột `v7_*` và `new_*` lần lượt ghi số bộ, hiệu suất (%), thời gian (giây), khe nhỏ nhất (mm) và vải thừa (mm²) của từng bản. Đo một lần mỗi cấu hình nên kết quả có thể dao động. Khi ngân sách tối đa 3 giây, solver có thể dừng sớm nếu bố cục đã đủ dày. Dùng ngân sách dài hơn để chạy đầy đủ các nhánh tìm kiếm.

Để chạy solver trên toàn bộ 1.000 ca, dùng `--count 1000 --stride 1`. Với ngân sách 5 giây/ca, lượt này mất khoảng 83 phút cộng thời gian kiểm tra và khởi động tiến trình.

```powershell
uv run --locked python scripts/analyze_dataset.py
```

Lệnh phân tích ghi lại `docs/dataset-analysis.md` từ dữ liệu đầu vào, không chạy benchmark solver.

## Tài liệu cuộc thi

Đề bài, thể lệ và hồ sơ đăng ký nằm trong `docs/`. Nhật ký kiểm chứng phiên bản Quality v7 (`val100 @ 15s`, `worst20 @ 30s`) lưu tại `bench/kaggle_quality_v7/`. Mã chuẩn bị trước và việc sử dụng AI cần được khai báo theo yêu cầu BTC khi dùng cho vòng chung kết.

- [Chuẩn bị cuộc thi](docs/hackathon-preparation.md)
- [Phân tích dữ liệu](docs/dataset-analysis.md)
- [Báo cáo kỹ thuật solver](docs/solver-technical-report.md)
- [Định hướng cải tiến solver](docs/solver-improvement-directions.md)

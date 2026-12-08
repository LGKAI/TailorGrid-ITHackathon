# Solver (Chặng 2 & Chặng 4)

Thư mục chứa lõi thuật toán xếp mảnh 2D (Nesting / Marker Making) viết bằng **C++17** (hỗ trợ đa luồng `std::thread` và tích hợp **Clipper2**).

## Cấu trúc mã nguồn (`solver/src/`)
- `nfp_clipper_solver.cpp` — **Solver chính (Exact NFP + Clipper2)**: tính tổng Minkowski chính xác trên đa giác con lồi, hợp nhất đường bao bằng `Clipper2::Union`, tìm miền khả thi chính xác $\mathcal{F}(B) = \text{IFP}(B) \setminus \bigcup \text{NFP}$ theo từng cửa sổ ngang (Strip-Windowed `Clipper2::Difference`), lát khối tuần hoàn tối ưu pitch + lấp đuôi đa luồng 6 nhân.
- `solver.cpp` — **Solver bổ trợ (0 dependency)**: phân rã lồi Hertel-Mehlhorn + Pair-Mating + nén hình trụ tuần hoàn Periodic Cylinder + GLS / Ruin & Recreate đa luồng 6 nhân.
- `checker.cpp` — **Exact Vector Self-Checker (C++17)**: kiểm tra hợp lệ cực nhanh (độc lập, 0 dependency), dùng song song với `checker/checker.py` (Python/Shapely).
- `mini_json.hpp` — Parser JSON nhẹ, 0 dependency.

## Cách cài đặt & biên dịch (Windows MSYS2 / Linux `g++`)

1. Tải `Clipper2` (Boost License 1.0):
```bash
git clone --depth 1 https://github.com/AngusJohnson/Clipper2.git solver/third_party/Clipper2
```

2. Biên dịch `nfp_clipper_solver` và `checker`:
```bash
mkdir -p solver/build
C2=solver/third_party/Clipper2/CPP/Clipper2Lib
g++ -O3 -std=c++17 -pthread -I "$C2/include" \
  solver/src/nfp_clipper_solver.cpp \
  "$C2/src/clipper.engine.cpp" "$C2/src/clipper.offset.cpp" \
  "$C2/src/clipper.rectclip.cpp" "$C2/src/clipper.triangulation.cpp" \
  -o solver/build/nfp_clipper_solver

g++ -O3 -std=c++17 solver/src/checker.cpp -o solver/build/checker
```

3. Chạy thử và benchmark trên `data/train/`:
```bash
./solver/build/nfp_clipper_solver data/train/set_000000.json out.json 10.0
python scripts/benchmark.py --count 10 --stride 100 --time 10.0
```

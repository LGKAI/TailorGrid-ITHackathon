# Solver (Chặng 2 & Chặng 4)

Thư mục chứa lõi thuật toán xếp mảnh 2D (Nesting / Marker Making) viết bằng **C++17** (hỗ trợ đa luồng `std::thread` và tích hợp **Clipper2**).

## Cấu trúc mã nguồn (`solver/`)
- `nfp_clipper_solver.cpp` — **Solver chính (Exact NFP + Clipper2)**: tính tổng Minkowski chính xác trên đa giác con lồi, hợp nhất đường bao bằng `Clipper2::Union`, tìm miền khả thi chính xác $\mathcal{F}(B) = \text{IFP}(B) \setminus \bigcup \text{NFP}$ theo từng cửa sổ ngang (Strip-Windowed `Clipper2::Difference`), lát khối tuần hoàn tối ưu pitch + lấp đuôi đa luồng 6 nhân.
- `solver.cpp` — **Solver bổ trợ (0 dependency)**: phân rã lồi Hertel-Mehlhorn + Pair-Mating + nén hình trụ tuần hoàn Periodic Cylinder + GLS / Ruin & Recreate đa luồng 6 nhân.
- `checker.cpp` — **Exact Vector Self-Checker (C++17)**: kiểm tra hợp lệ cực nhanh (độc lập, 0 dependency), dùng song song với `checker/checker.py` (Python/Shapely).
- `mini_json.hpp` — Parser JSON nhẹ, 0 dependency.

Xem cách cài Clipper2, biên dịch solver chính và chạy benchmark trong [README của dự án](../README.md).

Biên dịch solver bổ trợ từ thư mục gốc trên Windows bằng lệnh sau. Các tệp biên dịch dùng chung thư mục `build/`.

```powershell
New-Item -ItemType Directory -Force build | Out-Null
g++ -O3 -std=c++17 -pthread solver/solver.cpp -o build/solver.exe
```

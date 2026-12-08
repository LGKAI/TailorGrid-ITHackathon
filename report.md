# Báo cáo Kỹ thuật & Đánh giá Thuật toán — TailorGrid (IT Hackathon 2026)

## 1. Tổng quan Bài toán & Đặc trưng Dữ liệu

- **Mục tiêu**: Xếp số lượng **bộ sản phẩm hoàn chỉnh ($n$) lớn nhất** lên tấm vải $L = 6000\text{ mm} \times W = 1500\text{ mm}$ ($9{,}000{,}000\text{ mm}^2$) để tối thiểu hóa diện tích vải thừa $\text{WA} = L \times W - n \times A_{\text{bộ}}$. Quá **120 giây/bộ** hoặc có **1 vi phạm** đều bị tính $n = 0$.
- **Ràng buộc hình học**: Xoay tự do $[0^\circ, 360^\circ)$ **không lật** ($\epsilon = 10^{-6}\text{ mm}$), nằm trọn trong $[0, L] \times [0, W]$, khoảng cách giữa hai mảnh bất kỳ $\ge 1\text{ mm}$, đủ bộ hoàn chỉnh, hỗ trợ cả đa giác lõm (3–256 đỉnh) và hình tròn (`radius`).
- **Đặc trưng `data/train/` (1.000 file — xem chi tiết tại `docs/dataset_analysis.md`)**:
  - `6 – 16` loại mảnh/bộ, `9 – 40` mảnh/bộ (TB `25.0`), `4 – 96` đỉnh/đa giác (TB `40.3`).
  - **71.87% đa giác lõm**, **15.91% có 3 đỉnh gần thẳng hàng**, đường kính tối đa `603.49 mm`, cận trên lý thuyết $n_{\text{UB}}$ từ `6 – 44` bộ (TB `22.5`).

---

## 2. Kiến trúc Hệ thống Hiện tại

Hệ thống thống nhất vào cấu trúc `solver/` + `checker/` + `scripts/` của kho mã nguồn:

| Thành phần | Tệp | Chức năng |
|---|---|---|
| **Solver chính (Exact NFP + Clipper2)** | `solver/src/nfp_clipper_solver.cpp` | Tổng Minkowski chính xác trên từng cặp đa giác con lồi + `Clipper2::Union` gộp đường bao NFP + Strip-Windowed `Clipper2::Difference` tìm đỉnh tiếp xúc chính xác + lát khối tuần hoàn tối ưu pitch + lấp đuôi đa luồng 6 nhân. |
| **Solver bổ trợ (0 dependency)** | `solver/src/solver.cpp` | Phân rã lồi Hertel-Mehlhorn + Pair-Mating tự động + nén hình trụ tuần hoàn (Periodic Cylinder) + GLS / Ruin & Recreate đa luồng 6 nhân. |
| **Local Checker chính thức** | `checker/checker.py` | Kiểm duyệt chặt schema bằng Python + `Shapely` + `STRtree` (kèm 496 dòng `pytest`). |
| **Self-Checker C++17** | `solver/src/checker.cpp` | Kiểm tra vector độc lập không dependency, chạy siêu nhanh trong pipeline benchmark. |
| **Benchmark & SVG** | `scripts/benchmark.py` | Đo đạc hàng loạt trên `data/train/`, kiểm chứng 100% hợp lệ và xuất ảnh `.svg`. |

---

## 3. Kết quả Thực nghiệm Hiện tại (`data/train/`, 10s/bộ, 100% Valid)

| File | `solver.cpp` (GLS + Cylinder) | **`nfp_clipper_solver.cpp` (Exact NFP + Clipper2)** | `n / UB` (NFP) | Util (NFP) | MinGap (mm) | Thời gian |
|---|---:|---:|---:|---:|---:|---:|
| `set_000000.json` | 26 / 35 (72.5%) | **27 / 35** | 77.1% | **75.3%** | 1.2119 | 9.09s |
| `set_000100.json` | 15 / 21 (71.3%) | **16 / 21** | 76.2% | **76.1%** | 1.2109 | 9.57s |
| `set_000200.json` | 18 / 24 (72.0%) | **18 / 24** | 75.0% | **72.0%** | 1.3489 | 9.11s |
| `set_000300.json` | 16 / 21 (73.1%) | **17 / 21** | **81.0%** | **77.7%** | 1.1352 | 10.33s |
| `set_000400.json` | 28 / 36 (75.8%) | **29 / 36** | **80.6%** | **78.6%** | 1.1181 | 9.21s |
| `set_000500.json` | 9 / 12 (70.0%) | **9 / 12** | 75.0% | **70.0%** | 1.2111 | 9.05s |
| `set_000600.json` | **27 / 37 (72.8%)** | 25 / 37 | 67.6% | 67.4% | 1.3359 | 9.07s |
| `set_000700.json` | 25 / 34 (71.5%) | **26 / 34** | 76.5% | **74.3%** | 1.1833 | 9.11s |
| `set_000800.json` | 12 / 17 (68.3%) | **12 / 17** | 70.6% | **68.3%** | 1.1218 | 9.10s |
| `set_000900.json` | 15 / 20 (73.3%) | **15 / 20** | 75.0% | **73.3%** | 1.2037 | 9.55s |
| **Trung bình / Tổng** | **72.06% (`25.15M mm²`)** | **73.28% (`24.04M mm²`)** | **75.5%** | **73.28%** | **10/10 OK** | **9.32s** |

- **Exact NFP + Clipper2** vượt trội trên 5/10 file (đỉnh **`81.0% UB` / `78.6% Util`**), cắt giảm thêm `1.11M mm²` vải thừa chỉ trong **9.32s/file** (chưa tới 1/12 giới hạn 120s).
- Kết hợp chạy song song cả hai động cơ (`Portfolio = max(Exact NFP, Cylinder GLS)`) đạt ngay **73.82% TB / 76.3% UB** (`23.56M mm²` WA).

---

## 4. Điểm nghẽn Hiện tại & Hướng Tối ưu lên 82–88%+

1. **Giảm biên đệm dư của NFP (`MinGap` hiện là `1.12 – 1.35 mm`)**:
   - Do đang đặt `simp_tol = 0.30 mm` + `GAP_NFP = 1.12 mm`, mỗi cặp mảnh đang bị đệm dư `0.12 – 0.35 mm` so với khe `1.001 mm`. Dùng `Clipper2::InflatePaths` trực tiếp trên đa giác gốc (hoặc dung sai `0.08 mm` + `GAP_NFP = 1.03 mm`) sẽ thu hồi trực tiếp ~2–3% diện tích.
2. **Mở rộng tập góc & Heuristic chọn đỉnh NFP**:
   - Hiện `nfp_clipper_solver` chỉ dùng 4 góc chính ($0^\circ, 90^\circ, 180^\circ, 270^\circ$) và chọn đỉnh theo `min x_max`. Mở rộng sang **8 góc** + thêm tiêu chí **Maximum Contact / Minimum Bounding-Box Growth** + nén hậu kỳ (Compaction) trên nghiệm NFP sẽ đẩy tiếp lên **80–86%+**.
3. **Kết hợp AI/ML nhẹ & Hoàn thiện Sản phẩm (Thang 100 điểm Điều 15)**:
   - Dùng mô hình nhẹ học trên 1.000 file `data/train/` để dự đoán thứ tự mảnh & góc xoay ứng viên tốt nhất trong `< 50 ms` (ăn điểm *Kỹ thuật & AI* — 25 điểm).
   - Kết nối `solver/` vào `backend/` (FastAPI) + `frontend/` (Web + SVG Viewer) để trình diễn trực quan sơ đồ cắt & báo cáo tiết kiệm vải cho doanh nghiệp (ăn điểm *Sản phẩm & Khả thi* — 35 điểm).
   - Tuân thủ tuyệt đối `Điều 9.1` (code mới trong 24 giờ Chung kết) và `Điều 10` (khai báo minh bạch công cụ AI).

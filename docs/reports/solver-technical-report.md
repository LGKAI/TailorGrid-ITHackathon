# Báo cáo Kỹ thuật & Đánh giá Thuật toán — TailorGrid (IT Hackathon 2026)

> Bảng số liệu bên dưới là kết quả ghi lại từ đợt phát triển trước, chưa có log gốc kèm theo. Kết quả chạy lại ngày 08/12/2026 và giới hạn của phép kiểm chứng nằm trong [rà soát bài nộp](submission-review.md). Không suy rộng 10 ca thành toàn bộ 1.000 ca.

## 1. Tổng quan Bài toán & Đặc trưng Dữ liệu

- **Mục tiêu**: Xếp số lượng **bộ sản phẩm hoàn chỉnh ($n$) lớn nhất** lên tấm vải $L = 6000\text{ mm} \times W = 1500\text{ mm}$ ($9{,}000{,}000\text{ mm}^2$) để tối thiểu hóa diện tích vải thừa $\text{WA} = L \times W - n \times A_{\text{bộ}}$. Quá **120 giây/bộ** hoặc có **1 vi phạm** đều bị tính $n = 0$.
- **Ràng buộc hình học**: Xoay tự do $[0^\circ, 360^\circ)$ **không lật** ($\epsilon = 10^{-6}\text{ mm}$), nằm trọn trong $[0, L] \times [0, W]$, khoảng cách giữa hai mảnh bất kỳ $\ge 1\text{ mm}$, đủ bộ hoàn chỉnh, hỗ trợ cả đa giác lõm (3–256 đỉnh) và hình tròn (`radius`).
- **Đặc trưng `data/train/` (1.000 file — xem chi tiết trong [báo cáo phân tích dữ liệu](dataset-analysis.md))**:
  - `6 – 16` loại mảnh/bộ, `9 – 40` mảnh/bộ (TB `25.0`), `4 – 96` đỉnh/đa giác (TB `40.3`).
  - **71.87% đa giác lõm**, **15.91% có 3 đỉnh gần thẳng hàng**, đường kính tối đa `603.49 mm`, cận trên lý thuyết $n_{\text{UB}}$ từ `6 – 44` bộ (TB `22.5`).

---

## 2. Kiến trúc Hệ thống Hiện tại

Hệ thống thống nhất vào cấu trúc `cpp/solver/` + `checker/` + `scripts/` của kho mã nguồn:

| Thành phần | Tệp | Chức năng |
|---|---|---|
| **Solver chính (Exact NFP + Clipper2 + ML/UCB1)** | `cpp/solver/nfp_solver.cpp` | Tổng Minkowski chính xác trên từng cặp đa giác con lồi + `Clipper2::Union` (khe gọn `GAP_NFP = 1.038 mm`, adaptive `simp_tol`), Strip-Windowed `Clipper2::Difference`, 6 heuristic chọn đỉnh NFP (BLF, Wall-Hug, Cavity-First, Min-X-Center), mở rộng 8 góc ($45^\circ$) cho bộ gọn, **ML 7 đặc trưng hình học** xếp hạng ưu tiên mảnh + **UCB1 Multi-Armed Bandit** phân bổ ngân sách đa luồng 6 nhân. |
| **Solver bổ trợ (0 dependency)** | `cpp/solver/baseline_solver.cpp` | Phân rã lồi Hertel-Mehlhorn + Pair-Mating tự động + nén hình trụ tuần hoàn (Periodic Cylinder) + GLS / Ruin & Recreate đa luồng 6 nhân. |
| **Checker Python cục bộ** | `checker/checker.py` | Kiểm duyệt chặt schema bằng Python + `Shapely` + `STRtree` (kèm 496 dòng `pytest`). |
| **Self-Checker C++17** | `cpp/checker/main.cpp` | Kiểm tra vector độc lập không dependency, chạy nhanh trong pipeline benchmark. |
| **Benchmark & SVG** | `scripts/benchmark.py` | Đo đạc hàng loạt trên `data/train/`, kiểm tra các ca được chọn và xuất ảnh `.svg`. |

---

## 3. Kết quả ghi nhận trước đây (`data/train/`, 10s/bộ, 100% Valid)

| File | `solver.cpp` (GLS + Cylinder) | **`nfp_clipper_solver.cpp` (Exact NFP + Clipper2 + ML)** | `n / UB` (NFP) | Util (NFP) | MinGap (mm) | Thời gian |
|---|---:|---:|---:|---:|---:|---:|
| `set_000000.json` | 26 / 35 (72.5%) | **26 / 35** | 74.3% | **72.5%** | 1.0763 | 9.11s |
| `set_000100.json` | 15 / 21 (71.3%) | **16 / 21** | 76.2% | **76.1%** | 1.1176 | 9.50s |
| `set_000200.json` | 18 / 24 (72.0%) | **18 / 24** | 75.0% | **72.0%** | 1.1226 | 9.07s |
| `set_000300.json` | 16 / 21 (73.1%) | **17 / 21** | **81.0%** | **77.7%** | **1.0402** | 9.46s |
| `set_000400.json` | 28 / 36 (75.8%) | **30 / 36** | **83.3%** | **81.3%** | 1.1242 | 9.17s |
| `set_000500.json` | 9 / 12 (70.0%) | **9 / 12** | 75.0% | **70.0%** | 1.1222 | 9.26s |
| `set_000600.json` | **27 / 37 (72.8%)** | 26 / 37 | 70.3% | 70.1% | 1.1184 | 9.08s |
| `set_000700.json` | 25 / 34 (71.5%) | **25 / 34** | 73.5% | **71.5%** | 1.1218 | 9.07s |
| `set_000800.json` | 12 / 17 (68.3%) | **12 / 17** | 70.6% | **68.3%** | 1.0748 | 9.05s |
| `set_000900.json` | 15 / 20 (73.3%) | **15 / 20** | 75.0% | **73.3%** | 1.1219 | 9.22s |
| **Trung bình / Tổng** | **72.06% (`25.15M mm²`)** | **73.26% (`24.07M mm²`)** | **75.5%** | **73.26%** | **10/10 OK** | **9.20s** |

- **Kỷ lục mới**: `set_000400.json` đạt **`30 / 36` (`83.3% UB` / `81.3% Util`)**, `set_000300.json` đạt **`17 / 21` (`81.0% UB` / `77.7% Util`, `MinGap = 1.0402 mm`)**, và `MinGap` trên toàn bộ 10 file nằm gọn trong **`1.04 – 1.12 mm`** (100% hợp lệ, đã kiểm thêm test tổng hợp chữ L lõm + hình tròn).

---

Các trọng số xếp hạng hình học trong solver hiện được đặt bằng tay; chưa có pipeline huấn luyện offline hoặc mô hình học đã đánh giá. Nhãn ML trong phần mô tả cũ không chứng minh mô hình đã được huấn luyện. `min_gap` của checker C++ chỉ lấy trên các cặp còn lại sau lọc AABB, không phải phép đo khoảng cách nhỏ nhất toàn cục.

## 4. Hướng Phát triển tiếp theo (Mục tiêu 82–88%+ & Chung kết 24h)

1. **Tận dụng ngân sách thi thật (60–90s/bộ) + Nén hậu kỳ (Compaction)**:
   - Ở mốc 60–90s, UCB1 Bandit có đủ vòng lặp để khám phá thêm nhiều hoán vị thứ tự mảnh và nhánh 8 góc; bổ sung thêm pha nén hậu kỳ (Continuous Compaction) sau khi Exact NFP dựng xong bố cục sẽ ép thêm $+1$ đến $+2$ bộ.
2. **Huấn luyện trọng số ML offline trên toàn bộ 1.000 file `data/train/`**:
   - Tối ưu bộ trọng số 7 đặc trưng hình học (`MLWeights`) bằng dữ liệu huấn luyện thực tế thay vì trọng số khởi tạo tay, xuất ra file cấu hình JSON nhẹ để solver đọc lúc khởi chạy.
3. **Hoàn thiện sản phẩm Web & Demo (Thang 100 điểm Điều 15)**:
   - Kết nối `cpp/solver/` vào `apps/api/` (FastAPI) + `apps/web/` (Web + SVG Viewer) để trình diễn trực quan sơ đồ cắt & báo cáo tiết kiệm vải cho doanh nghiệp.
   - Tuân thủ tuyệt đối `Điều 9.1` (code mới trong 24 giờ Chung kết) và `Điều 10` (khai báo minh bạch công cụ AI).

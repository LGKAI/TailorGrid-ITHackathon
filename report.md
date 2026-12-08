# Báo cáo Nghiên cứu & Thực nghiệm Thuật toán — TailorGrid (IT Hackathon 2026)

## 1. Tổng quan Bài toán & Đặc trưng Dữ liệu

### 1.1. Mô tả bài toán & Ràng buộc chính thức
- **Mục tiêu**: Xếp số lượng **bộ sản phẩm hoàn chỉnh ($n$) lớn nhất** lên tấm vải hình chữ nhật $L = 6000\text{ mm} \times W = 1500\text{ mm}$ ($L \times W = 9{,}000{,}000\text{ mm}^2$) để tối thiểu hóa diện tích vải thừa:
  $$\text{WA} = L \times W - n \times A_{\text{bộ}}$$
- **Xếp hạng**: Ưu tiên tổng $\text{WA}$ nhỏ nhất; nếu tổng $\text{WA}$ chênh lệch $< 0.01\text{ mm}^2$, thuật toán chạy nhanh hơn thắng. Vượt quá **120 giây/bộ** hoặc có **bất kỳ 1 vi phạm nào** đều bị tính $n = 0$ ($\text{WA} = L \times W$).
- **Ràng buộc hình học & nghiệp vụ**:
  - Xoay tự do trong $[0^\circ, 360^\circ)$, **không được lật** (khớp phép biến đổi cứng $\epsilon = 10^{-6}\text{ mm}$).
  - Toàn bộ mảnh nằm trong $[0, L] \times [0, W]$ (được chạm mép).
  - Khoảng cách Euclid giữa hai mảnh bất kỳ $\ge g = 1\text{ mm}$ (áp dụng cả giữa hai mảnh cùng bộ).
  - Không xếp bộ dở dang: mỗi `set_id` phải đủ đúng `quantity` của từng `piece_id`.
  - Hỗ trợ cả **đa giác đơn có thể lõm** (3–256 đỉnh) lẫn **hình tròn** (`radius` nguyên $\ge 1$).
  - Lưu ý quan trọng: `set_id` có thể gán tự do sau khi xếp đủ $n \cdot q_t$ bản sao mỗi loại $t$ — các mảnh cùng bộ không cần nằm cạnh nhau.

### 1.2. Thống kê bộ dữ liệu huấn luyện (`data/train/`, 1.000 file)
- Số loại mảnh/bộ: `6 – 16` (TB `11.6`, đề cho phép tới `30`).
- Tổng số mảnh/bộ: `9 – 40` (TB `25.0`).
- Số đỉnh/đa giác: `4 – 96` (TB `40.3`, đề cho phép tới `256`). Tập `train/` có `0` hình tròn, nhưng test ẩn có thể có.
- Độ lồi (`area / convex_hull_area`): TB `0.930`, nhỏ nhất `0.417` (một số mảnh lưỡi liềm có `rect_fill` chỉ `31.6%`).
- Cận trên lý thuyết $n_{\text{UB}} = \lfloor LW / A_{\text{bộ}} \rfloor$: từ `6` đến `44` bộ (TB `22.5` bộ $\implies$ tới ~1.000 mảnh trên một tấm vải).

---

## 2. Các Công việc & Phiên bản Thuật toán đã Thực hiện

Toàn bộ mã nguồn thử nghiệm được viết bằng **C++17** (0 dependency ngoài, biên dịch với `g++ -O3 -std=c++17 -pthread`) kèm script đo đạc Python:

| Thành phần | Tệp | Vai trò |
|---|---|---|
| JSON Parser | `src/mini_json.hpp` | Đọc JSON đầu vào/đầu ra gọn nhẹ, không cần thư viện ngoài. |
| **Exact Vector Self-Checker** | `src/checker.cpp` | Kiểm tra độc lập 100% đúng quy chuẩn BTC: khớp quay số phức $\epsilon = 10^{-6}$, chặn lật, chặn bao chứa trong nhau, khoảng cách đoạn–đoạn / tròn–đoạn / tròn–tròn $\ge 1 - 10^{-6}$, biên vải và đủ bộ. |
| **Main Solver (v2 $\to$ v7)** | `src/solver.cpp` | Phân rã lồi (Ear-Clipping + Hertel-Mehlhorn) + SAT/MTV + Pair-Mating + nén hình trụ tuần hoàn (Periodic Cylinder) + GLS / Ruin & Recreate + đa luồng 6 nhân. |
| **Exact NFP Prototype** | `src/nfp_solver.cpp` | Tính tổng Minkowski chính xác trên từng cặp đa giác con lồi + offset bát giác ngoại tiếp + sinh trực tiếp giao điểm cạnh NFP–NFP và NFP–tường. |
| Benchmark & SVG | `scripts/benchmark.py` | Chạy hàng loạt trên `data/train/`, kiểm tra chéo 100% bằng `checker.exe` và xuất ảnh `.svg`. |

### Tiến hóa giải thuật qua từng phiên bản
1. **v2 (Baseline BLF + Phân rã lồi + Pre-rotated Templates)**:
   - Giảm đa giác theo dung sai Hausdorff ($0.35\text{ mm}$, cộng thẳng vào khe cắt an toàn), phân rã lồi Hertel-Mehlhorn, pre-rotate 8 góc không cấp phát bộ nhớ trong vòng lặp va chạm, chạy Incremental BLF + GLS cơ bản.
2. **v3 (Logarithmic Jump BLF + Lát khối tuần hoàn 1–2 bộ + GLS nén đều trục $x$ + Swap)**:
   - Thay dò tuyến tính bằng nhảy logarit qua mảnh chặn, khởi tạo ấm bằng lát khối 1–2 bộ + lấp đuôi, nén đều tọa độ $x$ toàn tấm vải + thêm bước hoán đổi 2 mảnh (`swap`).
3. **v4.1 (Periodic Cylinder Shrink-and-Separate + Contact-Slide BLF)**:
   - Xếp $k$ bộ ($k \cdot \text{pitch}_{\text{ideal}} > W_{\text{max\_piece}}$) trên **hình trụ tuần hoàn** $[0, P) \times [0, W]$ (mép phải nối vòng sang mép trái theo $\bmod P$), nén dần chu vi $P$ bằng GLS rồi chọn đường cắt tối ưu trải lên $[0, 6000]$ + lấp đuôi theo `x_hint`.
   - Nâng cấp BLF sang trượt đa hướng (ngang, dọc, chéo) + danh sách mức $y$ tiếp xúc.
4. **v5 (Pair-Mating + Pattern-Search GLS + Đa luồng 6 nhân)**:
   - Tự động ghép cặp 2 bản sao (`180°` đối đầu / `0°` xếp thìa / `90°`) cho các mảnh `rect_fill < 89%` thành siêu mảnh trước khi xếp, sau đó rã về 2 mảnh lẻ để GLS tinh chỉnh.
   - Thêm Pattern Search cục bộ, Density-Grid Pocket Teleport, suy giảm trọng số GLS và chạy song song 6 cấu hình bằng `std::thread`.
5. **v6 & v7 (24 góc pre-rotated + Ruin & Recreate LNS + Simulated Annealing)**:
   - Loại bỏ cấp phát bộ nhớ trong vòng lặp nóng, thêm bộ lọc nhanh trục $y$, thêm Large Neighborhood Search (gỡ 5–9 mảnh quanh điểm kẹt và xếp lại vào hốc tối ưu) + chấp nhận bước đi tạm tăng năng lượng kiểu Simulated Annealing.
6. **Exact Convex-Minkowski NFP (`nfp_solver.cpp`)**:
   - Thử nghiệm hướng giải thuật hoàn toàn khác không phụ thuộc lưới: sinh giao điểm chính xác giữa các biên NFP để đặt mảnh chạm đồng thời 2–3 mảnh lân cận.

---

## 3. Kết quả Thực nghiệm

### 3.1. So sánh v2 $\to$ v5 trên 10 bộ mẫu `data/train/` (`stride = 100`, 100% hợp lệ qua `checker.exe`)

| File | v2 (5s) | v3 (5s) | v4.1 (10s) | **v5 (10s, 6 luồng)** | `n / UB` v5 | Util v5 | MinGap v5 (mm) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `set_000000.json` | 18 / 35 | 22 / 35 | 26 / 35 | **26 / 35** | 74.3% | **72.5%** | 1.0030 |
| `set_000100.json` | 7 / 21 | 14 / 21 | 15 / 21 | **15 / 21** | 71.4% | **71.3%** | 1.0250 |
| `set_000200.json` | 13 / 24 | 17 / 24 | 17 / 24 | **18 / 24** | 75.0% | **72.0%** | 1.0906 |
| `set_000300.json` | 10 / 21 | 15 / 21 | 16 / 21 | **16 / 21** | 76.2% | **73.1%** | 1.0166 |
| `set_000400.json` | 14 / 36 | 26 / 36 | 28 / 36 | **28 / 36** | 77.8% | **75.8%** | 1.0486 |
| `set_000500.json` | 8 / 12 | 8 / 12 | 8 / 12 | **9 / 12** | 75.0% | **70.0%** | 1.0060 |
| `set_000600.json` | 22 / 37 | 25 / 37 | 24 / 37 | **27 / 37** | 73.0% | **72.8%** | 1.0353 |
| `set_000700.json` | 23 / 34 | 23 / 34 | 24 / 34 | **25 / 34** | 73.5% | **71.5%** | 1.0021 |
| `set_000800.json` | 11 / 17 | 11 / 17 | 12 / 17 | **12 / 17** | 70.6% | **68.3%** | 1.0161 |
| `set_000900.json` | 12 / 20 | 15 / 20 | 14 / 20 | **15 / 20** | 75.0% | **73.3%** | 1.0055 |
| **Trung bình / Tổng** | **52.76%** | **66.61%** | **69.29%** | **72.06%** | **74.3%** | **72.06%** | **10/10 Valid** |

- **Tổng diện tích vải thừa (WA)** trên 10 file giảm từ `42,520,423 mm²` (v2) xuống **`25,150,279 mm²`** (v5) — cắt giảm **40.9% lượng vải thừa** trong thời gian TB chỉ **9.53s/file** (chưa tới 1/12 giới hạn 120s).
- **Kiểm chứng test tổng hợp chữ L lõm + hình tròn (`L = 600, W = 300`, `UB = 12`)**:
  - `solver.cpp` v5: `n = 8 / 12` (**62.79%**, `Valid = True`, `MinGap = 1.0028 mm`).
  - `nfp_solver.cpp` (Exact NFP): **`n = 9 / 12` (70.64%, +7.85%**, `Valid = True`, `MinGap = 1.0379 mm`).
- **Kiểm chứng ngân sách thời gian dài (45s–60s trên v6/v7)**: `set_000000.json` vẫn dừng ở **`26 / 35` (`72.49%`)**, xác nhận nút thắt nằm ở cấu trúc hình học chứ không phải thiếu thời gian.

---

## 4. Phân tích Mổ xẻ Vải thừa & Các Điểm nghẽn Cốt lõi

Phân tích raster chính xác (3 mm/pixel) trên nghiệm v5 của 3 file đại diện cho thấy bức tranh phần ~28–31% vải thừa như sau:

| Thành phần vải thừa | `set_000000` (72.5%) | `set_000100` (71.3%) | `set_000800` (68.3%) | Bản chất |
|---|---:|---:|---:|---|
| 1. Lượng tử hóa số nguyên $n$ (tại UB) | 2.42% | 0.14% | 3.31% | Bất khả kháng |
| 2. Khe cắt $1\text{ mm}$ bắt buộc | 0.97% | 1.36% | 0.93% | Bất khả kháng |
| 3. Đuôi trống `[xmax..6000]` | 0.25% | 2.87% | 3.17% | Đã gần triệt tiêu |
| 4a. Khe hẹp bên trong ($\le 9\text{ mm}$) | **10.68%** | **13.30%** | **10.70%** | **Có thể thu hồi lớn** |
| 4b. Khe vừa ($9\text{–}18\text{ mm}$) | **9.46%** | **9.82%** | **8.90%** | **Có thể thu hồi lớn** |
| 4c. Hốc lớn ($> 18\text{ mm}$, rộng $>36\text{ mm}$) | **7.12%** | **2.69%** | **8.97%** | **Có thể thu hồi** |

### 3 Điểm nghẽn cốt lõi đã xác định
1. **Hiện tượng kẹt cứng (Jamming) của tìm kiếm cục bộ dựa trên lưới & 4 hướng trục (`solver.cpp` v5–v7)**:
   - Khi hai cạnh rập nghiêng $30^\circ$ gần chạm nhau, cả 4 bước trục $(\pm x, \pm y)$ đều hoặc va chạm hoặc làm khe hở rộng thêm; đồng thời lưới thô gần như không thể trúng hốc khít rộng vài milimét. Đây là nguyên nhân chính giữ chặt ~20% vải ở hai nhóm khe $\le 9\text{ mm}$ và $9\text{–}18\text{ mm}$, khiến việc tăng thời gian từ 10s lên 60s vẫn không tăng thêm được bộ nào.
2. **Bùng nổ độ phức tạp của NFP tự viết khi thiếu Boolean Union (`nfp_solver.cpp`)**:
   - Trên bài toán nhỏ (`Mixed L1+C1`), Exact NFP lập tức tăng **+7.85%** mật độ so với v5 — chứng minh đúng hướng đột phá.
   - Tuy nhiên, khi không có thư viện Boolean Union (như **Clipper2**) để hợp nhất 4–16 đa giác con Minkowski thành **1 đường bao ngoài duy nhất**, số giao điểm cạnh NFP–NFP tăng theo $O(N^2 C^2 E^2)$, khiến `nfp_solver.cpp` không kịp xếp nhiều bộ trong 10s trên tấm vải 300–500 mảnh.
3. **Ràng buộc thể lệ 24 giờ Chung kết (`Điều 9.1` & `Điều 15`)**:
   - Toàn bộ mã nguồn nộp Vòng Chung kết phải viết mới trong 24 giờ trên repo mới; đồng thời Ban Giám khảo chấm cả **Kỹ thuật & AI (25 điểm)**, **Tính sáng tạo (20 điểm)** và **Tính khả thi & ứng dụng (20 điểm)** chứ không chỉ điểm WA trên leaderboard.

---

## 5. Gợi ý Hướng Tiếp cận Mới (Mục tiêu 82–88%+ & Tối ưu Điểm Chung kết)

### Hướng 1: Lõi Exact NFP + Clipper2 Boolean Union (Đột phá chính cho WA)
- Tích hợp thư viện mã nguồn mở **Clipper2** (C++, giấy phép Boost 1.0 — hợp lệ 100% theo `Điều 9.2` Thể lệ và mục *Sử dụng dữ liệu* của Đề thi).
- Dùng `Clipper2::Union` để gộp các đa giác con Minkowski thành **1 đa giác NFP đơn duy nhất** cho từng cặp `(type_A, ang_i, type_B, ang_j)` (tính lười *lazy caching* trên 4–8 góc chính $\implies$ chỉ vài trăm NFP/test, chạy dưới 0.3s).
- Tính trực tiếp miền khả thi $\mathcal{F}(B) = \text{IFP}(B) \setminus \bigcup_j \text{NFP}(A_j, B)$ bằng `Clipper2::Difference` và chọn đỉnh tối ưu theo nhiều heuristic (BLF, Maximum Contact, Minimum Bounding-Box Growth) kết hợp **Iterated Greedy / Genetic Algorithm** tối ưu hoán vị thứ tự đặt mảnh.
- **Kỳ vọng**: Triệt tiêu phần lớn `10–13%` khe hẹp $\le 9\text{ mm}$ và `9%` khe vừa, đẩy mật độ trung bình từ **72% lên 82–88%+**.

### Hướng 2: Kiến trúc Quadtree-CDE + Continuous Coordinate Descent (Kiểu `sparrow` / `jagua-rs`)
- Thay Spatial Grid thô bằng **Collision Detection Engine dùng Quadtree đa tầng** (phân vùng nhanh điểm trống/va chạm ở độ phân giải nhỏ) kết hợp tối ưu liên tục **Nelder-Mead / Powell** trên $(x, y, \theta)$ và **Shrink-and-Separate toàn tấm vải** (loại bỏ hoàn toàn tổn thất mối nối hình trụ).
- Phù hợp làm pha nén hậu kỳ (Compaction) ngay sau khi Exact NFP dựng xong bố cục 82%+ để ép thêm $+1$ đến $+2$ bộ.

### Hướng 3: Kết hợp AI/ML nhẹ (Ăn trọn 25 điểm tiêu chí *Kỹ thuật & AI* ở Điều 15)
- Huấn luyện mô hình nhẹ (Graph/Tabular Regressor hoặc Contextual Bandit trên 1.000 file `data/train/`) để **dự đoán nhanh thứ tự ưu tiên đặt mảnh, góc xoay ứng viên tốt nhất và cặp Pair-Mating tối ưu** cho từng bộ rập ngay trong `< 50 ms`, thay vì thử mù hàng trăm hoán vị.
- Kết hợp giao diện trực quan hóa sơ đồ cắt vải + báo cáo tiết kiệm chi phí vải cho doanh nghiệp may mặc để tối đa hóa điểm **Tính khả thi & giá trị ứng dụng (20 điểm)**.

### Hướng 4: Chiến lược an toàn tuyệt đối cho Vòng Chung kết 24h
1. Giữ nguyên **Exact Vector Self-Checker** làm cổng kiểm duyệt cuối cùng (0% rủi ro bị $n = 0$).
2. Áp dụng cơ chế **Anytime Solver** với ngưỡng cắt thời gian an toàn (~85–95s trên giới hạn 120s).
3. Chuẩn bị sẵn kiến trúc mô-đun gọn để có thể tự code sạch toàn bộ trong 24 giờ thi (đảm bảo tuân thủ tuyệt đối `Điều 9.1` và khai báo trung thực công cụ AI theo `Điều 10`).

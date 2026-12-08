# Báo cáo Kỹ thuật & Đánh giá Thuật toán — TailorGrid (IT Hackathon 2026)

## 1. Tổng quan Bài toán & Đặc trưng Dữ liệu

### 1.1. Mục tiêu & Ràng buộc
- **Mục tiêu**: Xếp số lượng **bộ sản phẩm hoàn chỉnh ($n$) lớn nhất** lên tấm vải hình chữ nhật $L = 6000\text{ mm} \times W = 1500\text{ mm}$ ($9{,}000{,}000\text{ mm}^2$) để tối thiểu hóa diện tích vải thừa:
  $$\text{WA} = L \times W - n \times A_{\text{bộ}}$$
- **Xếp hạng**: Ưu tiên tổng $\text{WA}$ nhỏ nhất; nếu chênh lệch $< 0.01\text{ mm}^2$ thì bài chạy nhanh hơn thắng. Vượt quá **120 giây/bộ** hoặc có **bất kỳ 1 vi phạm nào** đều bị tính $n = 0$ ($\text{WA} = L \times W$).
- **Ràng buộc hình học & nghiệp vụ**:
  - Xoay tự do $[0^\circ, 360^\circ)$, **không được lật** (sai số khớp cứng $\epsilon = 10^{-6}\text{ mm}$).
  - Toàn bộ mảnh nằm trọn trong $[0, L] \times [0, W]$ (được chạm mép).
  - Khoảng cách Euclid giữa hai mảnh bất kỳ $\ge g = 1\text{ mm}$ (kể cả cùng bộ).
  - Không xếp bộ dở dang (`set_id` có thể gán sau khi xếp đủ $n \cdot q_t$ bản sao cho từng loại mảnh $t$).
  - Hỗ trợ cả **đa giác đơn có thể lõm** (3–256 đỉnh) và **hình tròn** (`radius` nguyên $\ge 1$).

### 1.2. Thống kê tập `data/train/` (1.000 file)
- Số loại mảnh/bộ: `6 – 16` (TB `11.6`, giới hạn đề `30`).
- Tổng mảnh/bộ: `9 – 40` (TB `25.0`).
- Số đỉnh/đa giác: `4 – 96` (TB `40.3`, giới hạn đề `256`); `0` hình tròn trong `train/` (test ẩn có thể có).
- Độ lồi (`area / convex_hull_area`): TB `0.930`, nhỏ nhất `0.417` (một số mảnh lưỡi liềm có `rect_fill` chỉ `31.6%`).
- Cận trên lý thuyết $n_{\text{UB}} = \lfloor LW / A_{\text{bộ}} \rfloor$: `6 – 44` bộ (TB `22.5` bộ $\implies$ tối đa ~1.000 mảnh/tấm vải).

---

## 2. Kiến trúc Hệ thống Hiện tại

Toàn bộ mã nguồn được xây dựng bằng **C++17** (0 dependency ngoài, biên dịch với `g++ -O3 -std=c++17 -pthread`) kèm script benchmark Python:

| Thành phần | Tệp | Chức năng |
|---|---|---|
| JSON Parser | `src/mini_json.hpp` | Đọc/phân tích JSON gọn nhẹ, không dùng thư viện ngoài. |
| **Exact Vector Self-Checker** | `src/checker.cpp` | Kiểm tra độc lập đúng quy chuẩn BTC: khớp quay số phức $\epsilon = 10^{-6}$, chặn lật hình, chặn bao chứa trong nhau, đo khoảng cách chính xác (đoạn–đoạn, tròn–đoạn, tròn–tròn $\ge 1 - 10^{-6}$), biên vải và đủ bộ. |
| **Solver chính** | `src/solver.cpp` | Lõi xếp rập đa luồng 6 nhân: phân rã lồi + Pair-Mating + nén hình trụ tuần hoàn + GLS / Ruin & Recreate + nén toàn tấm vải. |
| **Prototype Exact NFP** | `src/nfp_solver.cpp` | Tính tổng Minkowski chính xác trên từng cặp đa giác con lồi + offset ngoại tiếp + sinh trực tiếp giao điểm cạnh NFP–NFP và NFP–tường. |
| Benchmark & SVG | `scripts/benchmark.py` | Chạy hàng loạt trên `data/train/`, kiểm tra chéo 100% qua `checker.exe` và xuất ảnh `.svg`. |

### Cơ chế hoạt động của Solver hiện tại (`src/solver.cpp`)
1. **Tiền xử lý hình học**: Rút gọn đa giác theo dung sai Hausdorff ($\le 0.10\text{ mm}$, cộng thẳng sai số vào biên an toàn khe cắt), phân rã lồi bằng Ear-Clipping + Hertel-Mehlhorn, pre-rotate 24 góc ($15^\circ$) căn theo góc khung bao nhỏ nhất (không cấp phát bộ nhớ khi kiểm va chạm).
2. **Pair-Mating tự động**: Tìm thế ghép cặp khít nhất (`180°` đối đầu, `0°` xếp thìa, `90°/270°`) cho các mảnh không chữ nhật (`rect_fill < 89%`), đặt như siêu mảnh khi khởi tạo rồi rã về 2 mảnh đơn để pha nén tiếp tục tinh chỉnh.
3. **Nén trên Hình trụ Tuần hoàn (Periodic Cylinder $[0, P) \times [0, W]$)**: Xếp $k$ bộ ($k \cdot \text{pitch}_{\text{ideal}} > W_{\text{max\_piece}}$) lên hình trụ nối vòng trục $x$ ($\bmod P$), thu hẹp dần chu vi $P$ bằng Guided Local Search (GLS) kết hợp Pattern Search, Ruin & Recreate (gỡ 5–9 mảnh quanh điểm kẹt và xếp lại vào hốc tối ưu) và Simulated Annealing.
4. **Trải cuộn & Lấp đuôi**: Chọn đường cắt tối ưu trên hình trụ, trải các bản sao lên $[0, 6000]$, dùng Contact-Slide BLF lấp thêm các bộ hoàn chỉnh vào phần đuôi vải, sau đó chạy song song Global GLS Compaction (6 luồng `std::thread`) để ép thêm bộ.

---

## 3. Kết quả Thực nghiệm Hiện tại

### 3.1. Benchmark trên 10 bộ mẫu `data/train/` (`stride = 100`, 10s/bộ, kiểm chứng 100% qua `checker.exe`)

| File | Hợp lệ | `n / UB` | `n / UB (%)` | Tỉ lệ dùng vải | MinGap (mm) | Thời gian |
|---|---:|---:|---:|---:|---:|---:|
| `set_000000.json` | OK | 26 / 35 | 74.3% | **72.5%** | 1.0030 | 9.45s |
| `set_000100.json` | OK | 15 / 21 | 71.4% | **71.3%** | 1.0250 | 9.65s |
| `set_000200.json` | OK | 18 / 24 | 75.0% | **72.0%** | 1.0906 | 9.63s |
| `set_000300.json` | OK | 16 / 21 | 76.2% | **73.1%** | 1.0166 | 9.46s |
| `set_000400.json` | OK | 28 / 36 | 77.8% | **75.8%** | 1.0486 | 9.59s |
| `set_000500.json` | OK | 9 / 12 | 75.0% | **70.0%** | 1.0060 | 9.65s |
| `set_000600.json` | OK | 27 / 37 | 73.0% | **72.8%** | 1.0353 | 9.27s |
| `set_000700.json` | OK | 25 / 34 | 73.5% | **71.5%** | 1.0021 | 9.63s |
| `set_000800.json` | OK | 12 / 17 | 70.6% | **68.3%** | 1.0161 | 9.37s |
| `set_000900.json` | OK | 15 / 20 | 75.0% | **73.3%** | 1.0055 | 9.60s |
| **Trung bình / Tổng** | **10/10** | — | **74.3%** | **72.06%** | **$\ge 1.0021$** | **9.53s** |

- Tổng diện tích vải thừa (10 file): **`25,150,279 mm²`**.
- **Test tổng hợp chữ L lõm + hình tròn (`L = 600, W = 300`, `UB = 12`)**:
  - `solver.cpp`: `n = 8 / 12` (**62.79%**, `Valid = True`, `MinGap = 1.0028 mm`).
  - `nfp_solver.cpp` (Exact NFP): **`n = 9 / 12` (70.64%, +7.85%**, `Valid = True`, `MinGap = 1.0379 mm`).
- Khi tăng thời gian chạy lên **45–60s** trên `set_000000.json`, kết quả vẫn dừng ở `26 / 35` (`72.49%`), cho thấy điểm nghẽn mang tính cấu trúc chứ không phải thiếu thời gian.

---

## 4. Phân tích Vải thừa & Các Điểm nghẽn Cốt lõi

Phân tích raster (3 mm/pixel) trên nghiệm hiện tại của 3 bộ đại diện:

| Thành phần vải thừa | `set_000000` (72.5%) | `set_000100` (71.3%) | `set_000800` (68.3%) | Bản chất |
|---|---:|---:|---:|---|
| 1. Lượng tử hóa số nguyên $n$ (tại UB) | 2.42% | 0.14% | 3.31% | Bất khả kháng |
| 2. Khe cắt $1\text{ mm}$ bắt buộc | 0.97% | 1.36% | 0.93% | Bất khả kháng |
| 3. Đuôi trống `[xmax..6000]` | 0.25% | 2.87% | 3.17% | Đã gần triệt tiêu |
| 4a. Khe hẹp bên trong ($\le 9\text{ mm}$) | **10.68%** | **13.30%** | **10.70%** | **Thu hồi được** |
| 4b. Khe vừa ($9\text{–}18\text{ mm}$) | **9.46%** | **9.82%** | **8.90%** | **Thu hồi được** |
| 4c. Hốc lớn ($> 18\text{ mm}$) | **7.12%** | **2.69%** | **8.97%** | **Thu hồi được** |

### Các điểm nghẽn chính
1. **Kẹt cứng (Jamming) của tìm kiếm theo lưới & 4 hướng trục (`solver.cpp`)**: Với các cạnh rập nghiêng/cong, cả 4 bước trục $(\pm x, \pm y)$ đều hoặc va chạm hoặc làm hở thêm, còn lấy mẫu lưới thô khó rơi đúng hốc khít rộng vài milimét $\implies$ giữ lại ~20% diện tích trong các khe $\le 18\text{ mm}$.
2. **Độ phức tạp của Exact NFP khi thiếu Boolean Union (`nfp_solver.cpp`)**: Exact NFP chứng minh vượt trội (+7.85%) trên bài toán nhỏ, nhưng khi chưa có thư viện Boolean Union (như **Clipper2**) để gộp các đa giác con Minkowski thành 1 đường bao duy nhất, phép giao cạnh NFP–NFP tăng lên $O(N^2 C^2 E^2)$ trên 300–500 mảnh.
3. **Yêu cầu thể lệ Chung kết 24h (`Điều 9.1` & `Điều 15`)**: Mọi dòng code dự thi Chung kết phải viết mới trong 24 giờ trên repo mới; điểm chấm bao gồm cả **Kỹ thuật & AI (25 điểm)**, **Tính sáng tạo (20 điểm)** và **Tính khả thi & ứng dụng (20 điểm)**.

---

## 5. Đề xuất Hướng Tiếp cận Mới (Mục tiêu 82–88%+)

1. **Exact NFP + Clipper2 Boolean Union (Đột phá chính cho WA)**:
   - Tích hợp **Clipper2** (C++, giấy phép Boost 1.0 — hợp lệ theo `Điều 9.2` và mục *Sử dụng dữ liệu*).
   - Dùng `Clipper2::Union` hợp nhất đa giác con Minkowski thành 1 đa giác NFP đơn duy nhất (cache lười trên 4–8 góc chính), tính miền khả thi $\mathcal{F}(B) = \text{IFP}(B) \setminus \bigcup_j \text{NFP}(A_j, B)$ và đặt mảnh trúng chính xác đỉnh giao tiếp xúc 2–3 mảnh (triệt tiêu nhóm khe $\le 9\text{ mm}$), kết hợp Iterated Greedy / Genetic Algorithm tối ưu thứ tự đặt mảnh.
2. **Quadtree-CDE + Continuous Coordinate Descent (kiểu `sparrow` / `jagua-rs`)**:
   - Dùng Quadtree đa tầng tăng tốc dò hốc trống + tối ưu liên tục Nelder-Mead/Powell trên $(x, y, \theta)$ để nén hậu kỳ toàn tấm vải, loại bỏ hoàn toàn mối nối hình trụ.
3. **Kết hợp AI/ML nhẹ (Tối ưu tiêu chí *Kỹ thuật & AI* — 25 điểm)**:
   - Huấn luyện mô hình nhẹ trên 1.000 file `data/train/` để dự đoán thứ tự mảnh, tập góc ứng viên và cặp ghép Pair-Mating tối ưu trong `< 50 ms`, kèm giao diện trực quan hóa sơ đồ cắt và báo cáo tiết kiệm vải cho doanh nghiệp.
4. **An toàn vận hành 24h**: Giữ **Exact Vector Self-Checker** ở bước xuất cuối (0% rủi ro $n = 0$), cài ngưỡng dừng an toàn (~85–95s/120s), và khai báo trung thực công cụ AI theo `Điều 10`.

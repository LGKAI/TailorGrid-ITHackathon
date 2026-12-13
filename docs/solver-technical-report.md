# Báo cáo Kỹ thuật Solver — TailorGrid (IT Hackathon 2026)

> Tài liệu tổng hợp kiến trúc hợp nhất mới nhất (**Quality v7** — gộp toàn bộ cải tiến của nhóm + `16/12-gon` NFP + `Cavity-Seeded n+1` GLS), kết quả thực nghiệm đối chứng trên Kaggle Linux (`100%` hợp lệ, **Val-100 TB `78,74%` / Trung vị `79,02%`**, **20/20 file khó nhất đều tăng bộ**), và phân tích **3 điểm yếu chí mạng** cần giải quyết để vượt mốc `80–83%`.

---

## 1. Phát biểu Bài toán & Đặc trưng Dữ liệu

### 1.1. Mục tiêu & Ràng buộc ("All-or-Nothing")
- **Tấm vải cố định:** $L = 6000\text{ mm} \times W = 1500\text{ mm}$ ($9{,}000{,}000\text{ mm}^2$).
- **Mục tiêu:** Xếp số lượng **bộ sản phẩm hoàn chỉnh ($n$) lớn nhất** để tối thiểu hóa diện tích vải thừa $\text{WA} = L \times W - n \times A_{\text{bộ}}$ (nếu chênh lệch $< 0{,}01\text{ mm}^2$, đội nhanh hơn thắng).
- **Ràng buộc tuyệt đối:**
  - Xoay tự do $[0^\circ, 360^\circ)$, **không lật**, bản sao cứng với sai số đỉnh $\le 10^{-6}\text{ mm}$.
  - Nằm trọn trong $[0, L] \times [0, W]$ (được chạm biên).
  - Khoảng cách Euclid giữa mọi cặp mảnh $\ge 1{,}00\text{ mm}$ (kể cả cùng bộ; hỗ trợ đa giác lõm 3–256 đỉnh và hình tròn `radius`).
  - Quá **120 giây/bộ** hoặc **1 vi phạm duy nhất** đều tính $n = 0$.

### 1.2. Đặc trưng tập `data/train/` (1.000 file)
- `6 – 16` loại mảnh/bộ, `9 – 40` mảnh/bộ (TB `24,97`), `4 – 96` đỉnh/đa giác (TB `40,34`).
- **71,87% là đa giác lõm** (`8.332 / 11.593`), **15,91%** có 3 đỉnh gần thẳng hàng, $n_{\text{UB}}$ diện tích phẳng từ `6 – 44` bộ (TB `22,51`).
- **Lưu ý về trần thực tế:** Do làm tròn nguyên $\lfloor L \cdot W / A_{\text{bộ}} \rfloor$ trên các file $n_{\text{UB}}$ nhỏ (`6–12`) cộng với diện tích mất mát từ khe cắt `1 mm` (định lý Steiner: $\Delta A \approx 0{,}5\sum P_i + \frac{\pi}{4} m$ mỗi bộ), mục tiêu thực tế trên toàn tập là **`80–83%`** trung bình (`85%+` trên các file thuận lợi), không hứa `90%` trung bình.

---

## 2. Kiến trúc Solver Hợp nhất Hiện tại

| Thành phần | Tệp | Chức năng cốt lõi |
|---|---|---|
| **Solver chính (Hybrid Portfolio)** | `solver/nfp_clipper_solver.cpp` | Ghép cặp $180^\circ$ (cả đa giác lõm & hình thang lồi `rect_fill < 0,95`, lấy mẫu dọc cạnh NFP mỗi `6 mm`, tối ưu giao hoán Minkowski 2×) + **Multi-Heuristic MaxRects** (`Left / ShortSide / Bottom / Area`, 384 lượt perturbation, strip pruning) + **Elkeran 4-angle CrossPair** + **Parallel UCB1 Exact-NFP** (cache 64-shard `{0,2,4,6}` + Zero-Miss Clustered NFP) + **Fast Exact-NFP Compaction & Ruin-and-Recreate (LNS)** + **Internal Exact Self-Check**. |
| **Động cơ GLS 24 góc** | `solver/gls_engine.hpp` | Hertel-Mehlhorn + SAT + 24 góc ($15^\circ$) + Periodic Cylinder + Stage-2 Global GLS Compaction (`warm_start_push_more`) với **Egeblad 1D Line Scan**, **In-Place Rotation**, **Imamichi/Umetani Swap**, và kiểm tra deadline mỗi 4 vòng. |
| **Tự Kiểm Duyệt Nội Bộ** | `solver/self_check.hpp` | Kiểm tra hình học chính xác (`>= 1 mm`, biên vải, đủ bộ) trước khi xuất JSON; tự động fallback ứng viên hợp lệ kế tiếp để đảm bảo **0% rủi ro `n = 0`**. |
| **Checkers độc lập** | `solver/checker.cpp`, `checker/checker.py` | Kiểm chứng độc lập song song bằng C++17 (nhánh cận AABB) và Python (`Shapely` + `STRtree`). |

### Luồng thực thi 4 tầng trong 1 ngân sách thời gian $T$
1. **Khởi tạo & Chặn sớm (`< 1,5s`):**
   - Chặn ngay hình tròn bất khả thi (`2r > min(L, W) → n_ub = 0`).
   - Tiền tính ghép cặp $180^\circ$ (không đơn giản hóa biên NFP, lấy mẫu dọc cạnh dài mỗi `6 mm`) & `CrossPair` 4 góc tương đối `{0°, 90°, 180°, 270°}`.
   - Chạy **Multi-Heuristic MaxRects** (`Left / ShortSide / Bottom / Area`, 384 lượt, ưu tiên ~86% lượt có cặp, cắt tỉa `free_rects` theo `min_side[pos+1]`, giới hạn `min(1,5s, 18% T)`). Nếu đạt `best_n == n_ub` → **thoát sớm tức thì**.
2. **Tìm kiếm Song song (`Exact-NFP` + `GLS 24 góc`):**
   - Nửa số luồng chạy **UCB1 Bandit Exact-NFP** (ưu tiên các arm dùng chung 100% cache `{0,2,4,6}` gồm `nfp_tiled` $k=1..4$ và `Zero-Miss Clustered Exact-NFP`; chỉ bật `direct_nfp` và `CrossPair` NFP khi $T \ge 25\text{s}$).
   - Nửa số luồng chạy song song **GLS 24 góc** (`gls_engine.hpp`).
3. **Hậu xử lý Nén & Phá-Xây lại (`Compaction + LNS + Stage-2 GLS`):**
   - **Fast Exact-NFP Left Compaction** (2 lượt nén trái đơn điệu giữ nguyên template, nhanh gấp 2×) + **Full-Fabric Backfill** + **Exact-NFP Ruin-and-Recreate (LNS)** rút `20–44%` đuôi phải trộn `+1` bộ mới xếp lại trên cache nóng.
   - Trên ngân sách dài ($T \ge 25\text{s}$), chạy thêm **Stage-2 Warm-Start GLS** (Uniform X-Squeeze + 1D Scan + Swap) trên toàn bộ nhân CPU.
4. **Internal Self-Check:** Kiểm tra lại toàn bộ đỉnh xuất cuối trước khi ghi JSON.

---

## 3. Kết quả Thực nghiệm (100% Valid trên C++ & Python `Shapely`)

### 3.1. Chuẩn cơ sở toàn tập 1.000 file & Đường cong Trần Thời gian (Kaggle Linux 4 nhân)
- **Toàn tập 1.000 file `data/train/` (`v2 @ 15s`):** **`1.000 / 1.000` OK (`0` ca `n = 0`)**, Mean **`73,86%`**, Median **`74,05%`**, Min `60,01%`, Max **`85,36%`**, Max wall-time `14,97s`.
- **Kiểm định thống kê (`N = 100` held-out `@ 10s`, Portfolio vs. GLS-only):** `73,53%` vs. `71,19%` (**48 Thắng / 50 Hòa / 2 Thua**, Wilcoxon $p = 4{,}18 \times 10^{-10}$); độ lặp lại 3 lần trên máy sạch: `±0,0` trên cả 5/5 file.
- **Đường cong bão hòa thời gian (`20` file phân tầng):** `10s: 74,15% (357 bộ)` → `30s: 74,43% (358)` → `60s: 74,58% (359)` → `110s: 74,58% (359)` — **bão hòa hoàn toàn từ `60s → 110s`**, khẳng định nút thắt là **CHẤT LƯỢNG THUẬT TOÁN**, không phải thời gian.

### 3.2. Tiến trình cải tiến chất lượng (`v2 → v6`) trên Kaggle Linux
| Phiên bản | Thay đổi chính | `Val-100 @ 15s` (Valid) | Tổng `n` (`Val-100`) | `Worst-20 @ 30s` (Valid) | Tổng `+n` (`Worst-20`) |
|---|---|---:|---:|---:|---:|
| **v2** *(baseline)* | 64-shard NFP + Point-Reflection + Self-Check | `74,24%` (`100/100`) | `1752` | `64,91%` *(@15s)* | `+0` |
| **v3** | Thêm `direct_nfp` & `{1,3,5,7}` vào đầu UCB1 *(bị loãng cache)* | `74,15%` (`100/100`) | `1751` (`-1`) | `66,06%` (`20/20`) | `+3` |
| **v4** | Giữ sạch cache `{0,2,4,6}` + Zero-Miss Clustered NFP + Fast 2× Compaction + 1D/Swap GLS | `74,37%` (`100/100`) | `1755` (`+3`) | `67,00%` (`20/20`) | `+5` |
| **v5** | v4 + Exact-NFP Ruin-and-Recreate (LNS) ở đuôi phải | `74,41%` (`100/100`) | `1756` (`+4`) | `67,00%` (`20/20`) | `+5` |
| **v6** *(gộp nhóm)* | v5 + Multi-Heuristic MaxRects + Trapezoid Half-Turn | `74,62%` (`100/100`, Med `74,78%`) | `1760` (`+8`, 0 thua) | `67,65%` (`20/20`, `+2,74%`) | `+8` (7/20 file tăng) |
| **v7** *(hiện tại)* | v6 + `fa3dcd2` (lấy mẫu cạnh `6 mm`, `Fit::Area`, `min_side` pruning, `384` lượt) + `16/12-gon` NFP + Cavity-Seeded `n+1` GLS | **`78,74%`** (`100/100`, Med **`79,02%`**) | **`1854` (`+102`, 74 Thắng / 0 Thua)** | **`76,12%`** (`20/20`, **`+11,21%`**) | **`+25` (`20/20` file tăng!)** |

- **Đột phá nổi bật ở `v7`:**
  - **Val-100 (`@ 15s`):** Tăng vọt **`+4,50%`** so với v2 (**`+102` bộ, 74 Thắng / 0 Thua / 26 Hòa**, nhiều file chạm **`83%–85,12%`**: `set_000781: 85,12%`, `set_000895: 84,20%`, `set_000913: 84,13%`).
  - **Top-20 file khó nhất (`@ 30s`):** **20/20 file (100%) đều tăng bộ**, nâng trung bình từ `64,91%` lên **`76,12%`** (`+11,21%`), không còn file nào dưới `71,95%` (file khó nhất toàn tập `set_000563`: `4→5` bộ / `60,01%→75,01%`; `set_000743`: `20→24` bộ / `78,94%`; `set_000954`: `10→12` bộ / `79,15%`; `set_000905`: `12→14` bộ / `77,35%`).

### 3.3. Stress Test cực đoan (`scripts/stress_test.py`)
- `stress_256_vertices` (`5s`): **OK** (`13` bộ, `5,03s`, `min_gap = 1,0435 mm`) — không nổ $O(P^2)$ nhờ giới hạn $\le 14$ phần lồi.
- `stress_circles_mixed`: **OK** (`27` bộ, `76,7%`, `4,77s`).
- `stress_long_slender` (`1460 mm` sát mép `1500 mm`): **OK** (`29` bộ, `82,2%`, `4,92s`).
- `stress_impossible` (`r = 800 mm`): **OK** (`n = 0`, thoát tức thì).

---

## 4. Ba Điểm Yếu Chí Mạng Hiện Tại (Khóa trần `~74,6%`, cần phá để lên `80–83%`)

Dữ liệu thực nghiệm (`100` file validation + `20` file khó nhất + đường cong bão hòa `60s → 110s`) chỉ rõ **3 điểm yếu chí mạng** trong solver hợp nhất hiện nay:

### Điểm yếu chí mạng #1 — Không có Nén & Tách Chồng Lấn Toàn Cục Đồng Thời (*Jammed Local Optimum*)
- **Nguyên nhân gốc trong code:**
  - Cả `MaxRects`, `nfp_tiled` lẫn `compact_and_refill_nfp` đều hoạt động theo kiểu **đặt tuần tự / dịch từng mảnh đơn lẻ**.
  - Dù `compact_and_refill_nfp` đang là tầng thắng áp đảo (**`61/100` file ở v6**), nó chỉ dịch **1 mảnh mỗi lần** với **1 góc cố định**. Khi 5–10 mảnh đang tì khóa lẫn nhau theo nhiều phương $(dx_i, dy_i)$, dịch từng mảnh một hoàn toàn bất lực (đây là lý do 13/20 file khó vẫn đứng yên dưới `66,3%`).
  - `gls_engine.hpp` có tách chồng lấn toàn cục nhưng dùng **SAT rời rạc + bước nhảy thử-sai**, không có hàm độ xuyên thấu liên tục/gradient hay quy hoạch tuyến tính, nên chỉ thắng `4/100` file ở `15s` và bão hòa `0%` từ `60s → 110s`.
- **Hướng giải quyết & Paper cốt lõi (đã xác minh nguồn):**
  - **Egeblad, Nielsen & Odgaard (2007)** — *Fast neighborhood search for two- and three-dimensional nesting problems* (*EJOR*, 183(3), 1249–1266): tìm vị trí dịch chuyển 1D tối thiểu chồng lấn liên tục trong $O(mn\log(mn))$.
  - **Umetani, Yagiura, Imahori, Imamichi, Nonobe & Ibaraki (2009)** — *Solving the irregular strip packing problem via guided local search for overlap minimization* (*ITOR*, 16(6), 661–683).
  - **Gomes & Oliveira (2006)** — *Solving Irregular Strip Packing Problems by Hybridising Simulated Annealing and Linear Programming* (*EJOR*): nén và tách đồng thời mọi mảnh bằng LP.
  - **Imamichi, Yagiura & Nagamochi (2009)** (*Discrete Optimization*, 6(4), 345–361) & **Leung, Lin & Zhang (2012)** (*Computers & OR*, 39(3), 678–686): Swap + Unconstrained NLP Penetration Depth + Shrink-and-Shake.

### Điểm yếu chí mạng #2 — Nghịch lý "Hộp chữ nhật `MaxRects`" vs. "Bức tường Cache $O(T^2 \cdot A^2)$ của `Exact-NFP`"
- **Nguyên nhân gốc trong code:**
  - `MaxRects` mới (384 lượt + cạnh dài NFP + `Fit::Area`) cực mạnh về tổ hợp sắp xếp, **nhưng nó vẫn đóng gói mỗi cặp như một hình chữ nhật bao (AABB)** — vứt bỏ toàn bộ phần lõm bên ngoài của cặp và tự cộng đệm `1,04 mm` quanh 4 cạnh hộp.
  - Ngược lại, `Exact-NFP` lồng được biên lõm chính xác **nhưng bị trói cứng vào 4 góc `{0, 2, 4, 6}`**: chỉ cần đưa thêm các góc tự do (`CrossPair`, góc cặp $180^\circ$ tùy biến) vào vòng nóng UCB1 là cache NFP $O(T^2 \cdot A^2)$ bị loãng và tụt điểm ngay (như thực nghiệm v3 đã chứng minh).
  - Hệ quả: `nfp_clustered` hiện mới chỉ dám ghép cặp cùng loại trên `{0,4}/{2,6}` (chỉ thắng `2/100` file), chưa khai thác được **Siêu Đa Giác ghép cặp ở góc tự do** lẫn đặc thù **Multiple Identical Sets** (mỗi loại mảnh lặp lại `8–40` lần — rất lý tưởng để đúc cụm 2–4 mảnh thành "viên gạch" mật độ `85–92%` rồi mới xếp NFP).
- **Hướng giải quyết & Paper cốt lõi:**
  - **Elkeran (2013)** — *A new approach for sheet nesting problem using guided cuckoo search and pairwise clustering* (*EJOR*, 231(3), 757–769): ghép cặp góc tự do thành siêu đa giác rồi đưa thẳng vào NFP (tính NFP lười chỉ cho top-$K$ siêu đa giác đại diện thay vì toàn bộ ma trận góc).
  - **Bennell & Song (2010)** — *A beam search implementation for the irregular shape packing problem* (*J. Heuristics*, 16(2), 167–188): thay thứ tự tham lam đơn tuyến bằng Beam Search trên NFP.

### Điểm yếu chí mạng #3 — Phồng hình học bảo thủ kép & Rời rạc hóa góc xoay cứng (`min_gap ~ 1,12 mm` + chỉ `4` góc vs. xoay tự do $[0^\circ, 360^\circ)$)
- **Nguyên nhân gốc trong code:**
  - Để đảm bảo an toàn `0` lỗi ("All-or-Nothing"), solver đang cộng dồn **3 lớp phồng hình học** trong `Exact-NFP`:
    1. Đơn giản hóa đa giác `simp_tol = 0,22–0,30 mm` (tăng lên tới `8 mm` khi số phần lồi $> 14$) rồi cộng bù `2 × simp_dev` vào bán kính NFP.
    2. Phồng bằng bát giác ngoại tiếp (`8-gon`, dư thêm tới `+8,2%` ở đỉnh góc) + làm tròn lưới số nguyên.
    3. Khóa cứng trong `4` góc xoay rời rạc `{0, 2, 4, 6}` thay vì tận dụng xoay tự do $[0^\circ, 360^\circ)$ để khớp biên nghiêng giữa 2 mảnh lõm khác loại.
  - **Bằng chứng thực nghiệm:** Trên `val100_15s.csv` (v6), đa số file `nfp_tiled` / `compaction` có **`min_gap = 1,11–1,124 mm`** — dư trung bình `~0,12 mm` quanh chu vi toàn bộ `250–600` mảnh, làm mất oan **1–2% diện tích vải** ngay cả khi không đổi cấu trúc bố cục!
- **Hướng giải quyết & Paper cốt lõi:**
  - Giữ lớp đệm bảo thủ ở pha tìm kiếm, nhưng bổ sung **pha Tinh chỉnh Liên tục (Exact Continuous Micro-Compaction & Local Free-Angle Polish)** trên đa giác gốc (không đơn giản hóa) để kéo `min_gap` từ `1,12 mm` sát về `1,005 mm` và vi chỉnh góc $\pm 5^\circ$ mở thêm khe cho `+1` bộ.
  - Tham khảo lý thuyết xoay liên tục: **Stoyan, Pankratov & Romanova (2016)** — *Cutting and packing problems for irregular objects with continuous rotations: mathematical modelling and non-linear optimization* (*JORS*, 67(5), 786–800); **Martinez-Sykora et al. (2017)** (*EJOR*).

---

## 5. Lộ trình Ưu tiên cho Vòng Chung kết (`120s/bộ`)

| Ưu tiên | Hạng mục | Nhắm vào điểm yếu | Mục tiêu |
|---:|---|---|---|
| **1** | Đẩy **Kaggle v7** kiểm chứng bản gộp `v6+` (`fa3dcd2` + `1,5s` MaxRects + 86% paired ratio) | Chốt mốc chuẩn mới trước khi đại phẫu | Phá mốc **`75%+`** trên `val100`, **`70%+`** trên `worst20` |
| **2** | Cài **Egeblad 1D Fast Translation + Umetani GLS** (hoặc **LP Simultaneous Compaction**) thay thế vòng lặp thử-sai trong `gls_engine.hpp` | **Điểm yếu #1** | Phá kẹt cục bộ, tận dụng triệt để ngân sách `60–110s` Chung kết |
| **3** | **Elkeran Free-Angle Pairwise Super-Polygons** (top-$K$ cụm lặp lại) + **Continuous Micro-Compaction** trên đa giác gốc (kéo `min_gap 1,12 → 1,005 mm`) | **Điểm yếu #2 & #3** | Đẩy trung bình toàn tập tiến vào vùng **`78–82%`** |
| **4** | Kiểm chứng chéo với checker chính thức của BTC & tuân thủ Điều 9.1 / Điều 10 (khai báo AI & giấy phép `Clipper2` BSL-1.0) | An toàn thi đấu | `100%` hợp lệ, `0` lỗi `n = 0` |

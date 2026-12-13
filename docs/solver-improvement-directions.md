# Hướng Cải tiến Solver TailorGrid — Phân tích & Lộ trình Thực nghiệm

> Mục đích: từ 3 điểm yếu trong `solver-technical-report.md`, chọn ra **hướng cải tiến có kỳ vọng lợi nhuận / rủi ro tốt nhất** cho vòng chung kết (120s/bộ), kèm kế hoạch đo để quyết định bằng số liệu, không bằng cảm tính.
>
> Quy ước: những nhận định có đánh dấu **[CẦN ĐO]** là giả thuyết, phải chạy thí nghiệm ở mục 6 trước khi đầu tư lớn. Paper ghi "đã xác minh" là theo báo cáo gốc; paper đánh dấu **[xác minh lại]** do mình trích theo trí nhớ, cần kiểm tra trước khi đưa vào báo cáo/khai báo.

---

## 0. Tóm tắt điều hành

| # | Phát hiện chính | Hệ quả |
|---|---|---|
| 1 | Hàm mục tiêu hiện tại là **số nguyên $n$** (bậc thang). Mọi tầng (MaxRects, NFP, LNS) chỉ biết "được thêm 1 bộ hay không", không có tín hiệu liên tục. | Đây là **nguyên nhân gốc** của bão hòa `60s → 110s`: thêm thời gian không giúp vì không có gradient để leo. |
| 2 | Cách đặt bài toán đúng hơn: **bài toán khả thi cố định** — "có xếp được $n+1$ bộ vào tấm vải $6000\times1500$ với tổng chồng lấn $=0$ không?", rồi **tối thiểu hóa chồng lấn** (đã có hàm liên tục). | Đổi từ *packing tham lam* sang *overlap minimization*. Đây là hướng có trần cao nhất (#1). |
| 3 | Điểm yếu #3 (phồng hình học) **bị phóng đại**. Ước lượng thô: dư `0,12 mm` quanh chu vi ≈ **0,15–0,4% diện tích vải**, không phải `1–2%` (xem 4.1). | Làm **sau cùng**, như bước đánh bóng rẻ; không phải đòn bẩy trung bình. |
| 4 | Điểm yếu #2 (siêu đa giác) có giá trị cao nhất khi gắn với đặc thù **bộ lặp 8–40 lần**: giải một "ô tuần hoàn" nhỏ rồi nhân bản. | Là đường **bổ trợ #1**: ô nhỏ dễ tối ưu hơn bài toán 250–600 mảnh. |

**Thứ tự đề xuất:** E0 (chẩn đoán, 1 ngày) → **#1 dạng khả thi $n+1$** (trục chính) → **#2 ô tuần hoàn / cụm** (nạp ứng viên khởi tạo cho #1) → **#3 đánh bóng cuối** (ăn nốt ngưỡng).

---

## 1. Chẩn đoán trước khi code: `74,6%` bị mất ở đâu?

Hiệu suất file $=\dfrac{n\cdot A_{\text{bộ}}}{L\cdot W}$. Trước khi thử bất kỳ thuật toán nào cần tách phần mất thành 4 nguồn:

1. **Làm tròn nguyên:** $\lfloor LW/A\rfloor$ so với $LW/A$. Không thể cứu.
2. **Khe `1 mm` (kerf):** theo báo cáo $\Delta A\approx 0{,}5\sum P_i+\tfrac{\pi}{4}m$ mỗi bộ. Không thể cứu hoàn toàn, nhưng **thay đổi theo bố cục** (cạnh song song mất ít hơn góc nhọn).
3. **Khe rỗng hình học** do hai hình không khớp nhau (phần cứu được chính).
4. **Hao biên / đầu-cuối tấm vải** (mảnh không lấp kín mép).

**Đề xuất chỉ số mới — cận trên có tính kerf:**

$$n_{\text{UB}}^{\text{kerf}}=\Big\lfloor \frac{L\cdot W}{A_{\text{bộ}}+\tfrac12\sum P_i\cdot s} \Big\rfloor,\quad s\in[0{,}5,\;1]$$

(với $s$ là hệ số hiệu chỉnh, hiệu chuẩn bằng bố cục tốt nhất đã có). Báo cáo tiến bộ theo **khoảng cách đến $n_{\text{UB}}^{\text{kerf}}$**, không theo $n_{\text{UB}}$ phẳng. Nhờ đó biết file nào còn dư địa thật và file nào đã chạm trần vật lý, tránh đốt thời gian vào file không cứu được.

> Hệ quả quản trị: nếu phần lớn khoảng cách `74,6% → 83%` là do kerf + làm tròn, thì mục tiêu `80–83%` cần được hiệu chỉnh lại trước khi cam kết.

---

## 2. Điểm yếu #1 — Kẹt cục bộ, không có tín hiệu liên tục

### 2.1. Vấn đề cốt lõi (diễn đạt lại)

`compact_and_refill_nfp`, `nfp_tiled`, MaxRects đều tối ưu **số bộ** — hàm bậc thang. Giữa $n$ và $n+1$ bộ có **vùng phẳng rộng**: bố cục tệ và bố cục "suýt thêm được 1 bộ" đều có điểm như nhau. Do đó mọi nâng cấp "dịch nhanh hơn / thử nhiều hơn" đều vô hiệu khi đã kẹt. Cái thiếu không phải tốc độ mà là **hàm đo độ "suýt"**.

### 2.2. Các phương án

| Phương án | Ý tưởng | Ưu | Nhược | Đánh giá |
|---|---|---|---|---|
| **A. Overlap-minimization cố định tấm vải, mục tiêu $n+1$** (Umetani 2009; Imamichi 2009; Egeblad 2007) | Lấy bố cục tốt nhất $n$ bộ, thêm 1 bộ (chồng lấn), rồi GLS/dịch 1D giảm tổng chồng lấn về 0. | Có gradient/độ đo liên tục; dùng được toàn bộ 120s; phù hợp "all-or-nothing" vì kiểm chứng cuối là chính xác. | Cần hàm chồng lấn đủ nhanh; đa giác lõm 71,87% cần phân rã. | **Khuyến nghị chính** |
| **B. LP nén & tách đồng thời** (Gomes & Oliveira 2006) | Cho mọi mảnh dịch đồng thời bằng LP với ràng buộc tuyến tính hóa. | Phá được "khóa lẫn nhau nhiều mảnh". | Tuyến tính hóa NFP lõm phức tạp; cần solver LP (phụ thuộc/giấy phép). | Phương án 2, dùng như *hậu xử lý nén*, không phải động cơ chính |
| **C. Beam search trên NFP** (Bennell & Song 2010) | Giữ nhiều trạng thái đặt-từng-mảnh. | Dễ cắm vào hạ tầng NFP sẵn có. | Vẫn là đặt tuần tự → vẫn không có gradient; chi phí cache. | Chỉ giúp khởi tạo |
| **D. "Sparrow"-style** (Gardeyn & Wauters, ~2025) **[xác minh lại]** | Overlap-minimization dùng "poles of inaccessibility" xấp xỉ hình bằng đĩa, hàm phạt chồng lấn ở dạng đóng, lấy mẫu vị trí nhanh. | Gần đây, báo cáo kết quả mạnh trên benchmark strip packing, mã nguồn mở. | Phải kiểm tra giấy phép & điều khoản cuộc thi (Điều 9.1/10) trước khi dùng mã; nên chỉ **mượn ý tưởng**, tự cài. | Nguồn ý tưởng cho hàm chồng lấn |

### 2.3. Thiết kế đề xuất (A + mượn ý D)

**Chuyển 1 mm kerf thành bài toán chồng lấn thuần túy.** Khoảng cách Euclid giữa hai mảnh $\ge 1$ mm $\iff$ hai mảnh đã **nở đều $0{,}5$ mm** không giao nhau (nội phần). Do đó:

- Tạo $\tilde P_i=P_i\oplus B(0{,}5\text{ mm})$ bằng offset **ngoại bảo toàn** (Clipper2 `InflatePaths`, đỉnh round, rồi lấy đa giác ngoại tiếp để bảo thủ).
- Khi đó ràng buộc khoảng cách quy về **không chồng lấn** ($\tilde P_i\cap\tilde P_j=\emptyset$) và biên tấm vải co lại $0{,}5$ mm mỗi bên cho $\tilde P$ — hết cần xử lý ngưỡng $1{,}00$ riêng trong vòng nóng.
- Cuối cùng **luôn kiểm chứng trên đa giác gốc** bằng `self_check.hpp` (khoảng cách chính xác $\ge 1$ mm). Phần phồng chỉ ở pha tìm kiếm.

**Vòng lặp khả thi:**

```
S* = bố cục tốt nhất n bộ (từ MaxRects/NFP/compaction)
target = n + 1
S  = S* + thêm 1 bộ đầy đủ (các mảnh đặt vào lỗ trống lớn nhất, cho phép chồng lấn)
best_overlap = E(S)
while còn thời gian:
    chọn mảnh i có chồng lấn lớn nhất (có thể trọng số GLS)
    quét 1D theo x và y (Egeblad) để tìm vị trí tối thiểu chồng lấn
    thử thêm: xoay tại chỗ ±δ, hoán đổi 2 mảnh cùng/ khác loại (Imamichi)
    cập nhật trọng số cặp đang chồng lấn (GLS - Umetani)
    nếu E(S) == 0:  # khả thi
        kiểm chứng chính xác trên đa giác gốc
        nếu hợp lệ: S* = S; target += 1; thêm tiếp 1 bộ
    nếu kẹt lâu: shake / khởi động lại từ S* với seed khác
```

**Hàm chồng lấn $E(S)$ (chọn 1 trong 2):**
1. *Độ xuyên thấu liên tục* trên phân rã lồi (đã có Hertel-Mehlhorn + SAT): $E=\sum_{(i,j)} d^{\text{pen}}_{ij}\,\cdot w_{ij}$ — rẻ, tái dùng được `gls_engine.hpp`.
2. *Xấp xỉ bằng đĩa (poles)*: mỗi mảnh ≈ $k$ đĩa; chồng lấn là tổng xuyên thấu đĩa–đĩa, dạng đóng, có gradient. Rẻ hơn nhiều với đa giác lõm, nhưng cần pha tiền xử lý và xấp xỉ có sai số (không ảnh hưởng vì cuối cùng kiểm chứng chính xác).

Khuyến nghị bắt đầu bằng (1) (tái dùng mã), chuyển sang (2) nếu thông lượng (số đánh giá/giây) là nút thắt.

### 2.4. Vì sao hướng này nhắm đúng "bão hòa 60s → 110s"

- Có tín hiệu liên tục → thêm thời gian = thêm bước leo → **đường cong thời gian không còn phẳng**.
- Có thể dùng đa luồng: mỗi luồng một seed/một mảnh dịch, tổng hợp bằng "best overlap".
- Mục tiêu $n+1$ đặt rõ ràng; khi đạt thì nâng $n+2$ — tận dụng hết 120s.

### 2.5. Chỉ số thành công / điều kiện dừng

- Trên `worst20 @ 60s`: số file tăng ít nhất $+1$ bộ **≥ 8/20** (hiện 7/20 ở v6 @30s).
- Đường cong thời gian: Δ(`60s→110s`) **> +0,3%** trên `val100` (hiện ≈ 0).
- Nếu sau 2 tuần chỉ cải thiện < +0,5% trung bình: giữ làm bước hậu xử lý, quay sang ô tuần hoàn (#2).

---

## 3. Điểm yếu #2 — AABB của MaxRects vs. bức tường cache NFP

### 3.1. Chẩn đoán đúng vấn đề

Có hai điều khác nhau bị trộn:

- (a) *Chất lượng cụm:* cặp/cụm hiện hoặc là AABB (mất phần lõm) hoặc NFP-chính xác nhưng khóa trong `{0,2,4,6}`.
- (b) *Cơ hội cấu trúc:* mỗi loại mảnh lặp **8–40 lần** → mọi cụm tốt chỉ cần tính **một lần** rồi nhân bản.

Báo cáo mới đề cập (a). Đòn bẩy lớn hơn là (b).

### 3.2. Các phương án

| Phương án | Mô tả | Ưu | Nhược |
|---|---|---|---|
| **A. Siêu đa giác góc tự do, NFP lười top-$K$** (Elkeran 2013) | Ghép cặp ở góc bất kỳ, chọn $K$ cụm tốt nhất rồi mới tính NFP cho cụm đó. | Đúng hướng báo cáo; kiểm soát cache bằng $K$ nhỏ. | Cache vẫn có thể nở nếu $K$ lớn; cần đo chất lượng cụm bằng *mật độ cụm*. |
| **B. Ô tuần hoàn (periodic cell) + nhân bản** | Giải bài toán nhỏ: $m$ bộ (thường 1–3) trong dải cao $1500$ mm, **tuần hoàn theo $x$ với chu kỳ $p$** (động cơ `Periodic Cylinder` đã có), rồi lặp $\lfloor 6000/p\rfloor$ lần; phần dư xử lý bằng solver hiện có. | Bài toán nhỏ → GLS/overlap-min hiệu quả hơn nhiều; nhân bản lập tức cho $n$ lớn; tận dụng mã có sẵn. | Ranh giới đầu/cuối tuần hoàn lãng phí; $p$ phải chọn khéo; đòi hỏi bài toán *mix loại mảnh* trong 1 ô. |
| **C. Mạng tinh thể (lattice) cho từng cụm** | Với cụm $C$ và góc $\theta$, tìm $(v_1,v_2)$ trên biên NFP$(C,C)$ cực tiểu $|\det(v_1,v_2)|$ sao cho cả $v_1,v_2,v_1-v_2$ không chồng lấn → mật độ lattice. | Cho cận mật độ tức thời cho từng cụm; sàng lọc cụm rất nhanh. | Chỉ tốt khi tấm vải lớn so với cụm; 6000×1500 với cụm lớn thì hiệu ứng biên đáng kể. |

### 3.3. Khuyến nghị

1. **Dùng C làm bộ lọc**, A làm sinh cụm, B làm khung lắp ráp:
   - Sinh cụm 2–4 mảnh ở góc tự do (không cần NFP trọn vẹn: chấm điểm bằng *mật độ cụm* = tổng diện tích mảnh / diện tích bao lồi hoặc diện tích alpha-shape).
   - Sàng bằng mật độ lattice (C) để chọn top-$K$ ($K\approx 8$–$16$).
   - Chỉ top-$K$ mới vào NFP chính xác → **cache không nở** vì số "hình" tổng thể ≈ $K$, không phải $T^2A^2$.
2. **Ô tuần hoàn (B) cho các file có $n_{\text{UB}}\ge 16$:** ô 1–2 bộ trong dải $1500$ mm, tối ưu bằng động cơ ở mục 2. Phần dư đầu/cuối dùng solver chung.
3. **Giữ cache sạch** (bài học v3): mọi góc mới chỉ được vào vòng nóng nếu số lần tái dùng NFP $\ge$ ngưỡng (ước lượng trước bằng số mảnh cùng loại). Thêm số liệu *cache hit rate* vào log để phát hiện loãng sớm.

### 3.4. Rủi ro & ngăn chặn

- Bẫy v3: thêm góc làm tụt điểm do loãng cache → **mọi thay đổi phải qua A/B đo cache-hit** trước.
- Hiệu ứng biên ô tuần hoàn → đo "hao biên" riêng (mục 1).
- Siêu đa giác phải **giữ nguyên chính xác** (không đơn giản hóa) khi xuất; chỉ dùng xấp xỉ khi chấm điểm cụm.

---

## 4. Điểm yếu #3 — Phồng hình học & rời rạc hóa góc

### 4.1. Hiệu chỉnh kỳ vọng (quan trọng)

Báo cáo ghi dư `~0,12 mm` làm mất "1–2% diện tích". Kiểm tra bậc độ lớn:

- Mất diện tích khi mỗi khe lớn hơn tối thiểu một lượng $\delta$: mỗi mảnh dịch ngoài $\delta/2$ trên toàn chu vi, tổng $\approx \tfrac{\delta}{2}\sum P_i$.
- Với $\sum P_i\approx 550\times(400\text{–}1000)\,\text{mm}\approx 2{,}2\text{–}5{,}5\times10^5$ mm và $\delta=0{,}12$:

$$\Delta A\approx 0{,}06\times(2{,}2\text{–}5{,}5)\times10^{5}\approx 1{,}3\text{–}3{,}3\times10^{4}\ \text{mm}^2\;\approx\;0{,}15\text{–}0{,}37\%\ \text{của }9\times10^{6}.$$

→ **thấp hơn 4–10 lần** so với `1–2%`. Cách quy đổi lên điểm số: một bộ ≈ $\tfrac{9\times10^6}{22}\approx 4\times10^5$ mm² ≈ `4,4%` của file. Khả năng một file nằm trong ngưỡng `0,15–0,4%` để được thêm 1 bộ ~ `3–9%` → **kỳ vọng ≈ +0,15–0,4% điểm trung bình**, nhưng phân phối "ăn cả" (vài file nhảy +1 bộ).

> **[CẦN ĐO]** Thay giả định bằng số thật: đo $\sum P_i$ và $\delta$ thực trên `val100` rồi tính lại. Nếu đúng như trên thì #3 là *đánh bóng cuối*, không phải trục chính.

### 4.2. Hướng làm (chi phí thấp, rủi ro thấp)

1. **Micro-compaction chính xác cuối cùng** trên đa giác **gốc** (không đơn giản hóa):
   - Mỗi mảnh theo thứ tự: tìm bước dịch lớn nhất theo hướng $(-1,0),(0,-1),(-1,-1)$ sao cho khoảng cách chính xác tới mọi láng giềng vẫn $\ge 1{,}0005$ mm; dùng **bisection** trên bước, khoảng cách tính bằng cặp cạnh–đỉnh (không cần NFP).
   - Lặp đến hội tụ (monotone → dừng chắc chắn).
2. **Bù đệm theo cặp thay vì toàn cục:** thay `2 × simp_dev` cộng chung bằng sai số *thực tế* của từng cặp (đa giác đơn giản hóa đã biết độ lệch tối đa theo từng mảnh).
3. **Bát giác → đa giác ngoại tiếp mịn hơn (16-gon):** dư đỉnh góc giảm từ `+8,2%` xuống ≈ `+2%` với chi phí cache nhỏ.
4. **Xoay tự do cục bộ ±5°:** dùng trong vòng cuối (không vào cache), mỗi mảnh thử vài góc, chấp nhận nếu mở thêm khoảng trống đo được bằng diện tích rỗng lân cận. Chỉ ăn khi đã có dư địa ở mục 2.

### 4.3. Xoay tự do ở pha tìm kiếm

Xoay tự do chỉ đáng khi **hai loại mảnh khác nhau có cạnh nghiêng gần song song**. Hướng rẻ: **dò góc ghép cạnh** — với mỗi cặp loại mảnh, liệt kê hướng các cạnh dài (>30 mm), ứng viên góc $=$ hiệu hướng giữa hai cạnh; chọn top vài góc/cặp vào cụm ở mục 3 (không đưa vào vòng nóng UCB1). Đây cũng thỏa nguyên tắc "không làm loãng cache".

---

## 5. Bảng ưu tiên (kỳ vọng, chi phí, rủi ro)

| Hạng | Hạng mục | Kỳ vọng ($\Delta$ trung bình) | Công sức | Rủi ro | Phụ thuộc |
|---:|---|---|---|---|---|
| 0 | **E0 chẩn đoán + $n_{\text{UB}}^{\text{kerf}}$** | — (định hướng) | Thấp | Thấp | — |
| 1 | **Overlap-min khả thi $n+1$** (mục 2.3) | **+2–4%** (nếu thắng, vì phá được bão hòa) | Cao | Trung bình (hiệu năng hàm $E$) | E0 |
| 2 | **Cụm top-$K$ + ô tuần hoàn** (mục 3.3) | +1–3% trên $n_{\text{UB}}$ lớn | Trung bình–Cao | Trung bình (biên, cache) | Một phần #1 |
| 3 | **Micro-compaction chính xác + 16-gon** (mục 4.2) | +0,15–0,4% | Thấp | Thấp | — |
| 4 | **Dò góc ghép cạnh** (mục 4.3) | +0,3–1% (kỳ vọng thấp, chưa đo) | Trung bình | Trung bình | Cụm (#2) |
| 5 | LP nén đồng thời (Gomes–Oliveira) | +0,5–1% sau #1 | Cao | Cao (phụ thuộc LP) | Sau #1 |

*Con số kỳ vọng là ước lượng định hướng để xếp thứ tự, **không** phải cam kết; E0 và thí nghiệm sẽ thay thế chúng.*

---

## 6. Kế hoạch thí nghiệm (có điểm dừng quyết định)

**Giao thức chung:** cùng seed, cùng máy Kaggle 4 nhân, `val100 @ 15s`, `worst20 @ 60s`, `set_000743` làm file kiểm định nhanh; so sánh cặp (Wilcoxon) và luôn kèm `valid = 100%`.

| Thí nghiệm | Việc làm | Thành công khi | Nếu thất bại |
|---|---|---|---|
| **E0** | Xuất bảng/ file: $n$, $n_{\text{UB}}$, $n_{\text{UB}}^{\text{kerf}}$, $\sum P_i$, `min_gap` thực, hao biên, tỉ lệ thắng theo tầng | Biết % file còn dư địa thật; hiệu chỉnh mục tiêu | — (bắt buộc) |
| **E1** | Hàm $E(S)$ (penetration trên phân rã lồi) + kiểm tra tốc độ: số đánh giá/s | ≥ `10^5` cặp/s/luồng | Chuyển sang xấp xỉ đĩa (poles) |
| **E2** | Vòng khả thi $n+1$ từ bố cục tốt nhất, đơn luồng | Có file tăng $+1$ bộ mà v6 không đạt | Kiểm tra trọng số GLS / thêm shake |
| **E3** | Đa luồng + seed đa dạng; đo đường cong thời gian `30/60/110s` | Δ(`60→110s`) > +0,3% | Xem lại nhóm nhiễu/ khởi tạo |
| **E4** | Cụm top-$K$ (lọc lattice) vào NFP; đo cache-hit | Cache-hit không giảm so với v6; số bộ không giảm | Giảm $K$ / bỏ góc mới |
| **E5** | Ô tuần hoàn 1–2 bộ + phần dư | Thắng ít nhất 15% file có $n_{\text{UB}}\ge16$ | Chỉ dùng làm khởi tạo cho E2 |
| **E6** | Micro-compaction chính xác + 16-gon | `min_gap` trung bình ≤ 1,03 mm; `valid=100%` | Giữ tắt; không ảnh hưởng chính |

**Cổng chất lượng bắt buộc cho mọi nhánh:** (1) `self_check.hpp` + `checker.py` đều `100%` valid; (2) không file nào rơi xuống `n = 0`; (3) thời gian < `120s` với dự phòng ≥ 10s (đo cả khi máy chấm chậm hơn); (4) kết quả tái lập (cùng seed).

---

## 7. An toàn thi đấu (không đổi)

- **Quy tắc vàng:** mọi tối ưu chỉ áp dụng ở pha tìm kiếm; **bố cục xuất ra luôn qua kiểm chứng chính xác trên đa giác gốc**, rơi về ứng viên hợp lệ kế tiếp nếu lỗi.
- Hàm chồng lấn/xấp xỉ (poles, offset, đơn giản hóa) **không bao giờ** là căn cứ cuối cho tính hợp lệ.
- Khai báo AI, kiểm tra giấy phép thư viện (`Clipper2` BSL-1.0) và điều khoản mã nguồn mở nếu mượn ý từ mã công khai (theo Điều 9.1/10 của thể lệ).
- Giữ **thoát sớm** khi `best_n == n_ub` hoặc khi khả thi đạt mục tiêu — tiết kiệm thời gian, giảm rủi ro vượt `120s`.

---

## 8. Tài liệu tham khảo

**Đã xác minh theo báo cáo gốc:**
- Egeblad, Nielsen & Odgaard (2007), *EJOR* 183(3), 1249–1266.
- Umetani, Yagiura, Imahori, Imamichi, Nonobe & Ibaraki (2009), *ITOR* 16(6), 661–683.
- Gomes & Oliveira (2006), *EJOR*.
- Imamichi, Yagiura & Nagamochi (2009), *Discrete Optimization* 6(4), 345–361.
- Leung, Lin & Zhang (2012), *Computers & OR* 39(3), 678–686.
- Elkeran (2013), *EJOR* 231(3), 757–769.
- Bennell & Song (2010), *J. Heuristics* 16(2), 167–188.
- Stoyan, Pankratov & Romanova (2016), *JORS* 67(5), 786–800; Martinez-Sykora et al. (2017), *EJOR*.

**Cần xác minh lại trước khi trích dẫn:**
- Gardeyn & Wauters (≈2025), thuật toán overlap-minimization mã nguồn mở ("Sparrow") — kiểm tra tên, năm, giấy phép.
- Các khái niệm *poles of inaccessibility* và *mạng tinh thể (lattice) dùng NFP* — nên đối chiếu nguồn gốc trước khi viết vào báo cáo.

# Tài liệu chuẩn bị: IT Hackathon 2026

Tổng hợp những kiến thức cần học, tài liệu nên đọc và các quy định cần biết trước khi bước vào vòng Sơ loại và Chung kết 24 giờ, dựa trên Đề thi chính thức và Thể lệ cuộc thi IT Hackathon 2026.

> Ghi chú 08/12/2026: thống kê huấn luyện được trích từ đề bên dưới khác tập JSON hiện có. Dùng [báo cáo phân tích](../reports/dataset-analysis.md) cho dữ liệu đo thực tế và [rà soát](../reports/submission-review.md) cho các điểm thể lệ cần hỏi BTC.

---

## 1. Hiểu rõ bài toán & Giới hạn kỹ thuật

- **Tên bài toán:** Lập sơ đồ cắt vải 2D (2D Irregular Strip Packing / Nesting / Marker Making).
- **Kích thước tấm vải:** Hình chữ nhật cố định `L = 6000 mm`, `W = 1500 mm`.
- **Cấu trúc một "bộ" sản phẩm:**
  - Tối đa 30 loại mảnh và tổng cộng tối đa 40 mảnh trong một bộ.
  - Mỗi mảnh là một đa giác đơn (3 đến 256 đỉnh, có thể lõm, không có lỗ, đỉnh liệt kê ngược chiều kim đồng hồ) hoặc hình tròn (bán kính nguyên >= 1 mm).
- **Các ràng buộc bắt buộc (vi phạm 1 lỗi = không hợp lệ, tính n = 0):**
  - **Xoay tự do, không lật:** Mảnh được xoay góc bất kỳ từ 0 đến dưới 360 độ, tuyệt đối không đối xứng gương (lật).
  - **Nằm trọn trong vải:** Toàn bộ mảnh nằm trong vùng `[0, L] x [0, W]` (được phép chạm mép vải).
  - **Khe dao cắt (g = 1 mm):** Khoảng cách Euclid nhỏ nhất giữa hai mảnh bất kỳ phải >= 1 mm (áp dụng cho cả hai mảnh cùng bộ; không áp dụng giữa mảnh và mép vải).
  - **Không xếp bộ dở dang:** Mỗi bộ (`set_id`) phải có đủ mọi loại mảnh với đúng số lượng (`quantity`).
- **Mục tiêu chấm điểm:**
  - Giảm thiểu diện tích vải thừa `WA = L x W - n x A_bộ` (tức là xếp được nhiều bộ hoàn chỉnh `n` nhất).
  - Nếu hai lời giải có `WA` chênh nhau dưới `0,01 mm^2` thì đội có thời gian chạy nhanh hơn thắng.
  - **Giới hạn thời gian:** Tối đa 2 phút cho mỗi bộ test.

---

## 2. Kiến thức & Thuật toán nên học trước

### 2.1. Hình học tính toán 2D (Computational Geometry)
- **Công thức dây giày (Shoelace formula):** Tính diện tích có hướng và xác định trọng tâm đa giác.
- **Phép biến đổi cứng (Rigid Transformation):**
  - Xoay một điểm quanh trọng tâm `G` một góc `theta` rồi tịnh tiến đến vị trí mới `C`:
    - `x' = Cx + (x - Gx) * cos(theta) - (y - Gy) * sin(theta)`
    - `y' = Cy + (x - Gx) * sin(theta) + (y - Gy) * cos(theta)`
- **Tính khoảng cách nhỏ nhất (để kiểm tra khe cắt 1 mm):**
  - Khoảng cách giữa điểm và đoạn thẳng.
  - Khoảng cách nhỏ nhất giữa hai đa giác bất kỳ (bao gồm đa giác lõm) và kiểm tra đa giác nằm trong/giao nhau (Point-in-Polygon, Segment-Segment Intersection).
  - Khoảng cách giữa đa giác và hình tròn, giữa hai hình tròn.

### 2.2. Thuật toán xếp mảnh (2D Nesting)
- **Minkowski Sum / Polygon Offset (Buffer):** Mở rộng biên đa giác ra thêm một khoảng an toàn (ví dụ >= 0,5005 mm mỗi phía để hai mảnh chạm biên mở rộng vẫn cách nhau > 1 mm) nhằm biến bài toán khe cắt 1 mm thành bài toán không giao nhau thông thường.
- **No-Fit Polygon (NFP) & Inner-Fit Polygon (IFP):**
  - **NFP:** Xác định quỹ đạo tâm/điểm tham chiếu của mảnh B khi trượt sát xung quanh biên ngoài của mảnh A mà không giao nhau. Đặc biệt hiệu quả để lồng mảnh nhỏ vào chỗ lõm của mảnh lớn.
  - **IFP:** Xác định vùng hợp lệ để đặt mảnh bên trong tấm vải chữ nhật `[0, L] x [0, W]`.
- **Chiến lược đặt mảnh & Tối ưu hóa:**
  - **Bottom-Left Fill (BLF)** hoặc các heuristic chọn vị trí ưu tiên tiết kiệm chiều dài / lấp đầy khoảng trống.
  - **Metaheuristics:** Simulated Annealing (Luyện kim mô phỏng), Genetic Algorithm (Giải thuật di truyền), Tabu Search hoặc Beam Search để tối ưu thứ tự đặt các mảnh và tập góc xoay ứng viên.

---

## 3. Công cụ, Thư viện & Các "bẫy" kỹ thuật

### 3.1. Ngôn ngữ & Thư viện nên làm quen
- **C++ (Khuyên dùng cho lõi thuật toán vì tốc độ nhanh, dễ đạt dưới 2 phút/test):**
  - `Clipper2`: Thư viện cực nhanh và ổn định để làm Polygon Offset (tạo khe cắt 1 mm) và các phép toán giao/hợp đa giác.
  - `Boost.Geometry` hoặc `CGAL`: Hỗ trợ hình học vector chính xác, tính khoảng cách, bao lồi, NFP.
- **Python (Tiện cho phân tích dữ liệu, prototype và viết script kiểm thử):**
  - `Shapely`: Đề thi có nhắc trực tiếp thư viện này để xử lý hình học vector và khoảng cách.
  - `pyclipper`: Binding Python cho Clipper để offset đa giác nhanh.

### 3.2. Các "bẫy" kỹ thuật đề thi cảnh báo
1. **Không dựa riêng vào ảnh bitmap để xác nhận hợp lệ:** Ảnh bitmap bị sai số ở biên lớn hơn chính khe cắt 1 mm, rất dễ vi phạm khe cắt và bị checker chấm `n = 0`. Phải tính toán và kiểm tra lại bằng hình học vector chính xác.
2. **Độ chính xác số thực:** Checker dùng số thực `double` (IEEE 754) với sai số chấp nhận `epsilon = 0,000001 mm`.
   - Khi xuất file JSON kết quả, nên in tọa độ với **ít nhất 9 chữ số thập phân**.
   - Khi đặt mảnh, nên chừa biên an toàn lớn hơn `0,000001 mm` (ví dụ giữ khoảng cách >= `1,001 mm` và cách mép vải một khoảng nhỏ an toàn như `0,0001 mm`).
3. **Hệ trục tọa độ khi vẽ kiểm tra (SVG):** Trục `y` của SVG hướng xuống dưới, trong khi trục `y` của đề thi hướng lên trên.
4. **Hình tròn:** Đầu ra chỉ cần nộp tọa độ `center: [x, y]`, không xấp xỉ hình tròn bằng đa giác khi tính khoảng cách thật với checker.

---

## 4. Tài nguyên & Dữ liệu cần xem trước

1. **Bộ dữ liệu huấn luyện (1000 file JSON từ `set_000000.json` đến `set_000999.json`):**
   - Repo: `https://github.com/miqua2308/ITHackathon.git`
   - Nên đọc kỹ `README.md` trong repo, viết script đọc thử một số file để xem phân bố kích thước mảnh (đặc điểm tập huấn luyện: 6–16 loại mảnh, 8–40 mảnh/bộ, 52–75 đỉnh/đa giác, đường kính ngoại tiếp <= 583 mm).
   - Lưu ý: Bộ test chấm thật ở vòng Chung kết sẽ dùng đường viền hoặc khoảng giá trị khác, không được phép nhận diện tên file/mã băm để trả kết quả dựng sẵn.
2. **Trang Demo, Checker & Leaderboard:**
   - URL: `https://it-hackathon-2026.vercel.app/`
   - Thử nộp một kết quả mẫu (ví dụ từ ví dụ trong đề thi) lên trang demo để nắm cách checker báo lỗi và cách công cụ vẽ SVG hiển thị.

---

## 5. Quy định Thể lệ & Chiến lược thi 24 giờ

### 5.1. Các mốc thời gian chính
- **03/12/2026 – 20/12/2026:** Đăng ký trực tuyến & nộp hồ sơ đề cương (Mẫu S1).
- **21/12/2026:** Sơ loại (nếu có) — chấm ý tưởng sơ bộ.
- **22/12/2026:** Công bố danh sách, hướng dẫn kỹ thuật, AI có trách nhiệm, bảo vệ dữ liệu, SHTT.
- **08:00 ngày 26/12/2026:** Khai mạc & công bố đề vòng Chung kết.
- **09:00 ngày 26/12/2026 – 11:00 ngày 27/12/2026:** Thi lập trình 24 giờ (nộp bài trước 11:15 ngày 27/12/2026).

### 5.2. Quy định bắt buộc trong 24 giờ thi
- **Tạo repo mới & Commit đều đặn:** Tạo kho mã nguồn mới sau thời điểm công bố đề vòng Chung kết, cấp quyền đọc cho BTC và commit thường xuyên (khuyến nghị ít nhất mỗi 2 giờ).
- **Mã nguồn có sẵn & Thư viện:** Chỉ dùng thư viện/mã nguồn mở có giấy phép phù hợp và phải khai báo đầy đủ. Code tự viết từ trước chỉ được dùng nếu đã công khai trước ngày khai mạc và khai báo (nhưng phần đó không được tính điểm sáng tạo, kỹ thuật).
- **Sử dụng công cụ AI:** Được phép dùng nếu khai báo trung thực tên công cụ, phạm vi và mục đích sử dụng theo mẫu của BTC. Không nhập dữ liệu bí mật của Nhà tài trợ hoặc dữ liệu cá nhân người khác vào AI bên ngoài khi chưa được phép.
- **Hồ sơ nộp bài vòng Chung kết (Điều 12):**
  1. Đường dẫn kho mã nguồn (đánh tag lúc hết giờ) kèm tệp `README` mô tả cài đặt, chạy thử.
  2. Slide thuyết trình (tối đa 12 trang).
  3. Video demo (tối đa 3 phút).
  - Thời gian thuyết trình: tối đa 5 phút + 3 phút hỏi đáp.

### 5.3. Phân bổ điểm số (Thang 100 điểm - Điều 15)
Để không mất điểm oan, đội thi cần chú ý cả các tiêu chí ngoài code:
1. **Tính sáng tạo:** 20 điểm
2. **Kỹ thuật & AI (phần việc tự làm trong 24 giờ):** 25 điểm
3. **Tính khả thi & giá trị ứng dụng (giá trị cho doanh nghiệp may mặc):** 20 điểm
4. **Sản phẩm & demo (mức độ hoàn thiện, UX, demo chạy được):** 15 điểm
5. **Thuyết trình & phản biện:** 10 điểm
6. **AI có trách nhiệm & tuân thủ (bảo vệ dữ liệu, minh bạch AI, tuân thủ giấy phép bên thứ ba):** 10 điểm

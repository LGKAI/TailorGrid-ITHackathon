# Rà soát bài sơ loại — đội Cơm Gà

Ngày rà soát: **08/12/2026**. Đối chiếu bản đề/thể lệ ngày 02/12/2026 trong [competition](../competition/), hồ sơ đã điền của đội ở máy cục bộ và mã nguồn hiện có. Chưa xác nhận có thông báo sửa đổi mới của BTC; các mốc dưới đây là mốc ghi trong bản tài liệu này.

## 1. Kết luận về tiến độ

Đội đã vượt giai đoạn đề cương: có hai solver C++17, checker Python/Shapely và checker C++, kiểm thử, benchmark và trình xuất SVG tĩnh. Chưa có API/web chạy được, slide hoặc video demo trong repo. Chưa có bằng chứng chạy toàn bộ 1.000 ca qua solver trong một đợt có log.

Hồ sơ đăng ký có 4 thành viên, đáp ứng quy mô 3–5 người theo Điều 6. Nhóm trưởng là Lê Gia Khánh; các thành viên Trần Trung Hiếu, Phạm Chấn Khoa và Cái Hoàng Bảo Kin. Việc đang là sinh viên, chỉ tham gia một đội, xác nhận trực tuyến và đồng ý xử lý dữ liệu vẫn cần đội tự hoàn tất; repo không xác minh được các thủ tục đó.

## 2. Yêu cầu và phần đã triển khai

| Yêu cầu từ đề / hồ sơ | Bằng chứng trong repo | Đánh giá |
| --- | --- | --- |
| Tối đa số bộ đủ mảnh, `WA = L × W − n × A_bộ` | Hai solver tìm bố cục, hai checker đếm đủ bộ | Đã có; không bảo đảm tối ưu toàn cục |
| Xoay, dời, không lật; giữ đủ và đúng thứ tự đỉnh | Solver xuất 10 chữ số thập phân; Python kiểm tra phép biến đổi cứng | Đã triển khai và có kiểm thử lỗi lật/co giãn/thiếu đỉnh |
| Biên vải, khe ít nhất 1 mm, sai số 1e-6 mm | Checker Python và C++ tính bằng hình học vector | Có kiểm tra cục bộ, chưa đối chiếu trực tiếp checker BTC |
| Đa giác lõm và hình tròn | NFP/Clipper2; nhánh `radius`/`center`; kiểm thử và ca tổng hợp | Chạy được trên các ca kiểm tra, chưa kiểm chứng mọi hình học đến 256 đỉnh |
| Chạy tối đa 120 giây mỗi ca | CLI nhận ngân sách giây, có kiểm tra thời gian trong tìm kiếm | Đã đo ca ngắn; chưa thử toàn bộ dữ liệu ở sát trần 120 giây |
| Chạy không mạng, không nhận diện test để trả bố cục dựng sẵn | Solver đọc hình học từ JSON, không có lời gọi mạng hoặc bảng bố cục theo tên test trong mã đã rà soát | Phù hợp ở mức rà mã; build/cài đặt ban đầu vẫn cần mạng |
| Đánh giá trên 1.000 đầu vào theo B5 | Có script phân tích đủ 1.000 JSON; báo cáo cũ benchmark 10 ca | Chưa đủ bằng chứng benchmark solver trên toàn bộ tập |
| Chương trình, mã nguồn, README theo B6 | CLI, CMake và README đã có | Có thể chạy lại theo hướng dẫn |
| SVG mở rộng theo B6 | `scripts/benchmark.py --svg` | Có SVG tĩnh; web tương tác vẫn là kế hoạch |

Solver chính chỉ thử các góc ứng viên hữu hạn (4/8 góc tùy nhánh). Đề cho phép xoay tự do, không bắt buộc duyệt mọi góc; hạn chế này ảnh hưởng chất lượng tìm kiếm. NFP có lượng tử hóa/rút gọn; tên “Exact NFP” không chứng minh toàn bộ đầu ra luôn hợp lệ. Luôn kiểm tra lời giải cuối bằng hình học gốc.

Các trọng số xếp hạng trong mã hiện được khởi tạo bằng tay, kết hợp UCB1 để phân bổ tìm kiếm. Chưa có pipeline hoặc dữ liệu huấn luyện trọng số để xác nhận một mô hình ML đã được huấn luyện.

## 3. Kết quả kiểm chứng lần này

Môi trường: Windows, GNU g++ 14.1.0, C++17, CMake Release, Python 3.12, pytest 9.2.0 và Shapely 2.2.0 theo `uv.lock`, Clipper2 commit `21ebba05db8894f0c7217ad35ea518080f324946`. Chỉ thay đường dẫn include khi chuyển mã C++; không sửa thuật toán.

| Kiểm tra | Kết quả |
| --- | --- |
| `uv sync --locked --offline` sau cài dependency và `uv run --locked --offline pytest -q` | Đồng bộ khớp lock; **12/12 kiểm thử qua** |
| Build CMake từ nguồn, tải dependency cố định | Build đủ `nfp_clipper_solver.exe`, `solver.exe`, `checker.exe` |
| Chạy NFP trên `set_000000`, ngân sách 10 giây | `n = 26`, WA `2.475.863,917419 mm²`, sử dụng `72,4904%`; qua cả hai checker |
| Benchmark NFP 3 ca, stride 100, ngân sách 10 giây | 3/3 hợp lệ theo C++; số bộ 26, 16, 18; sử dụng trung bình 73,53%; tổng WA khoảng `7.148.025 mm²` |
| Thời gian toàn tiến trình của 3 ca | 10,47 / 9,60 / 9,13 giây; khác ngân sách tìm kiếm và phụ thuộc máy |
| Đa giác chữ L + hình tròn, vải tổng hợp 300 × 200, ngân sách 3 giây | NFP 26 bộ, bổ trợ 27 bộ; cả hai qua checker Python và C++ |
| Không xếp vừa: vải 100 × 100, hình tròn bán kính 100 | NFP trả placements rỗng; Python xác nhận hợp lệ, n = 0 |
| Phân tích toàn bộ tập | 1.000 JSON, 11.593 loại đa giác, không có hình tròn; 0 lỗi đầu vào được script phát hiện |

Đây là kiểm chứng cục bộ, không phải điểm leaderboard. Bảng 10 ca trong [báo cáo solver](solver-technical-report.md) là số liệu lưu từ trước và chưa có log gốc để tái kiểm chứng đầy đủ. Cột `min_gap` của checker C++ chỉ xét các cặp qua lọc AABB, không phải đo khoảng cách nhỏ nhất toàn cục. Chưa chạy Linux/macOS hoặc benchmark toàn bộ 1.000 ca solver.

## 4. Hồ sơ đăng ký cần cập nhật

- **B3** đang ghi “đang ở giai đoạn đề cương, chưa lập trình và chưa có số liệu thử nghiệm”, đã lạc hậu so với repo. Chưa tự thay nội dung Word gốc.
- **B1** ghi 52–75 đỉnh theo mô tả trong đề; nên phân biệt mô tả BTC với dữ liệu đội đo thực tế.
- **B5**: phân biệt mục tiêu tối ưu với kết quả hiện tại; không ghi đã kiểm chứng toàn bộ 1.000 ca nếu mới phân tích đầu vào.
- Ngày ký và chữ ký nhóm trưởng vẫn cần hoàn thiện khi nộp. Phần xác nhận/đồng ý trên biểu mẫu trực tuyến không suy ra từ file Word.
- Các trường định danh và tài khoản chỉ có trong bản hồ sơ cục bộ; bản này tiếp tục không được đưa lên Git, không chép lại sang báo cáo công khai.

Đoạn đề xuất cho **B3**, để đội dùng khi cập nhật bản nộp:

> Nhóm đã triển khai nguyên mẫu CLI C++17 gồm solver dùng NFP/Clipper2 và một solver bổ trợ, kèm hai bộ kiểm tra cục bộ Python/C++. Đã phân tích 1.000 tệp đầu vào huấn luyện. Trong đợt kiểm tra ngày 08/12/2026, solver chính tạo lời giải hợp lệ theo checker C++ trên 3 ca được chọn với ngân sách 10 giây/ca, lần lượt đạt 26, 16 và 18 bộ; hiệu suất sử dụng vải trung bình 73,53%. Một ca huấn luyện và các ca tổng hợp có đa giác lõm, hình tròn được kiểm tra thêm bằng checker Python. Chưa đánh giá solver trên toàn bộ tập, chưa đối chiếu kết quả với checker BTC và chưa hoàn thiện API/web.

## 5. Phân biệt sơ loại và chung kết

Theo Điều 7–8, đăng ký trực tuyến và đề cương diễn ra 03–20/12/2026; sơ loại dự kiến 21/12, danh sách 22/12. Hồ sơ đội định hướng đúng bài toán và có kết quả sơ khởi để bổ sung proposal.

Theo Điều 9–12, **chung kết** yêu cầu repo mới sau công bố đề, cấp quyền đọc BTC, commit thường xuyên (khuyến nghị mỗi 2 giờ). Phần tự viết từ trước chỉ dùng khi đã công khai trước khai mạc và khai báo, không tính điểm sáng tạo/kỹ thuật cho phần có sẵn. Repo chuẩn bị này không tự thay thế repo thi chung kết. Cần khai báo AI và tài nguyên theo mẫu BTC; đã thêm [ghi nhận nội bộ](resource-declaration.md).

Hồ sơ chung kết gồm URL repo và README, slide tối đa 12 trang, video tối đa 3 phút, tag mã hết giờ. Thuyết trình tối đa 5 phút và hỏi đáp 3 phút. Thang 100 điểm ở Điều 15 gồm sáng tạo 20, kỹ thuật/AI 25, khả thi 20, sản phẩm/demo 15, thuyết trình 10, tuân thủ 10; không đồng nhất điểm tổng thể này với thứ hạng WA của đề thuật toán.

## 6. Điểm chưa thống nhất cần hỏi BTC

| Nội dung | Các bản ghi hiện có |
| --- | --- |
| Số đội vào chung kết | Điều 6 ghi tối đa 10; bảng Điều 8 còn ghi tối đa `[30]` |
| Thời lượng thi | Gọi là 24 giờ nhưng lịch ghi 09:00 26/12 đến 11:00 27/12 (26 giờ); khai mạc/công bố đề lúc 08:00 |
| Thống kê huấn luyện | Đề/hồ sơ: 8–40 mảnh, 52–75 đỉnh, đường kính tối đa 583 mm; dữ liệu hiện có: 9–40 mảnh, 4–96 đỉnh, tối đa 603,49 mm |
| Cách đo thời gian và nền tảng nộp | Đề nói cách đo sẽ công bố sau; thể lệ nói nền tảng sẽ thông báo |
| Biểu mẫu và văn bản | Thể lệ còn chỗ `[Tên trường]`; nên xác nhận bản cuối và mẫu khai báo AI |

Giữ nguyên tài liệu gốc; các chênh lệch trên là đối chiếu nội bộ, không tự diễn giải thành quy định mới. Không gửi liên hệ BTC trong đợt xử lý này.

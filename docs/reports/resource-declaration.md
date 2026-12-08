# Ghi nhận AI, mã có sẵn và tài nguyên

Ngày cập nhật: 08/12/2026. Đây là ghi nhận nội bộ, chưa phải mẫu khai báo chính thức của BTC.

## Mã chuẩn bị trước vòng chung kết

Repo hiện có solver C++17, checker Python/C++, kiểm thử, phân tích dữ liệu và benchmark. Toàn bộ phần đã tồn tại trước thời điểm công bố đề chung kết cần được khai báo nếu dùng lại theo Điều 9.2. Đội cần lưu commit/URL công khai và thời điểm công khai thực tế; đợt rà soát này không xác nhận repo đã công khai trước khai mạc.

## Công cụ AI

Trong đợt 08/12/2026 đã dùng **OpenAI Codex** để đọc tài liệu, đối chiếu tiến độ, sắp xếp thư mục, viết CMake/hướng dẫn và chạy kiểm tra. Đội cần tự rà lại và giải thích được thay đổi. Công cụ không được gọi khi chạy solver.

Các công cụ AI đã dùng ở các đợt phát triển thuật toán trước chưa được xác minh đầy đủ trong lần rà soát này. Các thành viên cần bổ sung tên công cụ, phần việc và mục đích thực tế trước khi nộp bản khai; không coi bảng ghi nhận này là bằng chứng rằng chưa từng dùng AI trước đó.

## Tài nguyên

Nguồn và phiên bản được ghi trong [THIRD_PARTY_NOTICES](../../THIRD_PARTY_NOTICES.md). Dùng `uv.lock` cho dependency Python, commit cố định trong CMake cho Clipper2. Bộ dữ liệu gồm 1.000 JSON hiện có trong repo, khác một số thống kê mô tả ở đề gốc; xem báo cáo rà soát.

## Hồ sơ còn cần đội hoàn tất

- Cập nhật B3 của proposal bằng kết quả kiểm chứng, không sửa ngược lịch sử hồ sơ gốc.
- Bổ sung khai báo AI trước đây và mã có sẵn theo mẫu chính thức của BTC.
- Xác nhận các điểm lịch trình/số đội chưa thống nhất trong thể lệ.
- Nếu vào chung kết: tạo repo mới đúng thời điểm, cấp quyền đọc BTC, commit thường xuyên, tag hết giờ; chuẩn bị slide tối đa 12 trang và video tối đa 3 phút.

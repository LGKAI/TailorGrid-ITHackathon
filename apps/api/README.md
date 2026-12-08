# API — kế hoạch

Chưa có mã FastAPI, dependency hoặc lệnh khởi động dịch vụ trong repo. Thành phần chạy được hiện tại là CLI, xem [hướng dẫn chạy](../../README.md).

Dự kiến `POST /api/solve` nhận JSON, gọi solver C++ rồi kiểm tra lại; `POST /api/validate` kiểm tra cặp đầu vào/lời giải bằng checker Python. Cần giới hạn thời gian chạy và quản lý tệp cho từng yêu cầu trước khi triển khai.

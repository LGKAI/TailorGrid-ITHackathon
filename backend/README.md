# Backend API (Chặng 3)

Thư mục chứa dịch vụ FastAPI kết nối lõi thuật toán C++ (`solver/`) và bộ kiểm tra hợp lệ (`checker/`) với giao diện Web (`frontend/`).

## API dự kiến
- `POST /api/solve`: Nhận file JSON đầu vào (hoặc chọn file trong `data/train/`), gọi binary C++ chạy tối ưu, chấm lại qua `checker/` và trả về `placements` cùng thông số (`valid`, `n`, `wa`, `utilization`, `runtime_ms`, `errors`).
- `POST /api/validate`: Kiểm tra độc lập một cặp file đầu vào và file lời giải JSON.

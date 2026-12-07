# Frontend Web & SVG Viewer (Chặng 3)

Thư mục chứa giao diện Web (React / Next.js + Tailwind CSS) cho phép trực quan hóa sơ đồ cắt vải 2D.

## Tính năng dự kiến
- Kéo-thả hoặc chọn nhanh file JSON từ bộ dữ liệu `data/train/`.
- Canvas SVG tương tác hỗ trợ Zoom & Pan (quy đổi trục `y` hướng lên của đề bài sang trục `y` hướng xuống của SVG) để kiểm tra khe cắt 1 mm và vị trí lồng ghép.
- Tô màu theo bộ (`set_id`) hoặc loại mảnh (`piece_id`), hiển thị thông số `n`, `WA`, tỷ lệ sử dụng vải, thời gian chạy và xuất file JSON kết quả.

# Solver (Chặng 2 & Chặng 4)

Thư mục chứa lõi thuật toán xếp mảnh 2D (Nesting / Marker Making) viết bằng C++17.

## Kế hoạch triển khai
- **Chặng 2 (Baseline):** Đọc/ghi JSON (`nlohmann/json`), phép xoay-dời quanh trọng tâm (xuất ít nhất 9 chữ số thập phân), chiến lược Bottom-Left Fill (BLF) theo từng bộ hoàn chỉnh với khe cắt an toàn >= 1,001 mm, kiểm chứng chéo bằng `checker/`.
- **Chặng 4 (Tối ưu):** Tích hợp `Clipper2` cho polygon offset/boolean chính xác, No-Fit Polygon (NFP) để lồng mảnh vào vùng lõm (71,87% đa giác trong tập huấn luyện là đa giác lõm), tìm kiếm đa luồng (`std::thread`) với giới hạn thời gian < 120 giây/bộ test.

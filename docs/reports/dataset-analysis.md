# Phân tích Bộ dữ liệu Huấn luyện IT Hackathon 2026

Nguồn dữ liệu: `data\train` (1000 file JSON).

## 1. Tổng quan & Kiểm tra tính hợp lệ dữ liệu đầu vào
- Tổng số file: 1000
- Kích thước tấm vải (L x W): 6000 x 1500 mm (Diện tích = 9,000,000 mm^2)
- Tổng số loại mảnh đa giác: 11,593
- Tổng số loại mảnh hình tròn: 0
- Số lỗi vi phạm cam kết đầu vào (đa giác đơn, CCW, diện tích > 0, không trùng đỉnh liên tiếp): 0

## 2. Thống kê cấu trúc bộ sản phẩm & hình học

| Chỉ số | Min | Trung vị (Median) | Trung bình (Mean) | Max |
|---|---:|---:|---:|---:|
| Số loại mảnh mỗi bộ | 6 | 12.0 | 11.59 | 16 |
| Tổng số mảnh mỗi bộ | 9 | 25.0 | 24.97 | 40 |
| Số đỉnh mỗi đa giác | 4 | 36.0 | 40.34 | 96 |
| Đường kính quanh trọng tâm (mm) | 13.98 | 212.95 | 237.98 | 603.49 |
| Diện tích 1 bộ A_bộ (mm^2) | 201,517.71 | 420,050.40 | 462,671.13 | 1,350,210.06 |
| Chặn trên lý thuyết số bộ n_max | 6 | 21.0 | 22.51 | 44 |
| Chặn dưới vải thừa lý thuyết WA_min (mm^2) | 183.80 | 199,619.08 | 233,777.27 | 1,254,637.77 |
| Hiệu suất sử dụng vải tối đa lý thuyết (%) | 86.06% | 97.78% | 97.40% | 100.00% |

## 3. Đặc điểm hình học quan trọng cho thuật toán
- **Tỷ lệ đa giác lõm:** 8,332 / 11,593 (71.87%). Phần lớn mảnh rập đều có phần lõm, đòi hỏi thuật toán No-Fit Polygon (NFP) hoặc ghép lồng sâu thay vì chỉ dùng hình bao chữ nhật (bounding box).
- **Tỷ lệ đa giác có 3 đỉnh liên tiếp gần thẳng hàng:** 1,844 / 11,593 (15.91%). Thuật toán cần xử lý tốt đỉnh thẳng hàng khi rút gọn hoặc tính NFP, nhưng lúc xuất kết quả cuối cùng bắt buộc phải giữ nguyên đủ số lượng và thứ tự đỉnh gốc.
- **Kích thước mảnh so với bề rộng vải W = 1500 mm:** Đường kính ngoại tiếp quanh trọng tâm lớn nhất đo được là 603.49 mm (< 1500 mm), khẳng định mọi mảnh đều có thể xoay tự do 360 độ mà không vượt quá bề rộng tấm vải.
- **Hình tròn trong tập huấn luyện:** Không có hình tròn trong 1000 file huấn luyện, tuy nhiên bộ kiểm tra cục bộ (`checker/`) và solver ở các chặng sau vẫn hỗ trợ đầy đủ hình tròn theo đúng đặc tả đề thi.

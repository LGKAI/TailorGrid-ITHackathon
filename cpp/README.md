# Mã nguồn C++

| Đường dẫn | Vai trò |
| --- | --- |
| `solver/nfp_solver.cpp` | Solver chính dùng NFP, Clipper2, heuristic và tìm kiếm đa luồng |
| `solver/baseline_solver.cpp` | Solver bổ trợ không phụ thuộc thư viện hình học ngoài |
| `checker/main.cpp` | Checker vector cục bộ cho benchmark |
| `common/mini_json.hpp` | Parser JSON dùng chung |

Build từ thư mục gốc bằng CMake theo [README](../README.md). CMake tạo `build/nfp_clipper_solver`, `build/solver`, `build/checker` (Windows thêm `.exe`). Tên binary giữ ổn định để script benchmark tiếp tục dùng được.

Không sửa thuật toán trong đợt tổ chức lại này. “Exact NFP” trong báo cáo là cách dựng miền đặt trên biểu diễn hình học đã tiền xử lý, có lượng tử hóa và rút gọn; không phải chứng minh tối ưu hay chính xác tuyệt đối. Solver chính dùng tập góc ứng viên hữu hạn; hình tròn dùng đa giác ngoại tiếp để tìm vị trí và xuất lại tâm.

Nếu chỉ cần build solver bổ trợ và checker, không tải Clipper2:

```powershell
New-Item -ItemType Directory -Force build | Out-Null
g++ -O3 -std=c++17 -pthread cpp/solver/baseline_solver.cpp -o build/solver.exe
g++ -O3 -std=c++17 cpp/checker/main.cpp -o build/checker.exe
```

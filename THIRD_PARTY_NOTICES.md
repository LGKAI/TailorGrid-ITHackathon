# Nguồn và tài nguyên bên thứ ba

| Tài nguyên | Nguồn / phiên bản | Sử dụng |
| --- | --- | --- |
| Clipper2 | [AngusJohnson/Clipper2](https://github.com/AngusJohnson/Clipper2/tree/21ebba05db8894f0c7217ad35ea518080f324946), 2.0.1, commit `21ebba05db8894f0c7217ad35ea518080f324946` | C++ NFP, hợp/trừ/offset đa giác; [Boost Software License 1.0](https://github.com/AngusJohnson/Clipper2/blob/21ebba05db8894f0c7217ad35ea518080f324946/LICENSE) được giữ trong dependency CMake tải về |
| Shapely | [shapely/shapely](https://github.com/shapely/shapely), phiên bản khóa trong `uv.lock` | Checker Python và phân tích; BSD 3-Clause, kèm thành phần GEOS và giấy phép riêng trong bản phân phối |
| pytest | [pytest-dev/pytest](https://github.com/pytest-dev/pytest), phiên bản khóa trong `uv.lock` | Kiểm thử; MIT |
| Dữ liệu huấn luyện | [miqua2308/ITHackathon](https://github.com/miqua2308/ITHackathon), được đề bài dẫn | 1.000 JSON hiện lưu trong `data/train/`; dùng theo phạm vi cuộc thi, chưa xác minh quyền cấp phép lại ngoài cuộc thi |
| Đề, thể lệ, biểu mẫu | BTC, bản ngày 02/12/2026 lưu ở `docs/competition/` | Đối chiếu yêu cầu và chuẩn bị hồ sơ |

Không tự gán giấy phép mã nguồn của đội khi chưa có quyết định của các tác giả. Khi đóng gói hoặc phân phối, giữ thông báo và giấy phép của các thành phần phụ thuộc đi kèm. Khai báo theo mẫu BTC khi được công bố, xem [ghi nhận tài nguyên](docs/reports/resource-declaration.md).

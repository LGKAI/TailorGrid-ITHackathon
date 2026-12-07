# TailorGrid - IT Hackathon 2026

Giải pháp Web và thuật toán tối ưu hóa sơ đồ cắt vải 2D (2D Irregular Strip Packing / Marker Making) cho cuộc thi **IT Hackathon 2026** (Đoàn Khoa CNTT - Trường ĐH Quốc tế, ĐHQG-HCM).

## Cấu trúc thư mục

- `checker/` — Bộ kiểm tra tính hợp lệ độc lập bằng Python (`Shapely`) bám sát quy chuẩn của đề thi: khớp bản sao cứng (chỉ xoay + dời, sai số <= 0,000001 mm), nằm trong vải `[0, L] x [0, W]`, khe dao cắt >= 1 mm (đa giác-đa giác, đa giác-hình tròn, hình tròn-hình tròn), đủ bộ hoàn chỉnh, tính `n` và `WA`.
- `scripts/` — Công cụ phân tích bộ dữ liệu huấn luyện (`analyze_dataset.py`).
- `data/` — Bộ dữ liệu huấn luyện 1000 file JSON (`data/train/set_000000.json` đến `set_000999.json`).
- `docs/` — Tài liệu cuộc thi và báo cáo phân tích dữ liệu (`docs/dataset_analysis.md`).
- `solver/` — Khung cho lõi thuật toán C++17 (Chặng 2 & Chặng 4).
- `backend/` — Khung cho API FastAPI (Chặng 3).
- `frontend/` — Khung cho giao diện Web + SVG Viewer (Chặng 3).
- `chuan_bi_IT_Hackathon_2026.md` — Tài liệu tổng hợp kiến thức, thuật toán, bẫy kỹ thuật và thể lệ cần chuẩn bị.

## Cài đặt môi trường Python (Chặng 1)

Yêu cầu đã cài `uv` và Python >= 3.11:

```bash
uv sync
```

## Sử dụng Local Checker

Kiểm tra một file lời giải JSON với file đầu vào tương ứng:

```bash
.venv/bin/python -m checker.checker <input.json> <output.json>
```

Chạy bộ unit test cho checker:

```bash
.venv/bin/pytest -v checker/tests
```

## Phân tích bộ dữ liệu huấn luyện

Chạy script thống kê toàn bộ 1000 file trong `data/train/` và xuất báo cáo ra `docs/dataset_analysis.md`:

```bash
.venv/bin/python scripts/analyze_dataset.py
```

Xem chi tiết kết quả thống kê tại [docs/dataset_analysis.md](docs/dataset_analysis.md).

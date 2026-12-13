# TailorGrid Quality v7 Report (fa3dcd2 + 16/12-gon NFP + Cavity-Seeded n+1 GLS Loop)

- **Environment**: Linux-6.18.55+-x86_64-with-glibc2.39, 4 cores, `g++ -O3 -std=c++17`
- **Total Runtime**: 35.4 min

## 1. Top-20 Hardest Files (`@ 30s` vs. previous `15s` baseline)
- **Avg Util**: `64.91%` -> **76.12%** (`+11.21%`)
- **Files improved (`delta_n > 0`)**: **20 / 20** | **Total `+n`**: **+25**

| File | UB | Old `n` | New `n` | Delta | New Util% | Source |
|---|---:|---:|---:|---:|---:|---|
| `set_000563.json` | 6 | 4 | **5** | +1 | 75.01% | compaction |
| `set_000542.json` | 9 | 6 | **7** | +1 | 71.95% | compaction |
| `set_000493.json` | 7 | 5 | **6** | +1 | 75.79% | compaction |
| `set_000583.json` | 10 | 7 | **8** | +1 | 73.46% | compaction |
| `set_000806.json` | 9 | 6 | **7** | +1 | 75.06% | compaction |
| `set_000470.json` | 10 | 7 | **8** | +1 | 73.88% | compaction |
| `set_000622.json` | 7 | 5 | **6** | +1 | 77.78% | compaction |
| `set_000684.json` | 9 | 6 | **7** | +1 | 75.63% | compaction |
| `set_000388.json` | 9 | 6 | **7** | +1 | 76.27% | maxrects |
| `set_000230.json` | 7 | 5 | **6** | +1 | 78.54% | compaction |
| `set_000040.json` | 9 | 6 | **7** | +1 | 76.41% | compaction |
| `set_000948.json` | 7 | 5 | **6** | +1 | 78.59% | compaction |
| `set_000743.json` | 30 | 20 | **24** | +4 | 78.94% | compaction |
| `set_000271.json` | 9 | 6 | **7** | +1 | 76.84% | compaction |
| `set_000954.json` | 15 | 10 | **12** | +2 | 79.15% | compaction |
| `set_000631.json` | 10 | 7 | **8** | +1 | 75.50% | compaction |
| `set_000951.json` | 9 | 6 | **7** | +1 | 77.19% | compaction |
| `set_000816.json` | 12 | 8 | **9** | +1 | 74.52% | compaction |
| `set_000905.json` | 18 | 12 | **14** | +2 | 77.35% | compaction |
| `set_000350.json` | 12 | 8 | **9** | +1 | 74.59% | compaction |

## 2. 100 Held-Out Validation Files (`@ 15s`, `set_000700..set_000999` stride 3)
- **Validity**: **100/100 OK** | **`n = 0`**: **0**
- **Avg Util**: **78.74%** (Median: **79.02%**)
- **Source of Best**: `{'compaction': 39, 'maxrects': 53, 'nfp_tiled': 7, 'gls': 1}`

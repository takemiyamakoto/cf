# Momentum-grid progress

**0 of 10 crystals** meet the full electronic criterion. The highest gain on the largest nuclear basis and latest available grids is 3.266e-100 in PdD. Break-even requires 1.

Each cell gives the largest percentage change in any of the nine rates over both modes and every nuclear solution at the finest inner grid. A dash means the comparison is unavailable. Bold values are below 1%. Each path requires three consecutive passes. A larger change resets the count.

| Mesh | Complete paths | Paths passing this step | Paths with three consecutive passes |
|---|---:|---:|---:|
| 2³ → 4³ | 39/39 | 0 | 0 |
| 4³ → 6³ | 37/39 | 3 | 0 |

## Minimum work beyond the completed paths

At least **1,161** direct electronic calculations are required beyond this snapshot if every next refinement passes. The count includes points already saved on incomplete paths. It counts a shared equilibrium geometry only once per grid and excludes points obtained by symmetry. Denser grids generally take longer per calculation.

| Grid | Direct calculations |
|---|---:|
| 6³ | 24 |
| 8³ | 397 |
| 10³ | 397 |
| 12³ | 343 |

## Bond and strain comparisons

Path names encode the crystal, fractional strain and indices of the moving pair. The earliest passing mesh assumes that every remaining step passes. It is a lower bound on the work still needed, with no guarantee of convergence.

| Path | 2³ → 4³ | 4³ → 6³ | Consecutive passes | Earliest passing mesh |
|---|---:|---:|---:|---:|
| `PdD_+0.0000_4-5` | 100% | 426.38% | 0 | 12³ |
| `PdD_+0.0200_4-5` | 100% | 520.48% | 0 | 12³ |
| `PdD_-0.0200_4-5` | 100% | 359.62% | 0 | 12³ |
| `PdD075_+0.0000_4-5` | 100% | 113.67% | 0 | 12³ |
| `PdD075_+0.0200_4-5` | 100% | 121.08% | 0 | 12³ |
| `PdD075_-0.0200_4-5` | 100% | 109.28% | 0 | 12³ |
| `TiD2_+0.0000_4-5` | 112.67% | 12.184% | 0 | 12³ |
| `TiD2_+0.0200_4-5` | 116.25% | 11.853% | 0 | 12³ |
| `TiD2_-0.0200_4-5` | 108.35% | 12.438% | 0 | 12³ |
| `TiD2_tet_+0.0000_4-5` | 135.37% | 12.712% | 0 | 12³ |
| `TiD2_tet_+0.0200_4-5` | 136.43% | 12.469% | 0 | 12³ |
| `TiD2_tet_-0.0200_4-5` | 133.76% | 12.813% | 0 | 12³ |
| `TiD2_v2_1_+0.0000_4-5` | 80.465% | 3.2166% | 0 | 12³ |
| `TiD2_v2_1_+0.0000_4-8` | 94.22% | 1.1665% | 0 | 12³ |
| `TiD2_v2_1_+0.0000_8-9` | 125.15% | 4.0108% | 0 | 12³ |
| `TiD2_v2_1_+0.0200_4-5` | 73.52% | 2.7436% | 0 | 12³ |
| `TiD2_v2_1_+0.0200_4-8` | 80.676% | **0.53468%** | 1 | 10³ |
| `TiD2_v2_1_+0.0200_8-9` | 104.16% | 3.7109% | 0 | 12³ |
| `TiD2_v2_1_-0.0200_4-5` | 86.544% | 3.6862% | 0 | 12³ |
| `TiD2_v2_1_-0.0200_4-8` | 108.81% | 1.3357% | 0 | 12³ |
| `TiD2_v2_1_-0.0200_8-9` | 148.91% | 4.5532% | 0 | 12³ |
| `TiD2_v2_2_+0.0000_4-7` | 76.17% | 4.409% | 0 | 12³ |
| `TiD2_v2_2_+0.0000_6-7` | 87.558% | **0.75156%** | 1 | 10³ |
| `TiD2_v2_2_+0.0200_4-7` | 68.635% | 3.7376% | 0 | 12³ |
| `TiD2_v2_2_+0.0200_6-7` | 72.951% | **0.32677%** | 1 | 10³ |
| `TiD2_v2_2_-0.0200_4-7` | 83.033% | 5.0861% | 0 | 12³ |
| `TiD2_v2_2_-0.0200_6-7` | 103.35% | 1.1462% | 0 | 12³ |
| `TiD2_v2_3_+0.0000_4-6` | 57.66% | 4.3763% | 0 | 12³ |
| `TiD2_v2_3_+0.0200_4-6` | 52.599% | 3.6429% | 0 | 12³ |
| `TiD2_v2_3_-0.0200_4-6` | 62.392% | 5.179% | 0 | 12³ |
| `YD2_+0.0000_4-5` | 86.445% | 38.159% | 0 | 12³ |
| `YD2_+0.0200_4-5` | 84.875% | 36.538% | 0 | 12³ |
| `YD2_-0.0200_4-5` | 87.708% | 39.646% | 0 | 12³ |
| `ZrD15_+0.0000_4-6` | 134.54% | 13.004% | 0 | 12³ |
| `ZrD15_+0.0200_4-6` | 140.29% | 12.297% | 0 | 12³ |
| `ZrD15_-0.0200_4-6` | 128.7% | — | 0 | 10³ |
| `ZrD2_+0.0000_4-5` | 952.38% | 5.2809% | 0 | 12³ |
| `ZrD2_+0.0200_4-5` | 882.3% | — | 0 | 10³ |
| `ZrD2_-0.0200_4-5` | 1034% | 4.9512% | 0 | 12³ |

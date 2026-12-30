# Momentum-grid progress

**0 of 10 crystals** meet the full electronic criterion. The highest gain on the largest nuclear basis and latest available grids is 3.266e-100 in PdD. Break-even requires 1.

Each cell gives the largest percentage change in any of the nine rates over both modes and every nuclear solution at the finest inner grid. A dash means the comparison is unavailable. Bold values are below 1%. Each path requires three consecutive passes. A larger change resets the count.

Percentages are relative to the coarser grid, so a fall can never exceed 100%. The factor beside each one gives the largest ratio on the same step, with × for a rise and ÷ for a fall.

| Mesh | Complete paths | Paths passing this step | Paths with three consecutive passes |
|---|---:|---:|---:|
| 2³ → 4³ | 39/39 | 0 | 0 |
| 4³ → 6³ | 39/39 | 3 | 0 |

## Minimum work beyond the completed paths

At least **1,161** direct electronic calculations are required beyond this snapshot if every next refinement passes. The count includes points already saved on incomplete paths. It counts a shared equilibrium geometry only once per grid and excludes points obtained by symmetry. Denser grids generally take longer per calculation.

| Grid | Direct calculations |
|---|---:|
| 8³ | 397 |
| 10³ | 397 |
| 12³ | 367 |

## Bond and strain comparisons

Path names encode the crystal, fractional strain and indices of the moving pair. The earliest passing mesh assumes that every remaining step passes. It is a lower bound on the work still needed, with no guarantee of convergence.

| Path | 2³ → 4³ | Factor | 4³ → 6³ | Factor | Consecutive passes | Earliest passing mesh |
|---|---:|---:|---:|---:|---:|---:|
| `PdD_+0.0000_4-5` | 100% | ÷ 1.7 × 10⁹ | 426.38% | × 5.264 | 0 | 12³ |
| `PdD_+0.0200_4-5` | 100% | ÷ 2.7 × 10⁹ | 520.48% | × 6.205 | 0 | 12³ |
| `PdD_-0.0200_4-5` | 100% | ÷ 3.2 × 10⁸ | 359.62% | × 4.596 | 0 | 12³ |
| `PdD075_+0.0000_4-5` | 100% | ÷ 3.8 × 10⁷ | 113.67% | × 2.137 | 0 | 12³ |
| `PdD075_+0.0200_4-5` | 100% | ÷ 1.2 × 10⁸ | 121.08% | × 2.211 | 0 | 12³ |
| `PdD075_-0.0200_4-5` | 100% | ÷ 8.7 × 10⁶ | 109.28% | × 2.093 | 0 | 12³ |
| `TiD2_+0.0000_4-5` | 112.67% | × 2.127 | 12.184% | × 1.122 | 0 | 12³ |
| `TiD2_+0.0200_4-5` | 116.25% | × 2.163 | 11.853% | × 1.119 | 0 | 12³ |
| `TiD2_-0.0200_4-5` | 108.35% | × 2.084 | 12.438% | × 1.124 | 0 | 12³ |
| `TiD2_tet_+0.0000_4-5` | 135.37% | × 2.354 | 12.712% | × 1.127 | 0 | 12³ |
| `TiD2_tet_+0.0200_4-5` | 136.43% | × 2.364 | 12.469% | × 1.125 | 0 | 12³ |
| `TiD2_tet_-0.0200_4-5` | 133.76% | × 2.338 | 12.813% | × 1.128 | 0 | 12³ |
| `TiD2_v2_1_+0.0000_4-5` | 80.465% | × 1.805 | 3.2166% | × 1.032 | 0 | 12³ |
| `TiD2_v2_1_+0.0000_4-8` | 94.22% | × 1.942 | 1.1665% | × 1.012 | 0 | 12³ |
| `TiD2_v2_1_+0.0000_8-9` | 125.15% | × 2.251 | 4.0108% | ÷ 1.042 | 0 | 12³ |
| `TiD2_v2_1_+0.0200_4-5` | 73.52% | × 1.735 | 2.7436% | × 1.027 | 0 | 12³ |
| `TiD2_v2_1_+0.0200_4-8` | 80.676% | × 1.807 | **0.53468%** | × 1.005 | 1 | 10³ |
| `TiD2_v2_1_+0.0200_8-9` | 104.16% | × 2.042 | 3.7109% | ÷ 1.039 | 0 | 12³ |
| `TiD2_v2_1_-0.0200_4-5` | 86.544% | × 1.865 | 3.6862% | × 1.037 | 0 | 12³ |
| `TiD2_v2_1_-0.0200_4-8` | 108.81% | × 2.088 | 1.3357% | × 1.013 | 0 | 12³ |
| `TiD2_v2_1_-0.0200_8-9` | 148.91% | × 2.489 | 4.5532% | ÷ 1.048 | 0 | 12³ |
| `TiD2_v2_2_+0.0000_4-7` | 76.17% | × 1.762 | 4.409% | × 1.044 | 0 | 12³ |
| `TiD2_v2_2_+0.0000_6-7` | 87.558% | × 1.876 | **0.75156%** | × 1.008 | 1 | 10³ |
| `TiD2_v2_2_+0.0200_4-7` | 68.635% | × 1.686 | 3.7376% | × 1.037 | 0 | 12³ |
| `TiD2_v2_2_+0.0200_6-7` | 72.951% | × 1.73 | **0.32677%** | × 1.003 | 1 | 10³ |
| `TiD2_v2_2_-0.0200_4-7` | 83.033% | × 1.83 | 5.0861% | × 1.051 | 0 | 12³ |
| `TiD2_v2_2_-0.0200_6-7` | 103.35% | × 2.034 | 1.1462% | × 1.011 | 0 | 12³ |
| `TiD2_v2_3_+0.0000_4-6` | 57.66% | × 1.577 | 4.3763% | × 1.044 | 0 | 12³ |
| `TiD2_v2_3_+0.0200_4-6` | 52.599% | × 1.526 | 3.6429% | × 1.036 | 0 | 12³ |
| `TiD2_v2_3_-0.0200_4-6` | 62.392% | × 1.624 | 5.179% | × 1.052 | 0 | 12³ |
| `YD2_+0.0000_4-5` | 86.445% | ÷ 7.378 | 38.159% | ÷ 1.617 | 0 | 12³ |
| `YD2_+0.0200_4-5` | 84.875% | ÷ 6.612 | 36.538% | ÷ 1.576 | 0 | 12³ |
| `YD2_-0.0200_4-5` | 87.708% | ÷ 8.136 | 39.646% | ÷ 1.657 | 0 | 12³ |
| `ZrD15_+0.0000_4-6` | 134.54% | × 2.345 | 13.004% | × 1.13 | 0 | 12³ |
| `ZrD15_+0.0200_4-6` | 140.29% | × 2.403 | 12.297% | × 1.123 | 0 | 12³ |
| `ZrD15_-0.0200_4-6` | 128.7% | × 2.287 | 13.796% | × 1.138 | 0 | 12³ |
| `ZrD2_+0.0000_4-5` | 952.38% | × 10.52 | 5.2809% | × 1.053 | 0 | 12³ |
| `ZrD2_+0.0200_4-5` | 882.3% | × 9.823 | 5.3395% | × 1.053 | 0 | 12³ |
| `ZrD2_-0.0200_4-5` | 1034% | × 11.34 | 4.9512% | × 1.05 | 0 | 12³ |

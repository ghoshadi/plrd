# SPEC exclusions for automatic curvature validation

[PLRD PR #37](https://github.com/ghoshadi/plrd/pull/37) requires automatic curvature validation to form at least **eight running-variable strata on each side of the cutoff, with at least ten observations in each stratum**. Observations exactly at the cutoff belong to the right side. Adjacent undersized strata can be merged, which cannot increase their number.

Consequently, at least 80 observations and eight distinct score locations per side are necessary. The catalogue removes **193 of 697 scenarios**, leaving **504**. These are settings whose prescribed sample size or population support makes passing the check impossible in every replication. This is a change to the default SPEC only: the generators remain flexible, and the executor neither redraws failed samples nor overrides automatic curvature validation.

A retained scenario is potentially feasible, not guaranteed to pass on every random draw. Side imbalance, unobserved score locations, trimming, or sparse stratum counts can still cause a recorded fit failure. In particular, the fixed Imbens-Wager discrete population has 12 retained locations on the left and 14 on the right, so its scenarios remain; a particular pre-trimmed draw may still fail.

Parameters and RNG stream IDs of retained scenarios are unchanged. The original RNG IDs below remain reserved and are not reassigned.

## Removed groups

| Group | Removed | Settings and reason |
| --- | ---: | --- |
| Hinne et al. | 72 | All eight profiles and nine effect sizes at n=100; fewer than 160 observations total. |
| Kolesar-Rothe | 57 | All 45 rows with a five-location side, plus 12 remaining n=100 rows. |
| Sales-Hansen | 4 | All normal/t3 and homogeneous/heterogeneous variants at n=50. |
| Eckles binomial | 7 | Trials 5 and 10 at all three sample sizes, plus the trials-9 ten-location extension; fewer than eight locations on at least one side. |
| Base support sweeps | 30 | Total support 4, 6, 8, 10, or 12, at all three sample sizes and both mean curves. |
| Support-gap sweeps | 9 | All gap/probability combinations use ten total locations. |
| Cutoff-atom sweeps | 6 | All support-size/atom-mass combinations use 9--11 total locations. |
| Discrete variance sweeps | 8 | Four variance profiles at ratios 1 and 10 with ten total locations. Continuous-support counterparts remain. |
| **Total** | **193** | |

## Exact scenario inventory

Scenario IDs are listed in their original catalogue order. `n` is the prescribed draw count, before any generator trimming.

| Original RNG ID | scenario_id | n | Reason |
| ---: | --- | ---: | --- |
| 47 | `hinne2022_hinne_linear_d0` | 100 | n=100 is below the minimum total of 160 observations. |
| 48 | `hinne2022_hinne_linear_d0.5` | 100 | n=100 is below the minimum total of 160 observations. |
| 49 | `hinne2022_hinne_linear_d1` | 100 | n=100 is below the minimum total of 160 observations. |
| 50 | `hinne2022_hinne_linear_d1.5` | 100 | n=100 is below the minimum total of 160 observations. |
| 51 | `hinne2022_hinne_linear_d2` | 100 | n=100 is below the minimum total of 160 observations. |
| 52 | `hinne2022_hinne_linear_d2.5` | 100 | n=100 is below the minimum total of 160 observations. |
| 53 | `hinne2022_hinne_linear_d3` | 100 | n=100 is below the minimum total of 160 observations. |
| 54 | `hinne2022_hinne_linear_d3.5` | 100 | n=100 is below the minimum total of 160 observations. |
| 55 | `hinne2022_hinne_linear_d4` | 100 | n=100 is below the minimum total of 160 observations. |
| 56 | `hinne2022_quad_d0` | 100 | n=100 is below the minimum total of 160 observations. |
| 57 | `hinne2022_quad_d0.5` | 100 | n=100 is below the minimum total of 160 observations. |
| 58 | `hinne2022_quad_d1` | 100 | n=100 is below the minimum total of 160 observations. |
| 59 | `hinne2022_quad_d1.5` | 100 | n=100 is below the minimum total of 160 observations. |
| 60 | `hinne2022_quad_d2` | 100 | n=100 is below the minimum total of 160 observations. |
| 61 | `hinne2022_quad_d2.5` | 100 | n=100 is below the minimum total of 160 observations. |
| 62 | `hinne2022_quad_d3` | 100 | n=100 is below the minimum total of 160 observations. |
| 63 | `hinne2022_quad_d3.5` | 100 | n=100 is below the minimum total of 160 observations. |
| 64 | `hinne2022_quad_d4` | 100 | n=100 is below the minimum total of 160 observations. |
| 65 | `hinne2022_cubic_d0` | 100 | n=100 is below the minimum total of 160 observations. |
| 66 | `hinne2022_cubic_d0.5` | 100 | n=100 is below the minimum total of 160 observations. |
| 67 | `hinne2022_cubic_d1` | 100 | n=100 is below the minimum total of 160 observations. |
| 68 | `hinne2022_cubic_d1.5` | 100 | n=100 is below the minimum total of 160 observations. |
| 69 | `hinne2022_cubic_d2` | 100 | n=100 is below the minimum total of 160 observations. |
| 70 | `hinne2022_cubic_d2.5` | 100 | n=100 is below the minimum total of 160 observations. |
| 71 | `hinne2022_cubic_d3` | 100 | n=100 is below the minimum total of 160 observations. |
| 72 | `hinne2022_cubic_d3.5` | 100 | n=100 is below the minimum total of 160 observations. |
| 73 | `hinne2022_cubic_d4` | 100 | n=100 is below the minimum total of 160 observations. |
| 74 | `hinne2022_hinne_lee_d0` | 100 | n=100 is below the minimum total of 160 observations. |
| 75 | `hinne2022_hinne_lee_d0.5` | 100 | n=100 is below the minimum total of 160 observations. |
| 76 | `hinne2022_hinne_lee_d1` | 100 | n=100 is below the minimum total of 160 observations. |
| 77 | `hinne2022_hinne_lee_d1.5` | 100 | n=100 is below the minimum total of 160 observations. |
| 78 | `hinne2022_hinne_lee_d2` | 100 | n=100 is below the minimum total of 160 observations. |
| 79 | `hinne2022_hinne_lee_d2.5` | 100 | n=100 is below the minimum total of 160 observations. |
| 80 | `hinne2022_hinne_lee_d3` | 100 | n=100 is below the minimum total of 160 observations. |
| 81 | `hinne2022_hinne_lee_d3.5` | 100 | n=100 is below the minimum total of 160 observations. |
| 82 | `hinne2022_hinne_lee_d4` | 100 | n=100 is below the minimum total of 160 observations. |
| 83 | `hinne2022_cate1_d0` | 100 | n=100 is below the minimum total of 160 observations. |
| 84 | `hinne2022_cate1_d0.5` | 100 | n=100 is below the minimum total of 160 observations. |
| 85 | `hinne2022_cate1_d1` | 100 | n=100 is below the minimum total of 160 observations. |
| 86 | `hinne2022_cate1_d1.5` | 100 | n=100 is below the minimum total of 160 observations. |
| 87 | `hinne2022_cate1_d2` | 100 | n=100 is below the minimum total of 160 observations. |
| 88 | `hinne2022_cate1_d2.5` | 100 | n=100 is below the minimum total of 160 observations. |
| 89 | `hinne2022_cate1_d3` | 100 | n=100 is below the minimum total of 160 observations. |
| 90 | `hinne2022_cate1_d3.5` | 100 | n=100 is below the minimum total of 160 observations. |
| 91 | `hinne2022_cate1_d4` | 100 | n=100 is below the minimum total of 160 observations. |
| 92 | `hinne2022_cate2_d0` | 100 | n=100 is below the minimum total of 160 observations. |
| 93 | `hinne2022_cate2_d0.5` | 100 | n=100 is below the minimum total of 160 observations. |
| 94 | `hinne2022_cate2_d1` | 100 | n=100 is below the minimum total of 160 observations. |
| 95 | `hinne2022_cate2_d1.5` | 100 | n=100 is below the minimum total of 160 observations. |
| 96 | `hinne2022_cate2_d2` | 100 | n=100 is below the minimum total of 160 observations. |
| 97 | `hinne2022_cate2_d2.5` | 100 | n=100 is below the minimum total of 160 observations. |
| 98 | `hinne2022_cate2_d3` | 100 | n=100 is below the minimum total of 160 observations. |
| 99 | `hinne2022_cate2_d3.5` | 100 | n=100 is below the minimum total of 160 observations. |
| 100 | `hinne2022_cate2_d4` | 100 | n=100 is below the minimum total of 160 observations. |
| 101 | `hinne2022_hinne_ludwig_d0` | 100 | n=100 is below the minimum total of 160 observations. |
| 102 | `hinne2022_hinne_ludwig_d0.5` | 100 | n=100 is below the minimum total of 160 observations. |
| 103 | `hinne2022_hinne_ludwig_d1` | 100 | n=100 is below the minimum total of 160 observations. |
| 104 | `hinne2022_hinne_ludwig_d1.5` | 100 | n=100 is below the minimum total of 160 observations. |
| 105 | `hinne2022_hinne_ludwig_d2` | 100 | n=100 is below the minimum total of 160 observations. |
| 106 | `hinne2022_hinne_ludwig_d2.5` | 100 | n=100 is below the minimum total of 160 observations. |
| 107 | `hinne2022_hinne_ludwig_d3` | 100 | n=100 is below the minimum total of 160 observations. |
| 108 | `hinne2022_hinne_ludwig_d3.5` | 100 | n=100 is below the minimum total of 160 observations. |
| 109 | `hinne2022_hinne_ludwig_d4` | 100 | n=100 is below the minimum total of 160 observations. |
| 110 | `hinne2022_hinne_curvature_d0` | 100 | n=100 is below the minimum total of 160 observations. |
| 111 | `hinne2022_hinne_curvature_d0.5` | 100 | n=100 is below the minimum total of 160 observations. |
| 112 | `hinne2022_hinne_curvature_d1` | 100 | n=100 is below the minimum total of 160 observations. |
| 113 | `hinne2022_hinne_curvature_d1.5` | 100 | n=100 is below the minimum total of 160 observations. |
| 114 | `hinne2022_hinne_curvature_d2` | 100 | n=100 is below the minimum total of 160 observations. |
| 115 | `hinne2022_hinne_curvature_d2.5` | 100 | n=100 is below the minimum total of 160 observations. |
| 116 | `hinne2022_hinne_curvature_d3` | 100 | n=100 is below the minimum total of 160 observations. |
| 117 | `hinne2022_hinne_curvature_d3.5` | 100 | n=100 is below the minimum total of 160 observations. |
| 118 | `hinne2022_hinne_curvature_d4` | 100 | n=100 is below the minimum total of 160 observations. |
| 150 | `kr2018_5_5_1_100` | 100 | 5 left / 5 right population locations; at least eight per side are required. Also n=100 < 160. |
| 151 | `kr2018_5_5_1_1000` | 1000 | 5 left / 5 right population locations; at least eight per side are required. |
| 152 | `kr2018_5_5_1_10000` | 10000 | 5 left / 5 right population locations; at least eight per side are required. |
| 153 | `kr2018_5_5_2_100` | 100 | 5 left / 5 right population locations; at least eight per side are required. Also n=100 < 160. |
| 154 | `kr2018_5_5_2_1000` | 1000 | 5 left / 5 right population locations; at least eight per side are required. |
| 155 | `kr2018_5_5_2_10000` | 10000 | 5 left / 5 right population locations; at least eight per side are required. |
| 156 | `kr2018_5_5_3_100` | 100 | 5 left / 5 right population locations; at least eight per side are required. Also n=100 < 160. |
| 157 | `kr2018_5_5_3_1000` | 1000 | 5 left / 5 right population locations; at least eight per side are required. |
| 158 | `kr2018_5_5_3_10000` | 10000 | 5 left / 5 right population locations; at least eight per side are required. |
| 159 | `kr2018_5_25_1_100` | 100 | 5 left / 25 right population locations; at least eight per side are required. Also n=100 < 160. |
| 160 | `kr2018_5_25_1_1000` | 1000 | 5 left / 25 right population locations; at least eight per side are required. |
| 161 | `kr2018_5_25_1_10000` | 10000 | 5 left / 25 right population locations; at least eight per side are required. |
| 162 | `kr2018_5_25_2_100` | 100 | 5 left / 25 right population locations; at least eight per side are required. Also n=100 < 160. |
| 163 | `kr2018_5_25_2_1000` | 1000 | 5 left / 25 right population locations; at least eight per side are required. |
| 164 | `kr2018_5_25_2_10000` | 10000 | 5 left / 25 right population locations; at least eight per side are required. |
| 165 | `kr2018_5_25_3_100` | 100 | 5 left / 25 right population locations; at least eight per side are required. Also n=100 < 160. |
| 166 | `kr2018_5_25_3_1000` | 1000 | 5 left / 25 right population locations; at least eight per side are required. |
| 167 | `kr2018_5_25_3_10000` | 10000 | 5 left / 25 right population locations; at least eight per side are required. |
| 168 | `kr2018_5_50_1_100` | 100 | 5 left / 50 right population locations; at least eight per side are required. Also n=100 < 160. |
| 169 | `kr2018_5_50_1_1000` | 1000 | 5 left / 50 right population locations; at least eight per side are required. |
| 170 | `kr2018_5_50_1_10000` | 10000 | 5 left / 50 right population locations; at least eight per side are required. |
| 171 | `kr2018_5_50_2_100` | 100 | 5 left / 50 right population locations; at least eight per side are required. Also n=100 < 160. |
| 172 | `kr2018_5_50_2_1000` | 1000 | 5 left / 50 right population locations; at least eight per side are required. |
| 173 | `kr2018_5_50_2_10000` | 10000 | 5 left / 50 right population locations; at least eight per side are required. |
| 174 | `kr2018_5_50_3_100` | 100 | 5 left / 50 right population locations; at least eight per side are required. Also n=100 < 160. |
| 175 | `kr2018_5_50_3_1000` | 1000 | 5 left / 50 right population locations; at least eight per side are required. |
| 176 | `kr2018_5_50_3_10000` | 10000 | 5 left / 50 right population locations; at least eight per side are required. |
| 177 | `kr2018_25_5_1_100` | 100 | 25 left / 5 right population locations; at least eight per side are required. Also n=100 < 160. |
| 178 | `kr2018_25_5_1_1000` | 1000 | 25 left / 5 right population locations; at least eight per side are required. |
| 179 | `kr2018_25_5_1_10000` | 10000 | 25 left / 5 right population locations; at least eight per side are required. |
| 180 | `kr2018_25_5_2_100` | 100 | 25 left / 5 right population locations; at least eight per side are required. Also n=100 < 160. |
| 181 | `kr2018_25_5_2_1000` | 1000 | 25 left / 5 right population locations; at least eight per side are required. |
| 182 | `kr2018_25_5_2_10000` | 10000 | 25 left / 5 right population locations; at least eight per side are required. |
| 183 | `kr2018_25_5_3_100` | 100 | 25 left / 5 right population locations; at least eight per side are required. Also n=100 < 160. |
| 184 | `kr2018_25_5_3_1000` | 1000 | 25 left / 5 right population locations; at least eight per side are required. |
| 185 | `kr2018_25_5_3_10000` | 10000 | 25 left / 5 right population locations; at least eight per side are required. |
| 186 | `kr2018_25_25_1_100` | 100 | n=100 is below the minimum total of 160 observations. |
| 189 | `kr2018_25_25_2_100` | 100 | n=100 is below the minimum total of 160 observations. |
| 192 | `kr2018_25_25_3_100` | 100 | n=100 is below the minimum total of 160 observations. |
| 195 | `kr2018_25_50_1_100` | 100 | n=100 is below the minimum total of 160 observations. |
| 198 | `kr2018_25_50_2_100` | 100 | n=100 is below the minimum total of 160 observations. |
| 201 | `kr2018_25_50_3_100` | 100 | n=100 is below the minimum total of 160 observations. |
| 204 | `kr2018_50_5_1_100` | 100 | 50 left / 5 right population locations; at least eight per side are required. Also n=100 < 160. |
| 205 | `kr2018_50_5_1_1000` | 1000 | 50 left / 5 right population locations; at least eight per side are required. |
| 206 | `kr2018_50_5_1_10000` | 10000 | 50 left / 5 right population locations; at least eight per side are required. |
| 207 | `kr2018_50_5_2_100` | 100 | 50 left / 5 right population locations; at least eight per side are required. Also n=100 < 160. |
| 208 | `kr2018_50_5_2_1000` | 1000 | 50 left / 5 right population locations; at least eight per side are required. |
| 209 | `kr2018_50_5_2_10000` | 10000 | 50 left / 5 right population locations; at least eight per side are required. |
| 210 | `kr2018_50_5_3_100` | 100 | 50 left / 5 right population locations; at least eight per side are required. Also n=100 < 160. |
| 211 | `kr2018_50_5_3_1000` | 1000 | 50 left / 5 right population locations; at least eight per side are required. |
| 212 | `kr2018_50_5_3_10000` | 10000 | 50 left / 5 right population locations; at least eight per side are required. |
| 213 | `kr2018_50_25_1_100` | 100 | n=100 is below the minimum total of 160 observations. |
| 216 | `kr2018_50_25_2_100` | 100 | n=100 is below the minimum total of 160 observations. |
| 219 | `kr2018_50_25_3_100` | 100 | n=100 is below the minimum total of 160 observations. |
| 222 | `kr2018_50_50_1_100` | 100 | n=100 is below the minimum total of 160 observations. |
| 225 | `kr2018_50_50_2_100` | 100 | n=100 is below the minimum total of 160 observations. |
| 228 | `kr2018_50_50_3_100` | 100 | n=100 is below the minimum total of 160 observations. |
| 279 | `sales_hansen2020_normal_FALSE_50` | 50 | n=50 is below the minimum total of 160 observations. |
| 282 | `sales_hansen2020_normal_TRUE_50` | 50 | n=50 is below the minimum total of 160 observations. |
| 285 | `sales_hansen2020_t3_FALSE_50` | 50 | n=50 is below the minimum total of 160 observations. |
| 288 | `sales_hansen2020_t3_TRUE_50` | 50 | n=50 is below the minimum total of 160 observations. |
| 294 | `eckles2025_binomial_5_1000` | 1000 | 5 trials give 3 left / 3 right population locations; at least eight per side are required. |
| 295 | `eckles2025_binomial_5_2000` | 2000 | 5 trials give 3 left / 3 right population locations; at least eight per side are required. |
| 296 | `eckles2025_binomial_5_10000` | 10000 | 5 trials give 3 left / 3 right population locations; at least eight per side are required. |
| 297 | `eckles2025_binomial_10_1000` | 1000 | 10 trials give 6 left / 5 right population locations; at least eight per side are required. |
| 298 | `eckles2025_binomial_10_2000` | 2000 | 10 trials give 6 left / 5 right population locations; at least eight per side are required. |
| 299 | `eckles2025_binomial_10_10000` | 10000 | 10 trials give 6 left / 5 right population locations; at least eight per side are required. |
| 607 | `support_4_500_linear` | 500 | 2 left / 2 right population locations; at least eight per side are required. |
| 608 | `support_4_500_ak_spline` | 500 | 2 left / 2 right population locations; at least eight per side are required. |
| 609 | `support_4_2000_linear` | 2000 | 2 left / 2 right population locations; at least eight per side are required. |
| 610 | `support_4_2000_ak_spline` | 2000 | 2 left / 2 right population locations; at least eight per side are required. |
| 611 | `support_4_10000_linear` | 10000 | 2 left / 2 right population locations; at least eight per side are required. |
| 612 | `support_4_10000_ak_spline` | 10000 | 2 left / 2 right population locations; at least eight per side are required. |
| 613 | `support_6_500_linear` | 500 | 3 left / 3 right population locations; at least eight per side are required. |
| 614 | `support_6_500_ak_spline` | 500 | 3 left / 3 right population locations; at least eight per side are required. |
| 615 | `support_6_2000_linear` | 2000 | 3 left / 3 right population locations; at least eight per side are required. |
| 616 | `support_6_2000_ak_spline` | 2000 | 3 left / 3 right population locations; at least eight per side are required. |
| 617 | `support_6_10000_linear` | 10000 | 3 left / 3 right population locations; at least eight per side are required. |
| 618 | `support_6_10000_ak_spline` | 10000 | 3 left / 3 right population locations; at least eight per side are required. |
| 619 | `support_8_500_linear` | 500 | 4 left / 4 right population locations; at least eight per side are required. |
| 620 | `support_8_500_ak_spline` | 500 | 4 left / 4 right population locations; at least eight per side are required. |
| 621 | `support_8_2000_linear` | 2000 | 4 left / 4 right population locations; at least eight per side are required. |
| 622 | `support_8_2000_ak_spline` | 2000 | 4 left / 4 right population locations; at least eight per side are required. |
| 623 | `support_8_10000_linear` | 10000 | 4 left / 4 right population locations; at least eight per side are required. |
| 624 | `support_8_10000_ak_spline` | 10000 | 4 left / 4 right population locations; at least eight per side are required. |
| 625 | `support_10_500_linear` | 500 | 5 left / 5 right population locations; at least eight per side are required. |
| 626 | `support_10_500_ak_spline` | 500 | 5 left / 5 right population locations; at least eight per side are required. |
| 627 | `support_10_2000_linear` | 2000 | 5 left / 5 right population locations; at least eight per side are required. |
| 628 | `support_10_2000_ak_spline` | 2000 | 5 left / 5 right population locations; at least eight per side are required. |
| 629 | `support_10_10000_linear` | 10000 | 5 left / 5 right population locations; at least eight per side are required. |
| 630 | `support_10_10000_ak_spline` | 10000 | 5 left / 5 right population locations; at least eight per side are required. |
| 631 | `support_12_500_linear` | 500 | 6 left / 6 right population locations; at least eight per side are required. |
| 632 | `support_12_500_ak_spline` | 500 | 6 left / 6 right population locations; at least eight per side are required. |
| 633 | `support_12_2000_linear` | 2000 | 6 left / 6 right population locations; at least eight per side are required. |
| 634 | `support_12_2000_ak_spline` | 2000 | 6 left / 6 right population locations; at least eight per side are required. |
| 635 | `support_12_10000_linear` | 10000 | 6 left / 6 right population locations; at least eight per side are required. |
| 636 | `support_12_10000_ak_spline` | 10000 | 6 left / 6 right population locations; at least eight per side are required. |
| 673 | `support_gap_0.005_0.01` | 2000 | 5 left / 5 right population locations; at least eight per side are required. |
| 674 | `support_gap_0.005_0.1` | 2000 | 5 left / 5 right population locations; at least eight per side are required. |
| 675 | `support_gap_0.005_0.5` | 2000 | 5 left / 5 right population locations; at least eight per side are required. |
| 676 | `support_gap_0.05_0.01` | 2000 | 5 left / 5 right population locations; at least eight per side are required. |
| 677 | `support_gap_0.05_0.1` | 2000 | 5 left / 5 right population locations; at least eight per side are required. |
| 678 | `support_gap_0.05_0.5` | 2000 | 5 left / 5 right population locations; at least eight per side are required. |
| 679 | `support_gap_0.2_0.01` | 2000 | 5 left / 5 right population locations; at least eight per side are required. |
| 680 | `support_gap_0.2_0.1` | 2000 | 5 left / 5 right population locations; at least eight per side are required. |
| 681 | `support_gap_0.2_0.5` | 2000 | 5 left / 5 right population locations; at least eight per side are required. |
| 682 | `support_atom_9_0.1` | 2000 | 4 left / 5 right population locations; at least eight per side are required. |
| 683 | `support_atom_9_0.5` | 2000 | 4 left / 5 right population locations; at least eight per side are required. |
| 684 | `support_atom_10_0.1` | 2000 | 4 left / 6 right population locations; at least eight per side are required. |
| 685 | `support_atom_10_0.5` | 2000 | 4 left / 6 right population locations; at least eight per side are required. |
| 686 | `support_atom_11_0.1` | 2000 | 5 left / 6 right population locations; at least eight per side are required. |
| 687 | `support_atom_11_0.5` | 2000 | 5 left / 6 right population locations; at least eight per side are required. |
| 688 | `variance_side_jump_1_10` | 2000 | 5 left / 5 right population locations; at least eight per side are required. |
| 690 | `variance_side_jump_left_1_10` | 2000 | 5 left / 5 right population locations; at least eight per side are required. |
| 692 | `variance_cutoff_spike_1_10` | 2000 | 5 left / 5 right population locations; at least eight per side are required. |
| 694 | `variance_cutoff_dip_1_10` | 2000 | 5 left / 5 right population locations; at least eight per side are required. |
| 696 | `variance_side_jump_10_10` | 2000 | 5 left / 5 right population locations; at least eight per side are required. |
| 698 | `variance_side_jump_left_10_10` | 2000 | 5 left / 5 right population locations; at least eight per side are required. |
| 700 | `variance_cutoff_spike_10_10` | 2000 | 5 left / 5 right population locations; at least eight per side are required. |
| 702 | `variance_cutoff_dip_10_10` | 2000 | 5 left / 5 right population locations; at least eight per side are required. |
| 736 | `eckles_binomial_ten_locations` | 2000 | 9 trials give 6 left / 4 right population locations; at least eight per side are required. |

# SPEC exclusions and small-sample curvature choices

[PLRD PR #37](https://github.com/ghoshadi/plrd/pull/37) requires automatic curvature validation to form at least **eight running-variable strata on each side of the cutoff, with at least ten observations in each stratum**. Observations exactly at the cutoff belong to the right side. Adjacent undersized strata can be merged, which cannot increase their number.

The catalogue contains **607 of the original 697 scenarios**. Every setting with nominal `n <= 200` uses PLRD's explicit `diff.curvatures = FALSE` choice, so it does not require the automatic curvature pretest. This restores all **103** previously removed small-sample settings and also applies to the 16 existing Babii-Kumar settings at `n = 200`: **119 settings** in total use this choice. The method choice is recorded in SPEC's `plrd_diff_curvatures` column and is based on nominal `n`, not the realized sample size after trimming. Larger settings retain the automatic `NULL` choice.

The remaining **90 exclusions** all have nominal `n > 200` and fewer than eight possible running-variable locations on at least one side of the cutoff. These settings cannot pass automatic validation in any replication. The generators remain flexible for custom specifications. Retained DGP parameters and original RNG stream IDs are preserved; the RNG IDs of omitted scenarios remain reserved.

A retained automatic-curvature scenario is potentially feasible, not guaranteed to pass on every random draw. Side imbalance, unobserved score locations, trimming, or sparse stratum counts can still cause a recorded fit failure. In particular, the fixed Imbens-Wager discrete population has 12 retained locations on the left and 14 on the right, so its scenarios remain; a particular pre-trimmed draw may still fail. Explicitly choosing common curvature for small samples does not guarantee that every subsequent estimator fit succeeds.

## Restored small-sample groups

| Group | Restored | Settings |
| --- | ---: | --- |
| Hinne et al. | 72 | All eight profiles and nine effect sizes at n=100. |
| Kolesar-Rothe | 27 | All support combinations and three mean functions at n=100, including five-location sides. |
| Sales-Hansen | 4 | All normal/t3 and homogeneous/heterogeneous variants at n=50. |
| **Total restored** | **103** | All use `diff.curvatures = FALSE`. |

The 16 Babii-Kumar settings at n=200 were already present; they now also use `diff.curvatures = FALSE`.

## Remaining excluded groups

| Group | Removed | Settings and reason |
| --- | ---: | --- |
| Kolesar-Rothe | 30 | All rows with a five-location side at n=1000 or n=10000. |
| Eckles binomial | 7 | Trials 5 and 10 at all three sample sizes, plus the trials-9 ten-location extension; fewer than eight locations on at least one side. |
| Base support sweeps | 30 | Total support 4, 6, 8, 10, or 12, at all three sample sizes and both mean curves. |
| Support-gap sweeps | 9 | All gap/probability combinations use ten total locations. |
| Cutoff-atom sweeps | 6 | All support-size/atom-mass combinations use 9--11 total locations. |
| Discrete variance sweeps | 8 | Four variance profiles at ratios 1 and 10 with ten total locations. Continuous-support counterparts remain. |
| **Total excluded** | **90** | |

## Exact remaining exclusion inventory

Scenario IDs are listed in their original catalogue order. `n` is the prescribed draw count, before any generator trimming.

| Original RNG ID | scenario_id | n | Reason |
| ---: | --- | ---: | --- |
| 151 | `kr2018_5_5_1_1000` | 1000 | 5 left / 5 right population locations; at least eight per side are required. |
| 152 | `kr2018_5_5_1_10000` | 10000 | 5 left / 5 right population locations; at least eight per side are required. |
| 154 | `kr2018_5_5_2_1000` | 1000 | 5 left / 5 right population locations; at least eight per side are required. |
| 155 | `kr2018_5_5_2_10000` | 10000 | 5 left / 5 right population locations; at least eight per side are required. |
| 157 | `kr2018_5_5_3_1000` | 1000 | 5 left / 5 right population locations; at least eight per side are required. |
| 158 | `kr2018_5_5_3_10000` | 10000 | 5 left / 5 right population locations; at least eight per side are required. |
| 160 | `kr2018_5_25_1_1000` | 1000 | 5 left / 25 right population locations; at least eight per side are required. |
| 161 | `kr2018_5_25_1_10000` | 10000 | 5 left / 25 right population locations; at least eight per side are required. |
| 163 | `kr2018_5_25_2_1000` | 1000 | 5 left / 25 right population locations; at least eight per side are required. |
| 164 | `kr2018_5_25_2_10000` | 10000 | 5 left / 25 right population locations; at least eight per side are required. |
| 166 | `kr2018_5_25_3_1000` | 1000 | 5 left / 25 right population locations; at least eight per side are required. |
| 167 | `kr2018_5_25_3_10000` | 10000 | 5 left / 25 right population locations; at least eight per side are required. |
| 169 | `kr2018_5_50_1_1000` | 1000 | 5 left / 50 right population locations; at least eight per side are required. |
| 170 | `kr2018_5_50_1_10000` | 10000 | 5 left / 50 right population locations; at least eight per side are required. |
| 172 | `kr2018_5_50_2_1000` | 1000 | 5 left / 50 right population locations; at least eight per side are required. |
| 173 | `kr2018_5_50_2_10000` | 10000 | 5 left / 50 right population locations; at least eight per side are required. |
| 175 | `kr2018_5_50_3_1000` | 1000 | 5 left / 50 right population locations; at least eight per side are required. |
| 176 | `kr2018_5_50_3_10000` | 10000 | 5 left / 50 right population locations; at least eight per side are required. |
| 178 | `kr2018_25_5_1_1000` | 1000 | 25 left / 5 right population locations; at least eight per side are required. |
| 179 | `kr2018_25_5_1_10000` | 10000 | 25 left / 5 right population locations; at least eight per side are required. |
| 181 | `kr2018_25_5_2_1000` | 1000 | 25 left / 5 right population locations; at least eight per side are required. |
| 182 | `kr2018_25_5_2_10000` | 10000 | 25 left / 5 right population locations; at least eight per side are required. |
| 184 | `kr2018_25_5_3_1000` | 1000 | 25 left / 5 right population locations; at least eight per side are required. |
| 185 | `kr2018_25_5_3_10000` | 10000 | 25 left / 5 right population locations; at least eight per side are required. |
| 205 | `kr2018_50_5_1_1000` | 1000 | 50 left / 5 right population locations; at least eight per side are required. |
| 206 | `kr2018_50_5_1_10000` | 10000 | 50 left / 5 right population locations; at least eight per side are required. |
| 208 | `kr2018_50_5_2_1000` | 1000 | 50 left / 5 right population locations; at least eight per side are required. |
| 209 | `kr2018_50_5_2_10000` | 10000 | 50 left / 5 right population locations; at least eight per side are required. |
| 211 | `kr2018_50_5_3_1000` | 1000 | 50 left / 5 right population locations; at least eight per side are required. |
| 212 | `kr2018_50_5_3_10000` | 10000 | 50 left / 5 right population locations; at least eight per side are required. |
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

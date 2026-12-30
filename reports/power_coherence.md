# 功效线 / 判决点的自洽性（生成物，勿手改）

由 `ci/check_power_coherence.py --write` 生成；`--check` 会逐字节比对，改线未重生成即 CI 红。

规则：**power bar B must not be stricter than |decision - centre|; a stricter bar can refuse an interval that already excludes the decision point**

在册判决点 $d = 0.500000$，在册功效线 $B = 0.250000$。

## 1. L 线的分数区间

| 协议 | 档 / 分支 | $f$ 区间 | 中心 $c$ | 半宽 $h$ | $|d-c|$ | $B/|d-c|$ | 判决规则 | 功效门 | 判定 | 判读 |
|---|---|---|---|---|---|---|---|---|---|---|
| E09d | `resolution_branches.extremal_1_over_W` | 不报（fraction withheld: the interval did not resolve the gap） | — | — | — | — | — | — | — | — |
| E09d | `resolution_branches.substep_1_over_m` | [-1.739266, 0.628939] | -0.555163 | 1.184103 | 1.055163 | 0.237 | ✗ | ✗ | `power_stricter` | power bar is stricter than the decision rule needs; it is idle at this interval width |
| E09e | `coarse_m256` | [-1.739266, 0.628939] | -0.555163 | 1.184103 | 1.055163 | 0.237 | ✗ | ✗ | `power_stricter` | power bar is stricter than the decision rule needs; it is idle at this interval width |
| E09e | `fine_m1024` | [-0.309888, 0.171524] | -0.069182 | 0.240706 | 0.569182 | 0.439 | ✓ | ✓ | `power_stricter` | decision rule satisfied and power bar satisfied; the gate is stricter but idle here |
| E09f | `coarse_m256` | [-1.739266, 0.628939] | -0.555163 | 1.184103 | 1.055163 | 0.237 | ✗ | ✗ | `power_stricter` | power bar is stricter than the decision rule needs; it is idle at this interval width |
| E09f | `fine_m512` | [-0.601760, 0.370244] | -0.115758 | 0.486002 | 0.615758 | 0.406 | ✓ | ✗ | `power_stricter` | **swallowed** |

## 2. 回望历史判据（只报告，不改任何旧裁决）

| 判据 | 类 | 阈 / 线 | 实测 | 比值 | 判定 |
|---|---|---|---|---|---|
| E09b-B2 | 一致性 / 解释力 | 0.040000 | 0.011588 | 2.253 | `uninformative` |
| E08-G1 | 一致性 / 解释力 | 0.100000 | 0.008582 | 11.652 | `uninformative` |
| E09-S2a | 否证 | 0.164609 | 0.941406 | 5.719 | `robust` |

## 3. 发现

* E09f/fine_m512: f_hi = 0.370244 <= 0.5 satisfies the decision rule while delta_f = 0.486002 > 0.25 fails the power bar; the gate is 0.406x stricter than the rule needs (swallow zone 0.365758)
* E09b-B2: bar 0.04 vs effect 0.017755 (2.253x) -> uninformative (historical, verdict unchanged)
* E08-G1: bar 0.1 vs effect 0.008582 (11.652x) -> uninformative (historical, verdict unchanged)
* E09-S2a: observed 0.941406 vs bar 0.164609 (5.719x) -> robust (power irrelevant to this class)

## 附：在册阈值一览（由契约的 `prediction_freeze` 汇总）

| 量 | 算子 | 阈值 | 声明于 |
|---|---|---|---|
| `a7_cone_ordering_violations` | `<=` | 0.000000 | E03e-T12-ax0-rho1.0-m128.json |
| `abs_A_ratio_128_over_64_minus_1` | `<=` | 0.020000 | E03e-T12-ax0-rho1.0-m128.json |
| `abs_anisotropy_minus_one_at_rho1` | `<=` | 0.050000 | E03-lat_open_d1_T12_rho0.35.json, E03b-lat_open_d1-T24-rho0.35.json, E03d-T12-axis0-rho0.35.json |
| `abs_anisotropy_minus_one_on_orthogonal_axis` | `<=` | 0.050000 | E03d-T12-axis0-rho0.35.json |
| `abs_d_s_minus_degree_null` | `>` | 0.300000 | E01-lattice_dag_d1-N1024.json |
| `abs_d_s_minus_expected` | `<=` | 0.350000 | E01-lattice_dag_d1-N1024.json |
| `abs_energy_rel_error` | `<=` | 3.000000 | E04-drop-E32.json |
| `abs_gap_at_theta_half_minus_ledger` | `<=` | 0.000001 | E09g-theta-0p25.json |
| `abs_line_desaturated_ratio_minus_published` | `<=` | 0.040000 | E09b-band-sign-1.json |
| `abs_line_onset_ratio_minus_field_superseded` | `<=` | 0.040000 | E09b-band-sign-1.json |
| `abs_line_saturated_ratio_minus_published` | `<=` | 0.040000 | E09b-band-sign-1.json |
| `abs_loglog_slope_anisotropy` | `<=` | 0.100000 | E03b-lat_open_d1-T24-rho0.35.json |
| `abs_loglog_slope_v_plus` | `<=` | 0.150000 | E03b-lat_open_d1-T24-rho0.35.json |
| `abs_model_anisotropy_minus_one` | `<=` | 0.050000 | E03c-T24-fr0.2_r1.json |
| `abs_null_anisotropy_minus_one_at_ref` | `<=` | 0.200000 | E03c-T24-fr0.2_r1.json |
| `abs_pred_256_minus_512` | `<=` | 0.000000 | E10b-rung-dwell.json |
| `abs_pred_minus_meas_activation_ratio` | `<=` | 0.040000 | E09b-band-sign-1.json |
| `abs_ratio_drift_m128_vs_m256` | `<=` | 0.020000 | E09b-band-sign-1.json |
| `abs_replay_minus_ledger_desaturated_ratio_at_theta_half` | `<=` | 0.040000 | E09g-theta-0p25.json |
| `abs_replay_minus_ledger_saturated_ratio_at_theta_half` | `<=` | 0.040000 | E09g-theta-0p25.json |
| `abs_rho1_anisotropy_minus_1` | `<=` | 0.050000 | E03e-T12-ax0-rho1.0-m128.json |
| `abs_rho1_field_minus_1` | `<=` | 0.000000 | E03f-T12-ax0-rho1.0.json |
| `abs_sup_R_plateau_minus_1` | `<=` | 0.050000 | E03e-T12-ax0-rho1.0-m128.json |
| `abs_sup_R_ratio_128_over_64_minus_1` | `<=` | 0.050000 | E03e-T12-ax0-rho1.0-m128.json |
| `abs_sup_R_ratio_512_over_256_minus_1` | `<=` | 0.050000 | E03f-T12-ax0-rho1.0.json |
| `abs_sup_R_time_minus_sup_R_slope` | `<=` | 0.100000 | E08-T25-ax0-m256.json |
| `abs_sup_R_time_ratio_512_over_256_minus_1` | `<=` | 0.050000 | E08-T25-ax0-m256.json |
| `abs_sup_R_transposition_difference` | `<=` | 0.050000 | E03e-T12-ax0-rho1.0-m128.json, E03f-T12-ax0-rho1.0.json |
| `abs_transposition_difference` | `<=` | 0.050000 | E03d-T12-axis0-rho0.35.json |
| `abs_v_minus_linear_minus_measured` | `<=` | 0.164609 | E05-linear-m128.json |
| `abs_v_plus_linear_minus_measured` | `<=` | 0.164609 | E05-linear-m128.json |
| `adjacent_pair_sign_agreement` | `>=` | 3.000000 | E10b-rung-dwell.json |
| `admitted_shells_at_m256_plus` | `>=` | 3.000000 | E13b-ceiling-admission.json, E13c-ceiling-admission.json |
| `anisotropy_at_rho_0.35` | `>=` | 1.150000 | E03-lat_open_d1_T12_rho0.35.json, E03b-lat_open_d1-T24-rho0.35.json |
| `anisotropy_gap_A035_minus_A07` | `>=` | 0.000000 | E03-lat_open_d1_T12_rho0.35.json |
| `anisotropy_on_suppressed_axis` | `>=` | 1.100000 | E03d-T12-axis0-rho0.35.json |
| `assembly_rel_diff` | `<=` | 0.000000 | E02-chain_1d-N16.json |
| `blind_cells_with_two_plus_nodes` | `>=` | 3.000000 | E13g-node-tail-rate.json |
| `blind_cells_with_two_plus_shells` | `>=` | 3.000000 | E13f-ceiling-rate.json |
| `both_instruments_drift_up` | `>=` | 1.000000 | E11-two-instrument-speed.json |
| `cancellation_gap_relative` | `<=` | 0.100000 | E10e-speed-cancellation.json |
| `census_drift_degree_preserving` | `>` | 0.000000 | E03b-lat_open_d1-T24-rho0.35.json |
| `centre_drift_m256_m1024` | `<=` | 0.002878 | E09e-m1024-decision.json |
| `centre_drift_m256_to_m512` | `<=` | 0.001439 | E09f-m512-calibration.json |
| `chain_rate_spread_worst_cell` | `<=` | 1.350000 | E14-chain-gradient-control.json |
| `closed_form_vs_ols_gap` | `<=` | 0.000000 | E10d-lattice-phase-closed-form.json |
| `closure_dev` | `<=` | 0.300000 | E01-lattice_dag_d1-N1024.json |
| `cone_ordering_violations` | `<=` | 0.000000 | E03f-T12-ax0-rho1.0.json |
| `d_s_finite_size_range` | `<=` | 0.250000 | E01-lattice_dag_d1-N1024.json |
| `debris_bias` | `<=` | 0.100000 | E03b-lat_open_d1-T24-rho0.35.json |
| `degeneracy_error_max` | `<=` | 0.000000 | E04-drop-E32.json |
| `delta_f` | `<=` | 0.250000, 0.700000 | E09c-power-audit.json, E09d-resolution-comparison.json, E09e-m1024-decision.json, E09f-m512-calibration.json |
| `delta_f` | `>=` | 0.350000 | E09f-m512-calibration.json |
| `distinct_jump_counts_across_rungs` | `<=` | 1.000000 | E10d-lattice-phase-closed-form.json |
| `drift_disagreement_relative` | `<=` | 0.100000 | E11-two-instrument-speed.json |
| `dual_relative_gap` | `<=` | 0.000000 | E04-drop-E32.json |
| `e_L2_fine` | `<=` | 0.050000 | E02-chain_1d-N16.json |
| `e_energy_fine` | `<=` | 0.080000 | E02-chain_1d-N16.json |
| `e_freq_fine` | `<=` | 0.050000 | E02-chain_1d-N16.json |
| `f0_bitwise_drift_count` | `<=` | 0.000000 | E03f-T12-ax0-rho1.0.json |
| `f_hi` | `<=` | 0.500000 | E09d-resolution-comparison.json, E09e-m1024-decision.json |
| `f_lo` | `>=` | 0.500000 | E09c-power-audit.json |
| `judged_nodes_total` | `>=` | 8.000000 | E13g-node-tail-rate.json |
| `judged_plus_shells_at_m256_rung` | `>=` | 2.000000 | E13f-ceiling-rate.json |
| `judged_shells_at_m256_lam015_plus` | `>=` | 3.000000 | E13d-ceiling-domain.json, E13e-ceiling-arrived.json |
| `judged_shells_total` | `>=` | 7.000000 | E13f-ceiling-rate.json |
| `k_values_with_an_all_matching_verdict` | `>=` | 5.000000 | E13e-ceiling-arrived.json |
| `kappa_over_abs_delta` | `<=` | 0.250000 | E10a-supr-reconciliation.json |
| `layers_where_b_beats_kappa` | `>=` | 12.000000 | E14b-local-rate.json |
| `max_abs_activation_time_error` | `<=` | 0.164609 | E09-node-line-d10.json |
| `max_abs_cache_mismatch` | `<=` | 0.000001 | E09c-power-audit.json, E09d-resolution-comparison.json, E09e-m1024-decision.json, E09f-m512-calibration.json |
| `max_abs_dev_from_committed` | `<=` | 0.029943 | E10c-staircase-reconstruction.json |
| `max_abs_dev_from_observed` | `<=` | 0.029943 | E10b-rung-dwell.json |
| `max_abs_peak_on_rho0_minus_side` | `<=` | 0.000000 | E13b-ceiling-admission.json, E13c-ceiling-admission.json, E13d-ceiling-domain.json, E13e-ceiling-arrived.json |
| `max_abs_rho1_arrival_symmetry_gap` | `<=` | 0.000000 | E08-T25-ax0-m256.json |
| `max_dev_from_committed_reading` | `<=` | 0.000000 | E10d-lattice-phase-closed-form.json |
| `max_dist_to_lattice` | `<=` | 0.029943 | E10c-staircase-reconstruction.json |
| `max_omega_ratio` | `<` | 1.000000 | E04-drop-E32.json |
| `max_over_theta_abs_gap_over_min_over_theta_abs_gap` | `<=` | 2.000000 | E09g-theta-0p25.json |
| `max_tracial_moment_relative_difference` | `<=` | 0.000000 | E05-linear-m128.json |
| `median_activation_time_error_over_mean_delay` | `<=` | 0.006097 | E09-node-line-d10.json |
| `median_freq_shift_drop` | `<` | 0.000000 | E04-drop-E32.json |
| `min_band_minus_plateau_speed` | `>` | 0.000000 | E12-per-hop-delay.json |
| `min_band_points_per_side_per_theta` | `>=` | 4.000000 | E09g-theta-0p25.json |
| `min_consecutive_difference_v_plus_linear` | `>=` | 0.000000 | E05-linear-m128.json |
| `min_distance_between_C1_value_and_blind_cell` | `>` | 0.001000 | E13-front-ceiling.json |
| `min_first_arrival_fit_r2` | `>=` | 0.980000 | E08-T25-ax0-m256.json |
| `min_per_hop_delay_over_cone_bound` | `>=` | 1.000000 | E12-per-hop-delay.json |
| `min_reading_over_coupled_root` | `>=` | 1.150000 | E14b-local-rate.json |
| `null_anisotropy_deviation_ratio` | `<=` | 0.500000 | E03-lat_open_d1_T12_rho0.35.json |
| `null_separation_fine` | `>=` | 3.000000 | E02-chain_1d-N16.json |
| `null_viable_fraction` | `>=` | 0.800000 | E03c-T24-fr0.2_r1.json |
| `order_log2_min_modes_in_band` | `>=` | 5.000000 | E04-drop-E32.json |
| `p_L2_max` | `<=` | 2.400000 | E02-chain_1d-N16.json |
| `p_L2_min` | `>=` | 1.600000 | E02-chain_1d-N16.json |
| `premature_onset_rate` | `==` | 0.000000 | E01-lattice_dag_d1-N1024.json |
| `reconstructed_dwell_256_512` | `<=` | 0.000000 | E10c-staircase-reconstruction.json |
| `relative_move_of_v_plus_256_to_512` | `>` | 0.000100 | E10e-speed-cancellation.json |
| `shallow_ratio_and_saturation_band` | `<=` | 0.020000 | E14-chain-gradient-control.json |
| `share_within_2pct` | `>=` | 0.800000 | E14-chain-gradient-control.json |
| `sigma_continuous_over_sigma_lattice` | `<=` | 0.100000 | E10a-supr-reconciliation.json |
| `sign_preserving_anisotropy_deviation` | `<=` | -1.000000 | E03b-lat_open_d1-T24-rho0.35.json |
| `sign_preserving_null_neutral` | `==` | 1.000000 | E03b-lat_open_d1-T24-rho0.35.json |
| `skipped_node_fraction` | `<=` | 0.200000 | E09-node-line-d10.json |
| `split_gain_vs_grid` | `>=` | 20.000000 | E04-drop-E32.json |
| `spread_anisotropy` | `<=` | 0.200000 | E03-lat_open_d1_T12_rho0.35.json, E03b-lat_open_d1-T24-rho0.35.json |
| `spread_follow_axis` | `<=` | 0.200000 | E03d-T12-axis0-rho0.35.json |
| `spread_gain` | `<=` | 0.150000 | E01-lattice_dag_d1-N1024.json |
| `spread_v_eff` | `<=` | 0.150000 | E01-lattice_dag_d1-N1024.json |
| `spread_v_plus` | `<=` | 0.150000 | E03-lat_open_d1_T12_rho0.35.json, E03b-lat_open_d1-T24-rho0.35.json |
| `sup_R_lattice_step_coarser_than_family_difference` | `>=` | 0.010000 | E10a-supr-reconciliation.json |
| `sup_R_plateau_H_same` | `>=` | 1.100000 | E03e-T12-ax0-rho1.0-m128.json |
| `support_anisotropy_on_axis` | `>=` | 1.100000 | E03d-T12-axis0-rho0.35.json |
| `support_transposition_difference` | `<=` | 0.050000 | E03d-T12-axis0-rho0.35.json |
| `sustained_minus_support_order` | `<=` | 0.000000 | E03d-T12-axis0-rho0.35.json |
| `swapped_control_order` | `<` | 1.600000 | E02-chain_1d-N16.json |
| `tension_min` | `>` | 0.000000 | E02-chain_1d-N16.json |
| `unloaded_w_max` | `==` | 0.000000 | E02-chain_1d-N16.json |
| `upstream_leak` | `==` | 0.000000 | E03-lat_open_d1_T12_rho0.35.json, E03b-lat_open_d1-T24-rho0.35.json |
| `v_plus_increments_shrink` | `>=` | 1.000000 | E10e-speed-cancellation.json |
| `violation_rate` | `==` | 0.000000 | E01-lattice_dag_d1-N1024.json, E03-lat_open_d1_T12_rho0.35.json, E03b-lat_open_d1-T24-rho0.35.json, E03c-T24-fr0.2_r1.json |
| `worst_ceiling_gap_on_admitted_shells` | `<=` | 0.000001 | E13b-ceiling-admission.json, E13c-ceiling-admission.json |
| `worst_ceiling_gap_on_judged_arrived_shells` | `<=` | 0.000001 | E13e-ceiling-arrived.json |
| `worst_ceiling_gap_on_judged_in_domain_shells` | `<=` | 0.000001 | E13d-ceiling-domain.json |
| `worst_ceiling_gap_vs_closed_form` | `<=` | 0.000001 | E13-front-ceiling.json |
| `worst_gap_between_m64_and_m256_ceiling` | `<=` | 0.000001 | E13-front-ceiling.json |
| `worst_grid_induced_plateau_gap_in_quanta` | `<=` | 1.000000 | E12-per-hop-delay.json |
| `worst_instrument_relative_gap_S1` | `<=` | 0.006900 | E11-two-instrument-speed.json |
| `worst_monotonicity_drop_in_quanta` | `<=` | 1.000000 | E12-per-hop-delay.json |
| `worst_relative_error_against_the_local_coefficient` | `<=` | 0.100000 | E14b-local-rate.json |
| `worst_relative_error_of_a_nodes_tail_rate` | `<=` | 0.020000 | E13g-node-tail-rate.json |
| `worst_relative_error_of_the_approach_rate` | `<=` | 0.030000 | E13f-ceiling-rate.json |
| `worst_single_rate_gap` | `<=` | 1.050000 | E13g-node-tail-rate.json |

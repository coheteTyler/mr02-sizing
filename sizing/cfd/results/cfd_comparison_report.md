# CFD injector comparison

Status: PREDICTED. This note compares cold-flow OpenFOAM results. It is not a hot-fire measurement and it does not add numbers that are absent from the JSON.

Scanned directory: `/workspace/mr02/work/sizing/cfd/results`
JSON files read: `lean25_avulapati_summary.json`, `milestone1_summary.json`, `milestone2_summary.json`, `multi_injector_cfd_summary.json`, `panel_c_gci_offdesign_summary.json`, `platelet_splash_sweep.json`, `tier3_mixing_summary.json`

## Run context stored in the JSON

- `lean25_avulapati_summary.json` OpenFOAM esi v1912
- `milestone1_summary.json` OpenFOAM esi v1912
- `milestone1_summary.json` records plot paths: ['/workspace/mr02/work/sizing/cfd/plots/validation1_and_mr02_tier1.png', '/workspace/mr02/work/sizing/cfd/plots/splash_and_platelet_tier1.png']
- `platelet_splash_sweep.json` `schema`: platelet_splash_sweep_v1
- `platelet_splash_sweep.json` OpenFOAM esi v1912
- `tier3_mixing_summary.json` OpenFOAM esi v1912

## 1. Tier 1 validation — Cd versus L/d

Status: PREDICTED. OpenFOAM Cd is the CFD column. Cd_lichtarowicz is Lichtarowicz, Duggins and Markland (1965), J. Mech. Eng. Sci. 7(2):210-219, as stored in the JSON. Cd_sp8089 is NASA SP-8089 (1976) Fig. 15, as stored in the JSON.

Source: `milestone1_summary.json` key `validation1`.
These rows do not name a drill. The validation case generator uses the MR-02 diesel orifice, 1/16 in (1.588 mm), L/d swept (geometries/mr02_doublet_gox.py, schema fuel orifice).

| L/d | Re_d | cells | Cd CFD | Lichtarowicz | diff % | SP-8089 | diff % | mass err % | converged |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1.0 | 6595.4 | 4440 | 0.6878 | 0.7446 | -7.62 | 0.7500 | -8.29 | 0.0149 | yes |
| 2.0 | 6595.4 | 4824 | 0.7330 | 0.7994 | -8.31 | 0.8100 | -9.51 | 0.0056 | yes |
| 4.0 | 6595.4 | 5592 | 0.7448 | 0.7748 | -3.87 | 0.8200 | -9.17 | 0.0248 | yes |
| 6.0 | 6595.4 | 6360 | 0.7367 | 0.7510 | -1.90 | 0.8100 | -9.05 | 0.0161 | yes |

CFD Cd values above are PREDICTED.

## 2. MR-02 Tier 1 diesel orifice

Status: PREDICTED.

Source: `milestone1_summary.json` key `mr02_diesel_1_16_Ld4`.
Hole: 1/16 in (1/16 in (1.588 mm)). No coax post and no annulus gap in this orifice case.

| field | value |
| --- | --- |
| l_over_d | 4 |
| Cd_cfd | 0.7448 |
| dP_bar | 1.03081 |
| mass_error_pct | 0.02 |
| converged | yes |
| u_vena_max_m_s | 18.4531 |
| u_bulk_m_s | 11.6328 |
| x_vena_over_d | 0.383706 |
| cells | 5592 |
| iterations | 1200 |

These orifice metrics are PREDICTED.

## 2b. MR-02 Tier 1 GOX orifice

Status: PREDICTED.

Source: `milestone1_summary.json` key `mr02_gox_5_32_Ld4`.
Hole: 5/32 in (5/32 in (3.969 mm)). No coax post and no annulus gap in this orifice case.

| field | value |
| --- | --- |
| Cd_cfd | 0.7727 |
| mass_error_pct | 0.80 |
| converged | yes |
| p0_run_bar | 6.17478 |
| pc_bar | 5 |
| mdot_cfd_kg_s | 0.0115159 |
| required_P0_bar_for_target_mdot | 6.07021 |
| required_dP_bar_for_target_mdot | 1.07021 |
| mach_max_orifice | 0.65751 |
| mach_exit_centerline | 0.549393 |
| u_exit_centerline_m_s | 178.525 |
| T_min_k | 282.668 |
| T_max_k | 314.58 |
| cells | 5592 |
| iterations | 13500 |

These orifice metrics are PREDICTED.

## Tier 2 scaffold mesh

Mesh check only. This object is not a VOF solution.

Source: `milestone1_summary.json` key `tier2_vof_scaffold_mesh`.
| field | value |
| --- | --- |
| ok | yes |
| cells | 12000 |
| max_non_orthogonality | 0 |
| max_skewness | 2.69408e-14 |
| max_aspect_ratio | 1 |

## 3. Tier 2 like-doublet VOF

Status: PREDICTED. Sheet angles are the CFD result. JSON fields taylor_hasson_mass_within_30deg_pct and taylor_hasson_phi_90pct_deg are the prior-art comparison stored beside the CFD angles (Taylor 1960 / Hasson and Peck 1964, as named in D_cfd.md section 6.1).

Source: `milestone2_summary.json` key `validation2_doublet_vof`.
Holes: 1/16 in (1.588 mm) diesel like-doublet in the validation case. No coax post. Included-angle reference stored as assumed_straight_ray_deg = 30.00.

| field | value |
| --- | --- |
| phi_at_gox_station_alpha05_deg | 38.33 |
| phi_at_gox_station_flux90_deg | 38.80 |
| phi_mean_4_10mm_alpha05_deg | 37.79 |
| phi_mean_4_10mm_flux90_deg | 38.30 |
| assumed_straight_ray_deg | 30.00 |
| taylor_hasson_mass_within_30deg_pct | 77.60 |
| taylor_hasson_phi_90pct_deg | 48.30 |
| mesh.cells | 119808 |
| mesh.ok | yes |
| mesh.max_non_orthogonality | 0 |
| mesh.max_aspect_ratio | 3.24444 |
| vof.completed | yes |
| vof.end_time_s | 0.003 |
| vof.max_co | 0.552946 |
| vof.max_alpha_co | 0.525181 |
| vof.n_steps | 750 |

| s mm | phi alpha 0.5 deg | phi flux 90% deg |
| --- | --- | --- |
| 2 | 59.73 | 53.92 |
| 4 | 45.96 | 44.25 |
| 5.74 | 38.86 | 38.86 |
| 6.1 | 38.63 | 38.63 |
| 6.35 | 37.51 | 38.92 |
| 8 | 35.21 | 35.21 |
| 10 | 30.58 | 33.91 |
| 12 | 26.22 | 31.25 |

## 4. MR-02 Tier 2 panels

Status: PREDICTED. Cold-flow VOF. Diesel hole 1/16 in (1.588 mm), GOX hole 5/32 in (3.969 mm), from the MR-02 orifice spec used to build the panels. These panels have no coax post. Impingement distance s_b is a station, not a drill.

Source: `milestone2_summary.json` key `mr02_tier2_panels`.

| panel | row | graze deg | s_b mm | GOX bypass alpha<0.05 % | GOX bypass alpha<0.10 % | spray deflection deg | diesel wall clearance | diesel wall contact | GOX wall clearance mm |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| a | b40e1d7 | 35.00 | 5.74 | 51.78 | 64.44 | 31.60 | 3.54 mm (3.540 mm (0.1394 in); nearest fractional drill 9/64 in (3.572 mm), 0.032 mm off the stated length) | no | 3.53 |
| c | A yaw only (recommended) | 30.40 | 6.1 | 30.87 | 43.53 | 49.20 | 1.18 mm (1.180 mm (0.0465 in); nearest fractional drill 3/64 in (1.191 mm), 0.011 mm off the stated length) | no | 4.32 |
| e | C L/d 5 | 33.70 | 6.35 | 24.04 | 34.57 | 46.80 | 0.3 mm (0.300 mm (0.0118 in); nearest fractional drill 1/64 in (0.397 mm), 0.097 mm off the stated length) | yes | 5.04 |

Stored GOX bypass (alpha<0.05), low to high: panel e at 24.04%, panel c at 30.87%, panel a at 51.78%. PREDICTED.
Panel e stores wall_hit_diesel true with diesel wall clearance 0.3 mm.

## 5. Splash-plate Tier 1 and Tier 2

Status: PREDICTED. h_watson_mm and u_r_watson_m_s are the Watson (1964) comparison stored in the JSON, as named in D_cfd.md section 6.3.

### Tier 1

Source: `milestone1_summary.json` key `splash_plate_tier1`.
The Tier 1 JSON does not store a jet drill. The splash-plate case plot title in post.py identifies the Tier 1 jet as 1/16 in at H/d = 2 and D/d = 8. H/d = 2 on a 1/16 in jet is a standoff of 1/8 in (3.175 mm). D/d = 8 is a plate diameter of 1/2 in (12.700 mm).

| field | value |
| --- | --- |
| Cp_stag | 1.29351 |
| p_stag_bar | 0.741213 |
| q_dyn_bar | 0.573023 |
| ur_outlet_max_m_s | 4.20226 |
| mass_error_pct | 0.00 |
| cells | 2816 |
| converged | yes |

### Tier 1

Source: `multi_injector_cfd_summary.json` key `splash_plate_3d`.
The Tier 1 JSON does not store a jet drill. The splash-plate case plot title in post.py identifies the Tier 1 jet as 1/16 in at H/d = 2 and D/d = 8. H/d = 2 on a 1/16 in jet is a standoff of 1/8 in (3.175 mm). D/d = 8 is a plate diameter of 1/2 in (12.700 mm).

| field | value |
| --- | --- |
| cells | 13764 |

### Tier 2 / sweep

Source: `milestone2_summary.json` key `splash_plate_tier2_vof`.
#### splash_plate_tier2_vof

Lengths: standoff_mm: 1/8 in (3.175 mm); plate_radius_mm: 1/4 in (6.350 mm).

| field | value |
| --- | --- |
| rim_detachment_angle_deg | -0.03 |
| rim_free_sheet_ur_m_s | 10.96 |
| rim_free_sheet_ux_m_s | 0.01 |
| vof.max_co | 0.543978 |
| mesh.cells | 10656 |

| r | h CFD mm | h Watson mm | diff % | u_r CFD m/s | u_r Watson m/s |
| --- | --- | --- | --- | --- | --- |
| 2.04 (2.040 mm (0.0803 in); nearest fractional drill 5/64 in (1.984 mm), 0.056 mm off the stated length) | 0.1599 | 0.1652 | -3.21 | 14.1 | 14.74 |
| 3 (3.000 mm (0.1181 in); nearest fractional drill 1/8 in (3.175 mm), 0.175 mm off the stated length) | 0.1177 | 0.118 | -0.26 | 12.75 | 14.03 |
| 3.99 (3.990 mm (0.1571 in); nearest fractional drill 5/32 in (3.969 mm), 0.021 mm off the stated length) | 0.0943 | 0.0939 | 0.43 | 11.65 | 13.26 |
| 5.01 (5.010 mm (0.1972 in); nearest fractional drill 13/64 in (5.159 mm), 0.149 mm off the stated length) | 0.0815 | 0.0795 | 2.43 | 10.53 | 12.45 |
| 5.97 (5.970 mm (0.2350 in); nearest fractional drill 15/64 in (5.953 mm), 0.017 mm off the stated length) | 0.0743 | 0.071 | 4.55 | 9.59 | 11.71 |

### Tier 2 / sweep

Source: `platelet_splash_sweep.json` key `splash_sweep`.
#### sweep_splash_Hd15_a0

Lengths: standoff_mm: 3/32 in (2.381 mm); plate_radius_mm: 1/4 in (6.350 mm); jet_diameter_mm: 1/16 in (1.588 mm); jet_diameter_in: 1/16 in (1.588 mm); H/d: 1.5.

| field | value |
| --- | --- |
| rim_detachment_angle_deg | 0.08 |
| mean_abs_watson_error_pct | 13.63 |
| radial_sheet_speed_m_s | 10.8557 |
| coanda_wrap_around | no |
| completed | yes |
| vof.max_co | 0.56085 |
| mesh.cells | 1800 |

| r | h CFD mm | h Watson mm | diff % | u_r CFD m/s | u_r Watson m/s |
| --- | --- | --- | --- | --- | --- |
| 2.106 (2.106 mm (0.0829 in); nearest fractional drill 5/64 in (1.984 mm), 0.122 mm off the stated length) | 0.168227 | 0.160414 | 4.87 | None | 14.6958 |
| 3.091 (3.091 mm (0.1217 in); nearest fractional drill 1/8 in (3.175 mm), 0.084 mm off the stated length) | 0.126065 | 0.115038 | 9.58 | None | 13.9622 |
| 4.103 (4.103 mm (0.1615 in); nearest fractional drill 5/32 in (3.969 mm), 0.134 mm off the stated length) | 0.1049 | 0.0918974 | 14.15 | None | 13.1671 |
| 4.879 (4.879 mm (0.1921 in); nearest fractional drill 3/16 in (4.762 mm), 0.116 mm off the stated length) | 0.0956266 | 0.0810539 | 17.98 | None | 12.5542 |
| 5.939 (5.939 mm (0.2338 in); nearest fractional drill 15/64 in (5.953 mm), 0.014 mm off the stated length) | 0.0866 | 0.0712331 | 21.57 | None | 11.7354 |

#### sweep_splash_Hd20_a0

Lengths: standoff_mm: 1/8 in (3.175 mm); plate_radius_mm: 1/4 in (6.350 mm); jet_diameter_mm: 1/16 in (1.588 mm); jet_diameter_in: 1/16 in (1.588 mm); H/d: 2.0.

| field | value |
| --- | --- |
| rim_detachment_angle_deg | 0.09 |
| mean_abs_watson_error_pct | 13.64 |
| radial_sheet_speed_m_s | 10.728 |
| coanda_wrap_around | no |
| completed | yes |
| vof.max_co | 0.563023 |
| mesh.cells | 1800 |

| r | h CFD mm | h Watson mm | diff % | u_r CFD m/s | u_r Watson m/s |
| --- | --- | --- | --- | --- | --- |
| 2.106 (2.106 mm (0.0829 in); nearest fractional drill 5/64 in (1.984 mm), 0.122 mm off the stated length) | 0.166603 | 0.160414 | 3.86 | None | 14.6958 |
| 3.091 (3.091 mm (0.1217 in); nearest fractional drill 1/8 in (3.175 mm), 0.084 mm off the stated length) | 0.127421 | 0.115038 | 10.76 | None | 13.9622 |
| 4.103 (4.103 mm (0.1615 in); nearest fractional drill 5/32 in (3.969 mm), 0.134 mm off the stated length) | 0.104893 | 0.0918974 | 14.14 | None | 13.1671 |
| 4.879 (4.879 mm (0.1921 in); nearest fractional drill 3/16 in (4.762 mm), 0.116 mm off the stated length) | 0.0956051 | 0.0810539 | 17.95 | None | 12.5542 |
| 5.939 (5.939 mm (0.2338 in); nearest fractional drill 15/64 in (5.953 mm), 0.014 mm off the stated length) | 0.0865227 | 0.0712331 | 21.46 | None | 11.7354 |

#### sweep_splash_Hd30_a0

Lengths: standoff_mm: 3/16 in (4.763 mm); plate_radius_mm: 1/4 in (6.350 mm); jet_diameter_mm: 1/16 in (1.588 mm); jet_diameter_in: 1/16 in (1.588 mm); H/d: 3.0.

| field | value |
| --- | --- |
| rim_detachment_angle_deg | -1.37 |
| mean_abs_watson_error_pct | 13.03 |
| radial_sheet_speed_m_s | 10.7947 |
| coanda_wrap_around | no |
| completed | yes |
| vof.max_co | 0.563069 |
| mesh.cells | 1800 |

| r | h CFD mm | h Watson mm | diff % | u_r CFD m/s | u_r Watson m/s |
| --- | --- | --- | --- | --- | --- |
| 2.106 (2.106 mm (0.0829 in); nearest fractional drill 5/64 in (1.984 mm), 0.122 mm off the stated length) | 0.161757 | 0.160414 | 0.84 | None | 14.6958 |
| 3.091 (3.091 mm (0.1217 in); nearest fractional drill 1/8 in (3.175 mm), 0.084 mm off the stated length) | 0.121596 | 0.115038 | 5.70 | None | 13.9622 |
| 4.103 (4.103 mm (0.1615 in); nearest fractional drill 5/32 in (3.969 mm), 0.134 mm off the stated length) | 0.103866 | 0.0918974 | 13.02 | None | 13.1671 |
| 4.879 (4.879 mm (0.1921 in); nearest fractional drill 3/16 in (4.762 mm), 0.116 mm off the stated length) | 0.0965513 | 0.0810539 | 19.12 | None | 12.5542 |
| 5.939 (5.939 mm (0.2338 in); nearest fractional drill 15/64 in (5.953 mm), 0.014 mm off the stated length) | 0.0900877 | 0.0712331 | 26.47 | None | 11.7354 |

#### sweep_splash_Hd20_a15

Lengths: standoff_mm: 1/8 in (3.175 mm); plate_radius_mm: 1/4 in (6.350 mm); jet_diameter_mm: 1/16 in (1.588 mm); jet_diameter_in: 1/16 in (1.588 mm); H/d: 2.0.

| field | value |
| --- | --- |
| rim_detachment_angle_deg | 13.25 |
| mean_abs_watson_error_pct | 14.61 |
| radial_sheet_speed_m_s | 8.98312 |
| coanda_wrap_around | no |
| completed | yes |
| vof.max_co | 0.570828 |
| mesh.cells | 1800 |

| r | h CFD mm | h Watson mm | diff % | u_r CFD m/s | u_r Watson m/s |
| --- | --- | --- | --- | --- | --- |
| 2.106 (2.106 mm (0.0829 in); nearest fractional drill 5/64 in (1.984 mm), 0.122 mm off the stated length) | 0.166771 | 0.160414 | 3.96 | None | 14.6958 |
| 3.091 (3.091 mm (0.1217 in); nearest fractional drill 1/8 in (3.175 mm), 0.084 mm off the stated length) | 0.127873 | 0.115038 | 11.16 | None | 13.9622 |
| 4.103 (4.103 mm (0.1615 in); nearest fractional drill 5/32 in (3.969 mm), 0.134 mm off the stated length) | 0.107481 | 0.0918974 | 16.96 | None | 13.1671 |
| 4.879 (4.879 mm (0.1921 in); nearest fractional drill 3/16 in (4.762 mm), 0.116 mm off the stated length) | 0.0974737 | 0.0810539 | 20.26 | None | 12.5542 |
| 5.939 (5.939 mm (0.2338 in); nearest fractional drill 15/64 in (5.953 mm), 0.014 mm off the stated length) | 0.0860024 | 0.0712331 | 20.73 | None | 11.7354 |

#### sweep_splash_Hd20_coflow

Lengths: standoff_mm: 1/8 in (3.175 mm); plate_radius_mm: 1/4 in (6.350 mm); jet_diameter_mm: 1/16 in (1.588 mm); jet_diameter_in: 1/16 in (1.588 mm); H/d: 2.0.

| field | value |
| --- | --- |
| rim_detachment_angle_deg | 19.92 |
| mean_abs_watson_error_pct | 11.35 |
| radial_sheet_speed_m_s | 6.4717 |
| coanda_wrap_around | no |
| completed | yes |
| vof.max_co | 2.86662 |
| mesh.cells | 1800 |

| r | h CFD mm | h Watson mm | diff % | u_r CFD m/s | u_r Watson m/s |
| --- | --- | --- | --- | --- | --- |
| 2.106 (2.106 mm (0.0829 in); nearest fractional drill 5/64 in (1.984 mm), 0.122 mm off the stated length) | 0.16705 | 0.160414 | 4.14 | None | 14.6958 |
| 3.091 (3.091 mm (0.1217 in); nearest fractional drill 1/8 in (3.175 mm), 0.084 mm off the stated length) | 0.126822 | 0.115038 | 10.24 | None | 13.9622 |
| 4.103 (4.103 mm (0.1615 in); nearest fractional drill 5/32 in (3.969 mm), 0.134 mm off the stated length) | 0.103742 | 0.0918974 | 12.89 | None | 13.1671 |
| 4.879 (4.879 mm (0.1921 in); nearest fractional drill 3/16 in (4.762 mm), 0.116 mm off the stated length) | 0.0934339 | 0.0810539 | 15.27 | None | 12.5542 |
| 5.939 (5.939 mm (0.2338 in); nearest fractional drill 15/64 in (5.953 mm), 0.014 mm off the stated length) | 0.0813375 | 0.0712331 | 14.19 | None | 11.7354 |

Splash-plate CFD metrics are PREDICTED.

## 6. Platelet Tier 1

Status: PREDICTED. The Tier 1 JSON does not store slot width. geometries/platelet.py defaults orifice_width_m to 0.8e-3 m (0.800 mm (0.0315 in); nearest fractional drill 1/32 in (0.794 mm), 0.006 mm off the stated length). That default is the case generator, not a JSON field. A platelet slot is not a coax post.

Source: `milestone1_summary.json` key `platelet_tier1`.

| field | value |
| --- | --- |
| Cd_overall | 0.6717 |
| dP_bar | 0.798736 |
| maldistribution_pct | 20.86 |
| mass_error_pct | 0.00 |
| cells | 4848 |
| converged | yes |
| port_flow_pct | 29.37, 34.31, 36.32 |

Source: `multi_injector_cfd_summary.json` key `platelet_3d`.
Source: `platelet_splash_sweep.json` key `platelet_optimizer`.
Optimizer optimum stored in the JSON:

| field | value |
| --- | --- |
| name | opt_platelet_dual_r1000 |
| feed | dual-fed |
| taper_ratio | 1 |
| Cd_overall | 0.7381 |
| dP_bar | 0.661475 |
| maldistribution_pct | 2.87 |
| converged | yes |

| feature | nearest 1/64 | mm | note |
| --- | --- | --- | --- |
| orifice_width | 1/32 in | 0.8 | shop label from the result JSON; the meshed size is the millimetre column |
| orifice_length | 1/8 in | 3.2 | shop label from the result JSON; the meshed size is the millimetre column |
| pitch | 1/8 in | 3.2 | shop label from the result JSON; the meshed size is the millimetre column |
| channel_depth | 1/32 in | 0.8 | shop label from the result JSON; the meshed size is the millimetre column |
| h_inlet | 1/8 in | 3.2 | shop label from the result JSON; the meshed size is the millimetre column |
| h_end | 1/8 in | 3.2 | shop label from the result JSON; the meshed size is the millimetre column |
| header_length | 17/32 in | 13.6 | shop label from the result JSON; the meshed size is the millimetre column |
| inlet_width | 1/8 in | 3.2 | shop label from the result JSON; the meshed size is the millimetre column |

| name | feed | taper | Cd | maldistribution % |
| --- | --- | --- | --- | --- |
| opt_platelet_side_r0150 | side-fed | 0.15 | 0.6040 | 5.81 |
| opt_platelet_side_r0250 | side-fed | 0.25 | 0.6253 | 12.73 |
| opt_platelet_side_r0350 | side-fed | 0.35 | 0.6390 | 18.87 |
| opt_platelet_side_r0500 | side-fed | 0.5 | 0.6525 | 22.87 |
| opt_platelet_side_r0700 | side-fed | 0.7 | 0.6635 | 24.68 |
| opt_platelet_side_r1000 | side-fed | 1 | 0.6716 | 24.41 |
| opt_platelet_side_r0120 | side-fed | 0.12 | 0.5957 | 11.56 |
| opt_platelet_side_r0200 | side-fed | 0.2 | 0.6156 | 7.06 |
| opt_platelet_side_r0175 | side-fed | 0.175 | 0.6102 | 5.60 |
| opt_platelet_center_r0175 | center-fed | 0.175 | 0.6450 | 36.06 |
| opt_platelet_center_r1000 | center-fed | 1 | 0.6466 | 34.41 |
| opt_platelet_dual_r1000 | dual-fed | 1 | 0.7381 | 2.87 |

Platelet CFD metrics are PREDICTED.

## 7. Coaxial shear

Status: PREDICTED.

Source: `multi_injector_cfd_summary.json` key `coax_shear`.
Holes, posts, and gaps: theory.lasheras_hopfinger_Lb_mm: 14.548 mm (0.5727 in); nearest fractional drill 37/64 in (14.684 mm), 0.137 mm off the stated length; tier2_vof.vof_Lb_mm: 18.362 mm (0.7229 in); nearest fractional drill 23/32 in (18.256 mm), 0.106 mm off the stated length.

| field | value |
| --- | --- |
| status | PREDICTED |
| geometry.d_post_id | 1/16 in (1.587 mm) |
| geometry.lip_thickness | 1/64 in (0.397 mm) |
| geometry.gox_annulus_gap | 1/16 in (1.587 mm) |
| theory.status | PREDICTED |
| theory.d_post_id_callout | 0.0625 in (1.587 mm) |
| theory.lip_callout | 0.0156 in (0.397 mm) |
| theory.gox_gap_callout | 0.0625 in (1.587 mm) |
| theory.u_fuel_m_s | 23.2656 |
| theory.u_ox_m_s | 176.806 |
| theory.J | 0.428686 |
| theory.VR | 7.59943 |
| theory.We_g | 8432.61 |
| theory.Oh | 0.0122438 |
| theory.lasheras_hopfinger_Lb_over_di | 9.16393 |
| theory.recess_note | flush |
| theory.citation | Lasheras & Hopfinger (2000), Annu. Rev. Fluid Mech. 32:275-308 |
| tier1_steady.solver | simpleFoam |
| tier1_steady.cells | 1536 |
| tier1_steady.wall_time_s | 6.98 |
| tier1_steady.converged | yes |
| tier1_steady.dp_fuel_bar | -15.8955 |
| tier1_steady.cd_fuel | 0.0000 |
| tier2_vof.solver | interFoam |
| tier2_vof.cells | 1536 |
| tier2_vof.wall_time_s | 22.82 |
| tier2_vof.dp_fuel_bar | 2.4947 |
| tier2_vof.cd_fuel | 0.9585 |
| tier2_vof.dp_ox_bar | 0.9696 |
| tier2_vof.cd_ox | 1.0067 |
| tier2_vof.vof_Lb_over_di | 11.566 |
| tier2_vof.lasheras_hopfinger_Lb_over_di | 9.164 |
| tier2_vof.spray_half_angle_deg | 0.00 |

Metrics in this section are PREDICTED.

## 8. Pintle

Status: PREDICTED.

Source: `multi_injector_cfd_summary.json` key `pintle`.
Holes, posts, and gaps: tier2_vof.max_r_mm: 8.330 mm (0.3280 in); nearest fractional drill 21/64 in (8.334 mm), 0.004 mm off the stated length.

| field | value |
| --- | --- |
| status | PREDICTED |
| geometry.pintle_od | 1/4 in (6.350 mm) |
| geometry.slot_height | 1/64 in (0.397 mm) |
| geometry.gox_annulus_gap | 1/16 in (1.587 mm) |
| geometry.skip_distance | 1/8 in (3.175 mm) |
| theory.status | PREDICTED |
| theory.pintle_od_callout | 0.2500 in (6.350 mm) |
| theory.slot_height_callout | 0.0156 in (0.397 mm) |
| theory.gox_annulus_callout | 0.0625 in (1.587 mm) |
| theory.v_radial_m_s | 46.5313 |
| theory.v_axial_m_s | 353.611 |
| theory.TMR | 0.466542 |
| theory.LMR | 0.466542 |
| theory.blockage_factor | 1 |
| theory.spray_half_angle_deg | 47.01 |
| theory.formula | cos(alpha) = 1 / (1 + TMR) |
| theory.citation | Cheng et al. (2017) / Sakaki et al. (2017), pintle momentum balance |
| tier1_steady.solver | simpleFoam |
| tier1_steady.cells | 1512 |
| tier1_steady.wall_time_s | 6.75 |
| tier1_steady.converged | yes |
| tier1_steady.dp_fuel_bar | 43.4305 |
| tier1_steady.cd_fuel | 0.4595 |
| tier2_vof.solver | interFoam |
| tier2_vof.cells | 1512 |
| tier2_vof.wall_time_s | 175.64 |
| tier2_vof.dp_fuel_bar | 10.7453 |
| tier2_vof.cd_fuel | 0.9237 |
| tier2_vof.dp_ox_bar | 6.1319 |
| tier2_vof.cd_ox | 0.8006 |
| tier2_vof.vof_spray_half_angle_deg | 53.55 |
| tier2_vof.cheng_sakaki_half_angle_deg | 47.01 |
| tier2_vof.angle_diff_deg | 6.54 |

Metrics in this section are PREDICTED.

## 9. Tier 3 mixing

Status: PREDICTED. Cold-flow steady or time-averaged RANS mixing.

Source: `tier3_mixing_summary.json` key `panels`.

| panel | row | flow converged | scalar converged | flow solution | mixing index z=5 mm | mixing index exit | wall mean O/F z=5 mm | wall mean O/F exit | peak wall mean O/F | peak wall max O/F |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| a | b40e1d7 | yes | yes | steady | 0.783306 | 0.998177 | 0.2474 | 0.2761 | 0.2761 | 0.4414 |
| c | A yaw only (recommended) | yes | yes | steady | 0.777711 | 0.99569 | 0.1842 | 0.2563 | 0.2563 | 0.2599 |
| e | C L/d 5 | yes | yes | transient mean | 0.791317 | 0.99642 | 0.2300 | 0.2608 | 0.2608 | 0.2642 |

Metrics in this section are PREDICTED.

## 10a. Panel c grid convergence (GCI) and Pc = 4-6 bar off-design sweep

Status: PREDICTED. Cold-flow 3D VOF (interFoam).

Source: `panel_c_gci_offdesign_summary.json` key `<file>`.

| grid | case | h mm | cells | GOX bypass alpha<0.05 % | diesel wall clearance mm | pre-hit half-angle deg | diesel wall contact |
| --- | --- | --- | --- | --- | --- | --- | --- |
| coarse | panel_c_gci_coarse | 0.55 | 56160 | 23.76 | 4.19 | 51.38 | no |
| medium | mr02_tier2_panel_c | 0.4 | 148500 | 30.87 | 1.18 | 51.16 | no |
| fine | panel_c_gci_fine | 0.3 | 352152 | 35.99 | -1.11 | 50.03 | yes |

| quantity | convergence | observed order p | Richardson phi_ext | GCI_fine % | in asymptotic range | GCI reliable |
| --- | --- | --- | --- | --- | --- | --- |
| gox_bypass_vof_a005_pct | monotonic | 0.683508 | 59.5392 | 81.7909 | no | yes |
| diesel_wall_clearance_mm | monotonic | 0.50453 | -15.7622 | 1650.03 | yes | yes |
| phi_pre_alpha05_deg | divergent | 6.65052 | 49.8345 | 0.488338 | no | no |

| Pc bar | u_GOX m/s | J | GOX bypass alpha<0.05 % | diesel wall clearance mm | pre-hit half-angle deg | dP/Pc | stiffness screen | Helmholtz chug Hz | Hewitt |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 4.0 | 225.625 | 1.21711 | 28.88 | 2.7 | 51.16 | 1.125 | warn | 2.93 | pass |
| 5.0 | 180.5 | 0.973686 | 30.87 | 1.18 | 51.16 | 0.9 | warn | 3.28 | pass |
| 6.0 | 150.417 | 0.811405 | 7.68 | 1.74 | 47.29 | 0.75 | warn | 3.59 | pass |

Metrics in this section are PREDICTED.

## 10. Other JSON objects

These keys were in the scan and did not match a named injector section.

- `lean25_avulapati_summary.json` key `lean25`: object with 25 keys (case_dir=/workspace/mr02/work/sizing/cfd/runs/vof_lean25_lam2p5, row_key=lean25, s_b_mm=5.84, graze_deg=37.80, phi_pre_alpha05_deg=57.40, phi_pre_alpha01_deg=68.00, phi_post_alpha01_deg=49.40, gox_bypass_vof_a005_pct=41.54)
- `lean25_avulapati_summary.json` key `comparison_to_milestone2`: object with 4 keys (source=results/milestone2_summary.json)
- `lean25_avulapati_summary.json` key `avulapati_2012`: object with 7 keys (reference=Avulapati, Anand and Ravikrishna, ICLASS 2012, Contribution 1215)
- `lean25_avulapati_summary.json` key `wsl_fine_grid`: object with 8 keys (dx_m=0.0002, solver=compressibleInterFoam, validated_panel=lean25, validated_case=/workspace/mr02/work/sizing/cfd/wsl_export/decks/lean25, cells_expected=1188000)
- `multi_injector_cfd_summary.json` key `status`: PREDICTED
- `multi_injector_cfd_summary.json` key `openfoam_version`: v1912
- `platelet_splash_sweep.json` key `fluid_liquid`: object with 4 keys (name=Diesel_No2, rho=846.9, nu=2.8e-06, sigma=0.0279)
- `platelet_splash_sweep.json` key `config`: object with 2 keys
- `platelet_splash_sweep.json` key `wall_time_s`: 138.557
- `tier3_mixing_summary.json` key `model`: object with 20 keys (solver_flow=simpleFoam, turbulence=kOmegaSST, solver_scalar=scalarTransportFoam, noFunctionObjects=yes, n_procs_max=2, scalar_field_openfoam=T, yf_definition=Yf = s_f / (s_f + s_o) with s the mass-flux marker, diesel_inlet_Yf=1)
- `tier3_mixing_summary.json` key `operating_point`: object with 31 keys (pc_bar=5, pc_pa=500000, mdot_fuel_kg_s=0.078, mdot_ox_kg_s=0.022, mdot_diesel_per_hole_kg_s=0.0195, mdot_gox_per_hole_kg_s=0.011, n_diesel_holes=4, n_gox_holes=2)

## 11. Architectural trade-off matrix

Every CFD metric in this matrix is PREDICTED. Empty rows mean the scan had no JSON for that architecture. The matrix does not rank a missing architecture.

| architecture | result in scan | holes, posts, gaps | what was solved | stored headline | label |
| --- | --- | --- | --- | --- | --- |
| Sharp orifice validation | yes | 1/16 in (1.588 mm) hole; no post; no gap | steady incompressible orifice Cd versus L/d | validation1: Cd CFD 0.6878, 0.7330, 0.7448, 0.7367 | PREDICTED |
| MR-02 diesel orifice | yes | 1/16 in (1.588 mm) hole, L/d 4; no post; no gap | steady incompressible single hole | mr02_diesel_1_16_Ld4: Cd_cfd 0.7448 | PREDICTED |
| MR-02 GOX orifice | yes | 5/32 in (3.969 mm) hole, L/d 4; no post; no gap | steady compressible GOX orifice | mr02_gox_5_32_Ld4: Cd_cfd 0.7727 | PREDICTED |
| Like-doublet VOF | yes | 1/16 in (1.588 mm) holes; no post; no gap | cold-flow sheet angle | validation2_doublet_vof: phi_at_gox_station_alpha05_deg 38.33 | PREDICTED |
| MR-02 doublet + aimed GOX | yes | diesel 1/16 in (1.588 mm); GOX 5/32 in (3.969 mm); no coax post | 3D cold-flow VOF, panels a, c, e, and any other panel in the JSON | panel a: bypass 51.78%, diesel clearance 3.54 mm, no wall contact; panel c: bypass 30.87%, diesel clearance 1.18 mm, no wall contact; panel e: bypass 24.04%, diesel clearance 0.3 mm, wall contact | PREDICTED |
| Splash plate | yes | Tier 2 JSON standoff and plate radius when present; Tier 1 case is 1/16 in jet, standoff 1/8 in (3.175 mm), plate diameter 1/2 in (12.700 mm) | impingement, film, rim detachment | splash_plate_tier1: Cp_stag 1.29351; splash_plate_tier2_vof: rim_detachment_angle_deg -0.03; splash_plate_3d: rim_detachment_angle_deg 29.72; splash_sweep: object with 1 keys | PREDICTED |
| Etched platelet | yes | case-generator slot default 0.8 mm (0.800 mm (0.0315 in); nearest fractional drill 1/32 in (0.794 mm), 0.006 mm off the stated length); no post | manifold Cd and port maldistribution | platelet_tier1: Cd_overall 0.6717, maldistribution_pct 20.86; platelet_3d: object with 15 keys (status=PREDICTED, solver=simpleFoam, cells=6744, wall_time_s=19.73, converged=yes, dp_3d_bar=0.7375, cd_3d=0.5779, maldistribution_3d_pct=41.70); platelet_optimizer: optimum maldistribution 2.87% | PREDICTED |
| Coaxial shear | yes | see coaxial section | shear-coax mixing when a coax_shear JSON is present | coax_shear: object with 5 keys (status=PREDICTED) | PREDICTED |
| Pintle | yes | hole and gap only when the pintle JSON stores them | pintle spray when a pintle JSON is present | pintle: object with 5 keys (status=PREDICTED) | PREDICTED |
| Tier 3 mixing | yes | hole and gap only when the mixing JSON stores them | chamber mixing index and local O/F when a Tier 3 JSON is present | panels: object with 3 keys | PREDICTED |

## 12. Hole, post, and gap dimensions

Fractional-inch sizes below are exact n/64 conversions. Nearest-drill notes are shop labels.

- MR-02 diesel hole: 1/16 in (1.588 mm). Result keys `mr02_diesel_1_16_Ld4` encode 1/16.
- MR-02 GOX hole: 5/32 in (3.969 mm). Result keys `mr02_gox_5_32_Ld4` encode 5/32.
- MR-02 chamber ID used by the schema: 1.25 in, which is 1-1/4 in (31.750 mm).
- Splash-plate standoff at H/d = 2 on a 1/16 in jet: 1/8 in (3.175 mm).
- Splash-plate diameter at D/d = 8: 1/2 in (12.700 mm). Radius 1/4 in (6.350 mm).
- Platelet case-generator slot width default: 0.800 mm (0.0315 in); nearest fractional drill 1/32 in (0.794 mm), 0.006 mm off the stated length.
- Coax post wall, sizing note only (injector/options_tables.md): 1/32 in (0.794 mm) ASSUMED. Exact conversion of 1/32 in is 0.79375 mm. Use a coax_shear JSON dimension when one is in the scan.

Lengths stored on the scanned objects:

- `milestone2_summary.json` standoff_mm: 1/8 in (3.175 mm)
- `milestone2_summary.json` plate_radius_mm: 1/4 in (6.350 mm)
- `multi_injector_cfd_summary.json` max_liquid_r_mm: 7.440 mm (0.2929 in); nearest fractional drill 19/64 in (7.541 mm), 0.101 mm off the stated length
- `multi_injector_cfd_summary.json` wall_clearance_mm: 8.440 mm (0.3323 in); nearest fractional drill 21/64 in (8.334 mm), 0.106 mm off the stated length
- `milestone2_summary.json` s_b_mm: 5.740 mm (0.2260 in); nearest fractional drill 7/32 in (5.556 mm), 0.184 mm off the stated length
- `milestone2_summary.json` sheet_normal_shift_mm: -2.170 mm (-0.0854 in); nearest fractional drill -5/64 in (-1.984 mm), 0.186 mm off the stated length
- `milestone2_summary.json` max_diesel_r_mm: 12.330 mm (0.4854 in); nearest fractional drill 31/64 in (12.303 mm), 0.027 mm off the stated length
- `milestone2_summary.json` diesel_wall_clearance_mm: 3.540 mm (0.1394 in); nearest fractional drill 9/64 in (3.572 mm), 0.032 mm off the stated length
- `milestone2_summary.json` max_gox_r_mm: 12.350 mm (0.4862 in); nearest fractional drill 31/64 in (12.303 mm), 0.047 mm off the stated length
- `milestone2_summary.json` gox_wall_clearance_mm: 3.530 mm (0.1390 in); nearest fractional drill 9/64 in (3.572 mm), 0.042 mm off the stated length
- `milestone2_summary.json` s_b_mm: 6.100 mm (0.2402 in); nearest fractional drill 15/64 in (5.953 mm), 0.147 mm off the stated length
- `milestone2_summary.json` sheet_normal_shift_mm: -1.510 mm (-0.0594 in); nearest fractional drill -1/16 in (-1.587 mm), 0.077 mm off the stated length
- `milestone2_summary.json` max_diesel_r_mm: 14.690 mm (0.5783 in); nearest fractional drill 37/64 in (14.684 mm), 0.006 mm off the stated length
- `milestone2_summary.json` diesel_wall_clearance_mm: 1.180 mm (0.0465 in); nearest fractional drill 3/64 in (1.191 mm), 0.011 mm off the stated length
- `milestone2_summary.json` max_gox_r_mm: 11.550 mm (0.4547 in); nearest fractional drill 29/64 in (11.509 mm), 0.041 mm off the stated length
- `milestone2_summary.json` gox_wall_clearance_mm: 4.320 mm (0.1701 in); nearest fractional drill 11/64 in (4.366 mm), 0.046 mm off the stated length
- `milestone2_summary.json` s_b_mm: 1/4 in (6.350 mm)
- `milestone2_summary.json` sheet_normal_shift_mm: -1.990 mm (-0.0783 in); nearest fractional drill -5/64 in (-1.984 mm), 0.006 mm off the stated length
- `milestone2_summary.json` max_diesel_r_mm: 15.570 mm (0.6130 in); nearest fractional drill 39/64 in (15.478 mm), 0.092 mm off the stated length
- `milestone2_summary.json` diesel_wall_clearance_mm: 0.300 mm (0.0118 in); nearest fractional drill 1/64 in (0.397 mm), 0.097 mm off the stated length
- `milestone2_summary.json` max_gox_r_mm: 10.830 mm (0.4264 in); nearest fractional drill 27/64 in (10.716 mm), 0.114 mm off the stated length
- `milestone2_summary.json` gox_wall_clearance_mm: 5.040 mm (0.1984 in); nearest fractional drill 13/64 in (5.159 mm), 0.119 mm off the stated length

## 13. Labels

Every OpenFOAM discharge coefficient, sheet angle, bypass fraction, film thickness, maldistribution, and mixing index in this report is PREDICTED.
Lichtarowicz (1965), NASA SP-8089 Fig. 15, Watson (1964), and the Taylor/Hasson fields are the prior-art comparisons already stored in the JSON, cited from correlations.py and D_cfd.md.

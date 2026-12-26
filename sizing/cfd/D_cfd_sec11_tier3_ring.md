# D_cfd section 11: exact-area Tier 3 panels and 3D mixing ring

**Status: PREDICTED.** Cold-flow, single-phase CFD. Not validated against MR-01 hot-fire data or a cold-flow test. **Awaiting Laser's sign-off; do not use for hardware or other models before sign-off.**

Data: `results/tier3_exact_and_ring_summary.json`. Figure: `results/tier3_exact_and_ring.png`. Tests: `tests/test_tier3_exact_and_ring.py`.

## 11.1 Model and assumptions

All cases use 0.078000 kg/s diesel and 0.022000 kg/s GOX, so O/F = 0.022/0.078 = 0.28205, at a reference pressure of 5 bar. The chamber ID is 1-1/4 in (31.750 mm). Two injector elements are represented. Panels a, c, and e are compared in the 75 mm chamber on 34,560-cell hexahedral meshes. The ring study uses panel c in a 140 mm chamber on tetrahedral meshes.

The flow solver is incompressible RANS with k-omega SST and wall functions. Panels a and c and the ring cases use simpleFoam. Panel e uses the time average of pimpleFoam because its steady solution does not converge. Every solver invocation used `-noFunctionObjects`, and parallel runs used at most 3 ranks.

Assumptions:
1. Constant density rho_ref = 6.2865 kg/m3 (GOX at 5 bar), Newtonian fluid, no gravity.
2. Diesel is represented by a momentum-equivalent single-phase jet. Droplets, evaporation, combustion, heat transfer, and soot are absent.
3. Walls are no-slip and impermeable to the markers.
4. The ring is a sharp-edged central orifice sealed to the chamber wall. The 1D note allows a 1/32 in (0.794 mm) cold diametral slip clearance; leakage through that clearance is not modeled.

## 11.2 Exact-area inlet correction

**Proposition.** For an inlet patch of area A_p, the velocity scale that delivers the design marker mass flow is lambda = mdot_design / (s U_z A_p), and the marker inlet value remains s.

**Proof.**
1. A hole of normal area A_g whose axis makes an angle with the injector face, with axial direction cosine d_z > 0, cuts the face in an ellipse of area A_e = A_g / d_z. Its face-normal velocity is U_z = |U| d_z. Hence U_z A_e = |U| A_g.
2. The model velocity is |U| = |U_stream| sqrt(rho_stream / rho_ref). Then rho_ref |U|^2 = rho_stream |U_stream|^2, which preserves the jet momentum flux. Set the marker to s = sqrt(rho_stream rho_ref). Then s |U| A_g = rho_stream |U_stream| A_g = mdot_design.
3. On the mesh, the patch area A_p differs from A_e. Replacing U by lambda U changes the convective marker flux to lambda s U_z A_p. Setting this equal to mdot_design gives lambda = mdot_design / (s U_z A_p).
4. The corrected momentum flux is rho_ref lambda^2 |U|^2. Thus matching mass flow by changing velocity changes each jet's momentum flux by lambda^2. This is a discretization error, reported through the range of lambda below.

**Correction made in this run.** The previous marker writer also multiplied the inlet marker by lambda, giving marker flux proportional to lambda^2. The reported inlet-flow diagnostics did not read the written marker values and therefore hid this error. The writer now leaves the marker unchanged, and all three panel scalar solutions were rerun. The superseded panel a and c summaries are retained as `exact_result_double_corrected_markers.json`. The gmsh meshes also labeled the chamber wall, injector face, and ring as generic patches; these were changed to wall patches so that the wall functions apply.

Validity: d_z > 0; uniform velocity and marker over each patch; lambda close to 1 so that the momentum error remains small.

## 11.3 Marker transport, mixing index, and wall O/F

**Proposition.** If both markers obey the same transport equation and the inlet values are pure fuel or pure oxidizer, Y_f = s_f/(s_f+s_o) is the local fuel mass fraction.

**Proof.**
1. For a control volume, conservation of marker j gives d/dt integral(s_j dV) + integral_boundary (s_j u - D grad(s_j)) . dA = 0. With D uniform, the steady equation is div(u s_j) = D laplacian(s_j). Here D = max(volume-mean nu_t, nu)/Sc_t, with Sc_t = 0.7. Using one volume-mean diffusivity is an approximation; local diffusivity near the ring is not applied to the scalar.
2. At a fuel inlet s_o = 0, so Y_f = 1. At a GOX inlet s_f = 0, so Y_f = 0. The ratio cancels a common positive factor, and O/F = (1-Y_f)/Y_f = s_o/s_f. Small negative numerical values are clipped to zero before forming the ratio.
3. For a slab, define the volume-weighted mean m = sum(V_i Y_i)/sum(V_i) and variance v = sum(V_i (Y_i-m)^2)/sum(V_i). For a completely segregated mixture with Y in {0,1}, Y^2 = Y, so v_0 = m-m^2 = m(1-m). The mixing index is MI = 1 - sqrt(v/v_0). MI = 1 for a uniform slab and MI = 0 for complete segregation, provided 0 < m < 1.
4. Wall O/F is evaluated in cells adjacent to the chamber wall. Panel wall means are volume-weighted, as in the earlier Tier 3 report. Ring and long-chamber wall-region means are weighted by wall-face area. Peak wall O/F is the maximum over the stated set of wall cells.

Validity: passive markers with identical diffusivity; no reaction or phase change. The ratio of two markers is not itself a solution of the linear transport equation, so Y_f is a mixture indicator.

**Diffusive inlet flux.** A fixed marker value at an inlet also permits diffusion. The total inward marker flux is
m_total = sum_inlet [ -s phi + D (s_boundary - s_cell) A / delta ],
where phi is outward-positive. The exact-area correction fixes only the convective part. Both parts are reported below. The diffusive estimate uses the normal distance from the cell center to the face.

**Panel e averaging.** The transient run reached 0.030001219 s and was reconstructed. Fields U, p, phi, k, omega, and nut were averaged over 10 to 30 ms (81 snapshots) by the trapezoidal rule:
mean(f) = 1/(t_N-t_0) sum_i (t_{i+1}-t_i)(f_i+f_{i+1})/2.
Averaging is linear, so the mean flux remains divergence-free if every snapshot is divergence-free. Scalar transport on the mean flux omits the resolved turbulent marker flux mean(u' s'). This is an additional approximation for panel e.

## 11.4 Ring pressure loss

**Proposition.** For steady incompressible flow, the total-pressure loss across the ring scales with the upstream dynamic pressure.

**Proof.**
1. Define p_0 = rho_ref (p_kin + |u|^2/2), where p_kin is the kinematic pressure solved by OpenFOAM. Take the dot product of the steady momentum equation with u. For div(u)=0, u . (u . grad)u = u . grad(|u|^2/2), and therefore u . grad(p_0) = u . div(tau). Integrating along a streamline, total pressure decreases through viscous and turbulent dissipation.
2. Continuity gives u_c = Q/A_c and beta = A_h/A_c = (15/16 / 1.25)^2 = 0.5625. The hole velocity for uniform flow is u_c/beta.
3. Consider sudden expansion from a jet of velocity u_j to a duct of velocity u_2. If the pressure on the expansion face equals the jet pressure p_j, axial momentum gives (p_j-p_2) A_c = rho A_c u_2 (u_2-u_j), hence p_2-p_j = rho u_2 (u_j-u_2). Subtracting Bernoulli quantities,
p_0,j - p_0,2 = rho/2 (u_j^2-u_2^2) - rho u_2 (u_j-u_2) = rho/2 (u_j-u_2)^2.
Thus K = (u_j/u_c - 1)^2 for this idealization. `D_turbulence_gen.md` uses the Idelchik thick-orifice correlation, K = 1.465, which adds inlet and thickness effects.
4. CFD pressure is sampled 6 mm upstream of the ring's upstream face and 60 mm downstream of its downstream face, using 3 mm thick slabs. The primary average weights cells by V max(u_z,0). An area-type volume average and the static-pressure difference are also reported.
5. To remove the loss of the straight chamber, compute the same difference in the bare case between the same planes:
Delta P_net = Delta P_ring - Delta P_bare, K_CFD = Delta P_net / (rho_ref u_c^2/2).
6. The 1D value 10,768 Pa is for hot gas (rho = 1.0855 kg/m3, u_c = 116.4 m/s). The CFD is a cold momentum-scaled model. Compare K directly, and convert by
Delta P_hot,scaled = K_CFD (rho_hot u_hot^2/2).
This conversion assumes K is independent of Reynolds number and compressibility.

Validity: incompressible flow, low Mach number; downstream plane sufficiently far for pressure recovery; high Reynolds number. The 1D correlation assumes stabilized approach flow and Re_h >= 1e5. The CFD approach flow contains injector jets, and its Reynolds number differs.

## 11.5 Recirculation and mixing length

The downstream recirculation length is measured from the ring's downstream face. In 1 mm steps, compute the volume-weighted mean axial velocity of cells with r > 0.90 R_c within +/-0.75 mm. Follow the negative-velocity interval connected to the ring and linearly interpolate its first zero crossing. The upstream interval is measured the same way, walking upstream from the ring's upstream face. This is a near-wall estimate; it depends on the chosen radial band.

Two mixing lengths are reported: the axial position z, measured from the injector, after which MI remains >= 0.95 or >= 0.99 at every sampled station, with linear interpolation between stations. These thresholds are not the same definition as the 1D mixing length, which is the jet-spreading distance plus one variance-decay length. Compare them only as separate indicators.


## 11.6 Exact-area panel comparison (PREDICTED)

The comparison station is z = 70 mm, the last sampled station in the 75 mm chamber. Outlet values are weighted by forward outlet flux at z = 75 mm.

**Panel comparison, PREDICTED**

| Panel | Flow | MI at 70 mm | Outlet MI | Wall mean O/F at 70 mm | Wall mean O/F, all walls | Peak wall O/F, all walls | z at MI 0.95 [mm] | z at MI 0.99 [mm] |
|---|---|---|---|---|---|---|---|---|
| a | steady RANS | 0.99721 | 0.99776 | 0.2743 | 0.2593 | 0.5201 (z = 0.57 mm) | 21.1 | 50.3 |
| c | steady RANS | 0.99677 | 0.99756 | 0.2748 | 0.2411 | 0.2790 (z = 52.26 mm) | 28.5 | 55.4 |
| e | URANS, 10-30 ms | 0.99474 | 0.99567 | 0.2726 | 0.2573 | 0.2776 (z = 55.96 mm) | 19.6 | 55.5 |

**Axial mixing index, PREDICTED**

| z [mm] | a | c | e |
|---|---|---|---|
| 5 | 0.79941 | 0.77649 | 0.78303 |
| 10 | 0.86708 | 0.84252 | 0.87574 |
| 20 | 0.94736 | 0.92601 | 0.95284 |
| 30 | 0.97040 | 0.95433 | 0.96951 |
| 40 | 0.98244 | 0.97433 | 0.97996 |
| 50 | 0.98985 | 0.98564 | 0.98737 |
| 60 | 0.99508 | 0.99373 | 0.99214 |
| 70 | 0.99721 | 0.99677 | 0.99474 |

**Axial wall O/F, mean / maximum, PREDICTED**

| z [mm] | a | c | e |
|---|---|---|---|
| 5 | 0.2501 / 0.4263 | 0.1937 / 0.2416 | 0.2380 / 0.2672 |
| 10 | 0.2407 / 0.2706 | 0.1941 / 0.2474 | 0.2400 / 0.2698 |
| 20 | 0.2418 / 0.2723 | 0.2104 / 0.2598 | 0.2477 / 0.2733 |
| 30 | 0.2521 / 0.2762 | 0.2364 / 0.2725 | 0.2535 / 0.2756 |
| 40 | 0.2620 / 0.2785 | 0.2551 / 0.2776 | 0.2597 / 0.2770 |
| 50 | 0.2703 / 0.2789 | 0.2687 / 0.2790 | 0.2671 / 0.2776 |
| 60 | 0.2735 / 0.2785 | 0.2736 / 0.2787 | 0.2711 / 0.2775 |
| 70 | 0.2743 / 0.2778 | 0.2748 / 0.2781 | 0.2726 / 0.2771 |

**Inlet velocity correction**

| Panel | Velocity scale lambda | Momentum-flux factor lambda^2 | D [m2/s] |
|---|---|---|---|
| a | 0.8075 to 1.3807 | 0.652 to 1.906 | 0.010245 |
| c | 0.9729 to 1.0873 | 0.947 to 1.182 | 0.010902 |
| e | 0.8848 to 0.9623 | 0.783 to 0.926 | 0.011312 |


Ranking by mixing index at 70 mm: **a > c > e**. The difference between a and c is only 0.00043. Panel a has the highest exit mixing index but also by far the highest local wall O/F, near the injector. Panel c has a much lower peak wall O/F and nearly the same exit mixing. Panel e has the lowest peak wall O/F and the lowest exit mixing index. **Panel c is the preferred compromise** between mixing and wall exposure (PREDICTED).

Panel a has the largest inlet-area mismatch. Its convective mass flow matches the design, but the velocity correction nearly doubles the momentum flux of one diesel jet. Panel a needs a better inlet mesh before its ranking is treated as final.

Panel e stationarity: the volume-weighted RMS difference between the mean velocity fields over 10-20 ms and 20-30 ms is 3.92 m/s, or 20.0% of the RMS mean velocity (19.59 m/s). The 20 ms average is therefore not demonstrated to be stationary.

## 11.7 Ring cases and convergence (PREDICTED)

The prepared fine meshes had 623,176 cells (1-1/2 in ring), 623,651 cells (2 in ring), and 473,685 cells (bare). The fine 1-1/2 in case ran at about 0.8 s per iteration on 3 ranks and was still far from converged after about 408 iterations. It was stopped. The fine cases are preserved in the corresponding runs directories with the suffix _fine. All three reported cases use a coarser member of the same tetrahedral mesh family: bulk size 2.0 mm, injector-face size 0.8 mm, and ring size 1.0 mm. The fine mesh used 1.1, 0.55, and 0.6 mm respectively. All reported meshes passed checkMesh. The coarse cases use one non-orthogonal corrector; the prepared fine cases had two. No grid-convergence study was completed.

**Long-chamber convergence**

| Case | Cells | Flow iterations | p | max U | k | omega | Meets flow limits | Scalar residual fuel / ox | D [m2/s] |
|---|---|---|---|---|---|---|---|---|---|
| Bare | 102,107 | 1200 | 3.94e-03 | 1.06e-03 | 6.75e-04 | 2.18e-03 | **no** | 1.44e-03 / 1.42e-03 | 0.005366 |
| Ring 1-1/2 in (38.1 mm) | 135,321 | 1800 | 4.10e-03 | 6.63e-04 | 4.48e-04 | 1.18e-03 | **no** | 1.05e-03 / 1.05e-03 | 0.006058 |
| Ring 2 in (50.8 mm) | 135,160 | 1200 | 5.55e-03 | 1.08e-03 | 6.37e-04 | 1.27e-03 | **no** | 8.25e-04 / 8.29e-04 | 0.005429 |


Flow limits are 2.5e-3 for p and 1e-3 for U, k, and omega. **None of the three long-chamber flow solutions met every limit.** The ring results are preliminary. Between iterations 600 and 1800 of the 1-1/2 in case, the forward-flux-weighted total-pressure difference changed from 2,665 Pa to 1,757 Pa. Each case uses its own volume-mean diffusivity, consistent with the earlier Tier 3 method.

## 11.8 Ring pressure drop versus 1D (PREDICTED)

CFD bulk velocity is 5.7703 m/s and CFD dynamic pressure is 104.66 Pa. The CFD hole Reynolds number is about 73,829, below the 1e5 range of the 1D correlation. Hot dynamic pressure is 7,353.7 Pa. The 1D prediction is K = 1.465 and 10,768 Pa = 0.10768 bar = 2.15% of 5 bar for hot gas. At the CFD dynamic pressure, the same K gives 153.3 Pa.

**Pressure differences, PREDICTED**

| Case | Definition | Ring CFD [Pa] | Bare CFD [Pa] | Net CFD [Pa] | Net CFD [bar] | Net CFD / 5 bar | K net | Hot-scaled [Pa] | Hot-scaled [bar] | Hot-scaled / 5 bar | Hot-scaled vs 1D |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Ring 1-1/2 in (38.1 mm) | Forward-flux total | 1756.6 | 869.8 | 886.8 | 0.00887 | 0.177% | 8.47 | 62311 | 0.623 | 12.46% | +479% |
| Ring 1-1/2 in (38.1 mm) | Volume-averaged total | -682.2 | -926.4 | 244.2 | 0.00244 | 0.049% | 2.33 | 17157 | 0.172 | 3.43% | +59% |
| Ring 1-1/2 in (38.1 mm) | Volume-averaged static | -2223.3 | -2310.3 | 87.0 | 0.00087 | 0.017% | 0.83 | 6113 | 0.061 | 1.22% | -43% |
| Ring 2 in (50.8 mm) | Forward-flux total | 543.2 | 197.3 | 345.9 | 0.00346 | 0.069% | 3.31 | 24306 | 0.243 | 4.86% | +126% |
| Ring 2 in (50.8 mm) | Volume-averaged total | 285.2 | -174.4 | 459.6 | 0.00460 | 0.092% | 4.39 | 32291 | 0.323 | 6.46% | +200% |
| Ring 2 in (50.8 mm) | Volume-averaged static | -30.0 | -515.0 | 485.0 | 0.00485 | 0.097% | 4.63 | 34080 | 0.341 | 6.82% | +216% |

**Injector-face static pressure relative to outlet, PREDICTED**

| Case | Ring [Pa] | Bare [Pa] | Difference [Pa] | K | Hot-scaled [Pa] | Hot-scaled / 5 bar |
|---|---|---|---|---|---|---|
| Ring 1-1/2 in (38.1 mm) | -4078.2 | -4099.5 | 21.3 | 0.20 | 1497 | 0.30% |
| Ring 2 in (50.8 mm) | -3754.7 | -4099.5 | 344.8 | 3.29 | 24224 | 4.84% |


Negative raw differences mean that the averaged pressure increases between the two planes as static pressure recovers while the injector jets spread. Subtracting the bare chamber removes part of this effect, but the ring itself changes jet development. The injector-face comparison is an additional measure; the injector face also contains strong local pressure variations.

**Disagreement with the 1D model.** The CFD pressure loss depends strongly on the averaging definition and on ring position. The forward-flux values give larger losses than the 1D correlation for both positions. The 1D model assumes uniform, stabilized approach flow, whereas the CFD ring sits among high-speed injector jets whose kinetic energy is much larger than the bulk dynamic pressure. The different Reynolds number, incomplete iterative convergence, and the coarse mesh add uncertainty. These runs neither confirm the 10,768 Pa value nor establish a replacement for hot-gas design. A cold-flow measurement, or a converged and grid-checked simulation, is needed.

## 11.9 Ring mixing and wall O/F (PREDICTED)

**Ring mixing, PREDICTED**

| Case | MI at 70 mm | MI at 130 mm | Outlet MI at 140 mm | z at MI 0.95 [mm] | z at MI 0.99 [mm] | Common downstream wall mean O/F | Common downstream wall peak O/F |
|---|---|---|---|---|---|---|---|
| Bare | 0.97948 | 0.99033 | 0.99097 | 37.3 | 127.4 | 0.2769 | 0.2938 |
| Ring 1-1/2 in (38.1 mm) | 0.98930 | 0.99458 | 0.99472 | 35.2 | 79.3 | 0.2832 | 0.2953 |
| Ring 2 in (50.8 mm) | 0.98008 | 0.99288 | 0.99390 | 35.8 | 107.9 | 0.2797 | 0.2946 |

- Ring 1-1/2 in (38.1 mm): outlet unmixed fraction (1-MI) is reduced by 41.5% relative to bare.
- Ring 2 in (50.8 mm): outlet unmixed fraction (1-MI) is reduced by 32.4% relative to bare.

**Axial mixing index, long chamber, PREDICTED**

| z [mm] | Bare | Ring 1-1/2 in (38.1 mm) | Ring 2 in (50.8 mm) |
|---|---|---|---|
| 5 | 0.74352 | 0.73858 | 0.72982 |
| 10 | 0.82418 | 0.81470 | 0.80669 |
| 20 | 0.91725 | 0.89070 | 0.90715 |
| 30 | 0.93796 | 0.93463 | 0.93685 |
| 35 | 0.94665 | 0.94922 | 0.94840 |
| 40 | 0.95396 | 0.96534 | 0.95884 |
| 45 | 0.96168 | 0.98130 | 0.96489 |
| 50 | 0.96730 | 0.98466 | 0.96686 |
| 55 | 0.97212 | 0.98688 | 0.97214 |
| 60 | 0.97511 | 0.98815 | 0.97563 |
| 70 | 0.97948 | 0.98930 | 0.98008 |
| 80 | 0.98217 | 0.99005 | 0.98379 |
| 100 | 0.98610 | 0.99176 | 0.98868 |
| 120 | 0.98908 | 0.99376 | 0.99171 |
| 130 | 0.99033 | 0.99458 | 0.99288 |


The common downstream wall region starts at 55.5625 mm, the downstream face of the 2 in ring, for all three cases. A slab intersecting a ring contains only fluid cells. The long-chamber tetrahedral baseline differs from the short hexahedral panel c because of mesh, length, and diffusivity; the rings are compared with the long bare baseline.

Both rings improve downstream mixing. The ring at 1-1/2 in (38.1 mm) gives the higher outlet mixing index and the shorter distance to MI = 0.99.

The 1D report gives a ring mixing length of 2.08 D = 66.1 mm, mostly jet spreading (62.9 mm), independent of ring position. In the CFD, all three cases reach MI = 0.95 near or before the ring locations. The 1D length and the CFD threshold lengths use different criteria.

## 11.10 Recirculation and ring-face O/F (PREDICTED)

**Recirculation, PREDICTED**

| Case | Ring extent z [mm] | Downstream recirculation [mm] | Length / D | Length / radial step | Upstream connected reverse flow [mm] |
|---|---|---|---|---|---|
| Ring 1-1/2 in (38.1 mm) | 38.1 to 42.862 | 10.70 | 0.337 | 2.70 | 35.50 |
| Ring 2 in (50.8 mm) | 50.8 to 55.562 | 9.31 | 0.293 | 2.34 | 0.00 |

**Local wall and ring-face O/F, PREDICTED**

| Case | Surface | Mean O/F | Peak O/F | Bare mean O/F | Bare peak O/F |
|---|---|---|---|---|---|
| Ring 1-1/2 in (38.1 mm) | Chamber wall, 5 mm upstream | 0.2269 | 0.2588 | 0.2458 | 0.2858 |
| Ring 1-1/2 in (38.1 mm) | Chamber wall, 10 mm downstream | 0.2802 | 0.2946 | 0.2646 | 0.2922 |
| Ring 1-1/2 in (38.1 mm) | Chamber wall, all downstream | 0.2828 | 0.2953 | 0.2754 | 0.2938 |
| Ring 1-1/2 in (38.1 mm) | Ring upstream face | 0.2365 | 0.2802 | - | - |
| Ring 1-1/2 in (38.1 mm) | Ring bore | 0.2662 | 0.2919 | - | - |
| Ring 1-1/2 in (38.1 mm) | Ring downstream face | 0.2792 | 0.2922 | - | - |
| Ring 2 in (50.8 mm) | Chamber wall, 5 mm upstream | 0.2642 | 0.2853 | 0.2653 | 0.2918 |
| Ring 2 in (50.8 mm) | Chamber wall, 10 mm downstream | 0.2760 | 0.2942 | 0.2729 | 0.2937 |
| Ring 2 in (50.8 mm) | Chamber wall, all downstream | 0.2797 | 0.2946 | 0.2769 | 0.2938 |
| Ring 2 in (50.8 mm) | Ring upstream face | 0.2650 | 0.2877 | - | - |
| Ring 2 in (50.8 mm) | Ring bore | 0.2686 | 0.2919 | - | - |
| Ring 2 in (50.8 mm) | Ring downstream face | 0.2740 | 0.2925 | - | - |


For the 1-1/2 in ring, near-wall reverse flow extends upstream almost to the injector. This is part of the injector-driven outer recirculation and is not solely a ring-induced bubble. For the 2 in ring, the first near-wall sample immediately upstream has forward mean flow, although reverse flow exists elsewhere upstream.

No ring-surface cell reaches O/F = 1 in either case. This does not establish ring temperature or survival, because the model has no combustion or heat transfer.

## 11.11 Marker conservation (PREDICTED)

**Marker balance, PREDICTED**

| Case | Convective diesel in [kg/s] | Convective GOX in [kg/s] | Convective O/F | O/F including inlet diffusion | Diesel outlet vs convective inlet | Diesel outlet vs total inlet | GOX outlet vs total inlet |
|---|---|---|---|---|---|---|---|
| Panel a | 0.078000 | 0.022000 | 0.28205 | 0.27488 | +1.98% | -0.01% | +0.00% |
| Panel c | 0.078000 | 0.022000 | 0.28205 | 0.27576 | +1.77% | +0.04% | -0.00% |
| Panel e | 0.078000 | 0.022000 | 0.28205 | 0.27394 | +2.23% | -0.02% | +0.01% |
| Bare | 0.078000 | 0.022000 | 0.28205 | 0.27858 | +1.07% | +0.12% | -0.03% |
| Ring 1-1/2 in (38.1 mm) | 0.078000 | 0.022000 | 0.28205 | 0.28053 | -0.15% | -0.56% | +0.18% |
| Ring 2 in (50.8 mm) | 0.078000 | 0.022000 | 0.28205 | 0.28028 | +0.40% | -0.09% | +0.04% |


**Remaining limitation:** the convective inlet fluxes equal the design flows, but diffusion through the fixed-value inlet patches adds fuel marker and removes some oxidizer marker. On the hexahedral panels this lowers the total inlet O/F to about 0.274-0.276. Including the estimated diffusive flux closes most of the balance. The comparison is therefore exact in convective inlet flow, while the transported mixture is slightly richer than 0.28205. A future correction should adjust the inlet markers for the diffusive flux or impose the total marker flux directly.

The panel scalar solutions used 600 iterations; the long-chamber scalar solutions used 300. The linear solver was GAMG with equation relaxation 0.9. The earlier 120-iteration panel e solution was not converged and was discarded. Some long-chamber scalar residuals remain slightly above 1e-3 (maximum 1.44e-3 for the bare fuel marker), although the outlet marker balances are within about 1%.

## 11.12 Reproduction

Run from /workspace/mr02/work/sizing/cfd with /workspace/mr02/work/venv/bin/python, in this order:

1. mse13/finish_panels.py: panel e average (reused if present) and panel scalar transport.
2. mse13/stationarity.py: panel e half-window comparison.
3. mse13/build_coarse.py: rebuild coarse ring and bare cases; deletes existing cases of those names.
4. mse13/run_rings.py all: sequential 3-rank flow and scalar runs.
5. mse13/summarize.py, mse13/extra_checks.py, mse13/plot_summary.py, mse13/write_report.py.
6. /workspace/mr02/work/venv/bin/pytest -q tests/test_tier3_exact_and_ring.py

The reported 1-1/2 in flow was run for 600 iterations and continued to 1800. A fresh run of run_rings.py uses a maximum of 1200 iterations for each case.

---

**Sign-off:** Laser (Tyler Lazar) ______________________    Date: ______________    Status: **PENDING**. All results in this section are PREDICTED.

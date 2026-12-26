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


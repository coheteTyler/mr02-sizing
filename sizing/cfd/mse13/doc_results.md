## 11.6 Exact-area panel comparison (PREDICTED)

The comparison station is z = 70 mm, the last sampled station in the 75 mm chamber. Outlet values are weighted by forward outlet flux at z = 75 mm.

{{PANELS}}

Ranking by mixing index at 70 mm: **a > c > e**. The difference between a and c is only 0.00043. Panel a has the highest exit mixing index but also by far the highest local wall O/F, near the injector. Panel c has a much lower peak wall O/F and nearly the same exit mixing. Panel e has the lowest peak wall O/F and the lowest exit mixing index. **Panel c is the preferred compromise** between mixing and wall exposure (PREDICTED).

Panel a has the largest inlet-area mismatch. Its convective mass flow matches the design, but the velocity correction nearly doubles the momentum flux of one diesel jet. Panel a needs a better inlet mesh before its ranking is treated as final.

Panel e stationarity: the volume-weighted RMS difference between the mean velocity fields over 10-20 ms and 20-30 ms is 3.92 m/s, or 20.0% of the RMS mean velocity (19.59 m/s). The 20 ms average is therefore not demonstrated to be stationary.

## 11.7 Ring cases and convergence (PREDICTED)

The prepared fine meshes had 623,176 cells (1-1/2 in ring), 623,651 cells (2 in ring), and 473,685 cells (bare). The fine 1-1/2 in case ran at about 0.8 s per iteration on 3 ranks and was still far from converged after about 408 iterations. It was stopped. The fine cases are preserved in the corresponding runs directories with the suffix _fine. All three reported cases use a coarser member of the same tetrahedral mesh family: bulk size 2.0 mm, injector-face size 0.8 mm, and ring size 1.0 mm. The fine mesh used 1.1, 0.55, and 0.6 mm respectively. All reported meshes passed checkMesh. The coarse cases use one non-orthogonal corrector; the prepared fine cases had two. No grid-convergence study was completed.

{{CONVERGENCE}}

Flow limits are 2.5e-3 for p and 1e-3 for U, k, and omega. **None of the three long-chamber flow solutions met every limit.** The ring results are preliminary. Between iterations 600 and 1800 of the 1-1/2 in case, the forward-flux-weighted total-pressure difference changed from 2,665 Pa to 1,757 Pa. Each case uses its own volume-mean diffusivity, consistent with the earlier Tier 3 method.

## 11.8 Ring pressure drop versus 1D (PREDICTED)

CFD bulk velocity is 5.7703 m/s and CFD dynamic pressure is 104.66 Pa. The CFD hole Reynolds number is about 73,829, below the 1e5 range of the 1D correlation. Hot dynamic pressure is 7,353.7 Pa. The 1D prediction is K = 1.465 and 10,768 Pa = 0.10768 bar = 2.15% of 5 bar for hot gas. At the CFD dynamic pressure, the same K gives 153.3 Pa.

{{PRESSURE}}

Negative raw differences mean that the averaged pressure increases between the two planes as static pressure recovers while the injector jets spread. Subtracting the bare chamber removes part of this effect, but the ring itself changes jet development. The injector-face comparison is an additional measure; the injector face also contains strong local pressure variations.

**Disagreement with the 1D model.** The CFD pressure loss depends strongly on the averaging definition and on ring position. The forward-flux values give larger losses than the 1D correlation for both positions. The 1D model assumes uniform, stabilized approach flow, whereas the CFD ring sits among high-speed injector jets whose kinetic energy is much larger than the bulk dynamic pressure. The different Reynolds number, incomplete iterative convergence, and the coarse mesh add uncertainty. These runs neither confirm the 10,768 Pa value nor establish a replacement for hot-gas design. A cold-flow measurement, or a converged and grid-checked simulation, is needed.

## 11.9 Ring mixing and wall O/F (PREDICTED)

{{MIXING}}

The common downstream wall region starts at 55.5625 mm, the downstream face of the 2 in ring, for all three cases. A slab intersecting a ring contains only fluid cells. The long-chamber tetrahedral baseline differs from the short hexahedral panel c because of mesh, length, and diffusivity; the rings are compared with the long bare baseline.

Both rings improve downstream mixing. The ring at 1-1/2 in (38.1 mm) gives the higher outlet mixing index and the shorter distance to MI = 0.99.

The 1D report gives a ring mixing length of 2.08 D = 66.1 mm, mostly jet spreading (62.9 mm), independent of ring position. In the CFD, all three cases reach MI = 0.95 near or before the ring locations. The 1D length and the CFD threshold lengths use different criteria.

## 11.10 Recirculation and ring-face O/F (PREDICTED)

{{RECIRC}}

For the 1-1/2 in ring, near-wall reverse flow extends upstream almost to the injector. This is part of the injector-driven outer recirculation and is not solely a ring-induced bubble. For the 2 in ring, the first near-wall sample immediately upstream has forward mean flow, although reverse flow exists elsewhere upstream.

No ring-surface cell reaches O/F = 1 in either case. This does not establish ring temperature or survival, because the model has no combustion or heat transfer.

## 11.11 Marker conservation (PREDICTED)

{{BALANCE}}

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

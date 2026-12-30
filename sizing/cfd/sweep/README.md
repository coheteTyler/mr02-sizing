# MR-02 cold-flow VOF sweep (PREDICTED)

Fire-and-forget sweep of the MR-02 injector cold-flow VOF cases: baseline panel c and Geometry D, each on coarse / medium / fine grids, at Pc = 4, 5, 6 bar (18 cases). One launch runs every case: generate, mesh, solve with the GOX-tracer solver, reconstruct, post-process (spray metrics + GOX shear), render, and write videos. A failed case is logged and the sweep continues. Relaunching skips cases that already have CASE_DONE.

All CFD results are PREDICTED. Nothing here is validated against MR-01 hot-fire data.

## What the physics is (read before using numbers)

- Solver: interFoamGox = interFoam (VOF) plus a passive GOX tracer Y_gox solved every time step. Source in solver/interFoamGox/.
- Both phases are incompressible and isothermal: constant density and viscosity per phase from constant/transportProperties, no energy equation. GOX at the inlet is ~180 m/s at 5 bar, roughly Mach 0.5, so compressibility is not obviously negligible. A compressible check is listed as an option below; it is not enabled.
- Turbulence: constant/turbulenceProperties has simulationType laminar. No turbulence model, no sub-grid model. Shear layers are resolved only as far as the grid and the numerical diffusion of the schemes allow.
- Tracer: Y_gox is the GOX-origin fraction of the gas in a cell. It is transported by the gas flux phi_g = phi - alphaPhi10 (alphaPhi10 is the MULES diesel flux), with D_gox = 0, so spreading of Y_gox comes from the limitedLinear scheme's numerical diffusion. Boundary conditions: 1 at the GOX inlet, 0 at the diesel inlets, inletOutlet 0 at the outlet.
- Why a custom solver: the scalarTransport function object is unusable on this box (function objects crash in the Debian v1912 package), and in v1912 its phase mode reads alphaPhiUn, which interFoam creates but never fills. Solving scalarTransportFoam on frozen snapshots would not follow the transient flow. interFoamGox solves the tracer inside the time loop instead.
- Liquid cells have no gas, so the tracer equation has an all-zero row there. Those cells are pinned to their previous value (see YgoxEqn.H). Without that pin the linear solver hit a floating-point exception at about 0.19 ms.

## Options for Laser to choose (all disabled, default physics unchanged)

sweep_config.json, key optional_physics_checks:
- compressible_check: compressibleInterFoam on geometry_D__fine__pc5. Placeholder, not wired.
- reacting_spray: sprayFoam placeholder, not wired.
- turbulence_model: default laminar; RAS kOmegaSST listed as an option only.
Each needs a derivation and Laser's sign-off before it is wired in or run.

## Reproducing on computadora (Windows 11 + WSL)

    git clone https://github.com/coheteTyler/mr02-sizing.git
    cd mr02-sizing/sizing/cfd/sweep
    # OpenFOAM: ESI openfoam.com build, v2312 or newer recommended (WSL Ubuntu).
    # The solver build needs the sources and wmake, which the openfoam.com package ships.
    source /usr/lib/openfoam/openfoam2312/etc/bashrc
    sudo apt install python3-numpy ffmpeg
    # ParaView for rendering (pvbatch). Optional: without it the sweep still solves and post-processes.
    sudo apt install paraview
    bash build_solver.sh            # builds solver/bin/interFoamGox

    python3 run_sweep.py --dry-run  # plan, commands, detected OpenFOAM
    python3 run_sweep.py --smoke --np 6   # one coarse case to 0.04 ms, with renders

Launch once and leave it:

    nohup python3 run_sweep.py --np 8 > sweep_launch.log 2>&1 &

Done when runs/sweep/SWEEP_DONE exists (path relative to sizing/cfd). Summary: runs/sweep/sweep_summary.json. Log: runs/sweep/sweep.log. Per case, in runs/sweep/cases/<id>/: status.json, metrics.json, shear.json, frames/, frames_shear/, and MP4s <id>_spray.mp4, <id>_shear.mp4, <id>_ishear.mp4.

Resume: relaunch the same command; finished cases are skipped. --force reruns them. --only id1,id2 runs a subset. --no-render skips rendering. --of-source 'source .../etc/bashrc' if OpenFOAM is not loaded.

Versions: developed on ESI v1912 (Debian package). ESI v2xxx uses the same interFoam sources for this purpose; Foundation OpenFOAM (version x.y) renamed interFoam internals and is not supported by this solver copy. -noFunctionObjects is added automatically only for the Debian v1912 package (function-object crash); force with --no-function-objects or --function-objects. Decomposition uses method simple because the Debian package lacks scotch.

If pvbatch segfaults, a user-site VTK is shadowing ParaView's VTK: export PYTHONNOUSERSITE=1 (run_sweep.py sets this for its renders).

## Outputs per case

metrics.json: clearance, bypass, fan half-angle, same definitions as wall_fix_post.py.

shear.json (definitions in its "definitions" field):
- GOX shear-layer vorticity thickness vs distance s from the GOX hole, both sides of the jet in the plane y = 0, at every written time.
- Potential-core length: s where the centreline streamwise speed first drops below 0.95 of the inlet speed. null means not reached within 12.5 mm.
- Gas-side interfacial shear stress on alpha.diesel = 0.5: tau = |tangential part of 2 mu_gas S n|, n from grad(alpha.diesel), evaluated in the gas-side cell of each interface face. Area-weighted mean, 95th percentile, max. Written as field tauShearIf.
- Local gas Weber number We_g = rho_g (U_g - U_l)^2 d / sigma at each interface face, d = diesel orifice 1/16 in = 1.5875 mm.
- Spreading rate d(delta_w)/ds fitted over s = 1 to 8 mm, and the planar mixing-layer reference.
- Fields strainRateMag and vorticityMag written per time for rendering.

Renders:
- <id>_spray.mp4: 3D spray + axial view. Cyan translucent surface is Y_gox = 0.5. Injector face opacity in the axial view is 0.15.
- <id>_shear.mp4: slice y = 0 through the GOX axis, coloured by strain-rate magnitude, velocity arrows, Y_gox = 0.1/0.5/0.9 contours, alpha.diesel = 0.5 in white.
- <id>_ishear.mp4: diesel surface alpha.diesel = 0.5 coloured by tauShearIf, Y_gox = 0.5 translucent cyan.

## GOX jet shear: first results (PREDICTED, PENDING Laser sign-off)

Geometry D, coarse grid (h = 0.70 mm), Pc 5 bar, J = 0.97, to 1.8 ms. Late average over the 31 snapshots t >= 1.2 ms:
- Interface shear: mean 0.74 Pa, max 3.89 Pa.
- Local gas Weber number: mean 308, max 6919 (d = 1.5875 mm).
- Potential core: not reached within 12.5 mm. The centreline streamwise speed rises from 181 m/s at s = 0.5 mm to about 203 m/s near s = 9 mm, then falls to 182 m/s at 14 mm. The 0.95 x 180.5 m/s threshold is never crossed in the window. The rise along the axis is not explained yet; it may be jet contraction or acceleration around the diesel sheet. Do not read this as "no core".
- Vorticity thickness: about 1.2 to 1.5 mm over s = 1 to 8 mm. Fitted growth d(delta_w)/ds = 0.053 (R^2 = 0.76).
- Reference: planar turbulent mixing layer, Brown and Roshko, J. Fluid Mech. 64 (1974); Pope, Turbulent Flows (2000), sec. 5.4. Growth d(delta_w)/dx = 0.18 (1 - r)/(1 + r), r = U_slow/U_fast, equal density: 0.18 for r = 0, 0.151 for r = 15.76/180.5 = 0.087. The computed 0.053 is about 3x smaller. Reasons, not yet separated: the run is laminar (no turbulent mixing), the layer is a round jet in a confined box rather than a free planar layer, the GOX jet meets the diesel sheet, and the grid under-resolves the layer. Relation to J: only one J (0.97) has been run with the shear post-processing; the Pc 4 and 6 bar cases change J and will give the J dependence.

Resolution: the measured vorticity thickness is 1.2 to 1.5 mm, about 2 cells on the coarse D grid (0.70 mm), about 3 on medium D (0.53 mm), about 4 on fine D (0.39 mm). The layer right at the hole lip is thinner than that. Putting 8 cells across a 0.4 mm layer needs h = 0.05 mm, about 7.9x finer than fine D, so about 490x the cells (fine D has 202,566 cells, so order 1e8). That is not practical on the laptop; local refinement near the GOX hole is the realistic route. Until then shear thickness and interface shear are grid-dependent PREDICTED values.

## Laptop runtime estimate (estimate, not measured)

Measured solver clock times on the assistant box:
- Geometry D: coarse 56 s (4 ranks), medium 142 s (4), fine 348 s (6, dense rerun).
- Baseline: coarse 246 s (6), medium 346 s (8), fine 1396 s (6).
- Baseline medium at Pc 4: 687 s; Pc 6: 352 s (6 ranks). Pc 4 takes about 687/346 = 2.0x the Pc 5 time; Pc 6 about 1.0x.
- Tracer overhead: D coarse with tracer, 6 ranks, 37 s solver clock, versus 56 s on 4 ranks without it (56 x 4/6 = 37 s). No measurable overhead.

Scale to 8 ranks assuming ideal speedup, and assume the laptop core is as fast as a box core (unknown; treat as +/- 50 %):
- D: coarse 56x4/8 = 28 s, medium 142x4/8 = 71 s, fine 348x6/8 = 261 s. Sum 360 s per Pc, x3 Pc with factors (2.0 + 1 + 1.0) = 1440 s.
- Baseline: coarse 246x6/8 = 185 s, medium 346 s, fine 1396x6/8 = 1047 s. Sum 1578 s per Pc, x4.0 = 6312 s.
- Solve total about 7750 s = 2.2 h.
- Post + shear: D coarse took 26 s for shear; fine grids scale with cells and 90 snapshots, estimate ~10 min per fine case, ~1 h total.
- Render: D coarse took 131 s for three videos of 90 frames. Fine cases render slower, estimate 4 min average x 18 = 1.2 h.
- Total estimate about 4.5 h on the laptop at 8 ranks, within the ~6 h budget. Meshing is seconds per case.


## Overnight Full Sweep (A -> C -> B, Sch 80S 1.278 in bore, ESI OpenFOAM v2412)

Entry point from repo root:
```bash
bash sizing/cfd/sweep/overnight.sh          # full run (-np 14)
bash sizing/cfd/sweep/overnight.sh --quick  # 3 tiny cases, 0.04 ms (-np 4)
```

- **OpenFOAM version:** `/usr/lib/openfoam/openfoam2412/etc/bashrc` (matches box compressible smoke run).
- **Chamber bore:** NPS 1-1/4 Sch 80S, ID **1.278 in (32.461 mm, R = 16.2305 mm)** everywhere.
- **Cases (23 total, order A -> C -> B):**
  - **A (4 compressible cases, 2.5 ms, `compressibleInterFoam` + `Y_gox` FO):**
    - `A_open__geometry_D__coarse__pc1p145`: 60 mm, ~69k cells (~8 min @ 14 ranks)
    - `A_open__geometry_D__medium__pc1p145`: 60 mm, ~158k cells (~30 min)
    - `A_open__baseline_panel_c__medium__pc1p145`: 60 mm, ~132k cells (~25 min)
    - `A_open__geometry_D__fullpipe__pc1p145`: full 18 in (457.2 mm) pipe, ~122k cells (~28 min)
  - **C (1 compressible case, 2.5 ms, matched U/c0 = 0.452, Pc = 1.065 bar):**
    - `C_subsonic__geometry_D__medium__pc1p065`: 60 mm, ~158k cells (~30 min)
  - **B (18 incompressible `interFoamGox` cases, 1.8 ms, Pc = 4/5/6 bar):**
    - Geometry D + baseline panel c x coarse/medium/fine (~1.8 h solve + ~0.8 h post/render = ~2.6 h)
- **Estimated total wall time on computadora (Core Ultra 7 155H, 14 ranks):** ~2.0-2.5 h (A+C) + ~2.6-3.2 h (B) = **~4.6-5.7 h** (within the 6-7 h budget; scaled from measured box timings: 60.4 s serial for 27,648 cells x 0.20 ms compressible, and measured B timings above, with 2x VOF margin and ~0.70 parallel efficiency).
- **Outputs:** `sizing/cfd/runs/overnight/SWEEP_DONE`, `sweep_summary.json`, `overnight.log`, per-case `metrics.json`, `shear.json`, `flow_quality.json`, ParaView PNGs/MP4s; mirrored to `/mnt/c/Users/tyler/mr02_overnight/results/`.

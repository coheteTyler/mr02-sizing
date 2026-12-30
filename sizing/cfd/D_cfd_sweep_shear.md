# D_cfd section stub: GOX tracer and GOX jet shear in the sweep (PREDICTED, PENDING Laser sign-off)

Status: PENDING Laser sign-off. Nothing in this section is approved for design use.

## Tracer
Every sweep case carries Y_gox, the GOX-origin fraction of the gas, solved every time step by interFoamGox. Equation: d(alpha_g Y)/dt + div(phi_g Y) = div(D_gox alpha_g grad Y), phi_g = phi - alphaPhi10, D_gox = 0. Derivation to be written as a proof for sign-off.

## Shear definitions
See sizing/cfd/sweep/shear.py docstring and README "GOX jet shear". Strain-rate magnitude, vorticity thickness, potential core, gas-side interface shear tau = |tangential part of 2 mu_gas S n|, local gas Weber number.

## Model limits
Incompressible, isothermal, laminar (simulationType laminar). Shear layer under-resolved: 2 to 4 cells across a 1.2 to 1.5 mm vorticity thickness on the D grids.

## First numbers
Geometry D coarse Pc 5: tau mean 0.74 Pa, max 3.89 Pa; We_g mean 308; spreading 0.053 vs mixing-layer reference 0.15 to 0.18; potential core not reached within 12.5 mm (centreline accelerates to ~203 m/s). Full sweep not yet run.

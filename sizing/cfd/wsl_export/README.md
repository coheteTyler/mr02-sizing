# Fine-grid 0.20 mm compressibleInterFoam decks (computadora WSL)

These decks are the Tier-2 single-element VOF geometry at **0.20 mm** Cartesian hex resolution, solved with **compressibleInterFoam**. Panels:

| deck | geometry |
|---|---|
| `decks/a` | b40e1d7 |
| `decks/c` | A yaw only (recommended) |
| `decks/e` | C L/d 5 |
| `decks/lean25` | 2.5 deg lean, chi = 35 deg, td = -15 deg, r_I = 0.165 in, L/d = 4, s = 5.84 mm |

`lean25_row.json` is the gen3d solution for that candidate (inches, same schema as `angled_rows.json`). The deck bakes those hole axes into `system/topoSetDict`.

Domain and cell counts follow `build_mr02_tier2_vof_case` with `dx = 0.20 mm`:

- panels a, c, lean25: 108 x 110 x 100 = 1,188,000 cells
- panel e (taller y box): 108 x 118 x 100 = 1,274,400 cells

Fluids, 15.76 m/s diesel, 180.5 m/s GOX, and Pc = 5 bar match the incompressible Tier-2 runs. `purgeWrite 3` with `writeInterval` 0.3 ms keeps the 1.2, 1.5, and 1.8 ms fields.

## Generate again

From this directory, with the sizing tree on `PYTHONPATH` (the script inserts it):

```bash
python3 generate_wsl_deck.py
python3 generate_wsl_deck.py --validate lean25
```

`deck_config.yaml` sets the spacing, end time, panels, and core counts. Changing `dx_m` or `panels` and rerunning rewrites the decks.

## Run on WSL

OpenFOAM must be on `PATH` or sourced from `/usr/lib/openfoam`, `/opt/openfoam*`, or `$HOME/OpenFOAM`. Default is 8 ranks. For 16:

```bash
cd decks/lean25
NP=16 ./Allrun
```

`NP` must be 8 or 16. `Allrun` copies `system/decomposeParDict.8` or `system/decomposeParDict.16` (hierarchical 2x2x2 or 4x2x2) and then runs `blockMesh`, `topoSet`, `createPatch`, `checkMesh`, `decomposePar`, `mpirun`, `reconstructPar`.

`Allclean` removes time directories, `processor*`, the mesh, and logs.

## Debian OpenFOAM v1912

On this sizing image, runtime function objects crash inside `OSHA1stream`. `Allrun` always passes `-noFunctionObjects` to `compressibleInterFoam`. Keep that flag if you launch the solver by hand.

## Mesh check

`generate_wsl_deck.py --validate lean25` runs `blockMesh`, `topoSet`, `createPatch`, and `checkMesh` on the lean25 deck, writes `log.checkMesh`, and deletes `constant/polyMesh` so the deck stays small. `Allrun` rebuilds the mesh. Do not solve the 0.20 mm cases on the 4-core sizing box.

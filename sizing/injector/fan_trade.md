### A. Best hardware per half-angle (largest coverage, fan edge >= 1 mm from the wall)

| half-angle | best family (td, tox, Zf in) | r_ox in | coverage at Zf | wall clearance | sheet/GOX width at crossing | GOX width on sheet | GOX width past sheet |
|---|---|---|---|---|---|---|---|
| 10 deg | -5, 30, 1.0000 | 0.488 | 23.8% | +9.70 mm | 0.51 | 100% | 49% |
| 15 deg | -5, 30, 1.0000 | 0.488 | 36.2% | +9.59 mm | 0.78 | 100% | 22% |
| 20 deg | -5, 30, 1.0000 | 0.488 | 49.2% | +8.07 mm | 1.05 | 95% | 0% |
| 25 deg | -5, 30, 1.0000 | 0.488 | 63.0% | +5.87 mm | 1.35 | 74% | 0% |
| 30 deg | -5, 30, 1.0000 | 0.488 | 78.0% | +3.49 mm | 1.67 | 60% | 0% |
| 35 deg | +0, 30, 0.9375 | 0.483 | 85.2% | +2.35 mm | 2.64 | 38% | 0% |
| 40 deg | +5, 30, 0.8750 | 0.476 | 93.6% | +1.01 mm | 4.50 | 22% | 0% |
| 45 deg | +5, 35, 0.7500 | 0.486 | 93.3% | +1.07 mm | 3.67 | 27% | 0% |

### B. Each feasible family across half-angles: coverage % / wall clearance mm (best r_ox in the family)

| family (td, tox, Zf in) | 10 deg | 15 deg | 20 deg | 25 deg | 30 deg | 35 deg | 40 deg | 45 deg |
|---|---|---|---|---|---|---|---|---|
| -5, 30, 1.0000 | 23.8 / +9.70 | 36.2 / +9.59 | 49.2 / +8.07 | 63.0 / +5.87 | 78.0 / +3.49 | wall margin fails (+0.90), cov 95% | wall margin fails (-2.07), cov 113% | wall margin fails (-5.51), cov 135% |
| +0, 30, 0.9375 | 21.5 / +10.92 | 32.6 / +10.69 | 44.3 / +8.84 | 56.7 / +6.87 | 70.3 / +4.72 | 85.2 / +2.35 | wall margin fails (-0.31), cov 102% | wall margin fails (-3.41), cov 122% |
| +5, 30, 0.8750 | 19.7 / +11.82 | 30.0 / +11.12 | 40.7 / +9.41 | 52.2 / +7.59 | 64.6 / +5.62 | 78.3 / +3.44 | 93.6 / +1.01 | wall margin fails (-1.82), cov 112% |
| +5, 35, 0.7500 | 16.4 / +11.61 | 25.0 / +11.61 | 33.9 / +10.49 | 43.5 / +8.97 | 53.9 / +7.33 | 65.3 / +5.51 | 78.3 / +3.45 | 93.3 / +1.07 |

# MR-02 sizing

Performance and sizing model for MR-02, Tyler Lazar's diesel/GOX gas generator (next version of MR-01).

Everything here is **PREDICTED** until checked against hot-fire or cold-flow data. Each equation is derived in a `D_*.md` file, and each empirical correlation is listed with its source and validity range in `sizing/injector/CORRELATIONS.md`.

## Layout

- `sizing/injector/` holds the injector, feed and supply sizing code, tests, derivations and plots.
  - `TWOFAM.md` is the current two-element layout (1/16 in diesel like-doublets inboard, GOX outboard as the shearing jet).
  - `D_injector.md` has the derivations.
  - `CORRELATIONS.md` lists every correlation used, where it comes from, and whether we are inside its tested range.

## Run

```
python -m venv .venv && . .venv/bin/activate
pip install numpy scipy matplotlib pytest rocketcea coolprop
cd sizing/injector && pytest -q
python plot_2fam.py
```

RocketCEA needs gfortran.

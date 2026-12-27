# SEMA: Semi-Empirical Model Atmospheres

SEMA infers the temperature structure T(τ) of cool stars from their spectra, in the tradition of Holweger & Müller
(1974) for the Sun. The goal is a physical correction to the 1D LTE radiative-equilibrium models (MARCS,
GiantLayers): a few depth-dependent quantities shared by every line, not a per-pixel flux correction. It works
star by star for benchmarks (Sun, Arcturus, Gaia benchmark giants) and then as label-dependent trends for large
surveys (APOGEE, BOSS).

The full design is in [docs/design_plan.md](docs/design_plan.md): parametrization, line selection, how gf
circularity, NLTE, 3D and microturbulence are handled, stages, compute and prior work.

## Contents
- `docs/design_plan.md`: the design plan, started 2026-12-26.
- `scripts/response_functions/`: response functions of a synthetic spectrum to T(τ). The scripts make
  T-perturbed copies of a model (`mkpert.py`, Pe from GiantLayers LTE chemistry at fixed Pg), synthesize windows
  with synspec (`synth.py`, Slurm array `rf.sbatch` on Tempest) and plot the result (`plot_rf.py`).
- `figures/rf_arcturus*.png`: Arcturus response-function maps and depth-sensitivity curves.

## Related work elsewhere
- GiantLayers physics experiments (line scattering, turbulent pressure, mechanical heating, molecular opacity): these
  give the physical shapes to compare inferred ΔT(τ) against. Code: `~/projects/giantlayers` plus an uncommitted
  patch. Runs: Tempest `~/giantlayers-atmos/runs/physexp`.
- Optical gf calibration for BossBrain: Tempest `/home/group/davidnidever/synspec/boss2/astrogf_opt`. Its gf
  values were fitted with MARCS, so SEMA does not use them.

Tempest working area (planned): `/home/group/davidnidever/sema`.

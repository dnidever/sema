Overview
========

What SEMA does
--------------

Spectroscopic analyses of cool stars rest on one-dimensional (1D) model atmospheres in local thermodynamic
equilibrium (LTE), which are known to be approximate. Below about 4800 K no combination of stellar parameters,
abundances and gf values fits the atomic and molecular lines of a giant at the same time, and the problem points
to the temperature structure of the models.

SEMA therefore measures that structure from the spectra, in the tradition of Holweger & Müller (1974) for the
Sun. The result is a physical correction to the 1D LTE models: a few depth-dependent quantities shared by every
line, not a per-pixel flux correction. It works star by star for benchmarks (the Sun, Arcturus, Gaia benchmark
stars) and is meant to give label-dependent trends for survey grids (APOGEE, BOSS).

For each star the unknowns are:

* ΔT at 9 nodes in log τ\ :sub:`R` (−4, −3, −2.5, −2, −1.5, −1, −0.5, 0, +0.5), relative to the star's current model;
  ΔT is piecewise linear in log τ\ :sub:`R` between the nodes;
* optionally a microturbulence change Δv\ :sub:`t`;
* one abundance offset per element (species tied together where configured, for example TiO to Ti I).

Shared by all stars:

* one offset per line (its gf error), held to the laboratory error by a prior;
* one strength scale per molecule (ab initio molecular gf values are tight from line to line but may have an
  overall scale).

.. figure:: ../figures/schematic_art.png
   :alt: The SEMA iteration and what anchors it.
   :width: 100%

   The SEMA iteration (top) and what anchors the solution (bottom). Steps 1-4 repeat until the ΔT steps are
   smaller than their errors.

What anchors the solution
-------------------------

Line strengths alone fix ΔT only up to degeneracies with abundances and gf values. Four things break them:

* **The Sun's center-to-limb spectra.** The IAG spectra at 14 positions from disk center to the limb calibrate every
  line's gf value, since the same line samples different depths at different μ.
* **Laboratory and ab initio gf values.** Line offsets are held to their quoted laboratory errors; molecular line
  offsets are held tightly to each other, with one free band scale per molecule.
* **Fundamental T**\ :sub:`eff` **and log g.** An emergent-flux row ties each model's total flux to the
  interferometric effective temperature, and optional flux-conservation rows keep the deep layers in energy balance.
* **One abundance per element.** Atomic and molecular lines of the same element share an abundance (C I/CO,
  [O I]/OH, Mg I/MgH, Ti I/TiO), so the molecules, which form high, measure temperature rather than abundance.

The pipeline
------------

The pipeline is a quasi-Newton iteration. Each pass runs on the Tempest cluster as a chain of Slurm jobs (see
:doc:`tempest`).

1. **Base models.** A GiantLayers radiative-equilibrium model per star, from its T\ :sub:`eff`, log g, [Fe/H],
   [α/Fe] and mass (``scripts/forward/giants/setup.py`` writes the command and the per-star specs).

2. **Node perturbations and the Jacobian.** ``scripts/forward/mkmodels.py`` builds models at a prescribed
   T(τ\ :sub:`R`) = T\ :sub:`base` + ΔT: GiantLayers solves hydrostatic equilibrium and the radiative transfer at
   that fixed T, in place of its radiative-equilibrium iteration. The Jacobian set is the current model plus one
   model per node with +50 K at that node. Each model also gets energy diagnostics (``*.mod.flux.json``: emergent
   T\ :sub:`eff` and the flux-conservation error per depth).

3. **synspec windows.** ``scripts/forward/synth_windows.py`` synthesizes every model on short windows around the
   selected lines (flux, and for the Sun the specific intensities at the 14 IAG μ values), with synspec54 and
   line lists built once per window (Gaia-ESO atoms, gfATO in the Gaia-ESO gap, synspec molecules, ExoMol TiO).
   See :mod:`sema.synth` and :mod:`sema.linelist`.

4. **Per-line strengths.** ``scripts/forward/compare_flux.py`` (stars, flux) and ``compare_obs.py`` (the Sun, 14 μ
   and flux) compare each synthesis with the reduced spectrum. Per window they fit
   obs = c + b (model − 1) with one Gaussian broadening per spectrum and a small velocity shift, and per line
   they measure the observed and model equivalent widths against the fitted continuum. The datum of the fit is
   y = log\ :sub:`10`\ (EW\ :sub:`obs` / EW\ :sub:`model`) per line.

5. **Joint fit.** ``scripts/forward/fit_joint.py`` stacks the lines of all stars. The Jacobian rows are
   ∂ log EW / ∂T\ :sub:`node` from the +50 K models (reused while the current model moves, and rebuilt when the
   step gets large). The design matrix has per-star ΔT, Δv\ :sub:`t` and species columns, the shared line-offset and
   band-scale columns, and extra rows for the gf and band priors, solar limb darkening, T\ :sub:`eff` and flux
   conservation. ΔT is smoothed by a second-difference penalty (``lam``, ``lam_w``), measurements are clipped at
   5 MAD about each species' median, and the errors come from a bootstrap over lines.

6. **Iterate.** ``scripts/forward/giants/iterate.py`` adds the fitted ΔT to each star's node offsets and writes
   the next model specs; ``giants/iter.sh`` submits the next round of models, syntheses and comparisons. The
   iteration stops when the steps are smaller than their errors.

The observed spectra (ESPRESSO, UVES and CRIRES+ phase-3 products, PEPSI, and the IAG solar atlases) are reduced
to a common format by :mod:`sema.obs.reduce`, :mod:`sema.obs.pepsi` and :mod:`sema.obs.solar`: rest-frame air
wavelengths, normalized flux, telluric correction and mask bits.

Where to read more
------------------

* :doc:`config` describes the joint-fit configuration file and :doc:`outputs` the fit results.
* The design plan and the dated working notes (Sun inversion, joint fits, molecules and the near-IR) are under
  :doc:`notes`.
* The companion paper (in preparation) describes the method in full.

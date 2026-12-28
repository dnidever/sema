# Joint T(τ) fit: Sun + Arcturus

**Status (2026-12-28):** converged on ±2.5 Å windows. The adopted solution is flux-calibrated with emergent-Teff
constraints (it5f; figure `figures/joint/sun_arc_final_fluxcal.png`). The all-angle solution (it4, `sun_arc_final_w25.png`)
and the Sun subset test (`sun_subsets_w25.png`) show why.
The first pass on ±0.6 Å windows (2026-12-27) is kept below for the record.

## Adopted solution: flux-calibrated, with the Teff constraint (it5f, 2026-12-28 morning)
**Why:** the all-angle solution (below) makes models that emit too much flux. The fitted Sun emitted as a 5866 K star
and Arcturus as a 4396 K one, while the base GiantLayers models are exact (5780 / 4286 K, flux conserved to 0.2%).
The line strengths barely fix the absolute level, so the level drifts. Also, the Sun's centre and limb disagree in
1D LTE (see the subset test), and other stars are seen only in flux.

**Setup** (`joint_w25_it5f.json`):
- Sun: flux spectrum + continuum limb darkening (no μ line spectra).
- Both stars: an emergent-Teff row. The Sun is 5772 ± 20 K; Arcturus is 4286 ± 30 K (interferometric). Its derivatives
  come from GiantLayers energy diagnostics of the +50 K node models (`mkmodels.py` now writes `*.mod.flux.json`:
  emergent Teff and the flux-conservation error per depth).
- Line σ set to each star's residual rms (Sun flux 0.016 → 0.006 after the fit, Arcturus 0.031 dex). With 0.01 for
  both, Arcturus's lines were over-weighted ~9× against the Teff row.
- Iterated from it4; the last step is within ~1.5σ everywhere.

**T(τ) − GiantLayers (K):** the final model plus the last step, ±1σ bootstrap (line noise only, not model systematics).
Figure: `figures/joint/sun_arc_final_fluxcal.png`.

| log τ_R | −4 | −3 | −2.5 | −2 | −1.5 | −1 | −0.5 | 0 | +0.5 |
|---|---|---|---|---|---|---|---|---|---|
| Sun | −83±36 | −159±27 | −146±18 | −39±10 | +70±6 | +41±7 | −2±8 | +66±10 | −315±13 |
| Arcturus | −2±108 | +79±78 | +130±51 | +145±30 | +131±19 | +112±19 | +78±22 | −44±27 | −263±35 |

MARCS − GiantLayers is −30 … −55 K (deeper: −80 K) for both.

**Checks:**
- Emergent Teff: Sun 5768 K (5772 K measured); Arcturus 4329 K, +43 K or 1.4σ from 4286 K (the lines pull it up).
- Line residuals: Sun flux 0.042 → 0.006 dex; Arcturus 0.041 → 0.023 dex.
- Arcturus: Δvmicro −0.09 ± 0.13 km/s; Fe I − Fe II +0.010 ± 0.02 dex.

**Reading:**
- **Sun (1D LTE, flux-calibrated):** 140–160 K cooler than GiantLayers at log τ −3 … −2.5 (~100 K below MARCS), then
  50–70 K warmer at −1.5 and 0. That is a steeper mid-photosphere gradient than either 1D model, the same shape in
  every subset.
- **Arcturus:** 110–145 K warmer than GiantLayers at log τ −2.5 … −1, close to the model at −4 and τ ≈ 1, and steeper
  below τ = 1. Relative to −0.5 the change at −2 … −1 is +35 … +65 K: a shallower gradient through the line-forming
  region, with the Teff fixed.
- **The deepest node (+0.5)** comes out 260–315 K cooler for both stars. There the models violate flux conservation
  by −35% (Sun) and −18% (Arcturus). That node is set by the continuum limb darkening (Sun) and the Teff/continuum
  (Arcturus), and lines barely see it. It is probably absorbing a systematic, such as the continuum opacity or the
  τ-scale, rather than real structure. Treat it as unreliable until a flux-conservation prior is added for
  log τ ≥ 0, where the real atmosphere must carry the full flux.

**Flux-conservation prior tried (`joint_w25_it5f_fc`, one linear step, not adopted).** Rows ask the total
(radiative + MLT) flux error at log τ 0, +0.25, +0.5 to be 0 ± 5%.
- **Sun:** the error barely moves (−11/−22/−35% → −8/−19/−31%). The step warms everything ~30–70 K, and the Teff
  residual grows to −33 K. The limb darkening holds the deep node cool.
- **Arcturus:** the deep nodes warm by +90/+165 K and the flux error drops to −5/−10/−8%, but Teff goes 97 K too high.
- So the deep layers cannot satisfy limb darkening/Teff and GiantLayers' flux conservation at the same time. This
  points to a deep-layer systematic (continuum opacity, synspec-vs-GiantLayers τ scale, or MLT) rather than real
  structure. It needs a direct comparison of the synspec and GiantLayers continuum opacities and τ scales near τ = 1
  before more priors. Until then, report T(τ) only for log τ ≤ 0.

## All-angle solution (±2.5 Å windows, continuum from continuum pixels)
**What changed from the first pass:**
- `synth_windows.py` with `WHALF=2.5`: 118 merged windows, 798 Å (vs 183 windows / 240 Å). Line lists in
  `models/linelists_sun_w2.5`. Sun and Arcturus node models are in `models/{sun,arc}_jac_w25`.
- `compare_obs.py` / `compare_flux.py` with `CONT=pix`. Per window: obs = c0 + c1 t + b (model − 1), fitted over the
  line pixels (±half of each selected line) plus the window's continuum pixels. Continuum pixels are those where the
  model, broadened to a nominal width, is > 0.99 (a fixed set per window, with one 3σ clip). EWs are measured against
  that continuum. Only lines with bad pixels are dropped, not whole windows.
- Iterated: it2 = base + fit; it3 = it2 + fit; then the Jacobian was rebuilt at it3 (+50 K node models), and
  it4 = it3 + fit. The fit at it4 asks for ≤ 18 K (Sun) and ≤ 30 K (Arcturus), all within 1σ.
- The wide-window base fit already reproduced the narrow-window "cmp4" gradient (Sun −342 vs −360 K at log τ −3,
  relative to −0.5). So the joint continuum + line-strength estimator was right, and the continuum was not what drove
  the cool solar upper layers.

**T(τ) relative to the GiantLayers radiative-equilibrium model (K):** it4 plus the final step, ±1σ bootstrap (of the
final step).

| log τ_R | −4 | −3 | −2.5 | −2 | −1.5 | −1 | −0.5 | 0 | +0.5 |
|---|---|---|---|---|---|---|---|---|---|
| Sun (all angles) | −272±29 | −273±27 | −195±29 | −41±28 | +111±27 | +124±27 | +110±26 | +210±34 | −206±51 |
| Arcturus (joint) | −143±187 | −7±110 | +94±59 | +151±44 | +173±45 | +186±49 | +183±56 | +67±74 | −176±102 |

For reference, MARCS − GiantLayers is −30 to −55 K at all these depths for both stars.

**Arcturus:**
- At log τ −2 … −0.5 the data want +150 to +190 K relative to GiantLayers. The gradient over that range matches
  (relative to −0.5: −25 ± 62 at −2, −16 ± 19 at −1). So this is mostly a level shift, not a gradient change, and
  the level is only weakly set by line strengths (±45–55 K). An absolute constraint (angular diameter + F_bol) is the
  right way to pin it.
- The upper layers (log τ < −2.5) are still unconstrained (±110–190 K).
- Δvmicro −0.06 ± 0.16 km/s (1.7 km/s is fine). Fe I − Fe II = +0.014 ± 0.02 dex: ionization balance holds.
- Line residuals 0.042 → 0.031 dex.
- Fitting Arcturus alone with the lab gf (no solar calibration, `arc_labgf_w25_it4`) gives a steeper gradient:
  relative to −0.5, −68 ± 27 at −1 and +70 ± 36 at 0. Fe I − Fe II is then +0.034 ± 0.03. The joint (Sun-calibrated)
  fit is the adopted one; the lab-gf difference is a measure of the gf systematics.

**Sun:**
- Line residuals 0.047 → 0.009 dex (14 μ + flux); limb darkening 0.0016 → 0.0019.
- The adopted (all-angle) solution is ~270 K cooler than GiantLayers at log τ −3 … −4, i.e. ~220 K below MARCS
  and below the Holweger–Müller model. Around log τ −1.5 … 0 it is +110 to +210 K warmer. The deepest node
  (+0.5, −206 K) is set by the continuum limb darkening.
- The solar microturbulence is not degenerate with this: a vmicro column gives +0.06 ± 0.13 km/s (the fit is at
  1.0 km/s) and leaves ΔT unchanged.

**Which solar spectra drive this** (fits at it4 using only some of the spectra, `joint_w25_it4_{center,limb,flux,
fluxLD,noLD}`; increments are linear from it4, so differences > ~100 K are approximate):

| log τ_R | −4 | −3 | −2.5 | −2 | −1.5 | −1 | −0.5 | 0 | +0.5 |
|---|---|---|---|---|---|---|---|---|---|
| all angles | −272 | −273 | −195 | −41 | +111 | +124 | +110 | +210 | −206 |
| disk centre (μ ≥ 0.9) + LD | +94±114 | −49±77 | −93±45 | −23 | +73 | +49 | +14 | +88 | −281 |
| limb (μ ≤ 0.5) + LD | −124±37 | −195±29 | −168 | −31 | +121 | +135 | +118 | +209 | −149 |
| flux + LD | −72±107 | −165±75 | −162±46 | −55 | +64 | +48 | +11 | +80 | −297 |

- Every subset agrees on the shape between log τ −2.5 and 0. That is ~100–170 K cooler than GiantLayers at −2.5,
  warmer at −1.5 … 0, and a steeper gradient between −2.5 and −1.5 than either GiantLayers or MARCS.
- Above log τ −3 they disagree by 150–350 K. Disk centre alone is close to MARCS; the limb and the all-angle fit
  pull the top much cooler. One 1D LTE T(τ) cannot fit centre and limb line strengths at once. This is the expected
  signature of 3D inhomogeneities and/or NLTE, which a 1D LTE model absorbs into T(τ).
- **Consequence for other stars:** Arcturus (and any star) is observed in flux only. The consistent solar
  calibration for it is the Sun's flux (+ LD) solution, not the all-angle one. Arcturus's answer is the same within
  1σ for every solar variant tried, because the shared line offsets mostly carry the gf.

## Reading (converged)
- The method works. Both stars converge in a few iterations, the estimator is linear (model-as-data tests), and the
  results no longer depend on the continuum treatment.
- **Arcturus:** GiantLayers has the right gradient at log τ −2 … −0.5 to ±20–60 K; the data prefer a ~+170 K level
  shift there, which needs an absolute check. The upper layers need other lines (strong lines, CO/OH).
- **Sun:** the robust part (log τ −2.5 … 0) differs from GiantLayers by about ±150 K, with a steeper mid-photosphere
  gradient. The upper photosphere is model-dependent at the 1D LTE level: it depends on which angles are fitted.

## Next (recommended, updated after the flux-calibrated fit)
1. **Deep layers:** a flux-conservation prior alone conflicts with limb darkening/Teff (tried, see above). First
   compare the synspec vs GiantLayers continuum opacity and τ_R scale at log τ ≥ −0.5. Meanwhile, quote results
   for log τ ≤ 0 only.
2. **More stars** with the flux-calibrated setup: the cost is ~10 core-hours per star for a new Jacobian.
3. **Arcturus upper layers:** strong lines or H-band CO/OH (still ±80–110 K above log τ −3).

## Earlier "next" list (all-angle stage)
1. **Absolute levels:** compute each fitted model's emergent bolometric flux and compare with σTeff⁴ (Sun) and with
   the angular diameter + F_bol (Arcturus). This tests the +170 K Arcturus level and the solar deep layers.
2. **Use the Sun's flux + LD solution as the calibrator** for other stars (flux-only observables), and keep the
   all-angle fit as the 1D-LTE CLV diagnostic.
3. **Arcturus upper layers:** strong lines (Mg b, Ca II IR triplet wings) or H-band CO/OH.
4. **More stars**, now that the pipeline is cheap: ~10 core-hours per star per Jacobian (wide windows).

## Compute (2026-12-28 night)
29 core-hours in total by sacct (00:50–06:00, all SEMA jobs, allocated CPUs × wall time). The rough split was: wide-window syntheses for both stars (23 models, ≈ 4), comparisons (≈ 2.5), it2–it4 models,
syntheses and the it3 Jacobian (≈ 6), fits (< 0.5).

---

# First pass (±0.6 Å windows, 2026-12-27)

## What it does
`scripts/forward/fit_joint.py CONFIG.json OUT` fits several stars at once from line strengths.

- **Per star:**
  - ΔT at 9 log τ_R nodes (−4 … +0.5), relative to that star's current model;
  - optionally a vmicro change;
  - for every star after the first, one abundance offset per species.
- **Shared between stars:** one offset per line, which takes up the gf errors. The Sun's 14 μ angles + flux spectrum
  calibrate each line, and Arcturus's T(τ) then comes from how its lines depart from that calibration.
- **Data:** log(EW_obs/EW_model) within ±half of each line (Sun 0.25 Å, Arcturus 0.35 Å). Sun limb-darkening rows
  (Neckel 2005) are optional.
- **Jacobian:** one-sided +50 K node models. It is reused while the model moves (quasi-Newton).
- **Errors:** bootstrap over lines.

Configs: `joint_sun_arc*.json` (shared gf) and `arc_labgf*.json` (Arcturus alone, lab gf as published, species offsets).

**Arcturus inputs:**
- Spectrum: the SEMA ESPRESSO reduction of HIP 69673 (S/N ≈ 3200, air, rest frame, telluric-corrected).
- Base model: GiantLayers 4286/1.66/−0.52/+0.25, M = 1.0 (spherical), from the physics experiments.
- Synthesis: flux only (`MUS=none`), at vmicro 1.7 km/s, plus a 2.0 km/s run for the vmicro derivative.
- Lines: the same 212 Gaia-ESO lab-gf lines as the Sun. About 200 of them survive the ESPRESSO range and the
  telluric/bad-pixel cuts.

## The measurement problem found on the way
The first version (`compare_obs.py` up to v1) scaled each window's continuum by a fit to the line cores. That scale
(0.99–1.11) absorbs changes in line strength:

- Applying a fitted ΔT changed the model EWs exactly as the Jacobian predicted (to 0.0008 dex for the Sun), but the
  re-measured data ratio barely moved, so each iteration asked for the same step again.
- A fixed continuum (scale = 1) fails the other way. Over a ±0.25 Å band, a 1% continuum error is 5 mÅ, which is
  0.07 dex for a 30 mÅ line.

**Now (cmp4):** for each window, fit obs = c + b(model − 1) by least squares over pixels within ±half of the selected
lines. Here c is the continuum and a = b/c the line-strength factor. EWs are then measured against c.

Two estimators were tried:
- The profile factor a. It is linear (model-as-data test: actual vs predicted Δlog a 0.0009 dex rms for the Sun,
  0.0055 for Arcturus) but weights the line cores.
- The EW against the fitted c. This is the adopted one, because EWs don't depend on the macroturbulence profile.

Both give the same Sun gradient. Iteration check: the it1 refit equals (it0 solution − step already applied) to about
15–40 K for the Sun, and to within errors for Arcturus. So the fit is self-consistent.

## Results (joint fit, cmp4 EW; `models/arc_jac/fit_joint_sun_arc_c4ew.json`)
Figure: `figures/joint/sun_arc_joint_v1.png`.

**ΔT relative to log τ = −0.5 (K):**

| log τ_R | −4 | −3 | −2.5 | −2 | −1.5 | −1 | 0 | +0.5 |
|---|---|---|---|---|---|---|---|---|
| Sun | −284±17 | −360±10 | −352±9 | −240±9 | −94±13 | −28±11 | +21±8 | −255±20 |
| Arcturus | −144±275 | −65±204 | −1±144 | +39±97 | +54±61 | +44±32 | −98±46 | −233±100 |

**Sun:**
- Line residuals go from 0.058 to 0.0098 dex; limb-darkening residuals from 0.0094 to 0.0026.
- Mean ΔT: −64 ± 19 K.

**Arcturus:**
- Line residuals go from 0.034 to 0.031 dex.
- Mean ΔT: −4 ± 28 K; Δvmicro +0.08 ± 0.21 km/s.
- Species offsets agree within 0.04 dex. Fe I − Fe II = −0.001 ± 0.02: ionization balance holds at 4286/1.66.

**Arcturus alone with lab gf** (`fit_arc_labgf_c4ew.json`):
- Relative ΔT: +91 ± 57 at −2, +90 ± 36 at −1.5, −63 ± 30 at 0, −124 ± 70 at +0.5.
- Mean ΔT: +1 ± 24 K.
- The same shape as the joint fit.

## Reading
- **Arcturus:** the GiantLayers base model is consistent with the optical lines to roughly ±50–100 K at
  log τ −2 … 0. There is a mild hint of a steeper gradient around τ ≈ 1. The upper layers (log τ < −2.5) are
  unconstrained by these lines (±150–280 K). Strong lines, CO/OH in the IR, or the Ryde+2002 outer-layer tension are
  needed there.
- **Sun:** the data ask for an upper photosphere about 300 K cooler than the base relative to log τ = −0.5. This
  depends strongly on how the continuum is handled:
  - with core-fitted scales the answer was −110 K;
  - with the fitted c it is −360 K.

  So it is not yet trustworthy. The synthesized windows are only ±0.6 Å around each line, so the fit has few true
  continuum pixels. A −300 K solar upper photosphere is also much cooler than HM74 or MARCS; the mean 3D structure
  is cooler, but by less.

## Next (recommended)
1. **Wider synthesis windows (±2–3 Å):** the continuum is then set by real continuum pixels in both data and model,
   which removes the main systematic for both stars. This costs a re-synthesis of the node models (~10 core-hours
   for both stars).
2. Then iterate to convergence and add the absolute level: the Sun's Teff/flux; Arcturus's interferometric angular
   diameter + bolometric flux.
3. Arcturus upper layers: add strong lines (Mg b, Ca II IR triplet wings) or the H-band CO/OH.

## Compute
About 10 core-hours (Arcturus models + 11 syntheses ≈ 7, it1 models/syntheses ≈ 1.5, re-comparisons ≈ 2).

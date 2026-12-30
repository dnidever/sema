# Sun: first inversion test (work notes)

## Step 1: tools for the forward model (checked 2026-12-27)

**Disk-position intensities (synspec54).** The ninth record of `fort.55` is `NMU0 ANG0 IFLUX`:
- `NMU0 < 0`: |NMU0| μ values are read from the next record (use the 14 IAG μ: 1.00 … 0.20).
- `IFLUX = 1`: specific intensities are computed at those μ and written to unit 10 (lines) and unit 18
  (two continuum points); format `wave, flux` then the I(μ) values, 5 per line (FORMAT 1P5E15.5).
- The Python wrapper (`synspec/python/synspec/synthesis.py`, `write55`/`do_synspec`) never writes this
  record and reads only fort.7/fort.17, so SEMA needs its own small writer and a `fort.10` reader. No
  change to synspec itself.

**Hydrostatics at a given T(τ).** GiantLayers `Atmosphere.hydrostatic()` (`giantlayers/atmos/model.py`)
integrates dPg/dτ_R = (g − g_rad)/κ_R on the τ_R grid with the model's own opacity, at the stored `T`. So a
perturbed T(τ) gets a consistent Pg(τ), ρ(τ) by setting `atm.T` and calling `hydrostatic()`; then
`export.write_marcs()` writes a MARCS-format model for synspec. This replaces the fixed-Pg shortcut used for
the response functions (`scripts/response_functions/mkpert.py`), which only recomputed Pe.

## Plan
2. Reduce IAG centre-to-limb (14 μ), IAG flux, IAG telluric-free, PEPSI Sun to the common npz format.
3. Line list: lab-gf, LTE-safe lines (Fe I/II mostly), tagged by formation depth from the response functions.
4. Forward model: ΔT at spline nodes in log τ_R → hydrostatics → synspec I(μ) and flux → instrument LSF.
5. Check the unperturbed model against the data.
6. Invert disk centre + flux, then all μ; compare with Holweger–Müller (HM74) and VAL.

## Step 2: solar atlases reduced (2026-12-27, Tempest jobs 1782230–1782240, ~0.1 core-hours)
Code: `python/sema/obs/solar.py`, `scripts/reduce/reduce_sun.py` (+ `.sbatch`). Output on Tempest
`/home/group/davidnidever/sema/data/obs/sun/`: `sun_iag_clv.npz` (14 μ on one grid; flux/err/mask/tell are 14×N),
`sun_iag_flux.npz`, `sun_iag23.npz`, `sun_iag_telfree.npz`, `sun_pepsi.npz`, `summary.json` (copy in `data/obs/sun/`).
Air wavelengths, each product's own frame; tellurics flagged (bit 2, SkyCalc T < 0.99), not corrected.

| product | frame vs IAG flux atlas | S/N per res. element (6000 Å) | telluric-masked |
|---|---|---|---|
| IAG flux V1 (reference, vacuum from wavenumbers) | 0 | ~2300–3600 (estimated) | 20% (to 1065 nm) |
| IAG23 | +0.14 km/s | estimate unreliable (>10⁴) | 16% |
| PEPSI Sun, 3 days (day-to-day ≤0.02 km/s) | −0.65 km/s = gravitational redshift removed | ~10⁴ (from variance) | 12% |
| IAG CLV, 14 μ | −0.06 (μ=1) → +0.26 km/s (μ=0.2): convective-blueshift CLV | ~1000–3000 | 4–14% |
| telfree (Baker+2020) | −0.10 km/s | its `err` is not photon noise | – |

- All products were already vacuum; none needed air→vac conversion.
- IAG23 is a disk-integrated flux atlas: rms 0.8–1.2% vs the flux atlas, 1.8–2.8% vs disk centre.
- The noise estimate (second differences at the 0.024 cm⁻¹ resolution) agrees within ~30% with the μ=1.00 − μ=0.99
  difference.
- Telluric mask check against the empirical transmission (flux atlas / telfree): it catches 76% of pixels with
  real telluric depth > 2%, and 16% of masked pixels are clean. Not good enough to trust per pixel, so the line
  selection should also reject lines near empirical tellurics.
- Chunk-to-chunk wavelength scatter vs the flux atlas is 0.4 km/s (50 Å chunks): partly line-to-line convective
  shifts. Not yet understood in detail.

## Step 3 (started): line list
`scripts/catalog/select_lines.py` → `data/linelists/sun_lines.csv`: 284 Gaia-ESO lines (Heiter+2021) with
gfflag Y and synflag Y/U, LTE-safe species (Fe II, Ti II, Cr II, Ni I, Si I; Fe I, Ti I, Cr I, Ca I with E_low ≥ 2 eV);
173 Fe I, 13 Fe II; 271 inside the CLV range. GES covers 4750–6860 Å and 8490–8950 Å only.
Telluric screening (columns `n_tell_px`, `tell_free`): a line is rejected if, within ±0.3 Å, the high-passed SkyCalc
model of any product (14 μ, flux atlas, PEPSI) has T < 0.995, or the empirical transmission (flux atlas / telfree)
is below 0.98 where the model shows any absorption. The telfree atlas alone is too noisy (S/N ~200) to use as a
mask. Göttingen is low and humid (fitted H2O columns up to ~8–24 mm × airmass), so the weak visible water bands
(5040, 5400, 5900 Å) do matter; at 5414 Å the empirical line is 2.3% deep. Result: **212 telluric-free lines**
(133 Fe I, 9 Fe II, 21 Ni I, 13 Cr I, 11 Ti II, 10 Ti I, 10 Ca I, 5 Si I), 202 of them in the CLV range; the
strength index X spans 4.7 dex. Still to do: depth tags from the forward model's Jacobian.

## Intensity synthesis check
`python/sema/synth.py` on the GiantLayers solar model, Fe I 6151.6 Å: 4 s per 2.5 Å window; limb darkening
Ic(0.2)/Ic(1) = 0.505; core I/Ic 0.42 (μ=1) → 0.57 (μ=0.2); flux F/Fc 0.44. The flux column of fort.10 reads 0
in intensity mode; the flux comes from fort.7 as usual.

## Step 4: forward model (2026-12-27)
- `scripts/forward/mkmodels.py` (+ `.sbatch`, GiantLayers env without `python -I`, since `-I` drops PYTHONPATH):
  replaces GiantLayers' radiative-equilibrium iteration with a prescribed T(τ_R) = T_base + ΔT (piecewise linear in
  log τ_R through node values), then `Atmosphere.resample` re-solves hydrostatics and transfer at that T. With
  ΔT = 0 it reproduces the converged solar model to 0.01% in Pg and Pe. Time: ~40 s per model plus ~20 s to load
  the tables, 8 GB.
- Jacobian set `scripts/forward/sun_jac.json`: the base model (GiantLayers plane-parallel Sun) plus +50 K at nodes
  log τ_R = −4, −3, −2.5, −2, −1.5, −1, −0.5, 0, +0.5 (`models/sun_jac/` on Tempest). Pg responds by ≤ 2%.
- Line lists (`python/sema/linelist.py`): per window, Gaia-ESO atoms in synspec text format (fixed 102-character
  records; the wrapper seeks 103 bytes from the end), Barklem ABO widths converted to log γ₆ at 10⁴ K (Fe I 6151.6:
  −7.70), lines within 3 Å, strong lines (log gf > −1) within 30 Å, H within 60 Å; molecules from gfMOLsun.20.
  212 lines → 183 windows (240 Å).
- Synthesis (`scripts/forward/synth_windows.py`, array job): I(μ)/Ic at the 14 IAG μ and F/Fc, vmicro 1.0 km/s;
  ~11 min per model; 10 models ≈ 2 core-hours.

## Step 5: base model vs observations (`scripts/forward/compare_obs.py`)
Per spectrum one Gaussian broadening (macroturbulence + instrument), per window a velocity shift and continuum scale.
- Best FWHM: 3.0 km/s at μ = 1 rising to 3.5–3.75 km/s at μ = 0.5–0.8; 4.0 km/s for the flux.
- **Equivalent widths match at disk centre and in flux:** median log(EW_obs/EW_mod) = 0.000 at every strength, no
  trend with excitation energy (< 0.002 dex/eV). Toward the limb, strong lines become stronger than the model:
  +0.017 dex for EW > 50 mÅ at μ = 0.2, weak lines −0.007.
- **Core depths:** observed cores 3–6% deeper than the model for strong lines even where EWs agree: a single
  Gaussian macroturbulence cannot reproduce convective line shapes. So the first inversion uses EWs only.

## Step 6: first inversion, EWs only (`scripts/forward/ew_inversion.py`)
Data: log(EW_obs/EW_mod) of 3029 line×spectrum pairs (14 μ + flux). Model: Jacobian d log EW / dT_node from the
+50 K models; one free offset per line (absorbs gf and blend errors, so only the change of a line's strength across
the disk and to the flux constrains T); second-difference smoothing. Errors from a bootstrap over lines.
- Fit residual rms 0.0266 → 0.0101 dex. A per-species offset instead of per-line leaves 0.025 dex (line-to-line gf
  and blend scatter dominates).
- **The shape of T(τ) is constrained, its level is not.** Relative to log τ_R = −0.5:
  −128 ± 29 K (log τ −4), −97 ± 19 (−3), −52 ± 12 (−2.5), +7 ± 13 (−2), +53 ± 18 (−1.5), +39 ± 12 (−1),
  +34 ± 17 (0). The mean level, +38 ± 84 K, is undetermined: a uniform shift changes every line's strength in
  nearly the same way at all μ, and the per-line offsets absorb it.
- So the EW centre-to-limb data ask for a steeper upper photosphere (cooler by ~100 K at log τ −3 to −4) than the
  GiantLayers radiative-equilibrium model. Caveats: 1D LTE; Fe I NLTE and 3D temperature fluctuations both make
  limb lines stronger and could mimic a cooler top; vmicro fixed at 1.0 km/s; one-sided +50 K derivatives.
- Figure: `figures/sun/sun_ew_inversion_v1.png`.

**Next:** (1) add the continuum limb darkening (normalized spectra lose it; it fixes the absolute level near τ ≈ 1);
(2) a better broadening model (radial–tangential macroturbulence or depth-dependent) so line depths and shapes can
be used, especially strong-line cores for the upper layers; (3) vmicro as a fitted parameter; (4) compare with
Holweger–Müller and VAL C; (5) iterate the linearization around the new T(τ).

## Step 7: continuum limb darkening (2026-12-27)
- Observed: Neckel & Labs (1994) limb darkening in the analytic form of Neckel (2005), valid 422.6–1100 nm, μ ≥ 0.12
  (`python/sema/obs/limbdark.py`; the coefficients sum to exactly 1 at μ = 1 for every λ, a check on the values).
  At 5000 Å: I/I₁ = 0.880, 0.682, 0.443 at μ = 0.8, 0.5, 0.2.
- Model: synspec continuum intensities Ic(μ) per window (fort.18).
- **Both 1D radiative-equilibrium models are too limb-dark.** Observed/model − 1 at μ = 0.8, 0.5, 0.3, 0.2:
  | band | GiantLayers base | MARCS p5750 g4.5 |
  |---|---|---|
  | 4700–5200 Å | +1.6, +5.3, +7.9, +8.3% | +1.6, +5.5, +8.8, +9.9% |
  | 5800–6400 Å | +1.3, +3.8, +5.2, +5.1% | +1.4, +4.2, +6.2, +6.6% |
  | 8400–8900 Å | +0.9, +2.2, +2.4, +1.8% | +1.0, +2.6, +3.2, +3.0% |
- Synthesis check: for MARCS, synspec's I(μ)/I(1) agrees with the Eddington–Barbier estimate B(T(τ_R=μ))/B(T(τ_R=1))
  to ≤ 0.01 in the red and ≤ 0.035 at μ = 0.2 in the blue (where τ_λ ≠ τ_R and scattering matter). So the mismatch
  is the models' temperature gradient near τ ≈ 1, not the synthesis.
- Inversion (`LD=0.005` in `ew_inversion.py`): 90 points (≈12 continuum wavelengths × μ = 0.95…0.2, σ = 0.005 dex)
  added to the 3029 EW points. LD residual rms 0.0094 → 0.0035 dex; the line residuals are unchanged (0.0103).
  ΔT relative to log τ_R = −0.5: −134 ± 30 (−4), −90 ± 21 (−3), −34 ± 15 (−2.5), +29 ± 11 (−2), +65 ± 14 (−1.5),
  +38 ± 11 (−1), 0 (−0.5), 0 ± 21 (0), **−103 ± 69 K (+0.5)**. Limb darkening mainly lowers the deepest node, a
  shallower gradient through τ ≈ 1. The upper-layer shape from the lines is unchanged.
- **The absolute level is still free** (mean ΔT +83 ± 69 K): limb darkening is a ratio. The level needs an absolute
  constraint: the absolute disk-centre continuum intensity (Neckel & Labs 1984) or the total flux (Teff = 5772 K).
- The step is linear around the base model with +50 K derivatives, while the LD mismatch asks for ~100 K changes:
  iterate (rebuild the models at the new T(τ) and resynthesize).

## Step 8: H-band lines with laboratory gf, a feasibility check (2026-12-27)
- Data: NSO/KPNO disk-centre atlas (`data/obs/sun/sun_nso_dc.npz`, see reduction.md). Disk centre only.
- Background atomic lines: the H-band slice of synspec's gfATO.19 (Fortran binary, 116-byte records: 10 float64 +
  7 int32 + record markers), 95,577 lines in 1.44–1.83 µm → `data/linelists/gfATO19_hband.txt` (text records).
- Target lines (`scripts/catalog/select_lines_ir.py` → `data/linelists/sun_lines_ir.csv`): NIST ASD lines with gf,
  1.45–1.82 µm (queries saved in `data/linelists/nist_ir/`). 940 lines with gf, but only 466 graded C or better,
  mostly Fe II (105, weak in the Sun), V I, C I, Mg I, K I, O I, Si I; **only 4 Fe I**. After matching to gfATO,
  isolation (no laboratory-level line within ±0.3 Å with strength index within 1 dex), atmospheric T > 0.95 and
  NSO depth 0.03–0.70: **22 lines** (Si I 9, C I 3, Mg I 3, Fe I 2, Ti I 2, Fe II, S I, K I 1 each). NIST and
  gfATO log gf agree to 0.007 ± 0.084 dex for these.
- Ruffoni et al. (2013, ApJ 779, 17; 28 H-band Fe I lines): their absolute gf scale comes from "effective lifetimes"
  fitted to these lines **in the same KPNO solar atlas** with a 1D Castelli model. Only the relative gf among lines
  of one upper level are purely laboratory (branching fractions). Usable here only with one free offset per upper
  level.
- Conclusion: with disk centre only, H-band lines enter only through absolute strengths, so they need accurate
  laboratory gf, and there are ~22 such lines (plus Ruffoni ratios). A weak constraint. The deep layers are better
  reached through the near-IR **continuum** limb darkening (e.g. Pierce, Slaughter & Weinberger 1977, 0.3–2.4 µm):
  at 1.6 µm (H⁻ opacity minimum) the continuum forms deepest.

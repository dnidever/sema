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

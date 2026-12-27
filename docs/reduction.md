# SEMA: reduction of the batch-1 ESO spectra (2026-12-27)

Code: `python/sema/obs/reduce.py`; driver `scripts/reduce/run_star.py` (one star, all instruments, plus a QA figure);
Slurm array `scripts/reduce/reduce.sbatch`; summary `scripts/reduce/summary.py`.
On Tempest: code in `/home/group/davidnidever/sema/code`, inputs `data/raw/eso`, outputs **`data/obs/<HIP>_<INST>.npz`**,
QA figures `data/obs/qa/<HIP>.png`, table `data/obs/summary.csv` (copy: `data/obs/reduction_summary.csv`).
29 stars, 80 star/instrument spectra (ε Ind has no usable UVES: all iodine-cell). Cost: 2.9 core-hours in total
(including test runs).

## Output format (npz)
| key | content |
|---|---|
| `wave` | air wavelength, stellar rest frame (Å) |
| `flux`, `err` | pseudo-continuum-normalized, telluric-corrected flux and 1σ |
| `mask` | bits: 1 bad pixel, 2 telluric T < 0.85 (masked), 4 telluric-corrected (T < 0.995), 8 clipped spike, 16 no continuum |
| `tell` | telluric transmission at each pixel (minimum over the co-added files) |
| `seg` | segment id: one per co-add group (ESPRESSO: 1; UVES: one per resolving power; CRIRES+: setting × order × detector) |
| `wq_w`, `wq_dv`, `wq_src` | wavelength QA: chunk velocities (0 = vs Arcturus template, 1 = vs telluric model, 2 = overlap of two settings) |
| `meta` | JSON: star, files with per-file RV, BERV, airmass, telluric fit, zero-point shifts, segments, skipped/rejected files |

Use pixels with `(mask & (1|2|8)) == 0`.

## Method
1. **Read.** ESPRESSO: merged `FLUX`, vacuum `WAVE`, barycentric, header BERV (astropy when missing).
   UVES: `FLUX_REDUCED`, air wavelengths, frame from `SPECSYS` (most TOPOCENT; the 2020-12 FLAMES-UVES batch is
   HELIOCEN and in nm; the unit is taken from the column). CRIRES+: per order/detector, vacuum nm, TOPOCENT.
   UVES files with the iodine cell in the beam (`INS OPTI1 NAME = IN`, planet-search programmes) are skipped.
2. **Tellurics.** ESO SkyCalc molecular transmission for Paranal (PWV 1 and 10 mm, airmass 1, R = 400k), split into
   dry and H₂O optical depths (`data/telluric/`). Per file, the dry scale, H₂O column and an effective resolving power
   are fitted by least squares in telluric pixels. Pixels with T < 0.85 are masked; the rest are divided by T.
   The fitted "R" is an effective width for the telluric model, **not** the instrumental resolution (it wanders
   0.5–1.6× the nominal value); use the header R for the LSF until the LSF is measured properly.
3. **Wavelength zero points (CRIRES+ only).** Each order/detector is shifted onto the telluric lines (absolute
   reference in the observer frame); a segment keeps its own shift only if it agrees with its setting's median
   within 1.5 km/s. The archive CRIRES+ scales are off by −11 to +5 km/s by setting; **K2148 is ≈ −9 km/s in every
   star**. After correction, overlapping settings agree to 0.24 km/s rms. ESPRESSO is *not* shifted: it shows a
   constant +0.12 km/s against the telluric model for every star, independent of BERV, i.e. the telluric model's own
   zero point (line pressure shifts), not an ESPRESSO error. UVES is not shifted (too few tellurics).
4. **Continuum.** 92nd percentile in 250 km/s bins (150 km/s for CRIRES+), running median. A pseudo-continuum: fine
   for K giants, poor for M giants (TiO bands) and the blue of cool stars; SEMA's fitting must refit the continuum.
5. **RV.** CCF against Arcturus (Hinkle+2000 optical atlas; astrogf near-IR atlas), per file; K-band files take the
   star's median. RVs are template-relative: for Arcturus, −4.98 km/s against the ESPRESSO DRS −5.22.
6. **Co-add.** Each file shifted by its own RV to the rest frame, inverse-variance co-add on a ln-λ grid. Clipping:
   only narrow (≤3-pixel) 5σ excursions, upward only when there are 2 files. Files in groups of ≥3 that deviate
   >5× the others are dropped, unless they bring >20% unique coverage. A final continuum is fitted on the co-add.

## Results (medians over stars)
| | ESPRESSO | UVES | CRIRES+ |
|---|---|---|---|
| spectra | 29 | 23 | 28 |
| S/N per pixel | 570 | 212 | 297 |
| masked telluric / corrected | 1.4% / 7% | 0.4% / 4% | 16% / 50% |
| clipped | <1.2% | <3.4% | <0.7% |
| wavelength QA vs Arcturus template (rms of 30–50 Å chunks) | 0.13 km/s | 0.16 km/s | 0.34 km/s |
| RV spread between files | 0.003 km/s | 0.45 km/s | 0.34 km/s (between settings) |

- RVs from ESPRESSO, UVES and CRIRES+ agree to a few tenths of a km/s for most stars. Larger differences are
  between epochs, and probably real: Procyon (binary, UVES 2002 −1.96 vs ESPRESSO −4.82), ε For (HIP 14086, binary),
  ψ Phe (M4 III, variable), γ Sge, HD 16160. The co-add is not affected (each file uses its own RV).
- Cool stars (ψ Phe, α Cet, β Ara) have larger template-QA scatter (0.3–0.35 km/s): Arcturus is a poor template there.
- Figures: `figures/reduction/summary_wq.png` (wavelength QA, all stars) and per-star examples (Arcturus HIP 69673,
  ψ Phe HIP 8837, α Tau HIP 21421).

## Known limitations / next steps
- LSF: measure per instrument/setting (telluric lines in CRIRES+, ESPRESSO from its own LSF products) instead of the
  header value.
- Continuum: keep a relative-flux product (ESPRESSO has `FLUX_CAL`) for M giants; refit continuum in SEMA's fits.
- The CRIRES+ zero points are per segment only (no dispersion term); residual ±0.3 km/s within a setting.
- Multi-epoch co-adds of variable cool giants (ψ Phe, α Cet) average over the variability.
- Not yet reduced: the solar atlases (IAG CLV and flux, PEPSI Sun), and the near-IR astrogf atlases already on hand.

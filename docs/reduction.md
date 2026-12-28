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

## PEPSI library (2026-12-27)
Code: `python/sema/obs/pepsi.py`, `scripts/reduce/reduce_pepsi.py` (+ `.sbatch`); star map
`data/catalogs/pepsi_library_files_map.csv` (GBS stars get their HIP/HD key, the 18 others `PEPSI_<name>`).
Input: the 48 `cont_v2` deep spectra (Strassmeier+2018; per-star co-adds of 2–6 exposures from several nights,
blue + red arms, continuum-normalized by PEPSI, 3823–9130 Å). Output `data/obs/<key>_PEPSI.npz`, same keys as the
ESO products plus `flux_pepsi` (PEPSI's own normalization). Summary: `data/obs/pepsi_summary.csv`.
Job time: 3 min on 1 core.

- **The library is in air wavelengths, already in the stellar rest frame.** Read as vacuum, every star gives
  RV = −83 km/s. The PEPSI Paper I solar files are vacuum, so the two products differ.
- Residual RVs against the Arcturus template are +0.1–0.2 km/s for FGK stars, the template zero point (ESPRESSO
  gives the same offset).
- Wavelength QA: 30 Å chunk rms is 0.11–0.22 km/s for FGK stars, as good as ESPRESSO. It is worse for hot or
  metal-poor stars, where the template matches poorly (32 Gem, α CMa, HD 140283, HD 84937, σ Boo). η Boo is
  0.9 km/s (−0.8 km/s residual RV; it is a spectroscopic binary).
- **HD 189333 is suspect:** residual RV −3.7 km/s, chunk rms 2.3 km/s, S/N 163. Check it before use.
- Tellurics: the velocity is fitted freely (±250 km/s) from the O₂ A and B bands. The two bands agree within
  ~1 km/s for most stars; up to 17 km/s where the co-add mixes nights (ζ Her, μ UMa, σ Boo, 16 Cyg B).
  1–3% of pixels are masked and 1–16% corrected. For HD 140283 the tellurics sit at +166 km/s, the reverse of its
  −170 km/s RV, as expected.
- S/N per pixel at 5500–6500 Å: Arcturus 3190, α Tau 2470, β Gem 1880, α Ari 1770, ε Eri 1740, η Boo 1640,
  τ Cet 1590, α Cet 1520, μ Her 1440.
- **PEPSI vs ESPRESSO** for the 11 stars with both (5000–6800 Å, PEPSI smoothed to R = 140k): rms difference
  0.4–1.7% per pixel, median offset ≤ 0.13%. α Cet is the exception at 5%: our ESPRESSO pseudo-continuum fails
  at the TiO band heads (95th-percentile flux 1.3–1.4 at 7050 and 7300 Å; median 2.2 at 7500–7600 Å), and PEPSI
  is fine there.
- Pseudo-continuum failures over all 128 products (a 50 Å chunk with 95th-percentile flux > 1.25 or < 0.6): 7.
  They are α Cet ESPRESSO (TiO), the 32 Gem PEPSI blue edge (Balmer lines of an A star), and single chunks in
  HIP108870 ESPRESSO 3800 Å and the UVES products of HIP16537, HIP17378, HIP56343 and HIP671. For M giants a
  percentile continuum is a known weak point; the SEMA forward model fits its own continuum anyway.

## NSO/KPNO solar disk-centre FTS atlas (2026-12-27)
- Download: `scripts/download/get_nso.py` → Tempest `data/raw/solar/nso_niratl` (ph08900–ph13575: Wallace, Hinkle &
  Livingston 1993, 7350–11230 Å) and `nso_photatl` (wn5500 and up: 1.1–1.8 µm); 330 files, 53 MB, 3 s between
  requests (the server blocks fast clients). Acknowledge in papers: "NSO/Kitt Peak FTS data used here were produced
  by NSF/NOAO."
- Reduction: `scripts/reduce/reduce_nso.py` → `data/obs/sun/sun_nso_dc.npz` (+ `nso_summary.json`), 1.01 M points,
  7351–18177 Å (air). Flux = NSO's telluric-separated solar component / our pseudo-continuum; mask bit 1 = bad
  (fills, atmospheric T < 0.5; 8%), bit 2 = atmospheric T < 0.99 (59%: informational; select on the `tell` array).
  Fraction with atmospheric T < 0.9: 7% at 0.74–0.9 µm, 22% at 0.9–1.35 µm, 5% at 1.5–1.7 µm (H band), 53% at
  1.45–1.5 µm.
- Noise per 0.02 cm⁻¹: S/N ≈ 1100 (0.74–0.9 µm), 2300 (0.98–1.1), 570 (1.15–1.3), 1100 (1.5–1.75 µm).
- Wavelengths: line minima NSO − IAG μ = 1: −0.21 km/s (MAD 0.16, 151 lines); vs the IAG flux atlas −0.21 to
  −0.27 km/s below 0.9 µm and +0.02 km/s at 0.9–1.06 µm. The CCF numbers in the summary file are unreliable.
- Disk centre only (μ = 1): no near-IR centre-to-limb data.

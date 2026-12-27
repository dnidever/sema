# SEMA (Semi-Empirical Model Atmospheres): design plan (2026-12-26)

## Goal
Use well-observed stars to infer how the true temperature structure T(τ) of cool giants (and dwarfs) differs from
1D LTE radiative-equilibrium models (MARCS, GiantLayers). Then explain that difference with physics that can go
back into the RE models. The analogue is Holweger & Müller (1974) for the Sun, but for giants, across Teff, log g
and [M/H].

This is the opposite of a Luminaire-style flux correction. The free parameters are a few depth-dependent quantities
shared by every line, not one correction per pixel. A fit therefore has to explain excitation trends, ionization
balance, molecular bands, line wings and the flux distribution all at once, and that is what makes it a physical
test.

Why now: the optical-gf work on BossBrain finds that below about 4800 K, MgH and TiO are too strong in the models,
low-excitation Fe I prefers a cooler model, and Fe II comes out 0.1–0.2 dex low. Synthesis code (synspec vs
Turbospectrum) and atmosphere code (ATLAS vs MARCS) are ruled out. That leaves the 1D LTE structure, mostly in
the upper photosphere.

## What is inferred
Per star:
- **ΔT(τ_R):** a cubic spline through K_T nodes in log τ_Ross, added to a reference model (GiantLayers baseline at
  the star's Teff/log g/[M/H]). Start with K_T = 1 (a shift), then 2 (a slope), and go up to 4–6 only if the data
  support it, as in SIR. Nodes at log τ = −4, −3, −2, −1, 0, (+0.5).
- **vmic(τ):** one or two nodes (a value and a gradient).
- **Abundances** of the elements that matter for the chosen lines, free per star.
- **Nuisance:** radial velocity, vmacro/vsini, and a low-order continuum per chunk.
- **Optional (stage 3):** an rms temperature spread σT(τ), one node, to test for inhomogeneity (see "1.5D" below).

After every change in T, pressure and density are recomputed from hydrostatic equilibrium; GiantLayers does this at
fixed T. Radiative equilibrium is not imposed: as in HM74 the structure is semi-empirical. Teff stays defined by
the measured bolometric flux and interferometric radius, and the emergent flux distribution is checked against
spectrophotometry rather than enforced.

## Handling the known degeneracies

### 1. gf circularity
- **Use only lines with good lab gf:**
  - Fe I: Oxford/Blackwell, O'Brian+91, Den Hartog+14, Belmonte+17.
  - Fe II: Meléndez & Barbuy 2009, Den Hartog+19.
  - Ti I/II, Cr I/II, Ni I, Mg I, Si I, Ca I: the Wisconsin group (Lawler, Wood, Den Hartog) and other lab
    measurements.
  - Target accuracy about 0.05 dex or better. Tag every line with its gf source and accuracy; gf enters as a
    Gaussian prior with that width.
- **Molecules:** use ab initio bands with good relative intensities (MgH, CN, CO, TiO ToTo, OH). Use them for T
  only after fixing the element's abundance from atomic lines: Mg from Mg I lab-gf lines, then MgH constrains T.
- **Fit several stars together.** gf is the same in every star, while each star has its own ΔT(τ). Allow
  per-line gf offsets only within the lab priors, and fit all benchmarks jointly. A gf error then has to look the
  same in every star; a structure error changes with Teff, log g and [M/H].
- **Keep the optical-gf calibration separate.** Its astrogf_opt gf values were fitted with MARCS and absorb MARCS
  structure errors, so this project must not use them. Conversely, the ΔT result says how much of that
  calibration's gf correction is really atmosphere.

### 2. NLTE
- **Prefer near-LTE diagnostics:** Fe II, high-excitation Fe I (χ ≳ 3.5 eV), molecules, and strong-line wings (Mg I
  b, Ca II IRT and H&K wings, Na D wings). The wings form deeper and depend mostly on T and damping, which ABO
  theory gives well.
- **Apply published NLTE corrections** rather than dropping species (Amarsi+16/+22 Fe, Mg, Ca, Na, Ti; Bergemann
  grids; Lind+12 Fe). Run with and without them; a ΔT that changes a lot between the two is not trustworthy.
- **Ordering of stars:** start with near-solar-metallicity stars (Sun, Arcturus at [Fe/H] −0.5, μ Leo, β Gem,
  ε Vir), where NLTE is smallest. Add metal-poor giants (HD 122563) only once the method works, since they are
  NLTE-dominated.
- **Link to the RE physics experiments.** NLTE in the line source functions also changes the atmosphere (that is
  the line-scattering variant). A ΔT shaped like the scattering variant points to NLTE line formation as the
  physics.

### 3. 3D
- **The target is an effective 1D structure** that fits real stars better, so this goes after the ⟨3D⟩ question
  directly.
- **Caveat:** because line strength is nonlinear in T, the best 1D fit is not exactly ⟨3D⟩ on τ surfaces. Cold
  pockets boost molecules and low-χ neutrals. Different diagnostics then want different effective profiles,
  roughly:
  - molecules: the coolest;
  - low-χ neutral lines: in between;
  - ions and wings: closest to the true mean.
- **Test for this:** fit ΔT separately from (i) ions and wings, (ii) high-χ neutrals, (iii) low-χ neutrals,
  (iv) molecules.
  - If all four agree, one 1D structure is adequate.
  - If they disagree in the order above, add σT(τ): each layer gets a Gaussian distribution of T with rms σT, and
    the spectrum is averaged over a few quadrature points (the "1.5D" model). This adds one or two parameters; σT
    is then a measured inhomogeneity to compare with 3D models (Stagger, CO5BOLD; Magic+13 ⟨3D⟩ grid).
- **Line asymmetries and shifts (C-shapes)** in the high-resolution atlases show granulation directly. They are a
  check, not something to fit.

### 4. Depth-dependent microturbulence
- vmic only affects saturated lines. T changes lines depending on excitation energy and ionization stage; vmic
  depends only on saturation. Weak and strong lines of the same species with lab gf, spread across excitation,
  separate the two.
- **At atlas resolution:** 1–2 vmic nodes, with line-core shapes as an extra lever.
- **At APOGEE/BOSS resolution:** a constant vmic only.
- **Prior:** the vmic(τ) trend from 3D models (velocity rms versus height).
- **Diagnostic:** report the T–vmic correlation from the posterior or Hessian for every star.

## Method
- **Forward model:** synspec (fixed build, IPFEXO=2). Inputs: GiantLayers baseline + ΔT spline → HSE (GiantLayers
  fixed-T mode) → chemistry, Ne, partial pressures → synspec.
  - To do: a GiantLayers entry point "rebuild hydrostatics and export a .mod for a given T(τ)". The pieces exist
    in `atmos/model.py` (`Atmosphere.hydrostatic` and the export).
- **Jacobians:** finite differences over the T nodes, the vmic nodes and the abundances. Each is a full synspec run
  over the chunk, and runs can be batched per chunk. Later, response functions from the transfer (as in SIR)
  would make this much cheaper, but finite differences are enough for the pilot.
- **Solver:** Levenberg–Marquardt with SVD truncation, adding nodes in cycles (1 → 2 → 4 → 6 T nodes). Add a
  smoothness penalty on ΔT(τ), with its weight set by cross-validation across chunks.
- **Infrastructure:** use a copy of the astrogf framework (chunking, masks, Gauss–Newton, per-star continuum and
  RV), with T and vmic nodes as new per-star parameters and lab-gf priors in place of calibration. Use its own
  directory, as with astrogf_opt; `~/turbo/astrogf` stays untouched.
- **Masks:** mask lines without lab gf and lines blended with them (at depth > 1% within ±2 FWHM), telluric
  regions, cores of the strongest lines (which form in the chromosphere: Ca II H&K cores, Hα core, Na D cores, Mg b
  cores), and the 5700–5800 Å splice in the solar atlas.

## Data
| star | Teff / log g / [Fe/H] (fundamental) | spectrum | status |
|---|---|---|---|
| Sun | 5772 / 4.44 / 0 | Kurucz 2005 flux atlas, plus solar centre-to-limb intensity spectra | flux atlas on Tempest (astrogf_opt/data); CLV atlas needs a download (your OK) |
| Arcturus | ~4286 / 1.66 / −0.52 | Hinkle+2000 visible atlas (and the IR atlas for H band) | on the Mac (`~/atlas/arcturus.txt.gz`) |
| Procyon | ~6550 / 4.0 / 0 | a high-res atlas (UVES-POP / PEPSI / Griffin) | needs a download |
| μ Leo, β Gem, ε Vir, ξ Hya, α Tau (cooler, ~3900 K) | Gaia benchmark stars (Heiter+15, Jofré+14) | GBS library spectra (R ~ 70k) | already used in `optical_gf/gbs*` (check that the library is on Tempest) |
| HD 122563 | 4600 / 1.6 / −2.6 | GBS | later (NLTE-dominated) |

The Sun's centre-to-limb variation measures T(τ) almost directly and is the anchor. Arcturus and α Tau / μ Leo
cover the giant regime where MgH and TiO fail.

## Stages
1. **Infrastructure and Sun (≈1 week):**
   - the fixed-T rebuild and export in GiantLayers;
   - the lab-gf line selection;
   - an inversion of the Sun from the flux atlas (and CLV if it can be obtained).
   - Pass test: recover something close to HM74 (HM74 is 40–100 K hotter than MARCS over log τ5000 −3 to −0.5),
     using diagnostics HM74 never used, and fit Fe I and Fe II together.
2. **Arcturus, then the GBS giants (≈1–2 weeks):** joint fit, node cycles, the diagnostic-split test (ions, high-χ,
   low-χ, molecules). Result: ΔT(τ) per star with errors, and how it trends with Teff, log g and [M/H].
3. **Interpretation:**
   - Project each star's ΔT onto the GiantLayers physics-variant shapes: line scattering (ε), mechanical heating,
     turbulent pressure, molecular opacity (runs/physexp on Tempest), plus ⟨3D⟩ minus 1D from Magic+13.
   - If one mechanism, with a physically reasonable parameter that changes smoothly with the labels, explains the
     ΔT, put it in the GiantLayers RE solver and recompute. The semi-empirical models then become the validation.
   - If not, keep the semi-empirical ΔT(labels) as the empirical model and say which diagnostics it is fitted to.
4. **Large samples (APOGEE / BOSS), a separate project:**
   - Add 2–3 ΔT coefficients (the leading SVD modes from stage 2) as extra inputs to an ApogeeBrain/BossBrain-style
     grid and emulator.
   - Fit them as low-order functions of (Teff, log g, [M/H]) over stars with external labels: APOKASC log g,
     IRFM/Gaia Teff, cluster [M/H].
   - Single low-resolution spectra cannot constrain the ΔT shape, but a population constrains how it changes with
     the labels.

## Compute (rough)
- One synspec run over a 20 Å chunk at atlas resolution takes seconds to tens of seconds.
- Per star: about 2,000 Å of selected chunks × (6 T + 2 vmic + ~10 abundances + 1) ≈ 20 parameters, times
  5–10 iterations, comes to about 10–50 core-hours.
- Benchmark set (8–10 stars): about 100–500 core-hours on Tempest. Ask before going above about 200.
- Stage 4 grid extension: similar to a BossBrain grid build, about 10³–10⁴ core-hours. This needs a separate
  approval.

## Deliverables
- Per-star semi-empirical .mod files (MARCS format), with ΔT(τ) and its covariance.
- A table of ΔT(τ) and σT(τ) against the labels, and its projection onto the physics variants.
- A short paper-style note. This could become a section of the GiantLayers paper or a separate letter
  ("semi-empirical structures of cool giants").

## Decisions for you
1. Downloads: the solar CLV atlas and a Procyon atlas (sizes and sources to be confirmed before downloading).
2. Whether to include the near-IR (APOGEE H band, Arcturus IR atlas). It adds CO, OH, CN and H⁻ opacity-minimum
   lines that form deep, and it would give the strongest leverage on the deep structure.
3. Where the code lives: a new module in `~/projects/giantlayers` (the fixed-T rebuild) plus an `astrogf_semi`
   copy on Tempest for the fitter.
4. Ordering relative to the optical-gf calibration: the semi-empirical results should feed back into it (with
   gf recalibrated on the semi-empirical structures), not the other way round.

## Prior work (web literature check, 2026-12-26; not a full ADS search)
- **Single-star semi-empirical structures exist:**
  - Sun: HM74, VAL, Fontenla.
  - Arcturus outer layers: Ayres & Linsky 1975 (chromosphere); Ryde+2002 (outer layers cooled beyond log τ ≈ −3.8
    to fit OH, H2O and CO 4.6 µm); Sheminova 2013/15 (T(τ) from Ca II H&K wings, with +200 K in the continuum layers
    when using relative fluxes; it notes absolute flux calibration is the limit).
  - Arcturus inhomogeneity: Tsuji 2009 ("hybrid" infrared spectrum); Ohnaka+2018 (thermally inhomogeneous outer
    atmosphere in CO).
- **Flux inversions:** Allende Prieto+1998 (MISS, solar flux, 40 lines); Allende Prieto+2001 (inversions of a few
  solar-type stars). LTE, plane-parallel, a handful of stars.
- **3D work** (Collet+2009 on HD 122563, Gallagher+2016/17 on molecular bands) shows that the upper-layer T
  differences drive the Fe I excitation trends and the molecules. The field went the 3D (NLTE) route rather than
  empirical 1D.
- **Differentiable atmospheres:** Kurucz-a1 (arXiv 2507.06357, 2025), a PINN emulator of 1D LTE atmospheres that
  proposes gradient-based survey fitting as future work. It emulates RE models; it does not infer T(τ) from data.
- **Not found:** a systematic multi-star inversion of T(τ) (and σT, vmic(τ)) with lab-gf/NLTE/molecule line
  selection and label-dependent trends, or a survey-scale (APOGEE/BOSS) population fit of T(τ) corrections.
  Survey "Teff corrections" (APOKASC/ASPCAP) are scalar offsets, not structure corrections.
- **Tension to keep in mind:** Ryde+2002 want a cooler outer Arcturus (log τ < −3.8) for OH, H2O and CO, while the
  optical MgH/TiO wants hotter layers lower down. This points to depth-dependent ΔT and/or inhomogeneity (σT), not a
  single shift.
- **To do:** an ADS full-text search (needs your ADS token or a session in the browser) for "semi-empirical" +
  giant, "inversion" + stellar flux (2001–2026), and citations of Allende Prieto+1998 and Sheminova.

## Related
- The physics experiments (runs/physexp on Tempest; status note `giantlayers_physexp_STATUS.md` in the shared
  side-session notes folder) give the physical basis shapes for stage 3.
- Prior art: Holweger & Müller 1974; Vernazza, Avrett & Loeser 1981 (VAL); Ruiz Cobo & del Toro Iniesta 1992
  (SIR); Allende Prieto et al. ~1998–2001 (MISS, flux inversions of the Sun and bright stars); Magic+13 (⟨3D⟩ grid).

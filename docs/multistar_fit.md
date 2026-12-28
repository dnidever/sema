# SEMA: joint T(τ) fit of 14 stars (2026-12-28)

**Status:** converged (iteration g2; last step ≤ 1.6σ in every star except 61 Cyg A, 2.2σ).
Adopted solution: lab-gf priors on the line offsets (`models/giants/cfg/fit_g14w_gfp_g2.json` on Tempest).
Figure: `figures/giants/sample14_gfprior_g2.png`.

## Sample
Sun and Arcturus (as in `docs/joint_fit.md`), plus six giants and six dwarfs from GBS v3 (Soubiran+2024), all with
interferometric Teff. Star table: `scripts/forward/giants.json`.

| star | Teff / log g / [Fe/H] | spectrum | line rms (dex) | Teff row: obs − model (K) |
|---|---|---|---|---|
| Sun | 5772 / 4.44 / 0.00 | Kurucz flux + LD | 0.023 | +46 (σ 20) |
| Arcturus | 4286 / 1.66 / −0.52 | ESPRESSO | 0.015 | −43 (σ 30) |
| 7 Psc | 4227 / 1.66 / −0.66 | ESPRESSO | 0.014 | −41 (σ 77) |
| α Tau | 3921 / 1.17 / −0.20 | ESPRESSO | 0.039 | +55 (σ 80) |
| μ Leo | 4519 / 2.43 / +0.27 | ESPRESSO | 0.030 | −5 (σ 23) |
| Pollux | 4810 / 2.55 / +0.02 | ESPRESSO | 0.016 | −13 (σ 20) |
| ε Vir | 4950 / 2.72 / +0.06 | ESPRESSO | 0.016 | −20 (σ 20) |
| ξ Hya | 5034 / 2.78 / −0.09 | ESPRESSO | 0.015 | 0 (σ 34) |
| 61 Cyg B | 4174 / 4.68 / −0.21 | PEPSI | 0.074 | −100 (σ 47) |
| 61 Cyg A | 4398 / 4.63 / −0.13 | PEPSI | 0.047 | −61 (σ 34) |
| ε Ind | 4676 / 4.59 / −0.13 | ESPRESSO | 0.027 | −107 (σ 35) |
| ε Eri | 5062 / 4.60 / −0.08 | ESPRESSO | 0.018 | −15 (σ 29) |
| τ Cet | 5397 / 4.50 / −0.51 | PEPSI | 0.021 | +24 (σ 20) |
| 18 Sco | 5824 / 4.42 / +0.03 | PEPSI | 0.027 | +23 (σ 30) |

## Method (changes from the Sun + Arcturus fit)
- Base models: GiantLayers RE models at each star's GBS parameters (giants spherical, dwarfs plane-parallel; MARCS
  solar mixture scaled by [Fe/H] and [α/Fe]); Jacobian = +50 K at each of the 9 nodes; one extra synthesis at
  vmicro + 0.3 km/s. Flux-only ±2.5 Å windows below 7900 Å, CONT=pix comparison (`scripts/forward/giants/`).
- **gf treatment (user's decision):** each line's shared offset has a Gaussian prior 0 ± its lab gf error
  (Gaia-ESO `e_loggf`, floor 0.02 dex; 0.05 dex where none is quoted), and every star, the Sun included, has its
  own per-species abundance offsets (`fit_joint.py` config `"gf_prior"`).
- Line σ per star = its residual rms (table). Teff rows at max(σ_GBS, 20 K). Smoothing λ = 3e-3.
- Iterations: it0 (base) → it1 (giants) → g2 (all stars, from the gf-prior fit). Driver `giants/iter.sh`.

## gf: three treatments compared (same data, iteration 1)
| treatment | what it means | result |
|---|---|---|
| free line offsets | gf recalibrated on the stars | line rms 0.015–0.03 (0.06–0.07 for 61 Cyg) |
| **lab-gf prior** (adopted) | offsets held to the lab errors | offsets are 0.77σ rms of the lab errors, none beyond 3σ; T(τ) within 25 K of the free fit |
| lab gf only, no offsets | lab gf as published | line rms doubles (~0.04); every star gets a steeper gradient (−50 to −150 K at log τ −3); Teff misses grow |

So the lab gf values are consistent with the data at their quoted accuracy; the ~0.035 dex per-line scatter that
the offsets remove is the lab error, and leaving it in aliases into T(τ).

## Result: T(τ) − GiantLayers (K, ±1σ bootstrap over lines)
| star | log τ −3 | −2.5 | −2 | −1.5 | −1 | −0.5 | 0 |
|---|---|---|---|---|---|---|---|
| Sun | −125±37 | −164±23 | −85±13 | +23±9 | +9±12 | −27±15 | +26±17 |
| Arcturus | −3±60 | +38±36 | +51±19 | +51±15 | +67±19 | +88±23 | +28±28 |
| 7 Psc | +77±73 | +89±47 | +100±25 | +105±13 | +91±18 | +46±29 | −24±43 |
| α Tau | −92±74 | −35±50 | +6±30 | +22±20 | +5±24 | −38±36 | −99±51 |
| μ Leo | −34±80 | +7±61 | +38±43 | +50±28 | +40±15 | +13±13 | −22±29 |
| Pollux | −24±43 | 0±32 | +14±23 | +22±16 | +28±11 | +24±9 | +3±14 |
| ε Vir | +72±52 | +66±40 | +55±29 | +40±21 | +25±14 | +13±9 | +5±14 |
| ξ Hya | −162±41 | −147±30 | −140±22 | −131±17 | −101±15 | −30±15 | +79±19 |
| 61 Cyg B | −216±101 | −134±76 | −55±52 | +17±32 | +77±23 | +119±33 | +141±50 |
| 61 Cyg A | −131±65 | −52±47 | +18±31 | +70±18 | +93±14 | +82±20 | +42±30 |
| ε Ind | −165±86 | −115±66 | −63±47 | −7±30 | +51±16 | +109±18 | +162±35 |
| ε Eri | −109±51 | −50±41 | +1±34 | +33±29 | +40±25 | +25±23 | +3±24 |
| τ Cet | −121±38 | −111±28 | −99±20 | −82±15 | −61±13 | −33±12 | +4±13 |
| 18 Sco | −57±73 | −37±56 | −24±40 | −22±27 | −30±17 | −35±20 | −25±31 |

The deepest node (log τ +0.5) is not shown: it absorbs model systematics (see `docs/joint_fit.md`).

## Reading
- **Mid-photosphere (log τ −1):** cooler stars want a warmer layer than the RE model, giants and dwarfs alike:
  about 0 to −60 K near 5400–5800 K, +25 to +50 K near 4500–5000 K and +70 to +95 K near 4200–4400 K
  (Arcturus, 7 Psc, 61 Cyg A/B). The exceptions are α Tau (3921 K, +5 ± 24) and ξ Hya (−101 ± 15; caveat 1). Apart from
  those it looks like a Teff trend, not a gravity trend.
- **Gradient (log τ −2 vs −0.5):** the giants are flat or slightly shallower than the model (−40 to +55 K; ξ Hya −110 ± 23); the cool
  dwarfs are much steeper (ε Ind −172 ± 47, 61 Cyg B −174 ± 52 K: cooler upper layers, warmer near τ = 1).
  So gravity matters for the gradient, but only in the dwarfs that fit worst (next point).
- **Upper layers (log τ < −2.5):** errors of 40–100 K; most stars lean cooler than the model, as in the Sun.
- 18 Sco (solar twin, flux only) sits within ~35 K of its model at every depth, unlike the Sun's flux+LD
  solution. The Sun's strong upper-layer dip comes from its limb-darkening rows and centre-to-limb information that
  18 Sco does not have.

## Caveats (in order of importance)
1. **The line list is solar.** 154 of the ~200 lines are stronger than 80 mÅ in the giants (only 7 below 40 mÅ).
   Saturated lines respond mostly to microturbulence and damping, so T(τ) and vmicro trade off. The clearest case is
   ε Vir vs ξ Hya, near-twins that differ by ~200 K at log τ −2: line by line their observed EW ratio differs from the
   model ratio by a nearly constant 0.04 dex (no trend with excitation or strength), and the last fit still moves their vmicro in opposite directions (+0.29 vs −0.09 km/s). **A weak-line (and high-excitation) list for giants is the main next step.**
2. **Cool dwarfs (ε Ind, 61 Cyg A/B) do not fit well:** line rms 0.03–0.07 dex and Teff missed by 60–107 K
   (2–3σ). Likely damping (van der Waals) and MgH/TiO blends in lines chosen on the Sun. Their steep gradients
   should not be trusted yet.
3. **Teff tension:** with the gf values shared, the Sun's model ends 46 K below its Teff and Arcturus's 43 K above
   (2.3σ and 1.4σ). The lines and the interferometric Teff values disagree at the 1% level for these two.
4. α Tau has twice the line rms of the other giants (molecular blends at 3900 K).
5. Instruments are mixed (ESPRESSO, PEPSI, the Kurucz solar atlas); not yet cross-checked on a common star.

## Next steps
1. Giant line list: weak (< 50 mÅ in a 4500 K giant) and high-excitation Fe I/Fe II and other lab-gf lines, chosen on
   Arcturus/μ Leo, plus van der Waals checks for the dwarfs.
2. Instrument cross-check: ε Vir, Pollux, Arcturus and ε Eri have both ESPRESSO and PEPSI.
3. More cool giants (γ Sge, α Cet, β Ara) once the molecules are in the line list; α Cen A/B for the dwarfs.

## Compute
About 77 core-hours on Tempest (2026-12-28, 09:00 onward): base models and Jacobians for 12 stars (~2 core-hours a
star per Jacobian), three iterations, the Sun's 14-angle syntheses (~0.5 core-hour each), fits (< 1 min each).

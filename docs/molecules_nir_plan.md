# SEMA: molecular bands and the near-IR (plan, 2026-12-28)

## Why
The project started from molecules: in the optical-gf/BossBrain work, MgH and TiO are too strong in 1D LTE models
below about 4800 K. So far the fit uses only 212 atomic lines (4758–8847 Å, lab gf). In the giants most of those lines are
saturated, so T(τ) trades off against vmicro (the ε Vir/ξ Hya case). Molecular lines fix this:
- **The ab initio gf values are precise relative to each other** within a band system. A whole system can be off by
  one overall scale, but not line by line. So one strength scale per band system, shared by all stars, with a
  prior (the different line lists agree to roughly 0.05–0.1 dex).
- **Within one band the lower-level energies span 0 to over 1 eV** (rotational ladder). The run of line strength with
  E_low is an excitation temperature at the formation depth that the abundance doesn't affect.
- **They form high and are very sensitive to T**, exactly where the errors are biggest now (log τ < −2).
- Different molecules (CO, OH, CN, TiO, MgH) respond differently to T and pressure, and they also constrain C, N, O.

## Line lists on hand
| list | content | where |
|---|---|---|
| gfMOLsun.20 / gfMOLgiantfix.20 (synple, text) | CN, CO, OH, C2, CH, MgH, SiH, CaH, FeH, CrH, VO, SiO, AlO, CaO, MgO, NH, H2 | Tempest `synspec/linelists_src` |
| gfTiO.20.11 (synple binary; ExoMol ToTo, McKemmish+2019) | TiO, 8.3 M lines | Tempest `synspec/linelists_src` (copied 2026-12-28); read by `sema.linelist.binary_molecular_lines` |
| H2O-8.20.11 (synple binary; ExoMol) | H2O, 9.8 M lines, 72-byte records | Mac `~/projects/synple/linelists_data` only; needed for ψ Phe in the near-IR |
| exomol_mgh, kurucz_mgh | MgH alternatives (from the BossBrain MgH work) | Tempest `synspec/linelists_src` |

**Bug found 2026-12-28.** The window line lists had **no TiO** (TiO isn't in gfMOLsun.20). Fixed with env `TIO=` in
`synth_windows.py`, which adds a `_tio` line-list directory. Every synthesis from iteration g3 on uses it. TiO is
negligible above ~4300 K, but not for α Tau or the M giants.

## Near-IR spectra
CRIRES+ (0.95–2.49 µm, Y/J/H/K) is reduced for 15 of the 18 stars. The other three: α Tau (SpArc FTS H and K),
61 Cyg A/B (IGRINS and SpArc), and the Sun (NSO disk centre). Arcturus also has the Hinkle IR atlas.

## Diagnostics
| region | features | stars |
|---|---|---|
| optical 5100–5200 Å | MgH A–X, C2 Swan | dwarfs, K giants |
| optical TiO bandheads (5167, 5448, 5847, 6159, 6651, 7054, 7589 Å) | TiO α, γ′, γ | α Tau, M giants, 61 Cyg B |
| 7400–7900 Å; 7900–8100 Å (PEPSI) | VO; CN red | M giants; K giants |
| H band 1.5–1.8 µm | OH Δv=2, CO Δv=3, CN, atoms (Fe I, Si I, Mg I, Ti I), H⁻ opacity minimum | all |
| K band 2.29–2.45 µm | CO Δv=2 bandheads | giants (forms very high) |

## Fit changes needed
1. **Window sets beyond the solar line list.** One window file per region, with the molecular lines that are
   isolated or dominate. Synthesis needs WMAX/WMIN per instrument and near-IR line lists (the gfATO.19 H-band slice
   is already made, `data/linelists/gfATO19_hband.txt`).
2. **Compare in pixel space** (not EW): residuals on the pixels of each band window, plus a continuum level per
   window.
3. **Parameters:** one shared log-strength scale per band system (TiO, MgH, CN, CO Δv=2, CO Δv=3, OH), with priors;
   per-star C, N, O (and 12C/13C from 13CO), with Mg and Ti tied to their atomic species offsets. vmicro stays per
   star.
4. **Vacuum/air:** already handled. The reduced `data/obs/*_CRIRES.npz` are in air, stellar rest frame (reduction.md).
5. **Cost:** the near-IR windows are longer and the line lists denser. Estimate one star first.

## Order of work
1. M giants with TiO as blends in the atomic fit (running).
2. Optical molecular windows (MgH, TiO, CN) on the existing optical spectra: no new data needed.
3. H band (OH, CO, CN, atoms) from CRIRES+, then the K-band CO.
4. H2O for ψ Phe.

## Progress log
**2026-12-29, g4 (atomic, 18 stars, TiO in the M-giant syntheses).** Converged: the mean ΔT step is ≤ 8 K for every
star except β Ara (+15 ± 9 K). Line rms after the fit is 0.013–0.06 dex (61 Cyg B worst). The gf offsets have z rms 0.74,
with 5 of 212 lines at |z| > 2. Teff-row residuals (data − model): Sun +40, Arcturus −33, 7 Psc −69, α Tau +59,
61 Cyg B −75, 61 Cyg A −61, ε Ind −136, α Cet +82; the rest are within ±30 K. ψ Phe is frozen at sig 0.2.

**Optical molecular features (v1).** There are 180 features from synthesis-based purity selection (`scripts/forward/mol/`):
TiO 151, MgH 21, CN 7 (C2 1, dropped). Each star uses a feature only if the feature is clean in its nearest
reference star. The joint fit (`g18m_g4`) adds one band scale per molecule (prior 0.3 dex) and per-line priors of
0.03 dex. TiO is tied to the star's Ti I offset; MgH and CN are free per star.

**First molecular joint fit (g18m_g4, jobs 1804213/1804214).** It uses 127 TiO, 21 MgH and 7 CN features.
- **Band scales.** TiO comes out −0.001 ± 0.013 dex: the ExoMol TiO strength agrees with the stars' Ti I to 1%. The
  caveat is that this assumes the model O abundance is right. MgH and CN come out exactly 0 ± 0. They are not
  identifiable while every star has a free MgH/CN offset. To measure them, MgH needs a tie to Mg I (Mg I is not in
  the atomic list yet), and CN needs C and N from elsewhere (C2/CH, or [N/Fe] from the near-IR).
- **T(τ) changes.** α Tau goes −80 K at log τ −2…−1 and +140 K at −4. The K dwarfs (61 Cyg A/B, ε Ind) get hotter
  tops (+50…+130 K at log τ −4). α Cet and ψ Phe get cooler deep layers. Teff-row residuals get worse for the M
  giants (α Tau +56 → +134, α Cet +82 → +113, and ψ Phe +136 when unfrozen), so TiO and the Teff rows pull
  apart.
- **Next.** Iteration m1 (`mol/iter_mol.sh g18m_g4 m1 g18m_m1`) tests whether the steps hold once they are
  synthesized, rather than linearized.

**Iteration m1 (synthesized; jobs 1804218–1804227, fit g18m_m1 = 1804692; about 50 core-h).** The linear step from
g18m_g4 holds: the next steps are small (mean |ΔT| ≤ 31 K; ψ Phe frozen). TiO band scale +0.011 ± 0.012 dex.
With the molecular T(τ), the M giants' emergent Teff comes out below the interferometric Teff: α Tau by +100 K
(1.3σ of its 80 K error) and α Cet by +112 K (0.7σ). The dwarfs and the K giants are unchanged within ±40 K.
**Tie test (g18m_m1_free, TiO free per star).** It changes little (α Tau +85, α Cet +100). The cooler mid-layers come
from the feature-to-feature TiO pattern, not from the Ti I tie.
**Mg I tie (g18mg_m1).** Five Mg I lines (5528, 5711, 6318.7/6319.2/6319.5; GES gfflag U, prior 0.10 dex;
`scripts/forward/mg/`) are synthesized for every model, and MgH is tied to Mg I so that the MgH band scale is measured.
Result (fit 1804250; 8.7 core-h for the Mg syntheses): **MgH band scale −0.152 ± 0.027 dex** (bootstrap). The MgH
lines in gfMOLsun.20 are about 30% too strong compared with Mg I. Add about 0.045 dex of systematic error from the
Mg I gf values (5 GES "U" lines at 0.10 each), and Mg I NLTE is a further caveat. The five Mg I lines agree among
themselves (line offsets rms 0.028 dex, mean z 0.03). TiO stays at +0.013 ± 0.014. T(τ) steps and Teff residuals are
as in g18m_m1. CN stays unidentifiable (needs C and N).

**H band (CRIRES+, 12 stars: Arcturus, 7 Psc, μ Leo, Pollux, ε Vir, ξ Hya, ε Ind, ε Eri, γ Sge, α Cet, ψ Phe, β Ara).**
- Selection syntheses for 14600–17800 Å in 10 Å chunks, variants all/atoms/OH/CO/CN, reference stars ψ Phe, α Cet,
  Arcturus, ε Ind and ε Eri (m1 models; `select_synth.py` REGSET=h, atoms from gfATO.19; about 30 core-h).
- `select_lines.py` BAND=h found 970 clean features: CO 331, OH 315, CN 324. OH is clean only in ψ Phe at
  purity ≥ 0.75. CN is clean mostly in α Cet.
- `nir/thin_h.py` keeps the strongest 90 per molecule, at least 6 Å apart (`molh_lines_v1t.csv`, 270 features).
  Elow ranges: CO 0.09–2.4 eV, OH 0.04–1.6, CN 0.5–3.6. Each feature's ok flags are mapped onto the optical
  reference names used by the fit: α Tau ← α Cet, 61 Cyg B ← ε Ind, Sun ← ε Eri.
- Pipeline (`nir/setup_h.py`, `h_post.sbatch`, `merge_cmpw.py`): H windows are synthesized for every Jacobian/current
  model and merged into `<tag>_amgh.npz`. The CRIRES comparison (pixel continuum) is run on the current model's H
  windows, and its rows are appended to the optical comparison. CO and OH are free per star (their band scales are
  not identifiable without C and O); CN is shared with the optical CN.
- No H2O in the line lists yet. ψ Phe's H band will be poorly modelled (it stays frozen).

**First H-band joint fit (g18mgh_m1 = job 1805066; H syntheses 144 tasks, 129 core-h).** It uses 240 H features (CN 79,
CO 84, OH 77) in 12 stars. MgH −0.162 ± 0.028 and TiO +0.006 ± 0.015 are unchanged.
- **Raw residuals at m1** (log EW_obs/EW_mod against Elow, per molecule): CO and OH slopes are mostly −0.01 to −0.13
  dex/eV. β Ara has OH −0.31 dex/eV and CO −0.28 dex (mixing in a 5.9 Msun star?). ψ Phe has CO +0.39 and CN +0.84
  (no H2O in the lists; ψ Phe stays frozen).
- **T(τ) steps are far outside the linear range.** The K giants' tops warm by +250…+420 K at log τ −4 (μ Leo, Pollux,
  ε Vir, ξ Hya), and Arcturus gets +254 K at log τ +0.5 (its Teff residual goes −35 → −108 K). The molecular line
  offsets have rms 0.05–0.065 dex, above the 0.03 prior.
- **Variants.** Molecular line prior 0.06 changes nothing. Down-weighting the H rows (sig_nir 0.04, new
  `fit_joint.py` option) halves the steps (ε Vir top +158 K, Pollux +127, ξ Hya +132, μ Leo still +290). The
  hotter-top signal in the K giants survives the weighting.
- **Next.** One synthesized iteration with the H band (models + optical + Mg + H windows, about 170–200 core-h)
  would tell whether the hot-top step is real or a linearization artifact. Not started (needs OK). Check which
  features drive it (low-Elow CO/OH cores forming at log τ < −3?).

**Fixed band scales, looser top (2026-12-29, user's call: the molecular lists are good, leave them alone).**
- `fit_joint.py` has a new option `lam_w`: per-row weights on the second-difference smoothing (row m centred on node
  m+1). There was never a hard cap on ΔT; the smoothing (lam 3e-3, all rows) was what held the top back.
- `g18mgh_m1_nb`: band scales fixed at 0 (band_sig 1e-4), H at full weight. T(τ) is the same as g18mgh_m1 to ~1 K
  (MgH and TiO only touch the M giants, whose tops barely move).
- `g18mgh_m1_nbw`: as nb, plus lam_w = [0.1, 0.1, 0.3, 1, 1, 1, 1]. Tops go further: μ Leo +358, ε Vir +446,
  Pollux +273, ξ Hya +262, α Tau +170, ε Ind +221, Sun +221 (±65) at log τ −4. Fits: job 1805702, 0.26 core-h.
- Synthesized iteration m2 from nbw (`nir/iter_h.sh`, new; Jacobian reused, only the 18 new models synthesized:
  atomic, molecular, Mg I and H windows), jobs 1805712–1805724, config `g18mgh_m2_nbw`.

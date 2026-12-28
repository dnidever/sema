# SEMA: high-resolution spectra and benchmark stars (inventory and download plan, 2026-12-26)

**Goal:** the best available very-high-resolution, high-S/N spectra (optical and near-IR) of stars whose Teff and
log g are known independently of spectroscopy: interferometric angular diameter + bolometric flux, and parallax +
mass (or asteroseismology). Stage 1 of the design plan needs about 10 stars; later stages want a few hundred.

## 1. Already on hand (no download needed)

| star | spectrum | R | range | where | notes |
|---|---|---|---|---|---|
| Sun (flux) | Kurucz 2005 re-reduced KPNO flux atlas | ~400k | 300–1000 nm | Tempest `boss2/astrogf_opt/data/sun_kurucz2005` | telluric-corrected; flag 5700–5800 Å splice |
| Sun (flux) | NSO 1984 flux atlas | ~400k | 300–1250 nm | `astrogf_opt/data/sun_nso1984` | tellurics still in; cross-check only |
| Sun (disk centre) | NSO/KPNO FTS atlases (ph* 7350–11230 Å, wn* 1.1–1.8 µm) | ~500k | 0.735–1.82 µm | **downloaded 2026-12-27**: Tempest `sema/data/raw/solar/nso_*`, reduced `data/obs/sun/sun_nso_dc.npz` | telluric-separated by NSO |
| Arcturus | Hinkle+2000 visible atlas | ~150k | 372.7–930 nm | Mac `~/atlas/arcturus.txt.gz`; `astrogf_opt/data/arcturus_hinkle2000` | wavelength scale checked against lab Fe I |
| Arcturus | Hinkle+1995 IR atlas | ~100k | 0.9–5.3 µm | near-IR astrogf (`astrogf.download arcturus`) | needs per-block velocity corrections (`atlasvel.py`) |
| Aldebaran, ε Eri | Kitt Peak Mayall FTS (SpArc), reduced with `fts_reduce.py` | ~50–100k | mostly H band | `~/sparc_fts`; near-IR `obs/` | co-added, telluric-corrected |
| μ Leo | SpArc FTS | | H band | near-IR `obs/muleo.npz` | |
| Dubhe | SpArc #1317 | 20–24k | Y/J | | |
| 10 Leo | CRIRES-POP (Nicholls+2017) | ~100k | 1–5 µm | `~/crirespop_10leo` | wavelength scale wanders ±50 mÅ; corrected copy `obs_v3` |
| 97 GBS giants + 5 dwarfs | Gaia benchmark spectral library (HARPS, FEROS, NARVAL, HERMES, ESPaDOnS, FIES, ELODIE) | **degraded to 42k**, normalized | ~480–680 nm | `astrogf_opt/data/gbs2025`, `gbs2025_dwarfs` (`urls_ok.tsv`) | SEMA wants the native-resolution versions (§2) |

The near-IR files belong to the JWST astrogf thread (`~/turbo/astrogf`). Read or copy them only; never write there.
Its hand-over notes (`.../astrogf/diag/HANDOVER_for_optical_gf.md`) and `DATA.md` list sources, download code and
reduction quirks.

## 2. Archives to add

| archive | what it gives | R | range | why for SEMA |
|---|---|---|---|---|
| **PEPSI deep spectra II** (Strassmeier+2018, [pepsi.aip.de](https://pepsi.aip.de/?p=1524)) | 48 bright benchmark and MK-standard stars, 2 spectra each, plus a PEPSI solar atlas | ~220k | 383–912 nm | the best optical data for the northern Gaia benchmark stars (23 of 34 v1/v2 GBS) |
| **ESPRESSO Gaia benchmark spectra** (public) | 30 of 34 GBS | ~140k | 380–788 nm | covers the southern GBS that PEPSI misses |
| **GBS spectral library, native resolution** (Blanco-Cuaresma+2014; GBS v3 library, Casamiquela+2025) | HARPS/UVES/NARVAL/ESPaDOnS spectra of the GBS v3 stars | 65–115k | optical | the same stars as our R42k copies, without the degradation |
| **SpArc / Kitt Peak Mayall FTS archive** ([sparc.sca.iu.edu](https://sparc.sca.iu.edu)) | thousands of FTS scans of bright stars, 1970s–90s | up to ~300k | 0.4–5 µm (mostly IR) | very high-R near-IR for bright giants; `fts_reduce.py` already handles it |
| **IAG solar atlases** (Reiners+2016 flux; [Ellwarth+2023](https://arxiv.org/pdf/2303.08205) centre-to-limb, A&A 673 A19) | Sun: flux, and 14 disk positions (μ = 1 → limb), 165 spectra | ~700k (CLV) | optical–NIR | **the CLV anchor**: T(τ) of the Sun almost directly |
| **CRIRES-POP** ([Lebzelter+2012](https://arxiv.org/pdf/1202.4376)) | ~25 stars across the HRD (Procyon, 10 Leo, giants, a carbon star) | ~100k | 1–5 µm | near-IR molecules (CO, OH, CN) at very high R |
| **IGRINS spectral library** (Park+2018, VizieR J/ApJS/238/29) | 84 MK standards, flux-calibrated and telluric-corrected | 45k | H + K | wide Teff/log g coverage in H and K; plus the IGRINS archive for more stars |
| **UVES-POP** (Bagnulo+2003) | ~400 bright stars | ~80k | 300–1000 nm | broad optical coverage, many benchmarks |
| **ESO archive phase 3** (HARPS, UVES, FEROS, CRIRES+) | reduced 1D spectra of almost any bright southern star | 48–115k (optical), 100k (CRIRES+) | | fill-in for specific stars; CRIRES+ for the near-IR |
| **PolarBase** (ESPaDOnS, NARVAL), **ELODIE/SOPHIE**, **HERMES/Mercator**, **Keck KOA (HIRES)** | archive spectra of northern stars | 42–115k | optical | fill-in |
| **APOGEE DR17/DR19** | high-S/N spectra of interferometric and asteroseismic giants | 22.5k | H band | stage 4 (population); already at Utah/SAS |

## 3. Benchmark stars (independent Teff and log g)

| set | N | Teff / log g from | notes |
|---|---|---|---|
| **Gaia FGK benchmark stars v3** ([Soubiran+2024](https://ui.adsabs.harvard.edu/abs/2024A%26A...682A.145S), VizieR J/A+A/682/A145) | 192 | angular diameter + bolometric flux; parallax + mass | the core list; most uncertainties < 2%. Abundances in Casamiquela+2025 (arXiv 2504.19648) |
| Sun | 1 | — | flux + CLV |
| Interferometric metal-poor giants (Karovicova+2018/2020/2022) | ~10 | interferometry | tests SEMA at low [Fe/H] (NLTE-heavy; later) |
| Asteroseismic bright giants (Kepler/K2/TESS) | tens | seismic log g | log g to ±0.01–0.02 dex |
| Cool M giants (α Tau, μ Leo, β And, α Cet, γ Cru, …) | ~10 | interferometry | where TiO and MgH fail most; check which are in GBS v3 |

**Priority:** stars in GBS v3 with a PEPSI or ESPRESSO spectrum (optical, R > 140k) **and** an FTS/CRIRES/IGRINS
spectrum (near-IR). The first job is to cross-match GBS v3 against each archive's target list (metadata only, no
spectra downloads) and produce a star × archive table.

## 4. Proposed first steps (downloads need your OK; sizes to be confirmed)
1. **Metadata only:** GBS v3 table (VizieR), PEPSI library list, ESPRESSO-GBS list, CRIRES-POP and IGRINS target
   lists, SpArc object search. Output: `data/benchmarks.csv` with a star × archive matrix (which spectra exist, R,
   range).
2. **Batch 1 (stage 1 stars):**
   - IAG solar CLV atlas (CDS/solar-lib);
   - PEPSI spectra of Arcturus, Procyon, μ Leo, β Gem, ε Vir, ξ Hya (if present), α Tau and the PEPSI Sun;
   - ESPRESSO GBS spectra for the southern stars;
   - CRIRES-POP Procyon and its giants.
3. **Reduction:** reuse the astrogf pieces (`obs.py`, `fts_reduce.py`, wavelength checks against lab lines block by
   block, telluric masks) in a SEMA copy. One `data/obs/STAR_INSTRUMENT.npz` per spectrum, holding air rest-frame
   wavelength, normalized flux, sigma, mask, telluric transmission, R and provenance.
4. **Storage:** Tempest `/home/group/davidnidever/sema/data/` (fast group disk), raw downloads in their own
   directories (untrusted data: read with `python -I`).

## 5. Cross-match results (2026-12-26)
`data/benchmarks.csv` (from `scripts/catalog/*.py`; inputs in `data/catalogs/`): one row per GBS v3 star (201 rows:
192 with fundamental Teff/log g plus the extra stars of the VizieR table) with the spectra each archive holds.

| archive | GBS v3 stars covered |
|---|---|
| PEPSI library (R 220k) | 30 |
| ESO ESPRESSO (R 140–190k) | 45 |
| ESO HARPS / UVES | 86 / 84 |
| ESO CRIRES / CRIRES+ (R up to 86k in the metadata) | 113 (most have exactly 6 spectra: looks like one CRIRES+ programme covering the GBS; to check) |
| ESO NIRPS | 13 |
| IGRINS library | 6 |
| CRIRES-POP | 2 (18 Sco, ε Ind) |
| any optical R ≥ 48k | 119 |

**Tier 1** (R ≥ 140k optical from PEPSI or ESPRESSO, and a high-resolution near-IR spectrum): **44 stars, 23 of them
cooler than 5000 K**, from ψ Phe (3362 K) and α Cet through α Tau, Arcturus, μ Leo, Pollux and ε Vir to the dwarfs
(61 Cyg B, ε Ind, ε Eri, τ Cet, α Cen A/B) and Procyon. Tier 2 (optical only, or HARPS/UVES only): 75. Tier 3
(nothing found in these archives; mostly northern stars, see SpArc/PolarBase/ELODIE): 82.

Notes:
- ESO queries use a ±90″ box: Arcturus has moved ~40″ since J2000 and a ±20″ box missed its ESPRESSO data.
  The box can pick up a neighbour; check `target_name` when selecting files.
- CDS (VizieR, SIMBAD) refuses scripted requests from here; the CfA VizieR mirror works. SIMBAD name resolution is
  not available, so matches use the GBS names/HD numbers and positions.
- SpArc (Kitt Peak FTS): its search has an open JSON API (`/search/dosearch`, no login); coverage is now in the
  matrix (`scripts/catalog/sparc_coverage.py`): 636 spectra of 48 GBS stars, 47 with high-resolution scans
  (Arcturus 223, α Tau 76, γ Dra 35, ε Eri 30, Pollux 28, 61 Cyg A/B 25 each, ...). With it, tier 1 grows to 50 stars
  (26 below 5000 K).
- The ESPRESSO-GBS page (Adibekyan+2020) is gone (404); the same spectra are in the ESO archive.
- Counts are archive metadata only; nothing has been downloaded.

## 6. Next: batch 1 download proposal
Tier-1 stars cooler than 5200 K plus the Sun and Procyon (~28 stars):
- ESO: best-S/N ESPRESSO and CRIRES(+) 1D products per star (phase 3, public), plus UVES where ESPRESSO is thin.
- PEPSI: the library spectra of the same stars (pepsi.aip.de).
- IAG solar CLV atlas.
Size from the ESO metadata (`access_estsize`), 30 stars (tier 1 below 5200 K + Procyon): the 2 best-S/N ESPRESSO
spectra (43 files, 1.2 GB), all CRIRES(+) spectra (201 files, 0.4 GB) and the 3 best UVES spectra (68 files, 0.36 GB)
per star: **about 1.9 GB**, to Tempest `/home/group/davidnidever/sema/data/raw/eso/`. PEPSI and IAG sizes still to check.

## 7. Batch 1 downloaded (2026-12-27)
312 ESO phase-3 1D spectra (1.9 GB) for 30 stars (tier 1 below 5200 K + Procyon), in Tempest
`/home/group/davidnidever/sema/data/raw/eso/<INSTRUMENT>/<HIP or HD>/<dp_id>.fits`.
List: `data/catalogs/eso_batch1.csv` (`scripts/catalog/eso_batch1_list.py`); download: `scripts/catalog/eso_download.sh`
(restartable); check: `scripts/catalog/eso_check.py` -> `data/catalogs/eso_batch1_check.csv`.

| instrument | files | median S/N | median R (header) |
|---|---|---|---|
| ESPRESSO | 43 | 564 | 190,000 |
| CRIRES+ | 201 | 195 | 86,000 (nominal; check against lines) |
| UVES | 68 | 270 | 61,000 |

All 312 present and readable; header positions all within 5″ of the archive positions. Two files carry odd OBJECT
names (ε Eri file labelled "HD-39060", ε Vir file "No-Name") but sit on the star (8″ and 0.2″).
Not yet done at the time: reduction, PEPSI and IAG downloads, SpArc coverage (all since done or settled, below).

## 8. Solar atlases downloaded (2026-12-27)
Tempest `/home/group/davidnidever/sema/data/raw/solar/` (0.92 GB; list `data/catalogs/solar_batch.txt`, script
`scripts/catalog/url_download.sh`, restartable). All files open with astropy.

| dir | files | what |
|---|---|---|
| `iag/solarspectrum_mu*.fits` | 14 | IAG centre-to-limb atlas (Ellwarth+2023), μ = 1.00 … 0.20, R ≈ 700k, 4200–8000 Å; array (2, 3.8M) = wavelength, intensity |
| `iag/IAG23_atlas.fits` | 1 | IAG23 combined atlas (WAVELENGTH, FLUX), from the same page |
| `iag/solar_atlas_V1_405-1065.fits` | 1 | IAG flux atlas (Reiners+2016), 405–1065 nm |
| `iag_telfree/iag_telfree_solaratlas.fits` | 1 | telluric-corrected IAG flux atlas (Baker+2020, Zenodo 3598136): v, s, err, flags |
| `pepsi_sun/*.all6.gz` | 3 | PEPSI Sun-as-a-star deep spectra (Strassmeier+2018 Paper I), 3 days, R ≈ 250k, 383–912 nm |

Source page: https://www.astro.physik.uni-goettingen.de/research/solar-lib/ (also lists CO5BOLD and SME model
spectra at the same μ, not downloaded). Also available, not yet fetched: HARPS-N quiet-Sun flux atlas
(Hanassi-Savari+2025, VizieR J/A+A/702/A97, 3 spectra).

**PEPSI stellar library (Paper II, 48 stars): not downloaded.** Every link on the Paper II page
(`/files/misc/...awl.all6`) returns 404; the same names under `/files/` redirect to the PEPSI login
(pepsi.aip.de/accounts/login).
**Downloaded 2026-12-27** with the user's PEPSI account: the files are at `/files/misc/paperII/cont_v2/`
(49 continuum-normalized deep spectra incl. the Sun, 510 MB) and `/files/misc/paperII/no-cont/` (48, not normalized,
446 MB), plus `giants.csv`/`dwarfs.csv`. On Tempest in `data/raw/pepsi/`; list in
`data/catalogs/pepsi_library_files.txt`; all 97 read as FITS (Arg, Fun, Var, Mask; 3823–9130 Å).
For most tier-1 stars the ESPRESSO spectra (R 190k, S/N ~560) already cover the same ground; PEPSI matters most for
the northern stars without ESPRESSO (61 Cyg A/B, μ Her, 70 Vir, η Boo, β Boo, α UMa, α Ari, γ Aql, β UMi, μ UMa).

## 9. Reduced (2026-12-27)
Batch 1 is reduced: see `docs/reduction.md` (80 star/instrument spectra in Tempest `data/obs/`).

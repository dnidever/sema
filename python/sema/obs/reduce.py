"""SEMA observed-spectrum reduction for ESO phase-3 1D products (ESPRESSO, UVES, CRIRES+).

For one star and one instrument:
  1. read every file into segments (ESPRESSO/UVES: one merged segment; CRIRES+: one per setting/order/detector);
  2. tellurics: SkyCalc molecular transmission (dry + H2O optical depths at airmass 1), placed in the observer frame,
     with the dry scale, H2O column and resolving power fitted per file by minimizing the roughness of the corrected
     spectrum in telluric pixels; pixels with T < TCUT are masked, 0.97 < ... corrected;
  3. pseudo-continuum (high percentile in velocity bins, smoothed);
  4. radial velocity by CCF against an Arcturus template (optical: Hinkle+2000 atlas; near-IR: astrogf atlas),
     after the barycentric correction (ESPRESSO: already barycentric; UVES/CRIRES+: astropy, VLT site);
  5. rest-frame air wavelengths; co-add of the files on a common ln-lambda grid (per segment for CRIRES+), 5-sigma
     clipping of single-file outliers, final continuum on the co-add;
  6. wavelength QA: velocity of 30 A (optical) / 50 A (near-IR) chunks against the template, and for CRIRES+ of
     each order/detector against the telluric model in the observer frame (an absolute check).

Output: one npz per star and instrument (see save()). Mask bits: 1 bad pixel (QUAL, non-finite, err<=0),
2 telluric T < TCUT (masked), 4 telluric-corrected (T < 0.995), 8 clipped outlier, 16 no continuum.
"""
import os, json, glob, gzip, warnings
import numpy as np
from scipy.ndimage import gaussian_filter1d, median_filter

warnings.filterwarnings("ignore")
CL = 299792.458
TCUT = 0.85
BAD, TELL, TCOR, CLIP, NOCONT = 1, 2, 4, 8, 16


# ---------------------------------------------------------------------------------------------- wavelengths
def vac2air(w):
    """Convert vacuum to air wavelengths (formula used in astrogf; Morton 2000 / Ciddor).

    Parameters
    ----------
    w : float or array_like
        Vacuum wavelength(s) (A).

    Returns
    -------
    float or numpy.ndarray
        Air wavelength(s) (A).
    """
    s2 = (1e4 / w) ** 2
    n = 1 + 0.0000834254 + 0.02406147 / (130 - s2) + 0.00015998 / (38.9 - s2)
    return w / n


def air2vac(w):
    """Convert air to vacuum wavelengths by inverting :func:`vac2air` (three fixed-point iterations).

    Parameters
    ----------
    w : float or array_like
        Air wavelength(s) (A).

    Returns
    -------
    numpy.ndarray
        Vacuum wavelength(s) (A).
    """
    v = np.array(w, float)
    for _ in range(3):
        v = v * w / vac2air(v)
    return v


def berv_vlt(ra, dec, mjd):
    """Barycentric velocity correction for the VLT (Paranal).

    Parameters
    ----------
    ra, dec : float
        Target coordinates (deg, ICRS).
    mjd : float
        Mid-exposure time (MJD, UTC).

    Returns
    -------
    float
        BERV (km/s), defined so that v_bary = v_obs + berv.
    """
    from astropy.coordinates import SkyCoord, EarthLocation
    from astropy.time import Time
    import astropy.units as u
    loc = EarthLocation.from_geodetic(-70.4045 * u.deg, -24.6268 * u.deg, 2648 * u.m)
    c = SkyCoord(ra * u.deg, dec * u.deg)
    return float(c.radial_velocity_correction("barycentric", obstime=Time(mjd, format="mjd"), location=loc).to(u.km / u.s).value)


# ---------------------------------------------------------------------------------------------- readers
def _hget(h, *keys, default=None):
    """Return the first FITS header value found among ``keys``, else ``default``."""
    for k in keys:
        v = h.get(k)
        if v is not None:
            return v
    return default


def _unit_to_A(u, default=1.0):
    """Factor that converts a FITS wavelength unit string to A (``default`` if not recognized)."""
    u = str(u or "").strip().lower()
    if u in ("nm", "nanometer"):
        return 10.0
    if u in ("angstrom", "a", "aa", "0.1nm"):
        return 1.0
    if u in ("um", "micron", "micrometer"):
        return 1e4
    return default


def read_file(fn, inst):
    """Read one ESO phase-3 1D spectrum into segments.

    Parameters
    ----------
    fn : str
        FITS file (ESO ``ADP`` product).
    inst : {'ESPRESSO', 'UVES', 'CRIRES'}
        Instrument, which sets the column names and the wavelength frame.

    Returns
    -------
    dict
        ``meta``: header information (file, object, mjd, ra, dec, airmass, resolving power, frame, berv, ...);
        ``segs``: list of dicts with ``key`` (segment name: ``all`` for ESPRESSO, ``R<resolving power>`` for UVES,
        ``<setting>_o<order>_d<detector>`` for CRIRES+), ``wvac`` (vacuum A, in the file's frame: ESPRESSO
        barycentric, others topocentric unless SPECSYS says otherwise), ``f``, ``e`` and ``bad`` (bool mask).

    Raises
    ------
    ValueError
        If ``inst`` is not one of the supported instruments.
    """
    from astropy.io import fits
    with fits.open(fn, memmap=False) as h:
        p = h[0].header
        d = h[1].data
        mjd = float(p["MJD-OBS"]) + 0.5 * float(_hget(p, "EXPTIME", default=0)) / 86400.0
        meta = dict(file=os.path.basename(fn), inst=inst, object=str(p.get("OBJECT", "")), mjd=mjd,
                    date=str(p.get("DATE-OBS", "")), ra=float(p["RA"]), dec=float(p["DEC"]),
                    airmass=float(_hget(p, "HIERARCH ESO TEL AIRM START", "HIERARCH ESO TEL3 AIRM START", default=1.2)),
                    R_header=float(_hget(p, "SPEC_RES", default=np.nan)), snr_header=float(_hget(p, "SNR", default=np.nan)),
                    setting=str(_hget(p, "HIERARCH ESO INS WLEN ID", default="")))
        segs = []
        if inst == "ESPRESSO":
            meta["frame"] = "bary"
            b = p.get("HIERARCH ESO QC BERV")             # older DRS versions do not write it
            meta["berv"] = float(b) if b is not None else berv_vlt(meta["ra"], meta["dec"], mjd)
            meta["berv_source"] = "header" if b is not None else "astropy"
            meta["drs_rv"] = float(_hget(p, "HIERARCH ESO QC CCF RV", default=np.nan))
            w = np.asarray(d["WAVE"][0], float) * _unit_to_A(h[1].columns["WAVE"].unit)
            f = np.asarray(d["FLUX"][0], float); e = np.asarray(d["ERR"][0], float)
            bad = np.asarray(d["QUAL"][0]) != 0
            segs.append(dict(key="all", wvac=w, f=f, e=e, bad=bad))
        elif inst == "UVES":
            # frame from SPECSYS: most UVES ADPs are TOPOCENT, the 2020-12 FLAMES-UVES batch is HELIOCEN (= barycentric
            # to ~0.01 km/s)
            meta["frame"] = "bary" if str(p.get("SPECSYS", "")).strip().upper() in ("BARYCENT", "HELIOCEN") else "topo"
            # iodine absorption cell in the beam (planet-search RV programs): INS OPTI1 NAME = IN
            meta["iodine"] = str(p.get("HIERARCH ESO INS OPTI1 NAME", "")).strip() == "IN"
            meta["berv"] = berv_vlt(meta["ra"], meta["dec"], mjd)
            w = np.asarray(d["WAVE"][0], float) * _unit_to_A(h[1].columns["WAVE"].unit)
            w = air2vac(w)                                         # UVES pipeline wavelengths are in air
            fc = "FLUX_REDUCED" if "FLUX_REDUCED" in d.names else "FLUX"
            ec = "ERR_REDUCED" if "ERR_REDUCED" in d.names else "ERR"
            f = np.asarray(d[fc][0], float); e = np.asarray(d[ec][0], float)
            qc = "QUAL_REDUCED" if "QUAL_REDUCED" in d.names else ("QUAL" if "QUAL" in d.names else None)
            bad = (np.asarray(d[qc][0]) != 0) if qc else np.zeros(len(w), bool)
            # files at different resolving power (slit) are co-added separately
            segs.append(dict(key="R%d" % round(meta["R_header"], -3), wvac=w, f=f, e=e, bad=bad))
        elif inst == "CRIRES":
            meta["frame"] = "topo"
            meta["berv"] = berv_vlt(meta["ra"], meta["dec"], mjd)
            w = np.asarray(d["WAVE"][0], float) * _unit_to_A(h[1].columns["WAVE"].unit, default=10.0)   # vacuum
            f = np.asarray(d["FLUX"][0], float); e = np.asarray(d["ERR"][0], float)
            q = np.asarray(d["QUAL"][0]); o = np.asarray(d["ORDER"][0]); dt = np.asarray(d["DETEC"][0])
            for oo in np.unique(o):
                for dd in np.unique(dt):
                    m = (o == oo) & (dt == dd)
                    if m.sum() < 200:
                        continue
                    i = np.argsort(w[m])
                    segs.append(dict(key=f"{meta['setting']}_o{oo}_d{dd}", wvac=w[m][i], f=f[m][i], e=e[m][i],
                                     bad=(q[m][i] != 0)))
        else:
            raise ValueError(inst)
    for s in segs:
        s["bad"] = s["bad"] | ~np.isfinite(s["f"]) | ~np.isfinite(s["e"]) | (s["e"] <= 0) | ~np.isfinite(s["wvac"])
    return dict(meta=meta, segs=segs)


# ---------------------------------------------------------------------------------------------- tellurics
class Telluric:
    """SkyCalc molecular telluric absorption model.

    The optical depth at airmass 1 is split into a dry part and an H2O part per mm of precipitable water vapor:
    tau = s_d * tau_dry + s_w * tau_h2o, with s_d ~ airmass and s_w ~ airmass * PWV. The template grid is in vacuum A,
    uniform in ln lambda (R = 400000).

    Parameters
    ----------
    tdir : str
        Directory with ``skycalc_pwv1.fits`` and ``skycalc_pwv10.fits``; the derived optical depths are cached there as
        ``tellurics_tau.npz``.

    Attributes
    ----------
    w : numpy.ndarray
        Template wavelengths (A, vacuum).
    td, tw : numpy.ndarray
        Dry and H2O (per mm PWV) optical depths at airmass 1.
    dlnl : float
        Median ln-lambda step of the template.
    """

    def __init__(self, tdir):
        """Load (or build and cache) the dry and H2O optical depths from the SkyCalc files in ``tdir``."""
        npz = os.path.join(tdir, "tellurics_tau.npz")
        if not os.path.exists(npz):
            from astropy.io import fits
            t1 = fits.getdata(os.path.join(tdir, "skycalc_pwv1.fits")); t10 = fits.getdata(os.path.join(tdir, "skycalc_pwv10.fits"))
            w = np.asarray(t1["lam"], float) * 10.0
            k1 = -np.log(np.clip(np.asarray(t1["trans_ma"], float), 1e-12, 1))
            k10 = -np.log(np.clip(np.asarray(t10["trans_ma"], float), 1e-12, 1))
            tw = np.clip((k10 - k1) / 9.0, 0, None); td = np.clip(k1 - tw, 0, None)
            np.savez(npz, w=w, tau_d=td.astype(np.float32), tau_w=tw.astype(np.float32))
        z = np.load(npz)
        self.w, self.td, self.tw = z["w"], z["tau_d"].astype(float), z["tau_w"].astype(float)
        self.dlnl = np.median(np.diff(np.log(self.w)))

    def model(self, wobs, s_d, s_w, R):
        """Telluric transmission at observer-frame wavelengths.

        Parameters
        ----------
        wobs : numpy.ndarray
            Observer-frame vacuum wavelengths (A).
        s_d : float
            Scale of the dry optical depth (~ airmass).
        s_w : float
            Scale of the H2O optical depth (~ airmass * PWV in mm).
        R : float
            Resolving power of the Gaussian smoothing.

        Returns
        -------
        numpy.ndarray
            Transmission at ``wobs`` (1 outside the SkyCalc range, 370-2500 nm).
        """
        lo, hi = np.searchsorted(self.w, [wobs.min() * 0.998, wobs.max() * 1.002])
        if hi - lo < 10:                                   # outside the SkyCalc range (370-2500 nm)
            return np.ones(len(wobs))
        t = np.exp(-(s_d * self.td[lo:hi] + s_w * self.tw[lo:hi]))
        sig = 1.0 / R / 2.3548 / self.dlnl
        t = gaussian_filter1d(t, sig, mode="nearest")
        return np.interp(wobs, self.w[lo:hi], t, left=1.0, right=1.0)


def _rough(y, ok, sel, nsm):
    """Roughness of ``y`` in the selected pixels: mean squared relative residual from a running median.

    Parameters
    ----------
    y : numpy.ndarray
        Spectrum.
    ok : numpy.ndarray of bool
        Good pixels.
    sel : numpy.ndarray of bool
        Pixels where the roughness is evaluated.
    nsm : int
        Running-median width (pixels).

    Returns
    -------
    float
        Roughness (inf if fewer than 30 pixels are selected).
    """
    m = ok & np.isfinite(y)
    if sel.sum() < 30:
        return np.inf
    yy = np.where(m, y, np.nan)
    med = median_filter(np.nan_to_num(yy, nan=np.nanmedian(yy)), size=nsm, mode="nearest")
    r = (yy - med) / med
    return np.nansum(r[sel & m] ** 2) / max((sel & m).sum(), 1)


def _seg_shift(s, T, vmax=6.0):
    """Velocity of the telluric lines of one segment relative to the telluric model, by CCF.

    Parameters
    ----------
    s : dict
        Segment with ``wobs`` (observer-frame vacuum A), ``f`` and ``bad``.
    T : numpy.ndarray
        Telluric model transmission at ``s['wobs']``.
    vmax : float, optional
        Half-width of the coarse velocity search (km/s). Default 6.

    Returns
    -------
    float
        Shift (km/s); observed telluric lines sit at w_true * (1 + dv/c). NaN if the segment has too few telluric
        pixels or the CCF peak is below 0.5.
    """
    sel = ~s["bad"] & (T < 0.97) & (T > 0.2)
    if sel.sum() < 50:
        return np.nan
    k = continuum(s["wobs"], s["f"], ~s["bad"], binv=250.0, pct=95.0)
    if k is None:
        return np.nan
    v, c = ccf(s["wobs"], s["f"] / k, ~s["bad"] & (T < 0.995), s["wobs"], T, np.arange(-vmax, vmax + 0.001, 0.25))
    if not np.isfinite(v) or c < 0.5:
        return np.nan
    v, c = ccf(s["wobs"], s["f"] / k, ~s["bad"] & (T < 0.995), s["wobs"], T, np.arange(v - 0.75, v + 0.751, 0.02))
    return v if np.isfinite(v) and c >= 0.5 else np.nan


def fit_telluric(F, tell, berv, fit_shift=True):
    """Fit the telluric model to one file.

    Steps: (1) zero-point shift of each segment's wavelengths from its telluric lines (segments without enough
    tellurics get the median shift of their file); (2) dry scale, H2O column and resolving power by least squares of
    y = a T in telluric pixels (y = flux / pseudo-continuum, a free per segment), on grids; (3) shifts again with the
    fitted model.

    Parameters
    ----------
    F : dict
        File from :func:`read_file`; its segments are updated in place with ``wobs`` (corrected observer frame),
        ``wvac`` (corrected, file frame), ``T`` (transmission) and ``dv`` (km/s).
    tell : Telluric
        Telluric model.
    berv : float
        Barycentric correction (km/s).
    fit_shift : bool, optional
        Fit the per-segment zero-point shifts. Default True.

    Returns
    -------
    dict
        Fit summary: ``s_d``, ``s_w``, ``R``, ``nsel`` (telluric pixels), ``chi`` and ``chi_nom`` (cost of the fitted and
        nominal models), ``R_at_edge``, ``seg_dv`` and ``seg_dv_measured``.
    """
    meta = F["meta"]
    am = meta["airmass"]; R0 = meta["R_header"] if np.isfinite(meta["R_header"]) else 80000.0
    for s in F["segs"]:
        s["wobs"] = s["wvac"] / (1 + berv / CL) if meta["frame"] == "bary" else s["wvac"].copy()
        s["dv"] = 0.0; s["dv_measured"] = False
    par = dict(s_d=am, s_w=am * 2.5, R=R0)

    def shifts():
        """Measure and apply the per-segment telluric zero-point shifts for the current parameters."""
        dv = np.array([_seg_shift(s, tell.model(s["wobs"], par["s_d"], par["s_w"], par["R"])) for s in F["segs"]])
        fill = np.nanmedian(dv) if np.isfinite(dv).any() else 0.0
        for s, d in zip(F["segs"], dv):
            # a segment keeps its own shift only if it agrees with the file (setting) median within 1.5 km/s
            use = bool(np.isfinite(d) and abs(d - fill) < 1.5)
            d = d if use else fill
            s["wobs"] = s["wobs"] / (1 + d / CL); s["dv"] += d; s["dv_measured"] = use

    if fit_shift:
        shifts()
    nom = [tell.model(s["wobs"], am, am * 2.5, R0) for s in F["segs"]]
    sel = [(t < 0.95) & (t > 0.1) & ~s["bad"] for t, s in zip(nom, F["segs"])]
    ks = [continuum(s["wobs"], s["f"], ~s["bad"], binv=250.0, pct=95.0) for s in F["segs"]]
    nsel = int(sum(x.sum() for x, k in zip(sel, ks) if k is not None))
    best = dict(par, nsel=nsel)
    if nsel < 100:
        best["note"] = "few telluric pixels: nominal model"
    else:
        def cost(sd, sw, R):
            """Mean squared residual of y = a T over the telluric pixels of all segments.

            Parameters
            ----------
            sd, sw, R : float
                Dry scale, H2O scale and resolving power of the telluric model.

            Returns
            -------
            float
                Cost per pixel.
            """
            c, n = 0.0, 0
            for s, se, k in zip(F["segs"], sel, ks):
                if se.sum() < 30 or k is None:
                    continue
                T = tell.model(s["wobs"], sd, sw, R)[se]; y = s["f"][se] / k[se]
                a = np.sum(y * T) / np.sum(T * T)
                c += np.sum((y - a * T) ** 2); n += se.sum()
            return c / max(n, 1)
        sw_grid = am * 2.5 * np.geomspace(0.1, 6.0, 25)
        sd_grid = am * np.linspace(0.7, 1.3, 13)
        R_grid = R0 * np.geomspace(0.5, 1.6, 21)
        sd, sw, R = am, am * 2.5, R0
        for _ in range(3):
            sw = sw_grid[np.argmin([cost(sd, x, R) for x in sw_grid])]
            sd = sd_grid[np.argmin([cost(x, sw, R) for x in sd_grid])]
            R = R_grid[np.argmin([cost(sd, sw, x) for x in R_grid])]
        best.update(s_d=float(sd), s_w=float(sw), R=float(R), chi=float(cost(sd, sw, R)), chi_nom=float(cost(am, am * 2.5, R0)),
                    R_at_edge=bool(R in (R_grid[0], R_grid[-1])))
        par.update(s_d=best["s_d"], s_w=best["s_w"], R=best["R"])
        if fit_shift:
            shifts()
    for s in F["segs"]:
        s["T"] = tell.model(s["wobs"], par["s_d"], par["s_w"], par["R"])
        s["wvac"] = s["wobs"] * (1 + berv / CL) if meta["frame"] == "bary" else s["wobs"].copy()
    best["seg_dv"] = [round(float(s["dv"]), 3) for s in F["segs"]]
    best["seg_dv_measured"] = [s.get("dv_measured", False) for s in F["segs"]]
    return best


# ---------------------------------------------------------------------------------------------- continuum, CCF
def continuum(w, f, ok, binv=250.0, pct=92.0):
    """Pseudo-continuum: a high percentile of the flux in velocity bins, then a 3-bin running median.

    Parameters
    ----------
    w : numpy.ndarray
        Wavelengths (A).
    f : numpy.ndarray
        Flux.
    ok : numpy.ndarray of bool
        Pixels that may be used.
    binv : float, optional
        Bin width (km/s). Default 250.
    pct : float, optional
        Percentile taken in each bin. Default 92.

    Returns
    -------
    numpy.ndarray or None
        Continuum at every pixel (linear interpolation between bin centers), or None if fewer than two bins have
        15 good pixels.
    """
    lw = np.log(w)
    edges = np.arange(lw[0], lw[-1] + binv / CL, binv / CL)
    cx, cy = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        m = ok & (lw >= a) & (lw < b)
        if m.sum() >= 15:
            cx.append(0.5 * (a + b)); cy.append(np.percentile(f[m], pct))
    if len(cx) < 2:
        return None
    cy = np.array(cy)
    if len(cy) >= 3:
        cy = median_filter(cy, size=3, mode="nearest")
    return np.interp(lw, cx, cy)


def ccf(w, f, ok, tw, tf, vgrid):
    """Cross-correlation velocity of a spectrum against a template on a velocity grid.

    Parameters
    ----------
    w, f : numpy.ndarray
        Wavelengths (A) and normalized flux of the spectrum.
    ok : numpy.ndarray of bool
        Usable pixels.
    tw, tf : numpy.ndarray
        Template wavelengths (A, same air/vacuum convention as ``w``) and normalized flux.
    vgrid : numpy.ndarray
        Trial velocities (km/s), uniformly spaced.

    Returns
    -------
    v : float
        Velocity of the spectrum relative to the template (km/s; parabolic peak interpolation). NaN if fewer than
        200 pixels overlap.
    c : float
        Normalized CCF value at the peak.
    """
    m = ok & (w > tw[0] * 1.001) & (w < tw[-1] * 0.999) & np.isfinite(f)
    if m.sum() < 200:
        return np.nan, np.nan
    x = 1 - f[m]; x = x - x.mean()
    cc = np.empty(len(vgrid))
    for i, v in enumerate(vgrid):
        t = 1 - np.interp(w[m] / (1 + v / CL), tw, tf); t = t - t.mean()
        cc[i] = np.sum(x * t) / np.sqrt(np.sum(x * x) * np.sum(t * t))
    i = int(np.argmax(cc))
    di = 0.0
    if 0 < i < len(cc) - 1:
        a, b, c = cc[i - 1], cc[i], cc[i + 1]
        den = a - 2 * b + c
        di = 0.5 * (a - c) / den if den != 0 else 0.0
    return float(vgrid[i] + di * (vgrid[1] - vgrid[0])), float(cc[i])


def ccf2(w, f, ok, tw, tf, vmax=200.0):
    """Two-stage CCF velocity: a 1 km/s grid over +-vmax, then a 0.05 km/s grid over +-3 km/s.

    Parameters
    ----------
    w, f, ok, tw, tf
        As for :func:`ccf`.
    vmax : float, optional
        Half-width of the coarse search (km/s). Default 200.

    Returns
    -------
    v : float
        Velocity (km/s).
    c : float
        CCF peak value.
    """
    v0, c0 = ccf(w, f, ok, tw, tf, np.arange(-vmax, vmax + 0.1, 1.0))
    if not np.isfinite(v0):
        return v0, c0
    return ccf(w, f, ok, tw, tf, np.arange(v0 - 3, v0 + 3.001, 0.05))


def load_templates(root):
    """Load the Arcturus radial-velocity templates (rest frame, air wavelengths).

    Parameters
    ----------
    root : str
        Directory with ``arcturus_hinkle2000.txt.gz`` (optical, Hinkle et al. 2000) and
        ``arcturus_nir_astrogf.npz`` (near-IR, astrogf reduction).

    Returns
    -------
    dict
        ``opt`` and ``nir``: each a tuple (wavelength in A, normalized flux), telluric-free pixels only.
    """
    t = {}
    a = np.loadtxt(os.path.join(root, "arcturus_hinkle2000.txt.gz"))
    ok = (a[:, 1] > 0) & (a[:, 3] > 0.98)
    t["opt"] = (a[ok, 0], a[ok, 1])
    z = np.load(os.path.join(root, "arcturus_nir_astrogf.npz"))
    ok = z["ok"] & (z["tell"] > 0.9)
    t["nir"] = (z["wave"][ok], z["flux"][ok].astype(float))
    return t


def template_for(w, T):
    """Choose the Arcturus template that covers a wavelength range.

    Parameters
    ----------
    w : numpy.ndarray
        Wavelengths of a segment (A).
    T : dict
        Templates from :func:`load_templates`.

    Returns
    -------
    tuple or None
        The first of ``opt``/``nir`` that overlaps more than 30% of the range, else None.
    """
    lo, hi = np.nanmin(w), np.nanmax(w)
    for k in ("opt", "nir"):
        tw = T[k][0]
        if lo < tw[-1] and hi > tw[0] and (min(hi, tw[-1]) - max(lo, tw[0])) > 0.3 * (hi - lo):
            return T[k]
    return None


# ---------------------------------------------------------------------------------------------- per-file prep
def prep_file(F, tell, T):
    """Prepare one file for co-adding: tellurics, mask, normalization and radial velocity.

    Fits the telluric model (zero-point shifts for CRIRES+ only), builds the mask bits, divides out the transmission
    where T >= TCUT, puts the wavelengths in the barycentric frame, normalizes each segment by its pseudo-continuum and
    measures the RV of each segment against the Arcturus template (median over segments).

    Parameters
    ----------
    F : dict
        File from :func:`read_file` (updated in place).
    tell : Telluric
        Telluric model.
    T : dict
        Templates from :func:`load_templates`.

    Returns
    -------
    dict
        ``F``, with per-segment ``mask``, ``fc``/``ec`` (telluric-corrected flux and error), ``wbar`` (barycentric
        vacuum A), ``cont``, ``fn``/``en`` (normalized flux and error) and ``meta['rv']`` (km/s, NaN if no template
        applies).
    """
    meta = F["meta"]
    # telluric zero-point shifts only for CRIRES+ (ESPRESSO: laser-comb scale, better than the telluric model's
    # ~0.1 km/s pressure-shift zero point; UVES: too few telluric lines in most settings)
    meta["tell"] = fit_telluric(F, tell, meta["berv"], fit_shift=(meta["inst"] == "CRIRES"))
    for s in F["segs"]:
        s["mask"] = np.where(s["bad"], BAD, 0).astype(np.int16)
        s["mask"] |= np.where(s["T"] < TCUT, TELL, 0).astype(np.int16)
        s["mask"] |= np.where((s["T"] >= TCUT) & (s["T"] < 0.995), TCOR, 0).astype(np.int16)
        s["fc"] = s["f"] / np.clip(s["T"], TCUT, 1)
        s["ec"] = s["e"] / np.clip(s["T"], TCUT, 1)
        # barycentric vacuum wavelengths
        s["wbar"] = s["wvac"] if meta["frame"] == "bary" else s["wvac"] * (1 + meta["berv"] / CL)
        ok = (s["mask"] & (BAD | TELL)) == 0
        binv = 250.0 if meta["inst"] != "CRIRES" else 150.0
        c = continuum(s["wbar"], s["fc"], ok, binv=binv)
        if c is None or not np.any(c > 0):
            s["cont"] = np.full(len(s["f"]), np.nan); s["mask"] |= NOCONT
        else:
            s["cont"] = c
        s["fn"] = s["fc"] / s["cont"]; s["en"] = s["ec"] / s["cont"]
    # RV per file: CCF of each segment with a template (air), weighted median
    rvs = []
    for s in F["segs"]:
        tpl = template_for(s["wbar"], T)
        if tpl is None:
            continue
        ok = (s["mask"] & (BAD | TELL | NOCONT)) == 0
        v, c = ccf2(vac2air(s["wbar"]), s["fn"], ok, *tpl)
        if np.isfinite(v) and c > 0.3:
            rvs.append((v, c, ok.sum()))
    if rvs:
        r = np.array(rvs)
        meta["rv_segs"] = r[:, 0].round(3).tolist()
        meta["rv"] = float(np.median(r[:, 0])); meta["rv_ccfmax"] = float(np.median(r[:, 1]))
    else:
        meta["rv"] = np.nan
    return F


# ---------------------------------------------------------------------------------------------- co-add
def coadd(pieces, dlnl):
    """Co-add pieces of spectra on a common ln-lambda grid.

    Inverse-variance mean of good pixels. Files that deviate strongly from the others (groups of three or more) are
    dropped unless they bring their own coverage, and narrow (<= 3 pixel) 5-sigma excursions are clipped once.

    Parameters
    ----------
    pieces : list of dict
        Each with ``w`` (rest-frame air A), ``f``, ``e``, ``mask`` and optionally ``file``.
    dlnl : float
        Grid step in ln lambda.

    Returns
    -------
    grid : numpy.ndarray
        Wavelengths (A).
    f, e : numpy.ndarray
        Co-added flux and error.
    mask : numpy.ndarray of int16
        Mask bits (BAD, TELL, TCOR, CLIP).
    rejected : list of str
        Files dropped from the co-add.
    """
    lo = min(p["w"][0] for p in pieces); hi = max(p["w"][-1] for p in pieces)
    grid = np.exp(np.arange(np.log(lo), np.log(hi), dlnl))
    F, W, M = [], [], []
    for p in pieces:
        good = (p["mask"] & (BAD | TELL | NOCONT)) == 0
        inside = (grid >= p["w"][0]) & (grid <= p["w"][-1])
        f = np.interp(grid, p["w"], np.where(good, p["f"], np.nan)); e = np.interp(grid, p["w"], p["e"])
        g = np.interp(grid, p["w"], good.astype(float)) > 0.999
        j = np.clip(np.searchsorted(p["w"], grid), 0, len(p["w"]) - 1)               # nearest-right pixel's bits
        m = p["mask"][j]
        wt = np.where(inside & g & np.isfinite(f) & (e > 0), 1.0 / np.where(e > 0, e, np.inf) ** 2, 0.0)
        F.append(np.nan_to_num(f)); W.append(wt); M.append(np.where(inside, m, 0))
    F, W, M = np.array(F), np.array(W), np.array(M)
    rejected = []
    # file-level rejection (groups of >= 3): a file whose median |deviation| from the median of the others is > 5x
    # the typical value and > 0.005 is dropped (bad continuum / order merging / contamination)
    if len(pieces) >= 3:
        dev = []
        for i in range(len(pieces)):
            o = np.delete(np.arange(len(pieces)), i)
            fo = np.nanmedian(np.where(W[o] > 0, F[o], np.nan), axis=0)
            both = (W[i] > 0) & np.isfinite(fo)
            dev.append(np.median(np.abs(F[i] - fo)[both]) if both.sum() > 1000 else np.nan)
        dev = np.array(dev)
        for i in range(len(pieces)):
            others = np.delete(dev, i)
            o = np.delete(np.arange(len(pieces)), i)
            unique = np.mean(W[o].sum(0)[W[i] > 0] == 0) if (W[i] > 0).any() else 0.0
            if unique > 0.2:                     # never drop a file that brings its own wavelength coverage
                continue
            if np.isfinite(dev[i]) and dev[i] > 0.005 and dev[i] > 5 * np.nanmedian(others):
                W[i] = 0; rejected.append(pieces[i].get("file", str(i)))
    # pixel clipping: narrow (<= 3 pixel) excursions only, i.e. cosmic rays and spikes; broad differences (variable
    # stars observed at different epochs, small continuum differences) are averaged, not clipped
    clip = np.zeros_like(W, bool)
    if len(pieces) >= 2:
        from scipy.ndimage import label
        for i in range(len(pieces)):
            o = np.delete(np.arange(len(pieces)), i)
            wo = W[o].sum(0); fo = np.where(wo > 0, (F[o] * W[o]).sum(0) / np.where(wo > 0, wo, 1), np.nan)
            eo = np.where(wo > 0, 1 / np.sqrt(np.where(wo > 0, wo, 1)), np.nan)
            ei = np.where(W[i] > 0, 1 / np.sqrt(np.where(W[i] > 0, W[i], 1)), np.nan)
            d = F[i] - fo
            c = (W[i] > 0) & (wo > 0) & (np.abs(d) > 5 * np.hypot(ei, eo)) & (np.abs(d) > 0.03)
            if len(pieces) == 2:
                c &= d > 0                       # two files: only the upward (cosmic-ray) excursion is clipped
            lab, n = label(c)
            if n:
                size = np.bincount(lab.ravel())
                c &= size[lab] <= 3
            clip[i] = c
        W = np.where(clip, 0, W)
    ws = W.sum(0)
    f = np.where(ws > 0, (F * W).sum(0) / np.where(ws > 0, ws, 1), np.nan)
    e = np.where(ws > 0, 1 / np.sqrt(np.where(ws > 0, ws, 1)), np.nan)
    mask = np.bitwise_or.reduce(M, axis=0) & (TCOR | TELL)
    mask |= np.where(ws > 0, 0, BAD).astype(np.int16)
    mask |= np.where(clip.any(0), CLIP, 0).astype(np.int16)
    return grid, f, e, mask.astype(np.int16), rejected


# ---------------------------------------------------------------------------------------------- star driver
def reduce_star(star, inst, rawdir, outdir, tell, T, name=""):
    """Reduce all files of one star and instrument and write the npz product.

    Parameters
    ----------
    star : str
        Star key (directory name under ``rawdir/inst``, e.g. a HIP identifier).
    inst : {'ESPRESSO', 'UVES', 'CRIRES'}
        Instrument.
    rawdir : str
        Root of the raw files: ``rawdir/<inst>/<star>/*.fits``.
    outdir : str
        Output directory; the product is ``<outdir>/<star>_<inst>.npz`` (written atomically).
    tell : Telluric
        Telluric model.
    T : dict
        Templates from :func:`load_templates`.
    name : str, optional
        Common name of the star, stored in the metadata.

    Returns
    -------
    tuple or None
        ``(filename, meta, wavelength_qa, arrays)``, or None if there are no usable files. The npz holds ``wave``
        (air, rest frame, A), ``flux``, ``err``, ``mask``, ``tell``, ``seg``, the wavelength-QA arrays ``wq_w``,
        ``wq_dv``, ``wq_src`` and ``meta`` (JSON string).
    """
    files = sorted(glob.glob(os.path.join(rawdir, inst, star, "*.fits")))
    if not files:
        return None
    raw = [read_file(f, inst) for f in files]
    skipped = [F["meta"]["file"] for F in raw if F["meta"].get("iodine")]
    raw = [F for F in raw if not F["meta"].get("iodine")]
    if not raw:
        return None
    Fs = [prep_file(F, tell, T) for F in raw]
    rv_all = [F["meta"]["rv"] for F in Fs if np.isfinite(F["meta"].get("rv", np.nan))]
    rv = float(np.median(rv_all)) if rv_all else np.nan
    for F in Fs:  # K band etc. without a template: use the star's median RV
        if not np.isfinite(F["meta"].get("rv", np.nan)):
            F["meta"]["rv_used"] = rv
        else:
            F["meta"]["rv_used"] = F["meta"]["rv"]
    # group segments by key and co-add
    keys = sorted({s["key"] for F in Fs for s in F["segs"]})
    out = dict(w=[], f=[], e=[], mask=[], tell=[], seg=[])
    seginfo = []
    for k, key in enumerate(keys):
        pieces = []
        for F in Fs:
            for s in F["segs"]:
                if s["key"] != key:
                    continue
                v = F["meta"]["rv_used"]
                w = vac2air(s["wbar"]) / (1 + (v if np.isfinite(v) else 0.0) / CL)
                pieces.append(dict(w=w, f=s["fn"], e=s["en"], mask=s["mask"], T=s["T"], file=F["meta"]["file"]))
        if not pieces:
            continue
        nat = np.median(np.diff(np.log(pieces[0]["w"])))
        g, f, e, m, rej = coadd(pieces, nat)
        # final continuum on the co-add
        ok = (m & (BAD | TELL)) == 0
        c = continuum(g, f, ok & np.isfinite(f), binv=250.0 if inst != "CRIRES" else 150.0)
        if c is not None:
            f, e = f / c, e / c
        Tm = np.min([np.interp(g, p["w"], p["T"], left=1, right=1) for p in pieces], axis=0)
        for a, b in (("w", g), ("f", f), ("e", e), ("mask", m), ("tell", Tm), ("seg", np.full(len(g), k, np.int16))):
            out[a].append(b)
        seginfo.append(dict(seg=k, key=key, nfiles=len(pieces), files=[p["file"] for p in pieces], rejected=rej,
                            wmin=float(g[0]), wmax=float(g[-1])))
    for a in out:
        out[a] = np.concatenate(out[a])
    # wavelength QA
    out["seginfo"] = seginfo
    wq = wavelength_qa(Fs, out, T, tell, inst)
    meta = dict(star=star, name=name, inst=inst, rv=rv, rv_files=rv_all, nfiles=len(Fs), segments=seginfo, skipped_iodine=skipped,
                files=[F["meta"] for F in Fs], tcut=TCUT,
                mask_bits=dict(bad=BAD, telluric=TELL, tell_corrected=TCOR, clipped=CLIP, no_continuum=NOCONT),
                wave="air, stellar rest frame (A)", flux="normalized (pseudo-continuum), telluric-corrected")
    os.makedirs(outdir, exist_ok=True)
    fn = os.path.join(outdir, f"{star}_{inst}.npz")
    np.savez_compressed(fn + ".tmp.npz", wave=out["w"], flux=out["f"].astype(np.float32), err=out["e"].astype(np.float32),
                        mask=out["mask"], tell=out["tell"].astype(np.float32), seg=out["seg"],
                        wq_w=wq["w"], wq_dv=wq["dv"], wq_src=wq["src"], meta=json.dumps(meta, default=_js))
    os.replace(fn + ".tmp.npz", fn)
    return fn, meta, wq, out


def _js(o):
    """JSON fallback for numpy scalars and arrays (anything else becomes its string)."""
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    return str(o)


def wavelength_qa(Fs, out, T, tell, inst):
    """Wavelength quality checks of a co-add.

    Parameters
    ----------
    Fs : list of dict
        Prepared files (:func:`prep_file`).
    out : dict
        Co-add arrays (``w``, ``f``, ``mask``, ``seg``, ``seginfo``).
    T : dict
        Templates from :func:`load_templates`.
    tell : Telluric
        Telluric model.
    inst : str
        Instrument (sets the chunk size: 30 A optical, 50 A CRIRES+).

    Returns
    -------
    dict
        ``w`` (A), ``dv`` (km/s) and ``src``: 0 = chunk of the co-add against the Arcturus template, 1 = segment against
        its telluric model in the observer frame (absolute scale), 2 = overlapping segments of different settings.
    """
    W, DV, S = [], [], []
    chunk = 30.0 if inst != "CRIRES" else 50.0
    w, f, m = out["w"], out["f"], out["mask"]
    ok = ((m & (BAD | TELL | CLIP)) == 0) & np.isfinite(f)
    tpl_all = [T["opt"], T["nir"]]
    for a in np.arange(w.min(), w.max(), chunk):
        s = (w >= a) & (w < a + chunk) & ok
        if s.sum() < 300:
            continue
        tpl = [t for t in tpl_all if t[0][0] < a and t[0][-1] > a + chunk]
        if not tpl:
            continue
        v, c = ccf(w[s], f[s], np.ones(s.sum(), bool), *tpl[0], np.arange(-4, 4.001, 0.05))
        if np.isfinite(v) and c > 0.5:
            W.append(a + chunk / 2); DV.append(v); S.append(0)
    for F in Fs:
        for sg in F["segs"]:
            t = sg["T"]
            sel = ~sg["bad"] & (t > 0.2) & (t < 0.97)
            if sel.sum() < 50:
                continue
            ok2 = ~sg["bad"]
            y = sg["f"] / np.where(np.isfinite(sg["cont"]), sg["cont"], np.nanmedian(sg["f"]))
            # CCF of the observed spectrum against the telluric model, observer frame
            tw = sg["wobs"]; tf = tell.model(tw, F["meta"]["tell"]["s_d"], F["meta"]["tell"]["s_w"], F["meta"]["tell"]["R"])
            v, c = ccf(tw, y, ok2 & (t < 0.995), tw, tf, np.arange(-3, 3.001, 0.05))
            if np.isfinite(v) and c > 0.5:
                W.append(float(np.median(vac2air(tw[sel])))); DV.append(v); S.append(1)
    # src 2: overlapping segments of different settings / resolutions, cross-correlated with each other
    segs = getattr(out, "get", lambda k, d=None: d)("seginfo", None)
    if segs:
        okc = ((m & (BAD | TELL | CLIP)) == 0) & np.isfinite(f)
        sg = out["seg"]
        for a in segs:
            for b in segs:
                ka, kb = a["key"].split("_")[0], b["key"].split("_")[0]
                if ka >= kb or (inst == "CRIRES" and ka[0] != kb[0]):
                    continue
                lo, hi = max(a["wmin"], b["wmin"]), min(a["wmax"], b["wmax"])
                if hi - lo < 20:
                    continue
                ia = (sg == a["seg"]) & okc & (w > lo) & (w < hi); ib = (sg == b["seg"]) & okc & (w > lo) & (w < hi)
                if ia.sum() < 300 or ib.sum() < 300:
                    continue
                v, c = ccf(w[ia], f[ia], np.ones(ia.sum(), bool), w[ib], f[ib], np.arange(-15, 15.01, 0.05))
                if np.isfinite(v) and c > 0.8:
                    W.append(0.5 * (lo + hi)); DV.append(v); S.append(2)
    return dict(w=np.array(W), dv=np.array(DV), src=np.array(S, np.int8))

"""SEMA solar atlases: read, put on vacuum->air wavelengths, flag tellurics, estimate noise, write npz.

Products (raw files under data/raw/solar on Tempest):

- iag_clv: IAG (Goettingen VTT FTS) center-to-limb spectra, 14 mu (Ellwarth+2023), 4200-8000 A, 0.001 A grid
- iag23: IAG23 atlas, 4200-8000 A (same grid and reduction as the CLV set)
- iag_flux: IAG solar flux atlas V1 (Reiners+2016), 405-1065 nm, wavenumber grid
- telfree: telluric-corrected IAG flux atlas (Baker+2020, Zenodo 3598136), 500-1109 nm, wavenumber grid
- pepsi: PEPSI Sun-as-a-star (LBT, Strassmeier+2018), 3 days co-added, 3820-9137 A

Frames: the vacuum/air convention of each product is checked by CCF against iag_flux (vacuum by construction,
wavenumbers); the residual velocity offset is measured and recorded but not removed (the CLV spectra have real
mu-dependent convective shifts). Output wavelengths are air (as for the stellar spectra).
Tellurics are not corrected (except telfree): the SkyCalc model is fitted (velocity, dry scale, H2O, width) and
pixels with T < TSUN are flagged with bit 2; the model is stored in `tell`.
Noise: from the product where given (PEPSI variance, telfree err); otherwise estimated from second differences in
2000-pixel bins (FTS data are oversampled; resampling correlates the noise, so treat as approximate).
"""
import os, json, gzip, numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d
from .reduce import vac2air, air2vac, Telluric, CL, BAD, TELL

TSUN = 0.99
MUS = ["1.00", "0.99", "0.98", "0.97", "0.95", "0.90", "0.80", "0.70", "0.60", "0.50", "0.40", "0.35", "0.30", "0.20"]


# ------------------------------------------------------------------------------------------------- readers
def read_clv(raw, mu):
    """Read one IAG center-to-limb spectrum (Ellwarth et al. 2023).

    Parameters
    ----------
    raw : str
        Raw-data root (``data/raw/solar`` on Tempest).
    mu : str
        mu value as in the file name, one of ``MUS`` (e.g. ``'0.80'``).

    Returns
    -------
    wave : numpy.ndarray
        Wavelengths (A).
    flux : numpy.ndarray
        Normalized intensity.
    err : None
        No errors are given.
    meta : dict
        ``mu``, ``nr_obs``, ``exptime`` from the header.
    """
    d = fits.getdata(os.path.join(raw, "iag", f"solarspectrum_mu{mu}.fits"))
    h = fits.getheader(os.path.join(raw, "iag", f"solarspectrum_mu{mu}.fits"))
    return np.asarray(d[0], float), np.asarray(d[1], float), None, dict(mu=float(h["MU"]), nr_obs=h.get("NR_OBS"), exptime=h.get("EXPTIME"))

def read_iag23(raw):
    """Read the IAG23 disk-center atlas (4200-8000 A).

    Parameters
    ----------
    raw : str
        Raw-data root (``data/raw/solar`` on Tempest).

    Returns
    -------
    wave : numpy.ndarray
        Wavelengths (A) as delivered (the frame is checked later by :func:`frame`).
    flux : numpy.ndarray
        Normalized flux.
    err : numpy.ndarray or None
        Errors, if the product has them.
    meta : dict
        Product-specific information.
    """
    d = fits.getdata(os.path.join(raw, "iag", "IAG23_atlas.fits"), 1)
    return np.asarray(d["WAVELENGTH"], float), np.asarray(d["FLUX"], float), None, {}

def read_iag_flux(raw):
    """Read the IAG solar flux atlas V1 (Reiners et al. 2016), converting wavenumbers to A.

    Parameters
    ----------
    raw : str
        Raw-data root (``data/raw/solar`` on Tempest).

    Returns
    -------
    wave : numpy.ndarray
        Wavelengths (A) as delivered (the frame is checked later by :func:`frame`).
    flux : numpy.ndarray
        Normalized flux.
    err : numpy.ndarray or None
        Errors, if the product has them.
    meta : dict
        Product-specific information.
    """
    fn = os.path.join(raw, "iag", "solar_atlas_V1_405-1065.fits")
    f = np.asarray(fits.getdata(fn), float); h = fits.getheader(fn)
    sig = h["CRVAL1"] + (np.arange(len(f)) + 1 - h["CRPIX1"]) * h["CDELT1"]
    w = 1e8 / sig
    o = np.argsort(w)
    return w[o], f[o], None, {}

def read_telfree(raw):
    """Read the telluric-corrected IAG flux atlas (Baker et al. 2020); ``meta['flags']`` holds its per-pixel flags.

    Parameters
    ----------
    raw : str
        Raw-data root (``data/raw/solar`` on Tempest).

    Returns
    -------
    wave : numpy.ndarray
        Wavelengths (A) as delivered (the frame is checked later by :func:`frame`).
    flux : numpy.ndarray
        Normalized flux.
    err : numpy.ndarray or None
        Errors, if the product has them.
    meta : dict
        Product-specific information.
    """
    d = fits.getdata(os.path.join(raw, "iag_telfree", "iag_telfree_solaratlas.fits"), 1)
    w = 1e8 / np.asarray(d["v"], float); o = np.argsort(w)
    f, e, fl = (np.asarray(d[c], float)[o] for c in ("s", "err", "flags"))
    return w[o], f, e, dict(flags=fl)

def read_pepsi(raw):
    """Read the PEPSI Sun-as-a-star spectra (Strassmeier et al. 2018), one per file.

    Parameters
    ----------
    raw : str
        Raw-data root (``data/raw/solar`` on Tempest); files in ``pepsi_sun/``.

    Returns
    -------
    list of tuple
        ``(filename, wave (A), flux, error, mask)`` per file.
    """
    out = []
    for fn in sorted(os.listdir(os.path.join(raw, "pepsi_sun"))):
        with gzip.open(os.path.join(raw, "pepsi_sun", fn)) as g:
            d = fits.getdata(g, 1)
        m = np.asarray(d["Mask"], bool)
        out.append((fn, np.asarray(d["Arg"], float), np.asarray(d["Fun"], float), np.sqrt(np.asarray(d["Var"], float)), m))
    return out


# ------------------------------------------------------------------------------------------------- tools
def lngrid(w0, w1, dv):
    """Uniform ln-lambda grid.

    Parameters
    ----------
    w0, w1 : float
        Limits (A).
    dv : float
        Step (km/s).

    Returns
    -------
    numpy.ndarray
        Wavelengths (A).
    """
    return np.exp(np.arange(np.log(w0), np.log(w1), dv / CL))

def xcorr(w1, f1, w2, f2, lo, hi, vmax, dv=0.1):
    """Velocity of spectrum 1 relative to spectrum 2 by FFT cross-correlation.

    Correlates 1 - f on a ln-lambda grid of step ``dv`` over [lo, hi] and interpolates the peak with a parabola.

    Parameters
    ----------
    w1, f1 : numpy.ndarray
        Spectrum 1: wavelengths (A) and normalized flux.
    w2, f2 : numpy.ndarray
        Spectrum 2 (reference).
    lo, hi : float
        Wavelength range used (A).
    vmax : float
        Largest lag searched (km/s).
    dv : float, optional
        Grid step (km/s). Default 0.1.

    Returns
    -------
    v : float
        Velocity (km/s); positive means spectrum 1 is redshifted.
    c : float
        Normalized correlation at the peak.
    """
    g = lngrid(lo, hi, dv)
    a = 1 - np.interp(g, w1, f1); b = 1 - np.interp(g, w2, f2)
    a -= a.mean(); b -= b.mean()
    n = len(g); nl = int(vmax / dv)
    c = np.fft.irfft(np.fft.rfft(a, 2 * n) * np.conj(np.fft.rfft(b, 2 * n)), 2 * n)
    c = np.concatenate([c[-nl:], c[:nl + 1]]) / np.sqrt(np.sum(a * a) * np.sum(b * b))
    i = int(np.argmax(c)); d = 0.0
    if 0 < i < len(c) - 1:
        den = c[i - 1] - 2 * c[i] + c[i + 1]
        d = 0.5 * (c[i - 1] - c[i + 1]) / den if den != 0 else 0.0
    return float((i - nl + d) * dv), float(c[i])

def noise_est(w, f, res=0.024, nb=400):
    """Estimate the noise per FTS resolution element from second differences.

    Parameters
    ----------
    w : numpy.ndarray
        Wavelengths (A).
    f : numpy.ndarray
        Normalized flux.
    res : float, optional
        FTS resolution (cm^-1). Default 0.024.
    nb : int, optional
        Number of binned points per noise estimate. Default 400.

    Returns
    -------
    sigma : numpy.ndarray
        Noise at each pixel.
    k : int
        Number of pixels averaged per resolution element.

    Notes
    -----
    The IAG products are resampled far finer than their resolution, so pixel-to-pixel differences are smooth: the
    spectrum is first block-averaged to the resolution, and the MAD of the second differences is taken in groups of
    ``nb`` bins and interpolated back.
    """
    dl = np.median(np.diff(w)); k = max(int(round(np.median(w) ** 2 * res * 1e-8 / dl)), 1)
    n = len(f) // k * k
    fb = f[:n].reshape(-1, k).mean(1); wb = w[:n].reshape(-1, k).mean(1)
    d2 = np.abs(fb[2:] - 2 * fb[1:-1] + fb[:-2])
    nbin = max(len(d2) // nb, 1)
    sx = np.array([np.median(x) for x in np.array_split(wb[1:-1], nbin)])
    sy = np.array([np.nanmedian(x) for x in np.array_split(d2, nbin)]) * 1.4826 / np.sqrt(6.0)
    return np.interp(w, sx, sy), k

def fit_tell(tell, w, f, ok, vmax=40.0):
    """Fit the SkyCalc telluric model to an atlas or co-added spectrum.

    The telluric velocity comes from the O2 B and A bands; then the dry scale, H2O column and resolving power are fitted
    on grids by least squares of y = a T in telluric pixels, with a free per 20 A chunk.

    Parameters
    ----------
    tell : sema.obs.reduce.Telluric
        Telluric model.
    w : numpy.ndarray
        Vacuum wavelengths (A), in the frame of the spectrum.
    f : numpy.ndarray
        Normalized flux.
    ok : numpy.ndarray of bool
        Good pixels.
    vmax : float, optional
        Velocity search half-width for the O2 bands (km/s). Default 40.

    Returns
    -------
    T : numpy.ndarray
        Fitted transmission at ``w``.
    res : dict
        ``dv_tell`` (km/s), ``dv_tell_bands``, ``s_d``, ``s_w``, ``R`` and fit statistics.
    """
    res = {}
    vs = []
    for lo, hi in ((6866.0, 6935.0), (7595.0, 7700.0)):
        if w[0] < lo and w[-1] > hi:
            T0 = tell.model(w, 1.0, 2.0, 2e5)
            m = (w > lo) & (w < hi)
            vs.append(xcorr(w[m], f[m], w[m], T0[m], lo + 3, hi - 3, vmax)[0])
    dv = float(np.median(vs)) if vs else 0.0
    res["dv_tell"] = dv; res["dv_tell_bands"] = vs
    wo = w / (1 + dv / CL)
    T0 = tell.model(wo, 1.0, 2.0, 2e5)
    sel = ok & (T0 < 0.97) & (T0 > 0.1)
    if sel.sum() < 200:
        res.update(s_d=1.0, s_w=2.0, R=2e5, note="few telluric pixels")
        return tell.model(wo, 1.0, 2.0, 2e5), res
    chunk = np.floor(w[sel] / 20.0).astype(int)
    _, inv = np.unique(chunk, return_inverse=True)
    y = f[sel]
    def cost(sd, sw, R):
        """Mean squared residual of y = a T (a per 20 A chunk) for one set of telluric parameters."""
        T = tell.model(wo[sel], sd, sw, R)
        a = np.bincount(inv, y * T) / np.bincount(inv, T * T)
        return float(np.mean((y - a[inv] * T) ** 2))
    sd, sw, R = 1.0, 2.0, 2e5
    sdg = np.linspace(0.0, 5.0, 51); swg = np.concatenate([[0.0], np.geomspace(0.05, 30, 30)]); Rg = np.geomspace(5e4, 4e5, 13)
    for _ in range(3):
        sw = swg[np.argmin([cost(sd, x, R) for x in swg])]
        sd = sdg[np.argmin([cost(x, sw, R) for x in sdg])]
        R = Rg[np.argmin([cost(sd, sw, x) for x in Rg])]
    res.update(s_d=float(sd), s_w=float(sw), R=float(R), chi=cost(sd, sw, R), chi_none=cost(0.0, 0.0, R), nsel=int(sel.sum()))
    return tell.model(wo, sd, sw, R), res


def frame(w, f, ref, lo=5200.0, hi=5400.0):
    """Decide whether a spectrum has vacuum or air wavelengths, by CCF against a vacuum reference.

    Air wavelengths read as vacuum appear blueshifted by about 83 km/s; if so they are converted.

    Parameters
    ----------
    w, f : numpy.ndarray
        Wavelengths (A) and normalized flux.
    ref : tuple of numpy.ndarray
        Vacuum reference (wavelength in A, flux), e.g. the IAG flux atlas.
    lo, hi : float, optional
        Range used (A). Default 5200-5400.

    Returns
    -------
    w : numpy.ndarray
        Vacuum wavelengths (A).
    info : dict
        ``dv_raw``/``cc_raw`` before, ``dv``/``cc`` after any conversion, and ``converted`` if one was made.
    """
    v, c = xcorr(w, f, ref[0], ref[1], lo, hi, 120.0)
    info = dict(dv_raw=v, cc_raw=c)
    if abs(v + 83.0) < 15:          # air wavelengths read as vacuum appear blueshifted by ~83 km/s
        w = air2vac(w); info["converted"] = "air->vac"
        v, c = xcorr(w, f, ref[0], ref[1], lo, hi, 5.0)
    info.update(dv=v, cc=c)
    return w, info

def wave_qa(w, f, ref, lo, hi, step=50.0, ok=None):
    """Velocity offset of a spectrum against a reference in wavelength chunks.

    Parameters
    ----------
    w, f : numpy.ndarray
        Wavelengths (A) and normalized flux.
    ref : tuple
        ``(wave, flux)`` or ``(wave, flux, ok)``; masked pixels are set to 1.
    lo, hi : float
        Range (A).
    step : float, optional
        Chunk width (A). Default 50.
    ok : numpy.ndarray of bool or None, optional
        Good pixels of the spectrum.

    Returns
    -------
    numpy.ndarray
        Shape (nchunk, 3): chunk center (A), velocity (km/s), CCF peak.
    """
    out = []
    f = np.where(ok, f, 1.0) if ok is not None else f
    rf = np.where(ref[2], ref[1], 1.0) if len(ref) > 2 else ref[1]
    for a in np.arange(lo, hi - step + 1e-6, step):
        v, c = xcorr(w, f, ref[0], rf, a, a + step, 3.0, dv=0.05)
        out.append((a + step / 2, v, c))
    return np.array(out)


def save(fn, **kw):
    """Write a compressed npz atomically (to ``fn + '.tmp.npz'``, then renamed).

    Parameters
    ----------
    fn : str
        Output file name (ending in ``.npz``).
    **kw
        Arrays to store.
    """
    np.savez_compressed(fn + ".tmp.npz", **kw); os.replace(fn + ".tmp.npz", fn)

"""PEPSI stellar library (Strassmeier+2018, Paper II): one deep co-added spectrum per star (blue + red arms, several
nights), continuum-normalized by the PEPSI team (cont_v2), AIR wavelengths already in the stellar rest frame (an RV of
-83 km/s, the air/vacuum offset, results if they are read as vacuum; the Paper I solar files are vacuum), no BERV.

Per star: (1) tellurics: SkyCalc model with velocity (wide search; the co-adds are not in the telluric frame),
dry scale, H2O and width fitted (sema.obs.solar.fit_tell); pixels with T < TCUT masked, T < 0.995 divided out;
(2) RV by CCF against the Arcturus template (air); (3) air wavelengths, stellar rest frame; (4) our pseudo-continuum
(as for the ESO products; PEPSI's own normalization kept as flux_pepsi); (5) wavelength QA: 30 A chunks vs template.
Output data/obs/<key>_PEPSI.npz with the same keys as the ESO products."""
import os, json, numpy as np
from astropy.io import fits
from .reduce import (vac2air, air2vac, Telluric, continuum, ccf, ccf2, template_for, CL, TCUT, BAD, TELL, TCOR, NOCONT)
from .solar import fit_tell

def read(fn):
    """Read one PEPSI library spectrum.

    Parameters
    ----------
    fn : str
        FITS file.

    Returns
    -------
    w : numpy.ndarray
        Air wavelengths (A), stellar rest frame.
    f : numpy.ndarray
        Flux normalized by the PEPSI team (cont_v2).
    e : numpy.ndarray
        Error (square root of the variance column).
    m : numpy.ndarray of bool
        PEPSI mask.
    meta : dict
        Header information (object, RV, date, exposure time, co-added files).
    """
    h = fits.open(fn); d = h[1].data; H = h[0].header
    w = np.asarray(d["Arg"], float); f = np.asarray(d["Fun"], float); v = np.asarray(d["Var"], float)
    m = np.asarray(d["Mask"], bool)
    meta = dict(file=os.path.basename(fn), object=H.get("OBJECT"), radvel_hdr=H.get("RADVEL"), date_obs=H.get("DATE-OBS"),
                exptime=H.get("EXPTIME"), numfiles=H.get("NUMFILES"),
                files=[H.get(f"FILE{i}") for i in range(int(H.get("NUMFILES") or 0))])
    return w, f, np.sqrt(np.clip(v, 0, None)), m, meta

def reduce_one(fn, key, name, outdir, tell, T):
    """Reduce one PEPSI library spectrum to the SEMA product format.

    Fits and corrects tellurics, measures the residual RV against the Arcturus template, renormalizes with the SEMA
    pseudo-continuum and runs the wavelength QA (30 A chunks).

    Parameters
    ----------
    fn : str
        PEPSI FITS file.
    key : str
        Star key used in the output name (e.g. a HIP identifier).
    name : str
        Common name of the star.
    outdir : str
        Output directory; writes ``<outdir>/<key>_PEPSI.npz`` atomically, with the same keys as the ESO products
        plus ``flux_pepsi``.
    tell : sema.obs.reduce.Telluric
        Telluric model.
    T : dict
        Templates from :func:`sema.obs.reduce.load_templates`.

    Returns
    -------
    dict
        Metadata (telluric fit, RV, QA statistics, S/N, mask bits).
    """
    w, f, e, m, meta = read(fn)
    meta.update(star=key, name=name, inst="PEPSI")
    good = np.isfinite(f) & np.isfinite(e) & (e > 0) & ~m & (f > -0.05) & (f < 2.0)
    wv = air2vac(w)                       # vacuum, for the telluric model
    Tm, tr = fit_tell(tell, wv, np.where(good, f, 1.0), good, vmax=250.0)
    meta["tell"] = tr
    mask = np.where(good, 0, BAD).astype(np.uint8)
    mask |= np.where(Tm < TCUT, TELL, 0).astype(np.uint8)
    cor = (Tm >= TCUT) & (Tm < 0.995)
    mask |= np.where(cor, TCOR, 0).astype(np.uint8)
    fc = np.where(cor, f / np.maximum(Tm, 1e-3), f); ec = np.where(cor, e / np.maximum(Tm, 1e-3), e)
    # RV against the Arcturus template (air)
    wa = w
    ok = (mask & (BAD | TELL)) == 0
    tpl = template_for(wa, T)
    sel = ok & (wa > 5000) & (wa < 6800)
    xw, xf = wa[sel][::3], fc[sel][::3]
    rv, cc = ccf2(xw, xf, np.ones(len(xw), bool), *tpl, vmax=50.0)
    meta["rv_note"] = "residual RV of the rest-frame co-add vs the Arcturus template (template zero point ~ +0.25 km/s)"
    meta.update(rv=rv, rv_cc=cc)
    wr = wa / (1 + (rv if np.isfinite(rv) else 0.0) / CL)
    c = continuum(wr, fc, ok & np.isfinite(fc), binv=250.0)
    fn_ = fc / c if c is not None else fc
    en_ = ec / c if c is not None else ec
    # QA chunks vs template
    W, DV = [], []
    okq = ((mask & (BAD | TELL)) == 0) & np.isfinite(fn_)
    tw = tpl[0]
    for a in np.arange(max(wr.min(), tw[0]), min(wr.max(), tw[-1]) - 30, 30.0):
        s = okq & (wr >= a) & (wr < a + 30)
        if s.sum() < 300:
            continue
        v, cq = ccf(wr[s], fn_[s], np.ones(s.sum(), bool), *tpl, np.arange(-4, 4.001, 0.05))
        if np.isfinite(v) and cq > 0.5:
            W.append(a + 15); DV.append(v)
    W, DV = np.array(W), np.array(DV)
    meta.update(wq_median=float(np.median(DV)) if len(DV) else np.nan, wq_rms=float(np.std(DV)) if len(DV) else np.nan,
                frac_tell_masked=float(np.mean((mask & TELL) > 0)), frac_tell_corrected=float(np.mean((mask & TCOR) > 0)),
                snr_median=float(np.nanmedian((fn_ / en_)[okq & (wr > 5500) & (wr < 6500)])), tcut=TCUT,
                mask_bits=dict(bad=BAD, telluric=TELL, tell_corrected=TCOR, clipped=8, no_continuum=NOCONT),
                wave="air, stellar rest frame (A)", flux="our pseudo-continuum, telluric-corrected; flux_pepsi: PEPSI cont_v2")
    os.makedirs(outdir, exist_ok=True)
    out = os.path.join(outdir, f"{key}_PEPSI.npz")
    np.savez_compressed(out + ".tmp.npz", wave=wr, flux=fn_.astype(np.float32), err=en_.astype(np.float32), mask=mask,
                        tell=Tm.astype(np.float32), seg=np.zeros(len(wr), np.int16), flux_pepsi=fc.astype(np.float32),
                        wq_w=W, wq_dv=DV, wq_src=np.zeros(len(W), int), meta=json.dumps(meta, default=float))
    os.replace(out + ".tmp.npz", out)
    return meta

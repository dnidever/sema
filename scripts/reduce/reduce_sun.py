"""Reduce the solar atlases. usage: reduce_sun.py ROOT   (ROOT = .../sema; writes ROOT/data/obs/sun/*.npz and qa)."""
import sys, os, json, numpy as np
ROOT = sys.argv[1]; sys.path.insert(0, os.path.join(ROOT, "code"))
from sema.obs import solar as S
from sema.obs.reduce import Telluric, vac2air, BAD, TELL
raw = os.path.join(ROOT, "data/raw/solar"); out = os.path.join(ROOT, "data/obs/sun"); os.makedirs(out, exist_ok=True)
tell = Telluric(os.path.join(ROOT, "data/telluric"))
summary = {}

def finish(name, w, f, e, extra_bad, meta, ref, fit_t=True, qa=(4300, 7900)):
    """Finish one solar product: frame check, noise, tellurics, mask and wavelength QA.

    Parameters
    ----------
    name : str
        Product name (key in the summary).
    w, f : numpy.ndarray
        Wavelengths (A) as delivered and normalized flux.
    e : numpy.ndarray or None
        Errors; None: estimated with ``noise_est``.
    extra_bad : numpy.ndarray of bool
        Additional bad pixels.
    meta : dict
        Metadata (updated in place and stored in the summary).
    ref : tuple
        Vacuum reference ``(wave, flux, ok)`` (the IAG flux atlas).
    fit_t : bool, optional
        Fit the telluric model (False for an already corrected product). Default True.
    qa : tuple of float, optional
        Wavelength range of the QA chunks (A). Default (4300, 7900).

    Returns
    -------
    tuple
        ``(air wavelengths (A), flux, error, mask, telluric transmission, QA array)``.
    """
    good = np.isfinite(f) & (f > -0.05) & (f < 1.5) & ~extra_bad
    w, fi = S.frame(w, np.where(good, f, 1.0), ref[:2]); meta["frame"] = fi
    if e is None:
        e, k = S.noise_est(w, np.where(good, f, 1.0))
        meta["err"] = f"estimated: noise per FTS resolution element (0.024 cm-1, {k} pixels), from second differences"
    good &= np.isfinite(e) & (e > 0)
    if fit_t:
        T, tr = S.fit_tell(tell, w, np.where(good, f, 1.0), good)
    else:
        T, tr = np.ones(len(w)), dict(note="telluric-corrected product")
    meta["telluric"] = tr
    mask = np.where(good, 0, BAD).astype(np.uint8) | np.where(T < S.TSUN, TELL, 0).astype(np.uint8)
    q = S.wave_qa(w, f, ref, max(qa[0], w[0] + 5), min(qa[1], w[-1] - 5), ok=(mask == 0))
    meta["wq_median"] = float(np.median(q[:, 1])); meta["wq_rms"] = float(np.std(q[:, 1]))
    meta["frac_tell_masked"] = float(np.mean(T < S.TSUN))
    meta["wave"] = "air (A), atlas frame (as delivered: solar lines include gravitational redshift and convective shifts)"
    meta["mask_bits"] = {"bad": BAD, f"telluric_T<{S.TSUN}": TELL}
    print(name, json.dumps({k: meta[k] for k in ("frame", "telluric", "wq_median", "wq_rms", "frac_tell_masked")}, default=float), flush=True)
    summary[name] = meta
    return vac2air(w), f, e, mask, T, q

# reference: IAG flux atlas V1 (vacuum by construction)
wr, fr, _, _ = S.read_iag_flux(raw)
ref = (wr, fr)
fn = os.path.join(out, "sun_iag_flux.npz")
w, f, e, m, T, q = finish("iag_flux", wr, fr, None, np.zeros(len(wr), bool), dict(product="IAG flux atlas V1, Reiners+2016"), ref)
S.save(fn, wave=w, flux=f.astype(np.float32), err=e.astype(np.float32), mask=m, tell=T.astype(np.float32), wq=q,
       meta=json.dumps(summary["iag_flux"], default=float))
ref = (wr, fr, m == 0)          # later products are checked against the telluric-masked flux atlas
iag_flux_T = (w, T, f)

wt, ft, et, mt = S.read_telfree(raw)
w, f, e, m, T, q = finish("telfree", wt, ft, et, (ft <= 0) | (mt["flags"] > 0), dict(product="IAG telluric-free flux atlas, Baker+2020",
                          flags="flags>0 marked bad"), ref, fit_t=False, qa=(5050, 10500))
# telluric model check: the empirical transmission iag_flux / telfree vs the fitted SkyCalc model of iag_flux
wf, Tf, ff = iag_flux_T
o = (wf > w[0]) & (wf < w[-1]) & (wf > 5050) & (wf < 10500)
ratio = ff[o] / np.interp(wf[o], w, np.where(m == 0, f, np.nan))
from scipy.ndimage import median_filter
cont = median_filter(np.nan_to_num(ratio, nan=1.0), 20001)          # slow normalization differences
Te = ratio / cont
fin = np.isfinite(Te)
deep = fin & (Te < 0.98)
chk = dict(n_emp_T_lt_0p98=int(deep.sum()), frac_caught_by_mask=float(np.mean(Tf[o][deep] < S.TSUN)),
           frac_mask_pixels_with_emp_T_gt_0p995=float(np.mean(Te[fin & (Tf[o] < S.TSUN)] > 0.995)),
           rms_emp_minus_model_where_model_lt_0p99=float(np.nanstd((Te - Tf[o])[fin & (Tf[o] < 0.99)])))
summary["telluric_check"] = chk; print("telluric check", chk, flush=True)
S.save(os.path.join(out, "sun_iag_telfree.npz"), wave=w, flux=f.astype(np.float32), err=e.astype(np.float32), mask=m, tell=T.astype(np.float32),
       wq=q, flags=mt["flags"].astype(np.float32), meta=json.dumps(summary["telfree"], default=float))

w23, f23, _, _ = S.read_iag23(raw)
w, f, e, m, T, q = finish("iag23", w23, f23, None, np.zeros(len(w23), bool), dict(product="IAG23 atlas (IAG solar-lib)"), ref)
S.save(os.path.join(out, "sun_iag23.npz"), wave=w, flux=f.astype(np.float32), err=e.astype(np.float32), mask=m, tell=T.astype(np.float32), wq=q,
       meta=json.dumps(summary["iag23"], default=float))

# PEPSI: three days, put each on the vacuum frame, align to the first, co-add on day 1's grid (inverse variance)
P = S.read_pepsi(raw)
ws = []
for fnm, w, f, e, mk in P:
    wv, fi = S.frame(w, f, ref); ws.append((fnm, wv, f, e, mk, fi))
g = ws[0][1]; num = np.zeros(len(g)); den = np.zeros(len(g)); days = []
for fnm, wv, f, e, mk, fi in ws:
    v = S.xcorr(wv, f, ws[0][1], ws[0][2], 5200, 6200, 3.0, dv=0.05)[0] if fnm != ws[0][0] else 0.0
    wv = wv / (1 + v / S.CL)
    ok = np.isfinite(f) & np.isfinite(e) & (e > 0) & ~mk
    fi_ = np.interp(g, wv, np.where(ok, f, np.nan)); ei = np.interp(g, wv, np.where(ok, e, np.nan))
    o = np.isfinite(fi_) & np.isfinite(ei)
    num[o] += fi_[o] / ei[o] ** 2; den[o] += 1 / ei[o] ** 2
    days.append(dict(file=fnm, frame=fi, dv_to_day1=v))
fp = np.where(den > 0, num / np.maximum(den, 1e-30), np.nan); ep = np.where(den > 0, 1 / np.sqrt(np.maximum(den, 1e-30)), np.nan)
w, f, e, m, T, q = finish("pepsi", g, fp, ep, den <= 0, dict(product="PEPSI Sun-as-a-star, Strassmeier+2018, 3 days", days=days), ref,
                          qa=(4100, 9000))
S.save(os.path.join(out, "sun_pepsi.npz"), wave=w, flux=f.astype(np.float32), err=e.astype(np.float32), mask=m, tell=T.astype(np.float32), wq=q,
       meta=json.dumps(summary["pepsi"], default=float))

# CLV: 14 mu on one grid
F, E, M, TT, Q, metas = [], [], [], [], [], []
for mu in S.MUS:
    wc, fc, _, mm = S.read_clv(raw, mu)
    w, f, e, m, T, q = finish(f"clv_mu{mu}", wc, fc, None, np.zeros(len(wc), bool), dict(product="IAG CLV, Ellwarth+2023", **mm), ref)
    if F and len(w) != len(F[0][0]):
        f, e, m, T = (np.interp(F[0][0], w, x) for x in (f, e, m.astype(float), T)); m = m.astype(np.uint8); w = F[0][0]
    F.append((w, f)); E.append(e); M.append(m); TT.append(T); Q.append(q); metas.append(summary[f"clv_mu{mu}"])
S.save(os.path.join(out, "sun_iag_clv.npz"), wave=F[0][0], mu=np.array([float(x) for x in S.MUS]),
       flux=np.array([x[1] for x in F], np.float32), err=np.array(E, np.float32), mask=np.array(M, np.uint8),
       tell=np.array(TT, np.float32), wq=np.array(Q), meta=json.dumps(metas, default=float))

# noise check: mu 1.00 vs 0.99 (nearly the same spectrum), difference binned like the estimate
zc = np.load(os.path.join(out, "sun_iag_clv.npz"))
w = zc["wave"]; k = 8; s = (w > 6000) & (w < 6100)
d = (zc["flux"][0][s] - zc["flux"][1][s]); n = len(d) // k * k; db = d[:n].reshape(-1, k).mean(1)
dd = db - np.convolve(db, np.ones(25) / 25, mode="same")
summary["noise_check_6000_6100"] = dict(est_err_mu1=float(np.median(zc["err"][0][s])), est_err_mu099=float(np.median(zc["err"][1][s])),
                                        rms_diff_binned_over_sqrt2=float(1.4826 * np.median(np.abs(dd[30:-30])) / np.sqrt(2)))
print("noise check", summary["noise_check_6000_6100"], flush=True)
# products comparison: which does IAG23 match, flux or disk center?
z23 = np.load(os.path.join(out, "sun_iag23.npz")); zc = np.load(os.path.join(out, "sun_iag_clv.npz")); zf = np.load(os.path.join(out, "sun_iag_flux.npz"))
cmp = {}
for lo, hi in ((5200, 5300), (6100, 6200)):
    s = (z23["wave"] > lo) & (z23["wave"] < hi)
    a = z23["flux"][s]
    cmp[f"{lo}"] = dict(rms_vs_mu1=float(np.std(a - np.interp(z23["wave"][s], zc["wave"], zc["flux"][0]))),
                        rms_vs_flux=float(np.std(a - np.interp(z23["wave"][s], zf["wave"], zf["flux"]))))
summary["iag23_vs"] = cmp; print("iag23 comparison", cmp)
json.dump(summary, open(os.path.join(out, "summary.json"), "w"), indent=1, default=float)
print("done")

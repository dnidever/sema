"""Reduce the NSO/KPNO disk-centre FTS atlases: Wallace, Hinkle & Livingston (1993) photospheric atlas 7350-11230 A
(files ph*, dir nso_niratl) and the 1.1-1.8 um pages (files wn*, dir nso_photatl).
usage: reduce_nso.py ROOT   -> ROOT/data/obs/sun/sun_nso_dc.npz (+ entry in nso_summary.json)
Columns: vacuum wavenumber, solar component (telluric separated by NSO), atmospheric component, observed.
We keep the solar component, the main 25 cm-1 of each page, mask -1 fills, flag pixels where the atmospheric
component T < 0.99 (bit TELL; the separated solar spectrum is less certain there) and T < 0.5 as bad, divide by our
pseudo-continuum, estimate noise per resolution element, and check the wavelength scale against IAG disk centre.
NOTE: the CCF checks below (dv_vs_iag_*) are unreliable here (low correlation over masked 100-200 A chunks, values
near -2 km/s); line-minimum matching gives NSO - IAG(mu=1) = -0.21 km/s (MAD 0.16, 151 lines, 7350-7990 A)."""
import sys, os, re, glob, json, numpy as np
ROOT = sys.argv[1]; sys.path.insert(0, os.path.join(ROOT, "code"))
from sema.obs import solar as S
from sema.obs.reduce import vac2air, continuum, BAD, TELL
raw = os.path.join(ROOT, "data/raw/solar"); out = os.path.join(ROOT, "data/obs/sun")
sig, fs, ts, src = [], [], [], []
for d, pat in (("nso_niratl", "ph"), ("nso_photatl", "wn")):
    for fn in sorted(glob.glob(os.path.join(raw, d, pat + "*"))):
        s0 = float(re.sub(r"\D", "", os.path.basename(fn)))
        rows = [l.split() for l in open(fn)]
        c0 = float(rows[0][0]) if len(rows[0]) == 3 else 1.0
        a = np.array([r[:4] for r in rows if len(r) >= 4], float)
        m = (a[:, 0] >= s0) & (a[:, 0] < s0 + 25)
        sig.append(a[m, 0]); fs.append(np.where(a[m, 1] > -0.5, a[m, 1] / c0, np.nan)); ts.append(a[m, 2])
        src.append(np.full(m.sum(), 0 if pat == "ph" else 1, np.int8))
sig, f, T, src = (np.concatenate(x) for x in (sig, fs, ts, src))
o = np.argsort(1e8 / sig); wv = (1e8 / sig)[o]; f, T, src = f[o], T[o], src[o]
_, u = np.unique(wv, return_index=True); wv, f, T, src = wv[u], f[u], T[u], src[u]
good = np.isfinite(f) & (f > 0.0) & (f < 2.0) & (T > 0.5)
c = continuum(wv, f, good, binv=250.0)
fn_ = f / c
good &= np.isfinite(fn_) & (fn_ < 1.3)
e, k = S.noise_est(wv, np.where(good, fn_, 1.0), res=0.02)
mask = np.where(good, 0, BAD).astype(np.uint8) | np.where(T < S.TSUN, TELL, 0).astype(np.uint8)
w = vac2air(wv)
meta = dict(product="NSO/KPNO FTS disk-centre atlases (Wallace, Hinkle & Livingston 1993; 1.1-1.8 um pages)",
            acknowledgement="NSO/Kitt Peak FTS data used here were produced by NSF/NOAO.",
            wave="air (A), atlas frame", flux="NSO solar component / our pseudo-continuum (250 km/s bins, 92nd pct)",
            err=f"estimated: noise per 0.02 cm-1 ({k} pixels), from second differences",
            mask_bits={"bad": BAD, f"atm_T<{S.TSUN}": TELL}, range=[float(w[0]), float(w[-1])],
            frac_bad=float(np.mean(mask & BAD > 0)), frac_tell=float(np.mean(mask & TELL > 0)))
# wavelength scale vs IAG disk centre (7400-7950 A, both air) and IAG flux atlas (8000-10400 A)
zc = np.load(os.path.join(out, "sun_iag_clv.npz")); zf = np.load(os.path.join(out, "sun_iag_flux.npz"))
fc = np.where(zc["mask"][0] == 0, zc["flux"][0], 1.0); ff = np.where(zf["mask"] == 0, zf["flux"], 1.0)
fq = np.where(mask == 0, fn_, 1.0)
meta["dv_vs_iag_mu1"] = [S.xcorr(w, fq, zc["wave"], fc, a, a + 100, 3.0, dv=0.02) for a in range(7400, 7950, 100)]
meta["dv_vs_iag_flux"] = [S.xcorr(w, fq, zf["wave"], ff, a, a + 200, 3.0, dv=0.02) for a in range(8000, 10400, 400)]
for kk in ("dv_vs_iag_mu1", "dv_vs_iag_flux"):
    meta[kk] = [[float(v), float(cc)] for v, cc in meta[kk]]
# S/N in clean continuum per band
snr = {}
for lo, hi in ((7400, 9000), (9800, 11000), (11500, 13000), (15000, 17500)):
    m = (w > lo) & (w < hi) & (mask == 0)
    snr[f"{lo}-{hi}"] = float(np.median(1 / e[m])) if m.any() else None
meta["snr_median"] = snr
print(json.dumps(meta, indent=1, default=float))
S.save(os.path.join(out, "sun_nso_dc.npz"), wave=w, flux=fn_.astype(np.float32), err=e.astype(np.float32), mask=mask,
       tell=T.astype(np.float32), src=src, meta=json.dumps(meta, default=float))
json.dump(meta, open(os.path.join(out, "nso_summary.json"), "w"), indent=1, default=float)

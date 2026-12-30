"""Compare one synthesized model (synth_windows.py output) with the solar observations.
usage: compare_obs.py ROOT SYN.npz OUT.npz
For each of the 14 IAG mu spectra and the IAG flux atlas: per window a velocity shift (+-2 km/s; 1D models have no
convective shifts) and a continuum scale; one Gaussian broadening (FWHM, km/s; macroturbulence + instrument) per
spectrum, chosen on a grid to minimize the total chi^2. Per window: obs = c + b (model - 1), a continuum level c and a
line-strength factor a = b / c fitted together over all good pixels (log10 a is what fit_joint.py uses; a continuum
fitted to the line cores alone absorbs line-strength changes). Per-line EWs and depths are kept for diagnostics.
env CONT=pix (wide windows): as compare_flux.py, the continuum is also fitted to the window's continuum pixels (model
broadened to 3 km/s > 1 - CTOL), linear in wavelength, and the EWs (+-HALF) are measured against it."""
import sys, os, json, numpy as np, pandas as pd
from scipy.ndimage import gaussian_filter1d
ROOT, SYN, OUT = sys.argv[1:4]; HALF = float(sys.argv[4]) if len(sys.argv) > 4 else 0.3
CL = 299792.458
z = np.load(SYN); W = z["windows"]; mus = z["mus"]
L = pd.read_csv(os.path.join(ROOT, "data/linelists/sun_lines.csv")); L = L[L.tell_free].reset_index(drop=True)
clv = np.load(os.path.join(ROOT, "data/obs/sun/sun_iag_clv.npz")); fx = np.load(os.path.join(ROOT, "data/obs/sun/sun_iag_flux.npz"))
DV = 0.1                                       # km/s grid for broadening
def resamp(w, f, g):
    """Linear interpolation of (w, f) onto the grid g (A)."""
    return np.interp(g, w, f)
def lngrid(a, b):
    """Uniform ln-lambda grid from a to b (A) with step ``DV`` (km/s)."""
    return np.exp(np.arange(np.log(a), np.log(b), DV / CL))
spectra = [(f"mu{m:.2f}", clv["wave"], clv["flux"][k], clv["mask"][k], "I", k) for k, m in enumerate(mus)]
spectra.append(("flux", fx["wave"], fx["flux"], fx["mask"], "F", None))
FW = np.arange(0.0, 6.01, 0.25)                 # Gaussian FWHM grid (km/s)
VS = np.arange(-2.0, 2.001, 0.05)
PIX = os.environ.get("CONT", "") == "pix"; CTOL = float(os.environ.get("CTOL", "0.01"))
def linfit_pix(p, m2):
    """Window fit with continuum pixels: obs = c0 + c1 t + b (model - 1).

    Uses the near-line pixels and the window's continuum pixels; the continuum pixels are 3-sigma clipped once.

    Parameters
    ----------
    p : dict
        Window data: ``oball`` (observed flux on the window grid), ``cp`` (continuum-pixel mask), ``near``
        (near-line mask), ``t`` (normalized wavelength coordinate for the linear continuum term).
    m2 : numpy.ndarray
        Broadened model on the window grid.

    Returns
    -------
    c : numpy.ndarray
        Fitted continuum at every pixel.
    a : float
        Line-strength factor b / mean(c) over the near-line pixels.
    ea : float
        Its 1-sigma error.
    chi2 : float
        Sum of squared residuals in the near-line pixels.
    """
    ok = np.isfinite(p["oball"]); cp = p["cp"].copy(); f = ok & p["near"]
    for it in range(2):
        sel = f | cp; ts = p["t"] if cp.sum() >= 20 else 0 * p["t"]
        X = np.vstack([np.ones(sel.sum()), ts[sel], m2[sel] - 1]).T
        q, *_ = np.linalg.lstsq(X, p["oball"][sel], rcond=None); r = p["oball"] - (q[0] + q[1] * ts + q[2] * (m2 - 1))
        if it == 0:
            cp &= np.abs(r) < 3 * np.std(r[sel])
    cov = np.linalg.pinv(X.T @ X) * np.mean(r[sel] ** 2); c = q[0] + q[1] * ts; cm = float(np.mean(c[f]))
    return c, float(q[2] / cm), float(np.sqrt(cov[2, 2]) / abs(cm)), float(np.sum(r[f] ** 2))
def linfit(ob, m2):
    """obs = c + b (m2 - 1) over the window: continuum c and line-strength factor a = b / c, fitted together
    (the continuum cannot absorb line strength: it also has to match the window's continuum-like pixels)."""
    f = np.isfinite(ob); X = np.vstack([np.ones(f.sum()), m2[f] - 1]).T
    (c, b), *_ = np.linalg.lstsq(X, ob[f], rcond=None); r = ob[f] - X @ [c, b]
    cov = np.linalg.inv(X.T @ X) * np.mean(r ** 2)
    a = b / c; ea = np.sqrt(cov[1, 1]) / abs(c)
    return float(c), float(a), float(ea), float(np.sum(r ** 2))
res = {}
for name, wo, fo, mo, kind, k in spectra:
    per = []                                    # per window: model on grid for each FWHM, observed
    for i, (a, b) in enumerate(W):
        g = lngrid(a, b)
        if kind == "I":
            ms = resamp(z[f"w{i}_wave"], z[f"w{i}_I"][:, k], g)
        else:
            ms = resamp(z[f"w{i}_fwave"], z[f"w{i}_F"], g)
        s = (wo > a - 1) & (wo < b + 1)
        if s.sum() < 50:
            per.append(None); continue
        ob = np.interp(g, wo[s], np.where(mo[s] == 0, fo[s], np.nan))
        lines = L[(L.wave_air > a) & (L.wave_air < b)]
        core = np.zeros(len(g), bool)
        for x in lines.wave_air:
            core |= np.abs(g - x) < 0.25
        near = np.zeros(len(g), bool)
        for x in lines.wave_air:
            near |= np.abs(g - x) < HALF            # fit only near the selected lines (same mask in fit_joint.py)
        oball = ob.copy(); ob = np.where(near, ob, np.nan)
        per.append(dict(g=g, ms=ms, ob=ob, core=core & np.isfinite(ob), lines=lines.index.values, oball=oball, near=near,
                        t=(g - g.mean()) / (g[-1] - g[0]),
                        cp=np.isfinite(oball) & ~near & (gaussian_filter1d(ms, 3.0 / 2.3548 / DV) > 1 - CTOL)))
    LF = (lambda p, m2: linfit_pix(p, m2)) if PIX else (lambda p, m2: linfit(p["ob"], m2))
    chi = np.zeros(len(FW)); best = {}
    for j, fw in enumerate(FW):
        sig = fw / 2.3548 / DV
        for i, p in enumerate(per):
            if p is None or np.isfinite(p["ob"]).sum() < 20:
                continue
            mb = gaussian_filter1d(p["ms"], sig) if sig > 0 else p["ms"]
            c2 = [LF(p, np.interp(p["g"], p["g"] * (1 + v / CL), mb))[3] for v in VS]
            iv = int(np.argmin(c2)); chi[j] += c2[iv]; best[(j, i)] = (VS[iv], c2[iv])
    jb = int(np.argmin(chi)); fw = FW[jb]; sig = fw / 2.3548 / DV
    rows, wins = [], []
    for i, p in enumerate(per):
        if p is None or (jb, i) not in best:
            continue
        v = best[(jb, i)][0]
        mb = gaussian_filter1d(p["ms"], sig) if sig > 0 else p["ms"]
        m2 = np.interp(p["g"], p["g"] * (1 + v / CL), mb)
        c, a, ea, c2 = LF(p, m2); cv = np.broadcast_to(c, p["g"].shape)
        wins.append(dict(win=i, dv=float(v), c=float(np.mean(cv[p["near"]])), ncont=int(p["cp"].sum()), a=a, ea=ea, rms=float(np.sqrt(c2 / np.isfinite(p["ob"]).sum())),
                         lines=[int(l) for l in p["lines"]], depth_mod=float(1 - m2.min())))
        dlam = np.gradient(p["g"])
        for li in p["lines"]:
            x = L.wave_air[li] * (1 + v / CL); s = np.abs(p["g"] - x) < (HALF if PIX else 0.25); c = cv[s]
            obl = p["oball"] if PIX else p["ob"]       # PIX: the shifted line window may reach past the (rest-frame) mask
            if s.sum() < 5 or not np.isfinite(obl[s]).all():
                continue
            rows.append(dict(line=int(li), win=i, dv=v, scale=float(np.mean(c)),
                             depth_obs=float(1 - np.min(obl[s] / c)), depth_mod=float(1 - np.min(m2[s])),
                             ew_obs=float(np.sum((1 - obl[s] / c) * dlam[s]) * 1e3), ew_mod=float(np.sum((1 - m2[s]) * dlam[s]) * 1e3),
                             rms=float(np.sqrt(np.nanmean((obl[s] / c - m2[s]) ** 2)))))
    res[name] = dict(fwhm=float(fw), half=HALF, cont="pix" if PIX else "joint", chi=chi.tolist(), rows=rows, wins=wins)
    la = np.log10(np.clip([w["a"] for w in wins], 1e-3, None))
    print(f"{name:7s} FWHM {fw:4.2f} km/s  windows {len(wins)}  median log a {np.median(la):+.4f} std {np.std(la):.4f}", flush=True)
json.dump(res, open(OUT, "w"))

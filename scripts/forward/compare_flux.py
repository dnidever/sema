"""Compare a flux-only synthesis (synth_windows.py, MUS=none) with a reduced flux spectrum of a star (SEMA reduce
output: air, rest frame, normalized).
usage: compare_flux.py ROOT SYN.npz OBS.npz OUT.json [HALF=0.35]
Per window (of the selected lines): obs = c + b (model - 1), i.e. a continuum level c and a line-strength factor
a = b / c fitted together by linear least squares over all good pixels of the window, at a velocity shift found on a
grid. One Gaussian broadening (macroturbulence + rotation + instrument) for the whole spectrum minimizes the total
chi^2. log10(a) is the measurement the T(tau) fit uses (fit_joint.py measures a the same way on the node models).
Windows are dropped if a selected line has a flagged pixel within +-HALF (bad, telluric, clipped, no continuum,
telluric-corrected where the transmission is < 0.97). Per-line EWs (with the fitted continuum) are kept for diagnostics.
env CONT=pix (wide windows): the fit also uses the window's continuum pixels (broadened model > 1 - CTOL, default
0.01) and a linear continuum c0 + c1 t, so the level is set by real continuum, not by the line wings; one 3-sigma clip
of continuum pixels. EWs are measured against that continuum.
env CONT=env (M giants, no continuum pixels): c is fixed per window as the EPC-th percentile (default 95) of the
observed pixels over that of the broadened model, i.e. the observed pseudo-continuum is put on the model's
true-continuum scale; then only a is fitted (near-line pixels). EWs then include the TiO blanket in both."""
import sys, os, json, numpy as np, pandas as pd
from scipy.ndimage import gaussian_filter1d
ROOT, SYN, OBS, OUT = sys.argv[1:5]; HALF = float(sys.argv[5]) if len(sys.argv) > 5 else 0.35
CL = 299792.458; DV = 0.1
z = np.load(SYN); W = z["windows"]
L = pd.read_csv(os.path.join(ROOT, os.environ.get("LINES", "data/linelists/sun_lines.csv"))); L = L[L.tell_free].reset_index(drop=True)
LFIRST = int(os.environ.get("LFIRST", 0))
o = np.load(OBS, allow_pickle=True)
wo, fo, mo, to = o["wave"], o["flux"], o["mask"].astype(int), o["tell"]
bad = ((mo & (1 | 2 | 8 | 16)) > 0) | (((mo & 4) > 0) & (to < 0.97)) | ~np.isfinite(fo)
FW = np.arange(0.0, 14.01, 0.25); VS = np.arange(-3.0, 3.001, 0.05)
PIX = os.environ.get("CONT", "") == "pix"; ENV = os.environ.get("CONT", "") == "env"; CTOL = float(os.environ.get("CTOL", "0.01"))
EPC = float(os.environ.get("EPC", "95"))      # CONT=env: percentile of obs and broadened model that sets the level

def linfit(ob, m2, p=None):
    """Returns c (continuum, scalar or per pixel), a, ea, chi2. With CONT=pix, p carries near/t for the window."""
    if ENV and p is not None:                 # M giants: level fixed by the upper envelope (TiO leaves no continuum)
        ok = np.isfinite(p["oball"]); c = np.percentile(p["oball"][ok], EPC) / np.percentile(m2[ok], EPC)
        f = np.isfinite(ob); x = m2[f] - 1; yv = ob[f] / c - 1; a = float(np.dot(x, yv) / np.dot(x, x))
        r = yv - a * x; ea = float(np.sqrt(np.mean(r ** 2) / np.dot(x, x)))
        return float(c), a, ea, float(np.sum((r * c) ** 2))
    if not PIX or p is None:
        f = np.isfinite(ob); X = np.vstack([np.ones(f.sum()), m2[f] - 1]).T
        (c, b), *_ = np.linalg.lstsq(X, ob[f], rcond=None); r = ob[f] - X @ [c, b]
        cov = np.linalg.inv(X.T @ X) * np.mean(r ** 2)
        return float(c), float(b / c), float(np.sqrt(cov[1, 1]) / abs(c)), float(np.sum(r ** 2))
    ok = np.isfinite(p["oball"]); cp = p["cp"].copy(); f = ok & p["near"]
    for it in range(2):
        sel = f | cp; ts = p["t"] if cp.sum() >= 20 else 0 * p["t"]     # slope only with enough continuum
        X = np.vstack([np.ones(sel.sum()), ts[sel], m2[sel] - 1]).T
        q, *_ = np.linalg.lstsq(X, p["oball"][sel], rcond=None); r = p["oball"] - (q[0] + q[1] * ts + q[2] * (m2 - 1))
        if it == 0:
            rms = np.std(r[sel]); cp &= np.abs(r) < 3 * rms
    cov = np.linalg.pinv(X.T @ X) * np.mean(r[sel] ** 2); c = q[0] + q[1] * ts; cm = float(np.mean(c[f]))
    return c, float(q[2] / cm), float(np.sqrt(cov[2, 2]) / abs(cm)), float(np.sum(r[f] ** 2))    # chi2 over the line pixels only (fixed set)

per = []
for i, (a, b) in enumerate(W):
    if f"w{i}_F" not in z.files:
        per.append(None); continue
    g = np.exp(np.arange(np.log(a), np.log(b), DV / CL))
    s = (wo > a - 1) & (wo < b + 1)
    if s.sum() < 50:
        per.append(None); continue
    ob = np.interp(g, wo[s], fo[s]); bb = np.interp(g, wo[s], bad[s].astype(float)) > 0
    lines = L[(L.wave_air > a) & (L.wave_air < b)]
    lines = lines[lines.index >= LFIRST]          # LFIRST: measure only lines appended after this index (e.g. C/O windows)
    if PIX or ENV:                               # wide windows: drop only the affected lines
        lines = lines[[not bb[np.abs(g - x) < HALF].any() for x in lines.wave_air]]
        if not len(lines):
            per.append(None); continue
    elif any(bb[np.abs(g - x) < HALF].any() for x in lines.wave_air):
        per.append(None); continue
    near = np.zeros(len(g), bool)
    for x in lines.wave_air:
        near |= np.abs(g - x) < HALF                # fit only near the selected lines (same mask in fit_joint.py)
    per.append(dict(g=g, ms=np.interp(g, z[f"w{i}_fwave"], z[f"w{i}_F"]), ob=np.where(bb | ~near, np.nan, ob), lines=list(lines.index),
                    oball=np.where(bb, np.nan, ob), near=near, t=(g - g.mean()) / (g[-1] - g[0])))
    if PIX:      # continuum pixels: fixed per window, from the model broadened to a nominal 6 km/s
        ms6 = gaussian_filter1d(per[-1]["ms"], 6.0 / 2.3548 / DV); per[-1]["cp"] = ~bb & ~near & (ms6 > 1 - CTOL)

def best_v(p, mb):
    """Best velocity shift of the broadened model for one window.

    Parameters
    ----------
    p : dict
        Window data (``ob`` observed flux, ``g`` ln-lambda grid in A, plus what ``linfit`` needs).
    mb : numpy.ndarray
        Broadened model on ``p['g']``.

    Returns
    -------
    v : float
        Shift from the grid ``VS`` (km/s) that minimizes chi^2.
    chi2 : float
        chi^2 of the ``linfit`` at that shift.
    """
    c2 = [linfit(p["ob"], np.interp(p["g"], p["g"] * (1 + v / CL), mb), p)[3] for v in VS]
    iv = int(np.argmin(c2)); return VS[iv], c2[iv]
chi = np.zeros(len(FW))
for j, fw in enumerate(FW):
    sig = fw / 2.3548 / DV
    for p in per:
        if p is not None:
            chi[j] += best_v(p, gaussian_filter1d(p["ms"], sig) if sig > 0 else p["ms"])[1]
jb = int(np.argmin(chi)); fw = FW[jb]; sig = fw / 2.3548 / DV; wins, rows = [], []
for i, p in enumerate(per):
    if p is None:
        continue
    mb = gaussian_filter1d(p["ms"], sig) if sig > 0 else p["ms"]; v, _ = best_v(p, mb)
    m2 = np.interp(p["g"], p["g"] * (1 + v / CL), mb); c, a, ea, c2 = linfit(p["ob"], m2, p)
    cv = np.broadcast_to(c, p["g"].shape); ncont = int(p["cp"].sum()) if PIX else 0
    wins.append(dict(win=i, dv=float(v), c=float(np.mean(cv[p["near"]])), ncont=ncont, a=a, ea=ea, rms=float(np.sqrt(c2 / np.isfinite(p["ob"]).sum())),
                     lines=[int(l) for l in p["lines"]], depth_mod=float(1 - m2.min())))
    dl = np.gradient(p["g"])
    for li in p["lines"]:
        x = L.wave_air[li] * (1 + v / CL); obl = p["oball"] if (PIX or ENV) else p["ob"]
        s = (np.abs(p["g"] - x) < HALF) & np.isfinite(obl)
        rows.append(dict(line=int(li), win=i, dv=float(v), scale=float(np.mean(cv[s])), depth_obs=float(1 - np.nanmin(obl[s] / cv[s])),
                         depth_mod=float(1 - m2[s].min()), ew_obs=float(np.sum((1 - obl[s] / cv[s]) * dl[s]) * 1e3),
                         ew_mod=float(np.sum((1 - m2[s]) * dl[s]) * 1e3)))
la = np.log10(np.clip([w["a"] for w in wins], 1e-3, None))
print(f"FWHM {fw:.2f} km/s  windows {len(wins)}  median log a {np.median(la):+.4f}  std {np.std(la):.4f}  "
      f"median rms {np.median([w['rms'] for w in wins]):.4f}  median c {np.median([w['c'] for w in wins]):.4f}")
json.dump(dict(flux=dict(fwhm=float(fw), half=HALF, cont="pix" if PIX else ("env" if ENV else "joint"), chi=chi.tolist(), wins=wins, rows=rows)), open(OUT, "w"))

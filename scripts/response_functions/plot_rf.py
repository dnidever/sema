"""Response functions of the normalized Arcturus spectrum to T(tau). usage: plot_rf.py MODDIR BASEMOD OUT.png"""
import sys, glob, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
md, basemod, out = sys.argv[1:4]
CEN = np.round(np.arange(-5.0, 1.01, 0.25), 2)
L = open(basemod).read().splitlines(); n = int([l for l in L if "Number of depth points" in l][0].split()[0])
i0 = [k for k, l in enumerate(L) if "lgTauR" in l][0] + 1
lt = np.array([float(L[i0 + k].split()[1]) for k in range(n)])
dl = np.gradient(lt)
weff = np.array([np.sum(np.maximum(0, 1 - np.abs(lt - c) / 0.25) * dl) for c in CEN])   # dex covered by each hat
def smooth(w, f, fwhm_kms=4.5):
    # Gaussian in velocity on the (uniform ln-lambda) grid
    """Gaussian smoothing in velocity on a uniform ln-lambda grid.

    Parameters
    ----------
    w : numpy.ndarray
        Wavelengths (A), uniform in ln lambda.
    f : numpy.ndarray
        Flux.
    fwhm_kms : float, optional
        Gaussian FWHM (km/s). Default 4.5.

    Returns
    -------
    numpy.ndarray
        Smoothed flux.
    """
    dv = np.median(np.diff(np.log(w))) * 299792.458; s = fwhm_kms / 2.355 / dv
    k = np.exp(-0.5 * (np.arange(-int(4 * s) - 1, int(4 * s) + 2) / s) ** 2); k /= k.sum()
    return np.convolve(np.pad(f, len(k), mode="edge"), k, "same")[len(k):-len(k)]
B = np.load(f"{md}/base_spec.npz")
WIN = [("fe1weak", "Fe I 6151.6 (2.2 eV), 6159.4 (4.6 eV),\nCa I 6162.2 (strong), Fe I 6165.4 (4.1 eV)"),
       ("fe2", "Fe II 6516.1"), ("fe1strong", "Fe I 5269.5 (0.86 eV, strong)"),
       ("mgh", "MgH A-X lines"), ("mgb", "Mg I b 5167.3, 5172.7 (wings)"), ("ohband", "H band: OH, CO, Fe I")]
R = {}
for w, _ in WIN:
    wv = B[w + "_w"]; base = smooth(wv, B[w + "_f"] / B[w + "_c"])
    M = np.full((len(CEN), len(wv)), np.nan)
    for j in range(len(CEN)):
        try:
            P = np.load(f"{md}/p{j:02d}_spec.npz"); Q = np.load(f"{md}/m{j:02d}_spec.npz")
        except FileNotFoundError:
            continue
        fp = smooth(wv, np.interp(wv, P[w + "_w"], P[w + "_f"] / P[w + "_c"]))
        fm = smooth(wv, np.interp(wv, Q[w + "_w"], Q[w + "_f"] / Q[w + "_c"]))
        M[j] = (fp - fm) / 1.0 / weff[j]     # per +1% T over one dex of log tau
    M[0] = np.nan   # top bin lies only half inside the model
    R[w] = (wv, base, M)
fig = plt.figure(figsize=(22, 9.5))
gs = fig.add_gridspec(2, len(WIN), height_ratios=[1, 2.2], hspace=0.08, wspace=0.18)
for i, (w, title) in enumerate(WIN):
    wv, base, M = R[w]
    a = fig.add_subplot(gs[0, i]); a.plot(wv, base, "k", lw=1); a.set_title(title, fontsize=9); plt.setp(a.get_xticklabels(), visible=False)
    a.set_xlim(wv[0], wv[-1]); a.set_ylim(min(0, base.min() - 0.05), 1.05)
    if i == 0: a.set_ylabel("normalized flux")
    b = fig.add_subplot(gs[1, i], sharex=a)
    v = np.nanpercentile(np.abs(M), 99.5) or 1e-3
    im = b.pcolormesh(wv, CEN, M, cmap="RdBu_r", norm=TwoSlopeNorm(0, -v, v), shading="nearest")
    b.set_ylim(1.0, -4.62); b.set_xlabel("air wavelength (Å)")
    if i == 0: b.set_ylabel("log τ_Ross  (perturbed layer)")
    for y in (-3, -1): b.axhline(y, color="0.4", lw=0.5, ls=":")
    cb = fig.colorbar(im, ax=b, orientation="horizontal", pad=0.12, fraction=0.05); cb.ax.tick_params(labelsize=7)
fig.suptitle("Arcturus (GiantLayers 4286/1.66/−0.52/+0.25): response of the normalized spectrum to T(τ).  "
             "Colour = change in F/F_c for +1% T in a 1-dex layer at that depth (red: line weaker/flux up, blue: line deeper).  "
             "Smoothed to 4.5 km/s.", fontsize=10)
fig.savefig(out, dpi=105, bbox_inches="tight")
# depth sensitivity at single pixels: signed response, each curve scaled to its peak |value|
FEAT = [("fe1weak", 6159.39, "weak Fe I 6159.4 (4.6 eV), F=0.90", "C0", "-"),
        ("fe1weak", 6165.36, "Fe I 6165.4 (4.1 eV), F=0.49", "C1", "-"),
        ("fe1weak", 6151.62, "Fe I 6151.6 (2.2 eV), F=0.26", "C2", "-"),
        ("fe2", 6516.08, "Fe II 6516.1, F=0.67", "C3", "-"),
        ("fe1strong", 5269.54, "strong Fe I 5269.5 core, F=0.03", "C4", "-"),
        ("fe1strong", 5269.25, "strong Fe I 5269.5 inner wing", "C4", "--"),
        ("fe1weak", 6162.60, "Ca I 6162.2 red wing (+0.4 Å)", "C5", "--"),
        ("mgb", 5171.20, "Mg I b 5172.7 wing (-1.5 Å)", "C6", "--"),
        ("mgh", 5134.57, "MgH-dominated 5134.6", "C8", "-"),
        ("ohband", 15568.78, "OH 15568.8 (H band)", "C9", "-"),
        ("fe1weak", 6153.00, "'continuum' 6153.0, F=0.998", "0.5", ":")]
fig2, ax = plt.subplots(figsize=(8.5, 6.5))
for w, lam, lab, col, ls in FEAT:
    wv, base, M = R[w]; i = int(np.argmin(np.abs(wv - lam)))
    r = M[:, i]; r = r / np.nanmax(np.abs(r))
    ax.plot(r, CEN, color=col, ls=ls, lw=1.8, label=lab)
ax.axvline(0, color="0.5", lw=0.6); ax.set_ylim(1, -4.75); ax.set_xlim(-1.05, 1.05)
ax.set_xlabel("response of F/Fc to +T in that layer (scaled to peak |value|)\n+ : feature gets weaker (flux up)    − : feature gets deeper")
ax.set_ylabel("log τ_Ross"); ax.axhspan(-3, -1, color="0.92", zorder=0); ax.legend(fontsize=7.5, loc="lower left")
ax.set_title("Which depths each feature measures (Arcturus, GiantLayers model)", fontsize=10)
fig2.savefig(out.replace(".png", "_depths.png"), dpi=110, bbox_inches="tight")
np.savez(out.replace(".png", ".npz"), cen=CEN, **{f"{w}_{k}": v for w, (wv, base, M) in R.items() for k, v in (("w", wv), ("f", base), ("R", M))})
print("wrote", out)

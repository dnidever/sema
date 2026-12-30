"""Pick molecular features (MgH, TiO, CN, C2) that one molecule dominates, from the selection syntheses
(select_synth.py: all / atoms / atoms+one molecule, per reference star).
usage: select_lines.py ROOT MOLSELDIR OUT.csv
For each star the spectra are broadened (FWHM 7 km/s giants, 4 km/s dwarfs). Per molecule X: depth_X = N - X_only
(N = atoms only), total = 1 - A (A = everything). Candidates are local minima of A. In +-HALF around a candidate:
purity P = int(depth_X) / int(1 - A), EW = int(1 - A). A feature is kept if P >= PMIN_BEST and EW >= EWMIN in at least
one star and P >= PMIN_ALL in every star where EW >= 3 mA (so that no star measures mostly atoms under a molecule's
name; per-star flags ok_<star>: the fit uses a feature in a star only if its nearest reference star is ok). Features closer than SEP to each other (keep the deepest) or within EXCL of an atomic window are dropped.
Elow = that of the strongest line of X within +-0.08 A (strength gf exp(-E/kT), T = 3800 K).
Output columns follow sun_lines.csv (species, Element, Ion, wave_air, e_loggf, Elow, loggf, tell_free, ...) plus
per-star P/EW."""
import sys, os, glob, json, numpy as np, pandas as pd
from scipy.ndimage import gaussian_filter1d
ROOT, SD, OUT = sys.argv[1:4]
HALF, SEP, EXCL = 0.35, 0.75, 3.0
PMIN_BEST, PMIN_ALL, EWMIN = float(os.environ.get('PBEST', 0.75)), 0.55, 8.0
BAND = os.environ.get("BAND", "opt")            # opt | h (CRIRES+ H band: OH, CO, CN) | k (CRIRES+ K band: CO)
if BAND in ("h", "k"):                           # near-IR: same molecules and reference stars for H and K
    MOLS = dict(CO=608, OH=108, CN=607); PBEST = dict(CO=0.75, OH=0.75, CN=0.6)
    FW = dict(psiphe=7.0, alfcet=7.0, arcturus=7.0, epsind=4.5, epseri=4.5)
else:
    MOLS = dict(MgH=112, CN=607, C2=606, TiO=822)    # de-duplication priority order (TiO is everywhere in M giants)
    PBEST = dict(MgH=0.75, CN=0.6, C2=0.6, TiO=0.75)   # purity needed in the best star (CN/C2 never exceed ~0.65 here)
    FW = dict(psiphe=7.0, alftau=7.0, arcturus=7.0, **{"61cygb": 4.0}, sun=3.5)
CL = 299792.458; DV = 0.2
CH = None
def load(star, var):
    """Load one selection synthesis.

    Parameters
    ----------
    star : str
        Reference star (subdirectory of the selection directory).
    var : str
        Variant name (``all``, ``atoms`` or a molecule).

    Returns
    -------
    wave : numpy.ndarray
        Wavelengths (A).
    F : numpy.ndarray
        Normalized flux.
    chunks : numpy.ndarray
        Chunk limits (A).
    """
    z = np.load(os.path.join(SD, star, f"{var}.npz")); return z["wave"], z["F"].astype(float), z["chunks"]
stars = [s for s in FW if os.path.exists(os.path.join(SD, s, "all.npz"))]
spec = {}
for s in stars:
    w, A, CH = load(s, "all")
    g = np.exp(np.arange(np.log(w[0]), np.log(w[-1]), DV / CL)); sg = FW[s] / 2.3548 / DV
    def br(f, w_):
        """Interpolate a spectrum onto the common grid and broaden it with the star's Gaussian."""
        y = np.interp(g, w_, f)
        # keep chunk gaps (regions) from blending: chunks are contiguous within regions only
        return gaussian_filter1d(y, sg)
    d = dict(A=br(A, w))
    for v in ["atoms"] + list(MOLS):
        w2, f2, _ = load(s, v); d[v] = br(f2, w2)
    # pixels inside a synthesized region (not in the gaps between regions)
    reg = np.zeros(len(g), bool)
    for a, b in CH:
        reg |= (g >= a + 1) & (g <= b - 1)
    d["reg"] = reg; spec[s] = (g, d)
# atomic windows to avoid (the main line list, +-2.5 A)
L = pd.read_csv(os.path.join(ROOT, "data/linelists/sun_lines.csv")); L = L[L.tell_free]
aw = L.wave_air.values if BAND == "opt" else np.array([-1e9])   # near-IR: no atomic windows yet
# molecular line lists (positions, Elow) for the Elow assignment
ml = []
for fn in sorted(glob.glob(os.path.join(SD, "lists", "c*.mol"))):
    t = np.loadtxt(fn, usecols=(0, 1, 2, 3), ndmin=2); ml.append(t)
ml = np.vstack(ml); ml[:, 0] *= 10.0
rows = []; STAT = []
for X, code in MOLS.items():
    cand = []
    for s in stars:
        g, d = spec[s]; A = d["A"]
        mn = np.nonzero((A[1:-1] < A[:-2]) & (A[1:-1] <= A[2:]) & d["reg"][1:-1])[0] + 1
        dep = d["atoms"] - d[X]
        mn = mn[dep[mn] > 0.02]
        cand += list(g[mn])
    cand = np.unique(np.round(cand, 2))
    for x in cand:
        if np.min(np.abs(aw - x)) < EXCL:
            continue
        P, E = {}, {}
        for s in stars:
            g, d = spec[s]; k = np.abs(g - x) < HALF
            if not d["reg"][k].all():
                P[s], E[s] = np.nan, 0.0; continue
            dl = np.gradient(g)[k]
            tot = np.sum((1 - d["A"][k]) * dl) * 1e3; own = np.sum((d["atoms"][k] - d[X][k]) * dl) * 1e3
            P[s], E[s] = (own / tot if tot > 0 else 0.0), tot
        good = [s for s in stars if E[s] >= EWMIN and P[s] >= PBEST[X]]
        STAT.append((X, max((P[s] if E[s] >= EWMIN and np.isfinite(P[s]) else 0) for s in stars),
                     max(stars, key=lambda s: (P[s] if E[s] >= EWMIN and np.isfinite(P[s]) else 0))))
        if not good:
            continue
        ok = {f"ok_{s}": bool(E[s] < 3 or P[s] >= PMIN_ALL) for s in stars}   # star may use the feature
        # depth of the feature in its best star, for de-duplication
        sb = max(good, key=lambda s: E[s])
        m = (np.abs(ml[:, 0] - x) < 0.08) & (ml[:, 1].astype(int) == code)
        if not m.any():
            continue
        st = ml[m, 2] - ml[m, 3] / 8065.54 * 5040 / 3800; j = np.argmax(st)
        rows.append(dict(species=X, Element=X, Ion=0.0, wave_air=float(x), e_loggf=np.nan, r_loggf="ab initio",
                         synflag="M", Elow=float(ml[m, 3][j] / 8065.54), Eup=np.nan, ncomp=int(m.sum()),
                         loggf=float(ml[m, 2][j]), X=np.nan, n_tell_px=0, tell_free=True, best=sb, ewbest=E[sb],
                         **ok, **{f"P_{s}": P[s] for s in stars}, **{f"EW_{s}": E[s] for s in stars}))
S = pd.DataFrame(STAT, columns=["mol", "pbest", "star"])
for X in MOLS:
    t = S[S.mol == X]
    print(X, "candidates", len(t), " best-purity >=0.5/0.6/0.75:", [(t.pbest >= c).sum() for c in (0.5, 0.6, 0.75)],
          " by star (>=0.6):", t[t.pbest >= 0.6].star.value_counts().to_dict())
T = pd.DataFrame(rows)
if len(T):
    keep = []
    for X in MOLS:
        t = T[T.species == X].sort_values("ewbest", ascending=False)
        chosen = []
        for i, r in t.iterrows():
            if all(abs(r.wave_air - T.wave_air[c]) >= SEP for c in chosen + keep):
                chosen.append(i)
        keep += chosen
    T = T.loc[sorted(keep, key=lambda i: T.wave_air[i])].reset_index(drop=True)
T.to_csv(OUT, index=False)
print(len(T), "features;", T.species.value_counts().to_dict() if len(T) else {})
for X in MOLS:
    t = T[T.species == X] if len(T) else T
    if len(t):
        print(f"{X}: {len(t)}  Elow {t.Elow.min():.2f}-{t.Elow.max():.2f} eV  best stars {t.best.value_counts().to_dict()}")

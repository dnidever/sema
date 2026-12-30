"""First solar T(tau) inversion from equivalent widths (EWs are insensitive to the macroturbulence/broadening).
usage: ew_inversion.py SYNDIR CMP.json OUTPREFIX
Model EWs (+-0.25 A of each line, unbroadened synthesis) for base and the +50 K node models give the Jacobian
d log EW / d T_node per line and spectrum (14 mu + flux). Data: log(EW_obs/EW_model,base) from compare_obs.py.
Unknowns: Delta T at the 9 nodes, plus one log-abundance offset per species (absorbs the overall gf/abundance
scale). Solved by regularized least squares (second-difference smoothing of Delta T)."""
import sys, os, json, numpy as np, pandas as pd
SYN, CMP, OUT = sys.argv[1:4]
spec = json.load(open(os.path.join(os.path.dirname(__file__), "sun_jac.json"))) if os.path.exists(os.path.join(os.path.dirname(__file__), "sun_jac.json")) else None
nodes = np.array(spec["nodes"]); nn = len(nodes)
L = pd.read_csv(os.path.join(os.path.dirname(__file__), "..", "..", "data/linelists/sun_lines.csv")); L = L[L.tell_free].reset_index(drop=True)
cmp_ = json.load(open(CMP))
names = [k for k in cmp_ if k.startswith("mu")] + ["flux"]

def model_ews(fn):
    """Model EWs per line from an unbroadened synthesis.

    Parameters
    ----------
    fn : str
        ``synth_windows.py`` output (npz with intensities and flux per window).

    Returns
    -------
    dict of int to numpy.ndarray
        Line index -> EWs (mA) within +-0.25 A of the line: one per synthesis mu, then the flux.
    """
    z = np.load(fn); W = z["windows"]; out = {}
    for li, x in enumerate(L.wave_air):
        i = int(np.nonzero((W[:, 0] < x) & (W[:, 1] > x))[0][0])
        w = z[f"w{i}_wave"]; I = z[f"w{i}_I"]; s = np.abs(w - x) < 0.25
        g = np.linspace(x - 0.25, x + 0.25, 201); dl = g[1] - g[0]
        ew = [np.sum(1 - np.interp(g, w, I[:, k])) * dl * 1e3 for k in range(I.shape[1])]
        wf = z[f"w{i}_fwave"]; F = z[f"w{i}_F"]
        ew.append(np.sum(1 - np.interp(g, wf, F)) * dl * 1e3)
        out[li] = np.array(ew)
    return out

base = model_ews(os.path.join(SYN, "base_v1.0.npz"))
pert = [model_ews(os.path.join(SYN, f"p{j}_v1.0.npz")) for j in range(nn)]
rows, J, y, sp = [], [], [], []
for s_i, name in enumerate(names):
    for r in cmp_[name]["rows"]:
        li = r["line"]
        if r["ew_obs"] < 3 or r["ew_mod"] < 3 or base[li][s_i] < 3:
            continue
        y.append(np.log10(r["ew_obs"] / r["ew_mod"]))
        J.append([(np.log10(pert[j][li][s_i] / base[li][s_i])) / 50.0 for j in range(nn)])
        sp.append(L.species[li]); rows.append((name, li))
J, y = np.array(J), np.array(y)
nline = len(y)
# --- continuum limb darkening (Neckel & Labs 1994 via Neckel 2005): log[(I/I1)_obs/(I/I1)_mod] ---
LDW = float(os.environ.get("LD", "0"))          # 0 = off; else per-point sigma in log10 units
if LDW > 0:
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "python"))
    from sema.obs.limbdark import ld
    def ldmod(fn):
        """Model continuum limb darkening from a synthesis.

        Parameters
        ----------
        fn : str
            ``synth_windows.py`` output with intensities.

        Returns
        -------
        wc : numpy.ndarray
            Window centers (A).
        mus : numpy.ndarray
            mu values.
        logI : numpy.ndarray
            log10 Ic(mu)/Ic(1), shape (nwindow, nmu).
        """
        z = np.load(fn); W = z["windows"]; Ic = np.array([z[f"w{i}_Ic"] for i in range(len(W))])
        return W.mean(1), z["mus"], np.log10(Ic / Ic[:, [0]])
    wc, mus, lb = ldmod(os.path.join(SYN, "base_v1.0.npz"))
    lp = [ldmod(os.path.join(SYN, f"p{j}_v1.0.npz"))[2] for j in range(nn)]
    sel_w = np.unique([np.argmin(np.abs(wc - x)) for x in np.arange(4800, 8900, 350)])   # ~12 continuum wavelengths
    sel_m = np.nonzero((mus <= 0.95) & (mus >= 0.2))[0]
    lo = np.log10(ld(wc, mus))
    for i in sel_w:
        for k in sel_m:
            y = np.append(y, lo[i, k] - lb[i, k]); J = np.vstack([J, [(lp[j][i, k] - lb[i, k]) / 50.0 for j in range(nn)]])
            sp.append("LD"); rows.append((f"LD{mus[k]:.2f}", -1 - i))
    print("limb-darkening points", len(y) - nline, " median obs-model %.4f dex" % np.median(y[nline:]))
PERLINE = os.environ.get("PERLINE", "1") == "1"
if PERLINE:   # one offset per line: only the change of a line's strength across the disk (and to flux) constrains T
    keys = sorted(set(r[1] for r in rows if r[1] >= 0)); species = [f"line{k}" for k in keys]
    S = np.array([[1.0 if r[1] == k else 0.0 for k in keys] for r in rows])
else:
    species = sorted(set(sp)); S = np.array([[1.0 if s == t else 0.0 for t in species] for s in sp])
A = np.hstack([J, S])
sig = np.full(len(y), 0.01)                    # per-measurement log EW uncertainty (model + data systematics)
if LDW > 0:
    sig[nline:] = LDW
lam = float(os.environ.get("LAM", "3e-4"))                                     # smoothing weight on second differences of Delta T (per K^2)
D = np.zeros((nn - 2, nn + len(species)))
for k in range(nn - 2):
    D[k, k:k + 3] = [1, -2, 1]
AA = np.vstack([A / sig[:, None], np.sqrt(lam) * D * 1.0]); yy = np.concatenate([y / sig, np.zeros(nn - 2)])
x, *_ = np.linalg.lstsq(AA, yy, rcond=None)
C = np.linalg.inv(AA.T @ AA)
dT, edT = x[:nn], np.sqrt(np.diag(C))[:nn]
res = y - A @ x
if LDW > 0:
    print("  limb darkening: rms before %.4f after %.4f dex" % (np.std(y[nline:]), np.std(res[nline:])),
          " median residual %.4f" % np.median(res[nline:]))
    y_l, r_l = y[:nline], res[:nline]
    print("  lines only: rms before %.4f after %.4f" % (np.std(y_l), np.std(r_l)))
print("measurements", len(y), " rms before %.4f after %.4f dex" % (np.std(y), np.std(res)))
for k in range(nn):
    print(f"  log tau_R {nodes[k]:+.1f}: Delta T = {dT[k]:+7.1f} +- {edT[k]:5.1f} K   (sensitivity: sum|J| {np.sum(np.abs(J[:, k])):.3f})")
if not PERLINE:
    for t, v, e in zip(species, x[nn:], np.sqrt(np.diag(C))[nn:]):
        print(f"  {t:6s} offset {v:+.3f} +- {e:.3f} dex")
else:
    print("  per-line offsets: rms %.3f dex" % np.std(x[nn:]))
# bootstrap over lines (all spectra of a line together) for realistic errors
rng = np.random.default_rng(1); lines_ = np.array([r[1] for r in rows]); ul = np.unique(lines_); boot = []
for b in range(200):
    pick = rng.choice(ul, len(ul)); idx = np.concatenate([np.nonzero(lines_ == l)[0] for l in pick])
    Ab = A[idx]; keep = np.abs(Ab).sum(0) > 0
    AAb = np.vstack([Ab[:, keep] / sig[idx, None], np.sqrt(lam) * D[:, keep]]); yyb = np.concatenate([y[idx] / sig[idx], np.zeros(nn - 2)])
    xb, *_ = np.linalg.lstsq(AAb, yyb, rcond=None); boot.append(xb[:nn])
eb = np.std(boot, axis=0)
print("  bootstrap errors (K):", np.round(eb, 1).tolist())
B = np.array(boot); rel = B - B[:, [nn - 3]]          # relative to the log tau = -0.5 node
print("  Delta T relative to log tau -0.5 (K):", np.round(dT - dT[nn - 3], 1).tolist())
print("  bootstrap errors of that (K):        ", np.round(np.std(rel, axis=0), 1).tolist())
print("  mean Delta T (K): %.1f +- %.1f" % (dT.mean(), B.mean(1).std()))
edT = eb
# residual trends by spectrum
for name in names[::3] + ["flux"]:
    m = np.array([r[0] == name for r in rows])
    print(f"  {name}: rms before {np.std(y[m]):.4f} after {np.std(res[m]):.4f}")
np.savez(OUT + ".npz", nodes=nodes, dT=dT, edT=edT, species=species, offsets=x[nn:], y=y, res=res, J=J,
         rows=np.array([f"{a}|{b}" for a, b in rows]))

"""Figure: converged T(tau_R) of each star (final model + the last fit's step, with bootstrap errors), against the
GiantLayers base model and a reference model (MARCS).
usage: plot_final.py FIT.json OUT.png NAME:BASE.mod:FINAL.mod:REF.mod:REFLABEL [...]
FINAL.mod is the model the fit was run at; the plotted solution is FINAL + the fit's dT (piecewise linear)."""
import sys, json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt

def read_mod(fn):
    """Read log tau_R and T from a MARCS-format model.

    Parameters
    ----------
    fn : str
        Model file.

    Returns
    -------
    lt : numpy.ndarray
        log tau_R.
    T : numpy.ndarray
        Temperature (K).
    """
    L = open(fn).read().splitlines(); i = [k for k, l in enumerate(L) if "lgTauR" in l][0]; lt, T = [], []
    for l in L[i + 1:]:
        p = l.split()
        try:
            lt.append(float(p[1])); T.append(float(p[4]))
        except (ValueError, IndexError):
            break
    return np.array(lt), np.array(T)

fit = json.load(open(sys.argv[1])); nodes = np.array(fit["nodes"]); stars = [a.split(":") for a in sys.argv[3:]]
fig, ax = plt.subplots(2, len(stars), figsize=(5.4 * len(stars), 7.2), sharex=True,
                       gridspec_kw=dict(height_ratios=[2, 1.4]), squeeze=False)
grid = np.linspace(-4.5, 1.0, 200)
for c, (nm, fb, ff, fr, rl) in enumerate(stars):
    st = fit["stars"][nm]; dT = np.array(st["dT"]); e = np.array(st["edT"]); er = np.array(st["erel"])
    Tb = np.interp(grid, *read_mod(fb)); Tf = np.interp(grid, *read_mod(ff)); Tr = np.interp(grid, *read_mod(fr))
    Ts = Tf + np.interp(grid, nodes, dT, left=dT[0], right=dT[-1])
    Tn = np.interp(nodes, grid, Ts)
    a = ax[0, c]
    a.plot(grid, Tb, color="0.55", lw=1.5, label="GiantLayers (radiative equilibrium)")
    a.plot(grid, Tr, color="0.55", lw=1.2, ls="--", label=rl)
    a.plot(grid, Ts, color="k", lw=1.8, label="fitted T(τ) (this work)")
    a.errorbar(nodes, Tn, e, fmt="o", color="k", ms=4, capsize=2)
    a.set_title(nm.capitalize()); a.set_ylabel("T (K)"); a.legend(frameon=False, loc="upper left", fontsize=8)
    a.set_xlim(-4.5, 1.0); a.set_ylim(Tb.min() - 350, np.interp(0.7, grid, Tb) + 300)
    b = ax[1, c]; b.axhline(0, color="0.6", lw=0.8)
    b.plot(grid, Tr - Tb, color="0.55", lw=1.2, ls="--", label=rl + " − GiantLayers")
    d = Tn - np.interp(nodes, grid, Tb); k = list(nodes).index(-0.5)
    b.errorbar(nodes, d, e, fmt="o", color="k", ms=4, capsize=2, label="fit − GiantLayers (absolute, ±1σ)")
    b.errorbar(nodes + 0.07, d - d[k], er, fmt="s", mfc="w", color="k", ms=4, capsize=2,
               label="same, relative to log τ = −0.5")
    b.set_xlabel(r"log $\tau_R$"); b.set_ylabel("ΔT (K)"); b.legend(frameon=False, fontsize=7.5, loc="lower right")
    b.set_ylim(-500, 400)
fig.tight_layout(); fig.savefig(sys.argv[2], dpi=140)

"""Figure: base and fitted T(tau_R) for the stars of a fit_joint.py run.
usage: plot_joint.py FIT.json OUT.png NAME=BASE.mod [NAME=BASE.mod ...]   (optionally NAME=BASE.mod,PREV_DT.json:NAME
to add a previous iteration's dT to the base)"""
import sys, json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt

def read_marcs(fn):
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
            vals = float(p[1]), float(p[4])
        except (ValueError, IndexError):
            break
        lt.append(float(p[1])); T.append(float(p[4]))
    return np.array(lt), np.array(T)

fit = json.load(open(sys.argv[1])); nodes = np.array(fit["nodes"])
stars = [a.split("=", 1) for a in sys.argv[3:]]
fig, ax = plt.subplots(2, len(stars), figsize=(5.2 * len(stars), 7), sharex=True, gridspec_kw=dict(height_ratios=[2, 1.3]))
ax = np.atleast_2d(ax.T).T if len(stars) > 1 else ax[:, None]
for c, (nm, fn) in enumerate(stars):
    lt, T = read_marcs(fn); st = fit["stars"][nm]
    dT = np.array(st["dT"]); e = np.array(st["edT"]); rel = np.array(st["rel"]); er = np.array(st["erel"])
    dTl = np.interp(lt, nodes, dT, left=dT[0], right=dT[-1])
    a = ax[0, c]; a.plot(lt, T, color="0.5", lw=1.5, label="GiantLayers base")
    a.plot(lt, T + dTl, color="k", lw=1.8, label="fit")
    a.errorbar(nodes, np.interp(nodes, lt, T) + dT, e, fmt="o", color="k", ms=4, capsize=2)
    a.set_title(nm); a.set_ylabel("T (K)"); a.legend(frameon=False, loc="upper left")
    a.set_xlim(-4.5, 1.0); a.set_ylim(np.interp(-4.5, lt, T) - 400, np.interp(1.0, lt, T) + 300)
    b = ax[1, c]; b.axhline(0, color="0.6", lw=0.8)
    b.errorbar(nodes, rel, er, fmt="s", color="k", ms=4, capsize=2, label="ΔT − ΔT(−0.5) (gradient)")
    b.fill_between(nodes, dT - e, dT + e, color="0.85", label="ΔT (absolute)")
    b.set_xlabel(r"log $\tau_R$"); b.set_ylabel("ΔT (K)"); b.legend(frameon=False, fontsize=8, loc="lower left")
    b.set_ylim(-450, 450)
fig.tight_layout(); fig.savefig(sys.argv[2], dpi=130)

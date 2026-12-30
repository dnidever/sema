"""T(tau) corrections across the sample: Delta T relative to each star's GiantLayers RE model.
usage: plot_giants.py FIT.json OUT.png [name=SPEC.json:TAG ...]
Total Delta T = the current model's node offsets (mkmodels spec, TAG entry; for giants/dwarfs read from
models/giants/<name>/spec_<TAG>.json if given as name=TAG) + the fit's dT; error = bootstrap of the fit.
Top: one panel per star (log tau <= 0; the deepest node absorbs model systematics). Bottom: Delta T at log tau -2
and -1, and the gradient Delta T(-2) - Delta T(-0.5), vs Teff; giants circles, dwarfs squares."""
import sys, os, json, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
FIT, OUT = sys.argv[1:3]; pri = dict(a.split("=", 1) for a in sys.argv[3:])
HERE = os.path.dirname(os.path.abspath(__file__))
G = {s["name"]: s for s in json.load(open(os.path.join(HERE, "..", "giants.json")))["stars"]}
LAB = {"sun": "Sun", "arcturus": "Arcturus", "7psc": "7 Psc", "alftau": "α Tau", "muleo": "μ Leo", "pollux": "Pollux",
       "epsvir": "ε Vir", "ksihya": "ξ Hya", "61cygb": "61 Cyg B", "61cyga": "61 Cyg A", "epsind": "ε Ind",
       "epseri": "ε Eri", "taucet": "τ Cet", "18sco": "18 Sco"}
PAR = dict(sun=(5772, 4.44), arcturus=(4286, 1.66)); PAR.update({k: (s["teff"], s["logg"]) for k, s in G.items()})
f = json.load(open(FIT)); nodes = np.array(f["nodes"]); data = {}
for name, st in f["stars"].items():
    p = np.zeros(len(nodes))
    if name in pri:
        spec, _, tag = pri[name].rpartition(":")
        p = np.array(json.load(open(spec))["models"][tag])
    data[name] = (p + np.array(st["dT"]), np.array(st["edT"]))
order = sorted(data, key=lambda n: (PAR[n][1] > 3.5, -PAR[n][0]))      # giants then dwarfs, hot to cool
nc = 7; nr = int(np.ceil(len(order) / nc)) ; m = nodes <= 0.0
fig = plt.figure(figsize=(2.3 * nc, 2.2 * nr + 3.6))
gs = fig.add_gridspec(nr + 2, nc, height_ratios=[1] * nr + [0.25, 1.6])
GI, DW = "#2a6fb0", "#c0562b"        # giants / dwarfs
for k, n in enumerate(order):
    ax = fig.add_subplot(gs[k // nc, k % nc]); dT, e = data[n]; c = DW if PAR[n][1] > 3.5 else GI
    ax.fill_between(nodes[m], (dT - e)[m], (dT + e)[m], color=c, alpha=0.18, lw=0)
    ax.plot(nodes[m], dT[m], color=c, lw=2, marker="o", ms=4)
    ax.axhline(0, color="0.6", lw=0.8); ax.set_ylim(-260, 200); ax.set_xlim(-4.2, 0.2)
    ax.set_title(f"{LAB.get(n, n)}  {PAR[n][0]}/{PAR[n][1]:.2f}", fontsize=9)
    ax.tick_params(labelsize=7); ax.grid(color="0.93", lw=0.5)
    if k % nc:
        ax.set_yticklabels([])
    else:
        ax.set_ylabel("ΔT (K)", fontsize=8)
    ax.set_xlabel(r"log $\tau_R$", fontsize=7)
for q, (title, fn) in enumerate((("ΔT at log τ = −2", lambda d: d[3]), ("ΔT at log τ = −1", lambda d: d[5]),
                                 ("gradient: ΔT(−2) − ΔT(−0.5)", lambda d: d[3] - d[6]))):
    ax = fig.add_subplot(gs[nr + 1, 2 * q:2 * q + 2 + (q == 2)])
    for n in order:
        dT, e = data[n]; dw = PAR[n][1] > 3.5
        ee = e[3] if q != 1 else e[5]
        ax.errorbar(PAR[n][0], fn(dT), ee, fmt="s" if dw else "o", color=DW if dw else GI, ms=6, capsize=2, mec="white")
        ax.annotate(LAB.get(n, n), (PAR[n][0], fn(dT)), xytext=(4, 3), textcoords="offset points", fontsize=7)
    ax.axhline(0, color="0.6", lw=0.8); ax.invert_xaxis(); ax.set_title(title, fontsize=10)
    ax.set_xlabel(r"$T_{\rm eff}$ (K)", fontsize=8); ax.tick_params(labelsize=7); ax.grid(color="0.93", lw=0.5)
    if q == 0:
        ax.set_ylabel("K", fontsize=8)
        ax.plot([], [], "o", color=GI, label="giants"); ax.plot([], [], "s", color=DW, label="dwarfs"); ax.legend(fontsize=7, frameon=False, loc="upper left")
fig.suptitle(r"Fitted $T(\tau)$ minus GiantLayers radiative-equilibrium model (bootstrap 1σ band)", fontsize=11)
fig.tight_layout(); fig.savefig(OUT, dpi=130); print("wrote", OUT)

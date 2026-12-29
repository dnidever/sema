"""log g vs Teff for the SEMA joint-fit sample, over the GBS v3 benchmarks.

python scripts/forward/giants/plot_hrd.py OUT.png
"""
import csv, json, sys
import matplotlib.pyplot as plt

root = __file__.rsplit("/scripts/", 1)[0]
gbs = list(csv.DictReader(open(f"{root}/data/benchmarks.csv")))
stars = json.load(open(f"{root}/scripts/forward/giants.json"))["stars"]
fit = [dict(name="Sun", teff=5772, logg=4.44), dict(name="Arcturus", teff=4277, logg=1.58)] + stars
labels = {"7psc": "7 Psc", "alftau": "α Tau", "muleo": "μ Leo", "pollux": "Pollux", "epsvir": "ε Vir",
          "ksihya": "ξ Hya", "61cygb": "61 Cyg B", "61cyga": "61 Cyg A", "epsind": "ε Ind",
          "epseri": "ε Eri", "taucet": "τ Cet", "18sco": "18 Sco"}
# cool candidates: tier-1 (ESPRESSO/PEPSI optical + high-R near-IR), not yet in the fit
cand = {"* psi Phe": "ψ Phe (M4 III)", "* alf Cet": "α Cet (M1.5 III)", "* gam Sge": "γ Sge (M0 III)",
        "* bet Ara": "β Ara (K3 Ib)"}

fig, ax = plt.subplots(figsize=(7.5, 6))
T = [float(r["Teff"]) for r in gbs if r["Teff"] and r["logg"]]
G = [float(r["logg"]) for r in gbs if r["Teff"] and r["logg"]]
ax.scatter(T, G, s=10, c="#c8c8c8", lw=0, label="GBS v3 benchmarks", zorder=1)
t1 = [r for r in gbs if r["tier"] == "1" and r["Teff"]]
ax.scatter([float(r["Teff"]) for r in t1], [float(r["logg"]) for r in t1], s=22, facecolor="none",
           edgecolor="#8a8a8a", lw=0.8, label="tier 1 (optical R≥140k + near-IR)", zorder=2)
for s in fit:
    dwarf = s["logg"] > 3.5
    ax.scatter(s["teff"], s["logg"], s=70, marker="s" if dwarf else "o",
               c="#d0741c" if dwarf else "#2a62b8", edgecolor="white", lw=1.2, zorder=4)
    nm = labels.get(s["name"], s["name"])
    off = {"Sun": (-6, -12), "18sco": (6, 6), "ksihya": (-44, 4), "epsvir": (6, -10), "alftau": (6, 6),
           "Arcturus": (-52, -4), "7psc": (6, -10), "61cygb": (6, 6), "61cyga": (-10, 8)}.get(s["name"], (5, 4))
    ax.annotate(nm, (s["teff"], s["logg"]), xytext=off, textcoords="offset points", fontsize=8,
                color="#333333", zorder=5)
for r in gbs:
    if r.get("Name") in cand:
        t, g = float(r["Teff"]), float(r["logg"])
        ax.scatter(t, g, s=80, marker="D", facecolor="none", edgecolor="#a3222b", lw=1.5, zorder=4)
        o = {"* bet Ara": (-30, -14), "* gam Sge": (6, 10)}.get(r["Name"], (6, -10))
        ax.annotate(cand[r["Name"]], (t, g), xytext=o, textcoords="offset points", fontsize=8,
                    color="#a3222b", zorder=5)
ax.scatter([], [], s=70, c="#2a62b8", label="fitted: giants (incl. Arcturus)")
ax.scatter([], [], s=70, marker="s", c="#d0741c", label="fitted: dwarfs (incl. Sun)")
ax.scatter([], [], s=80, marker="D", facecolor="none", edgecolor="#a3222b", lw=1.5,
           label="cool candidates (ESPRESSO + CRIRES)")
ax.set_xlim(6800, 3200); ax.set_ylim(5.0, 0.0)
ax.set_xlabel("Teff (K)"); ax.set_ylabel("log g")
ax.grid(color="#eeeeee", lw=0.6, zorder=0)
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
ax.legend(loc="upper left", fontsize=8, frameon=False)
ax.set_title("SEMA joint-fit sample (14 stars) on the Gaia benchmark stars", fontsize=10)
fig.tight_layout(); fig.savefig(sys.argv[1], dpi=150)

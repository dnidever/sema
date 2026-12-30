"""Molecular-feature extension of a joint-fit config: task lists to synthesize the molecular windows for every star's
Jacobian/current models, merge them with the atomic windows, compare with the spectra, and the new config.
usage: setup_mol.py ROOT CFG.json MOLLINES.csv OUT.json   (stars without molecular data, e.g. the Sun, are kept as is)
Writes models/giants/mol_{synth,merge,cmp}_<OUT stem>.txt and data/linelists/<comb>.csv (atoms then molecules)."""
import sys, os, json, pandas as pd
ROOT, CFG, ML, OUT = sys.argv[1:5]; stem = os.path.splitext(os.path.basename(OUT))[0]
G = {s["name"]: s for s in json.load(open(os.path.join(ROOT, "scripts/forward/giants.json")))["stars"]}
OBS = dict(arcturus=("HIP69673", "ESPRESSO", "pix"))
A = pd.read_csv(os.path.join(ROOT, "data/linelists/sun_lines.csv")); M = pd.read_csv(ML)
M = M[M.species.isin(["TiO", "MgH", "CN"])].reset_index(drop=True)     # C2: a single solar feature, dropped
REFS = dict(psiphe=(3362, 0.44), alftau=(3921, 1.17), arcturus=(4286, 1.58), **{"61cygb": (4174, 4.68)}, sun=(5772, 4.44))
TL = dict(arcturus=(4286, 1.58), sun=(5772, 4.44))
comb = os.path.join("data/linelists", "sun_" + os.path.splitext(os.path.basename(ML))[0] + ".csv")
pd.concat([A, M[[c for c in M.columns if c in A.columns or c.startswith("ok_")]]], ignore_index=True).to_csv(os.path.join(ROOT, comb), index=False)
cfg = json.load(open(CFG)); synth, merge, cmp = [], [], []
for st in cfg["stars"]:
    if st["name"] == "sun":
        continue
    d = st["dir"]; tags = [st["jac"], st["cur"]] + [st["pert"].format(j=j) for j in range(len(cfg["nodes"]))] + ([st["vt2"]] if st.get("vt2") else [])
    for t in dict.fromkeys(tags):
        tag, v = t.replace(".npz", "").rsplit("_v", 1)
        synth.append(f"{d} {tag} {v}"); merge.append(f"{d}/{tag}_v{v}.npz {d}/{tag}_v{v}_mol.npz {d}/{tag}_v{v}_am.npz")
    n = st["name"]; hip, inst, cm = OBS.get(n) or (G[n]["hip"], G[n].get("obs", "ESPRESSO"), G[n].get("cont", "pix"))
    tag, v = st["cur"].replace(".npz", "").rsplit("_v", 1)
    cmp.append(f"{d} {tag}_v{v}_am {os.path.join(ROOT, 'data/obs', hip + '_' + inst + '.npz')} {cm}")
    for k in ("jac", "cur", "pert", "vt2"):
        if st.get(k):
            st[k] = st[k].replace(".npz", "_am.npz")
    st["cmp"] = f"{tag}_v{v}_am_cmpw.json"
cfg["lines"] = comb
def ref(n):
    """Nearest reference star (in Teff/400 K and log g) to a star, used for the molecular-purity flags.

    Parameters
    ----------
    n : str
        Star name.

    Returns
    -------
    str
        Name of the reference star in ``REFS``.
    """
    t, g = TL.get(n) or (G[n]["teff"], G[n]["logg"])
    return min(REFS, key=lambda r: ((t - REFS[r][0]) / 400) ** 2 + (g - REFS[r][1]) ** 2)
cfg["mol"] = dict(species=sorted(set(M.species)), line_sig=0.03, band_sig=0.3, tie={"TiO": "Ti I"},
                  ref={st["name"]: ref(st["name"]) for st in cfg["stars"]})
print("reference stars:", cfg["mol"]["ref"])
json.dump(cfg, open(OUT, "w"), indent=1)
G_ = os.path.join(ROOT, "models/giants")
for nm, lst in (("synth", synth), ("merge", merge), ("cmp", cmp)):
    open(os.path.join(G_, f"mol_{nm}_{stem}.txt"), "w").write("\n".join(lst) + "\n")
print(len(synth), "synth tasks;", len(cmp), "stars; lines", comb, "species", cfg["mol"]["species"])

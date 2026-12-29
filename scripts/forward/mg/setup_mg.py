"""Add Mg I windows to a molecular joint-fit config, so the MgH band scale is measured (MgH tied to Mg I).
usage: setup_mg.py ROOT CFG.json MGLINES.csv OUT.json
Every star but the Sun (its windows carry intensities): the Mg windows of all its Jacobian/current models,
<tag>_am.npz + <tag>_mg.npz -> <tag>_amg.npz, and the comparison. Writes models/giants/mg_{synth,merge,cmp}_<stem>.txt
and the combined list data/linelists/<comb>_mg.csv (the config's lines, then the Mg lines)."""
import sys, os, json, pandas as pd
ROOT, CFG, ML, OUT = sys.argv[1:5]; stem = os.path.splitext(os.path.basename(OUT))[0]
G = {s["name"]: s for s in json.load(open(os.path.join(ROOT, "scripts/forward/giants.json")))["stars"]}
OBS = dict(arcturus=("HIP69673", "ESPRESSO", "pix"))
cfg = json.load(open(CFG)); A = pd.read_csv(os.path.join(ROOT, cfg["lines"])); M = pd.read_csv(ML)
comb = cfg["lines"].replace(".csv", "_mg.csv")
pd.concat([A, M], ignore_index=True).to_csv(os.path.join(ROOT, comb), index=False)
synth, merge, cmp = [], [], []
for st in cfg["stars"]:
    if st["name"] == "sun":
        continue
    d = st["dir"]; tags = [st["jac"], st["cur"]] + [st["pert"].format(j=j) for j in range(len(cfg["nodes"]))] + ([st["vt2"]] if st.get("vt2") else [])
    for t in dict.fromkeys(tags):
        tag, v = t.replace("_am.npz", "").rsplit("_v", 1)
        synth.append(f"{d} {tag} {v}"); merge.append(f"{d}/{tag}_v{v}_am.npz {d}/{tag}_v{v}_mg.npz {d}/{tag}_v{v}_amg.npz")
    n = st["name"]; hip, inst, cm = OBS.get(n) or (G[n]["hip"], G[n].get("obs", "ESPRESSO"), G[n].get("cont", "pix"))
    tag, v = st["cur"].replace("_am.npz", "").rsplit("_v", 1)
    cmp.append(f"{d} {tag}_v{v}_amg {os.path.join(ROOT, 'data/obs', hip + '_' + inst + '.npz')} {cm}")
    for k in ("jac", "cur", "pert", "vt2"):
        if st.get(k):
            st[k] = st[k].replace("_am.npz", "_amg.npz")
    st["cmp"] = f"{tag}_v{v}_amg_cmpw.json"
cfg["lines"] = comb; cfg["mol"]["tie"]["MgH"] = "Mg I"
json.dump(cfg, open(OUT, "w"), indent=1)
G_ = os.path.join(ROOT, "models/giants")
for nm, lst in (("synth", synth), ("merge", merge), ("cmp", cmp)):
    open(os.path.join(G_, f"mg_{nm}_{stem}.txt"), "w").write("\n".join(lst) + "\n")
print(len(synth), "synth tasks;", len(cmp), "stars; lines", comb, "ties", cfg["mol"]["tie"])

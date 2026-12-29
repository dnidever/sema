"""Add giants.json stars that a joint-fit config lacks (Jacobian it0, current it0, line sigma from their it0 comparison).
usage: add_stars_cfg.py ROOT CFG.json OUT.json"""
import sys, os, json, numpy as np
ROOT, CFG, OUT = sys.argv[1:4]
cfg = json.load(open(CFG)); G = json.load(open(os.path.join(ROOT, "scripts/forward/giants.json")))
have = {s["name"] for s in cfg["stars"]}
for s in G["stars"]:
    if s["name"] in have:
        continue
    d = os.path.join(ROOT, "models/giants", s["name"]); v, v2 = f"{s['vt']:.1f}", f"{s['vt'] + 0.3:.1f}"
    c = json.load(open(f"{d}/it0_v{v}_cmpw.json"))
    import pandas as pd
    L = pd.read_csv(os.path.join(ROOT, "data/linelists/sun_lines.csv"))
    r = [x for x in c["flux"]["rows"] if x["ew_obs"] > 0 and x["ew_mod"] > 0]
    y = np.array([np.log10(x["ew_obs"] / x["ew_mod"]) for x in r]); sp = np.array([L.species[x["line"]] for x in r])
    for k in set(sp):
        y[sp == k] -= np.median(y[sp == k])
    sig = float(max(0.012, np.std(y)))     # first guess: scatter after species medians; reset from the fit residuals
    cfg["stars"].append(dict(name=s["name"], dir=d, jac=f"it0_v{v}.npz", pert=f"it0p{{j}}_v{v}.npz", cur=f"it0_v{v}.npz",
                             cmp=f"it0_v{v}_cmpw.json", half=0.35, vt2=f"it0_v{v2}.npz", dvt=0.3, sig=round(sig, 3),
                             teff=dict(value=s["teff"], sig=max(s["eteff"], 20), jac=f"{d}/it0{{j}}.mod.flux.json",
                                       pert=f"{d}/it0p{{j}}.mod.flux.json", cur=f"{d}/it0.mod.flux.json")))
    print(s["name"], "sig", round(sig, 3))
json.dump(cfg, open(OUT, "w"), indent=1)

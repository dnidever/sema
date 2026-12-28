"""Joint-fit config: Sun + Arcturus (from a base config, e.g. joint_w25_it5f.json) + the giants of giants.json.
usage: make_cfg.py ROOT BASECFG OUT.json [name=CUR[:SIG] ...]
Per giant the Jacobian is its it0 set; CUR is the current model tag (default it0) and SIG the line sigma (default
0.03 dex; use the star's residual rms once known). Teff rows use max(eteff, 20 K)."""
import sys, os, json
ROOT, BASE, OUT = sys.argv[1:4]
over = dict(a.split("=", 1) for a in sys.argv[4:])
cfg = json.load(open(BASE)); G = json.load(open(os.path.join(ROOT, "scripts/forward/giants.json")))
for s in G["stars"]:
    d = os.path.join(ROOT, "models/giants", s["name"]); v, v2 = f"{s['vt']:.1f}", f"{s['vt'] + 0.3:.1f}"
    cur, sig = (over.get(s["name"], "it0") + ":0.03").split(":")[:2]
    cfg["stars"].append(dict(name=s["name"], dir=d, jac=f"it0_v{v}.npz", pert=f"it0p{{j}}_v{v}.npz", cur=f"{cur}_v{v}.npz",
                             cmp=f"{cur}_v{v}_cmpw.json", half=0.35, vt2=f"it0_v{v2}.npz", dvt=0.3, sig=float(sig),
                             teff=dict(value=s["teff"], sig=max(s["eteff"], 20), jac=f"{d}/it0{{j}}.mod.flux.json",
                                       pert=f"{d}/it0p{{j}}.mod.flux.json", cur=f"{d}/{cur}.mod.flux.json")))
json.dump(cfg, open(OUT, "w"), indent=1); print(OUT, [s["name"] for s in cfg["stars"]])

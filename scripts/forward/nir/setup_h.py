"""Add H-band (CRIRES+) molecular/atomic windows to a joint-fit config (from setup_mg.py or setup_mol.py).
usage: setup_h.py ROOT CFG.json HLINES.csv OUT.json
Stars with a CRIRES spectrum (data/obs/<HIP>_CRIRES.npz): the H windows of all their Jacobian/current models
(<tag>_h.npz, synth_mol.sbatch with SUF=h WMAX=1e9), merged into <tag>_<sfx>h.npz; the CRIRES comparison of the
current model's H windows (<cur>_h_cmpw.json, pixel continuum), whose rows are appended to the optical comparison
(<cur>_<sfx>h_cmpw.json, merge_cmpw.py). Other stars are kept as they are. The H lines are appended to the line list,
so earlier line indices do not change. Writes models/giants/<SUF>_{synth,merge,cmp,cmpmerge}_<stem>.txt.
env SUF=h (default) | k: the band suffix, so the same script adds K-band windows (_k.npz, ..._<sfx>k.npz)."""
import sys, os, json, pandas as pd
ROOT, CFG, HL, OUT = sys.argv[1:5]; stem = os.path.splitext(os.path.basename(OUT))[0]
B = os.environ.get("SUF", "h")       # band suffix: h (H band) or k (K band); used in every file name below
G = {s["name"]: s for s in json.load(open(os.path.join(ROOT, "scripts/forward/giants.json")))["stars"]}
HIP = dict(arcturus="HIP69673", **{n: s["hip"] for n, s in G.items()})
cfg = json.load(open(CFG)); A = pd.read_csv(os.path.join(ROOT, cfg["lines"])); H = pd.read_csv(HL)
comb = cfg["lines"].replace(".csv", f"_{B}.csv")
pd.concat([A, H], ignore_index=True).to_csv(os.path.join(ROOT, comb), index=False)
synth, merge, cmp, cm2 = [], [], [], []
for st in cfg["stars"]:
    n = st["name"]; obs = os.path.join(ROOT, "data/obs", HIP.get(n, "none") + "_CRIRES.npz")
    if n == "sun" or not os.path.exists(obs):
        continue
    d = st["dir"]; sfx = st["cur"].rsplit("_", 1)[1].replace(".npz", "")        # e.g. amg
    tags = [st["jac"], st["cur"]] + [st["pert"].format(j=j) for j in range(len(cfg["nodes"]))] + ([st["vt2"]] if st.get("vt2") else [])
    for t in dict.fromkeys(tags):
        tag, v = t.replace(f"_{sfx}.npz", "").rsplit("_v", 1)
        synth.append(f"{d} {tag} {v}"); merge.append(f"{d}/{tag}_v{v}_{sfx}.npz {d}/{tag}_v{v}_{B}.npz {d}/{tag}_v{v}_{sfx}{B}.npz")
    tag, v = st["cur"].replace(f"_{sfx}.npz", "").rsplit("_v", 1)
    cmp.append(f"{d} {tag}_v{v}_{B} {obs} pix")
    cm2.append(f"{d}/{st['cmp']} {d}/{tag}_v{v}_{B}_cmpw.json {d}/{tag}_v{v}_{sfx}{B}_cmpw.json")
    for k in ("jac", "cur", "pert", "vt2"):
        if st.get(k):
            st[k] = st[k].replace(f"_{sfx}.npz", f"_{sfx}{B}.npz")
    st["cmp"] = f"{tag}_v{v}_{sfx}{B}_cmpw.json"
cfg["lines"] = comb; cfg["mol"]["species"] = sorted(set(cfg["mol"]["species"]) | set(H.species))
json.dump(cfg, open(OUT, "w"), indent=1)
G_ = os.path.join(ROOT, "models/giants")
for nm, lst in (("synth", synth), ("merge", merge), ("cmp", cmp), ("cmpmerge", cm2)):
    open(os.path.join(G_, f"{B}_{nm}_{stem}.txt"), "w").write("\n".join(lst) + "\n")
print(len(synth), "synth tasks;", len(cmp), "stars with CRIRES; lines", comb)

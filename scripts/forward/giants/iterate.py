"""Next iteration for every star of a joint fit: model NEW = current model's node offsets + the fit's dT.
usage: iterate.py ROOT FIT.json CFG.json NEW
The current model of each star is its "cur" in CFG (tag before _v). Giants/dwarfs (giants.json): offsets of the
current model from models/giants/<name>/spec_<CUR>.json (zero for it0); writes spec_<NEW>.json and the task lists
models/giants/{synth,cmp}_<NEW>.txt. Sun/Arcturus: scripts/forward/{sun,arc}_<CUR>.json -> {sun,arc}_<NEW>.json."""
import sys, os, json
ROOT, FIT, CFG, NEW = sys.argv[1:5]
G = {s["name"]: s for s in json.load(open(os.path.join(ROOT, "scripts/forward/giants.json")))["stars"]}
f = json.load(open(FIT)); cfg = json.load(open(CFG)); F = os.path.join(ROOT, "scripts/forward")
synth, cmp = [], []
for st in cfg["stars"]:
    n = st["name"]; cur = st["cur"].split("_v")[0]; dT = f["stars"][n]["dT"]
    if st.get("freeze"):                 # star kept in the fit at low weight; its model is not updated
        dT = [0.0] * len(dT)
    if n in ("sun", "arcturus"):
        p = os.path.join(F, ("sun" if n == "sun" else "arc") + f"_{cur}.json"); spec = json.load(open(p))
        prev = spec["models"][cur]; out = p.replace(f"_{cur}.json", f"_{NEW}.json")
    else:
        s = G[n]; d = os.path.join(ROOT, "models/giants", n)
        prev = [0.0] * 9 if cur == "it0" else json.load(open(os.path.join(d, f"spec_{cur}.json")))["models"][cur]
        spec = json.load(open(os.path.join(d, "jac_it0.json"))); out = os.path.join(d, f"spec_{NEW}.json")
        v = f"{s['vt']:.1f}"; synth.append(f"{d} {NEW} {v}")
        cmp.append(f"{d} {NEW} {v} {os.path.join(ROOT, 'data/obs', s['hip'] + '_' + s.get('obs', 'ESPRESSO') + '.npz')} {s.get('cont', 'pix')}")
    new = [round(a + b, 1) for a, b in zip(prev, dT)]
    spec["models"] = {NEW: new}; spec["note"] = f"{NEW} = {cur} + fit {os.path.basename(FIT)}"
    json.dump(spec, open(out, "w"), indent=1); print(n, cur, "->", NEW, new)
open(os.path.join(ROOT, f"models/giants/synth_{NEW}.txt"), "w").write("\n".join(synth) + "\n")
open(os.path.join(ROOT, f"models/giants/cmp_{NEW}.txt"), "w").write("\n".join(cmp) + "\n")

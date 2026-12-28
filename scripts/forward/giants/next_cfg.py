"""Config for the next iteration: same as CFG, with every star's current model set to tag NEW.
usage: next_cfg.py CFG.json NEW OUT.json"""
import sys, json
c = json.load(open(sys.argv[1])); NEW = sys.argv[2]
for s in c["stars"]:
    v = s["cur"].split("_v")[1].replace(".npz", ""); s["cur"] = f"{NEW}_v{v}.npz"; s["cmp"] = f"{NEW}_v{v}_cmpw.json"
    s["teff"]["cur"] = s["dir"] + f"/{NEW}.mod.flux.json"
json.dump(c, open(sys.argv[3], "w"), indent=1)

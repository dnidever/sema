"""Set up the giant sample (../giants.json) on Tempest: one directory per star under models/giants/<name>/ with
a GiantLayers RE base-model command (base.args), a mkmodels Jacobian spec (jac.json: base + one-sided +50 K per
node) and the task lists for synthesis and comparison.  usage: python -I setup.py ROOT [ITER=it0] [NAMES,comma-separated SUFFIX]"""
import sys, os, json
ROOT = sys.argv[1]; IT = sys.argv[2] if len(sys.argv) > 2 else "it0"; ONLY = sys.argv[3].split(",") if len(sys.argv) > 3 else None
SUF = "" if ONLY is None else "_" + sys.argv[4] if len(sys.argv) > 4 else ""
G = json.load(open(os.path.join(ROOT, "scripts/forward/giants.json")))
MARCS = "/home/x51j468/atmos/MARCS_v3_2016"
REF = MARCS + "/mod_z+0.00/s4000_g+1.5_m1.0_t02_x3_z+0.00_a+0.00_c+0.00_n+0.00_o+0.00_r+0.00_s+0.00.mod"
NODES = [-4.0, -3.0, -2.5, -2.0, -1.5, -1.0, -0.5, 0.0, 0.5]
synth, cmp = [], []
for s in G["stars"]:
    if ONLY and s["name"] not in ONLY:
        continue
    d = os.path.join(ROOT, "models/giants", s["name"]); os.makedirs(d, exist_ok=True)
    cli = ["--tables", "/home/x51j468/giantlayers-atmos/tables_zro_toto", "--teff", str(s["teff"]), "--logg", str(s["logg"]),
           "--mass", str(s["mass"]), "--abundances", REF, "--metallicity", str(s["feh"]), "--alpha", str(s["alpha"])]
    open(os.path.join(d, "base.args"), "w").write(" ".join(cli + ["--start", os.path.join(MARCS, s["start"])]) + "\n")
    base = os.path.join(d, "gl_base.mod")
    models = {IT: [0.0] * 9}
    for j in range(9):
        v = [0.0] * 9; v[j] = 50.0; models[f"{IT}p{j}"] = v
    spec = dict(cli=cli + ["--no-plane-parallel-fallback"], base=base, nodes=NODES, models=models,
                note=f"{s['name']} {s['teff']}/{s['logg']}/{s['feh']}/{s['alpha']} M={s['mass']}; GiantLayers RE base; +50 K per node")
    json.dump(spec, open(os.path.join(d, f"jac_{IT}.json"), "w"), indent=1)
    vt, vt2 = f"{s['vt']:.1f}", f"{s['vt'] + 0.3:.1f}"
    for tag in models:
        synth.append(f"{d} {tag} {vt}")
    synth.append(f"{d} {IT} {vt2}")
    cmp.append(f"{d} {IT} {vt} {os.path.join(ROOT, 'data/obs', s['hip'] + '_' + s.get('obs', 'ESPRESSO') + '.npz')} {s.get('cont', 'pix')}")
open(os.path.join(ROOT, f"models/giants/synth_{IT}{SUF}.txt"), "w").write("\n".join(synth) + "\n")
open(os.path.join(ROOT, f"models/giants/cmp_{IT}{SUF}.txt"), "w").write("\n".join(cmp) + "\n")
open(os.path.join(ROOT, "models/giants/stars.txt"), "w").write("\n".join(s["name"] for s in G["stars"]) + "\n")
print(len(G["stars"]), "stars;", len(synth), "synth tasks")

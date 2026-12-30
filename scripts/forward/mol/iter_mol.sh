#!/bin/bash
# One iteration of the molecular joint fit: iter.sh (models, atomic windows, atomic comparisons), then the molecular
# windows of the NEW models only, merge, molecular comparisons, and the config cfg/<OUTCFG>.json for the next fit.
# usage (Tempest, login shell): iter_mol.sh FIT NEW OUTCFG    (FIT: cfg/<FIT>.json is a molecular config, from setup_mol.py)
R=/home/group/davidnidever/sema; C=$R/models/giants/cfg; G=$R/models/giants; M=$R/scripts/forward/mol
PY="/home/group/davidnidever/synspec/apogee2/validation/env/bin/python -I"; export PYTHONNOUSERSITE=1
FIT=$1; NEW=$2; OUT=$3
bash $R/scripts/forward/giants/iter.sh $FIT $NEW || exit 1
read jm js ja s1 s2 s3 c1 c2 < $G/jobs_$NEW.txt
$PY - $R $C/$FIT.json $NEW $C/$OUT.json <<'P' || exit 1
import sys, os, json
R, CFG, NEW, OUT = sys.argv[1:5]; cfg = json.load(open(CFG)); G = os.path.join(R, "models/giants")
gs = {s["name"]: s for s in json.load(open(os.path.join(R, "scripts/forward/giants.json")))["stars"]}
OBS = dict(arcturus=("HIP69673", "ESPRESSO", "pix")); synth, merge, cmp = [], [], []
for st in cfg["stars"]:
    old = st["cur"].split("_v")[0]; v = st["cur"].split("_v")[1].split("_")[0]; d = st["dir"]
    if st["name"] == "sun":                       # atomic only
        st["cur"] = st["cur"].replace(old + "_v", NEW + "_v", 1); st["cmp"] = st["cmp"].replace(old + "_v", NEW + "_v", 1)
    else:
        synth.append(f"{d} {NEW} {v}"); merge.append(f"{d}/{NEW}_v{v}.npz {d}/{NEW}_v{v}_mol.npz {d}/{NEW}_v{v}_am.npz")
        n = st["name"]; hip, inst, cm = OBS.get(n) or (gs[n]["hip"], gs[n].get("obs", "ESPRESSO"), gs[n].get("cont", "pix"))
        cmp.append(f"{d} {NEW}_v{v}_am {os.path.join(R, 'data/obs', hip + '_' + inst + '.npz')} {cm}")
        st["cur"] = f"{NEW}_v{v}_am.npz"; st["cmp"] = f"{NEW}_v{v}_am_cmpw.json"
    if "teff" in st and "cur" in st["teff"]:
        st["teff"]["cur"] = st["teff"]["cur"].replace(f"/{old}.mod", f"/{NEW}.mod").replace(f"_{old}.", f"_{NEW}.")
json.dump(cfg, open(OUT, "w"), indent=1)
stem = os.path.splitext(os.path.basename(OUT))[0]
for nm, lst in (("synth", synth), ("merge", merge), ("cmp", cmp)):
    open(os.path.join(G, f"mol_{nm}_{stem}.txt"), "w").write("\n".join(lst) + "\n")
print(len(synth), "molecular syntheses ->", OUT)
P
N=$(wc -l < $G/mol_synth_$OUT.txt); LINES=$($PY -c "import json;print(json.load(open('$C/$OUT.json'))['lines'])")
ms=$(sbatch --parsable --dependency=afterok:$jm:$ja --array=0-$((N-1)) $M/synth_mol.sbatch $G/mol_synth_$OUT.txt $R/data/linelists/mol_lines_v1.csv)
mc=$(sbatch --parsable --dependency=afterok:$ms:$s1:$s3 $M/merge_cmp.sbatch $G/mol_merge_$OUT.txt $G/mol_cmp_$OUT.txt $R/$LINES)
echo $ms $mc | tee $G/jobs_mol_$NEW.txt

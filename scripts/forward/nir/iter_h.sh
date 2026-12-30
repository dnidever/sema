#!/bin/bash
# One iteration of the optical + H-band joint fit (configs from setup_h.py): iter.sh (models, atomic windows and
# comparisons), then the NEW models' molecular, Mg I and (CRIRES stars) H windows, the merges
# <NEW>.npz + _mol -> _am, + _mg -> _amg, + _h -> _amgh, the optical and CRIRES comparisons, and cfg/<OUTCFG>.json
# (Jacobian unchanged; cur/cmp/teff.cur moved to NEW).
# usage (Tempest, login shell): iter_h.sh FIT NEW OUTCFG
R=/home/group/davidnidever/sema; C=$R/models/giants/cfg; G=$R/models/giants; F=$R/scripts/forward
PY="/home/group/davidnidever/synspec/apogee2/validation/env/bin/python -I"; export PYTHONNOUSERSITE=1
FIT=$1; NEW=$2; OUT=$3
bash $F/giants/iter.sh $FIT $NEW || exit 1
read jm js ja s1 s2 s3 c1 c2 < $G/jobs_$NEW.txt
$PY - $R $C/$FIT.json $NEW $C/$OUT.json <<'P' || exit 1
import sys, os, json
R, CFG, NEW, OUT = sys.argv[1:5]; cfg = json.load(open(CFG)); G = os.path.join(R, "models/giants")
gs = {s["name"]: s for s in json.load(open(os.path.join(R, "scripts/forward/giants.json")))["stars"]}
HIP = dict(arcturus="HIP69673", **{n: s["hip"] for n, s in gs.items()})
OBS = dict(arcturus=("HIP69673", "ESPRESSO", "pix"))
L = {k: [] for k in ("synth", "hsynth", "merge", "cmp", "hcmp", "cmpmerge")}
for st in cfg["stars"]:
    old = st["cur"].split("_v")[0]; v = st["cur"].split("_v")[1].split("_")[0]; d = st["dir"]; n = st["name"]
    if n == "sun":                                # atomic only
        st["cur"] = st["cur"].replace(old + "_v", NEW + "_v", 1); st["cmp"] = st["cmp"].replace(old + "_v", NEW + "_v", 1)
    else:
        b = f"{d}/{NEW}_v{v}"; hasH = st["cur"].endswith("_amgh.npz")
        L["synth"].append(f"{d} {NEW} {v}")
        L["merge"] += [f"{b}.npz {b}_mol.npz {b}_am.npz", f"{b}_am.npz {b}_mg.npz {b}_amg.npz"]
        hip, inst, cm = OBS.get(n) or (gs[n]["hip"], gs[n].get("obs", "ESPRESSO"), gs[n].get("cont", "pix"))
        L["cmp"].append(f"{d} {NEW}_v{v}_amg {os.path.join(R, 'data/obs', hip + '_' + inst + '.npz')} {cm}")
        if hasH:
            L["hsynth"].append(f"{d} {NEW} {v}"); L["merge"].append(f"{b}_amg.npz {b}_h.npz {b}_amgh.npz")
            L["hcmp"].append(f"{d} {NEW}_v{v}_h {os.path.join(R, 'data/obs', HIP[n] + '_CRIRES.npz')} pix")
            L["cmpmerge"].append(f"{b}_amg_cmpw.json {b}_h_cmpw.json {b}_amgh_cmpw.json")
        sfx = "amgh" if hasH else "amg"
        st["cur"] = f"{NEW}_v{v}_{sfx}.npz"; st["cmp"] = f"{NEW}_v{v}_{sfx}_cmpw.json"
    if "teff" in st and "cur" in st["teff"]:
        st["teff"]["cur"] = st["teff"]["cur"].replace(f"/{old}.mod", f"/{NEW}.mod").replace(f"_{old}.", f"_{NEW}.")
cfg["note"] = f"{NEW} iteration of {os.path.basename(CFG)}"
json.dump(cfg, open(OUT, "w"), indent=1)
stem = os.path.splitext(os.path.basename(OUT))[0]
for nm, lst in L.items():
    open(os.path.join(G, f"ih_{nm}_{stem}.txt"), "w").write("\n".join(lst) + "\n")
print(len(L["synth"]), "optical-molecular/Mg syntheses,", len(L["hsynth"]), "H syntheses ->", OUT)
P
LINES=$($PY -c "import json;print(json.load(open('$C/$OUT.json'))['lines'])"); OPTL=${LINES%_h.csv}.csv
N=$(wc -l < $G/ih_synth_$OUT.txt); NH=$(wc -l < $G/ih_hsynth_$OUT.txt)
ms=$(sbatch --parsable --dependency=afterok:$jm:$ja --array=0-$((N-1)) $F/mol/synth_mol.sbatch $G/ih_synth_$OUT.txt $R/data/linelists/mol_lines_v1.csv)
mg=$(SUF=mg sbatch --parsable --dependency=afterok:$jm:$ja --array=0-$((N-1)) $F/mol/synth_mol.sbatch $G/ih_synth_$OUT.txt data/linelists/mg_lines_v1.csv)
mh=$(SUF=h WMAX=1e9 sbatch --parsable --dependency=afterok:$jm:$ja --array=0-$((NH-1)) $F/mol/synth_mol.sbatch $G/ih_hsynth_$OUT.txt data/linelists/molh_lines_v1t.csv)
# merges and optical comparisons (optical line list), then the CRIRES comparisons and their append (full list)
mc=$(sbatch --parsable --dependency=afterok:$ms:$mg:$mh:$s1:$s3 $F/mol/merge_cmp.sbatch $G/ih_merge_$OUT.txt $G/ih_cmp_$OUT.txt $R/$OPTL)
hp=$(sbatch --parsable --dependency=afterok:$mc $F/nir/h_post.sbatch /dev/null $G/ih_hcmp_$OUT.txt $G/ih_cmpmerge_$OUT.txt $R/$LINES)
echo $ms $mg $mh $mc $hp | tee $G/jobs_ih_$NEW.txt

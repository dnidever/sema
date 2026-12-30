#!/bin/bash
# One iteration of the full joint fit: optical atomic + molecular (_mol) + Mg I (_mg) + CRIRES H (_h) + C/O (_cno)
# + CRIRES K (_k) windows, for configs made by setup_h.py, setup_cno.py and setup_h.py with SUF=k.
#
# Steps:
#   1. iter.sh: the NEW models from FIT's steps, their atomic windows and the Sun/Arcturus comparisons.
#   2. For every star except the Sun, the NEW model's extra window sets that the star's current files carry
#      (the letters of its suffix: am = molecular, g = Mg I, h = H band, c = C/O, k = K band).
#   3. Merges in order (<NEW>.npz + _mol -> _am, + _mg -> _amg, + _h -> _amgh, + _cno -> _amghc, + _k -> _amghck),
#      the optical comparison of _amg, then the H, C/O and K comparisons, each appended to the previous one.
#   4. The joint fit of cfg/<OUTCFG>.json (Jacobian unchanged; cur/cmp/teff.cur moved to NEW).
# Every step skips outputs that already exist, so the chain can be resubmitted after a preemption.
#
# usage (Tempest, login shell): iter_all.sh FIT NEW OUTCFG
#   FIT     config name of the fit just made (models/giants/cfg/<FIT>.json and fit_<FIT>.json)
#   NEW     tag of the new models (e.g. m3)
#   OUTCFG  name of the config to write for the NEW iteration
R=/home/group/davidnidever/sema; C=$R/models/giants/cfg; G=$R/models/giants; F=$R/scripts/forward
PY="/home/group/davidnidever/synspec/apogee2/validation/env/bin/python -I"; export PYTHONNOUSERSITE=1
FIT=$1; NEW=$2; OUT=$3
bash $F/giants/iter.sh $FIT $NEW || exit 1
read jm js ja s1 s2 s3 c1 c2 < $G/jobs_$NEW.txt
$PY - $R $C/$FIT.json $NEW $C/$OUT.json <<'P' || exit 1
"""Write the NEW iteration's config and job lists for every extra window set (see iter_all.sh)."""
import sys, os, json
R, CFG, NEW, OUT = sys.argv[1:5]; cfg = json.load(open(CFG)); G = os.path.join(R, "models/giants")
gs = {s["name"]: s for s in json.load(open(os.path.join(R, "scripts/forward/giants.json")))["stars"]}
HIP = dict(arcturus="HIP69673", **{n: s["hip"] for n, s in gs.items()})
OBS = dict(arcturus=("HIP69673", "ESPRESSO", "pix"))
# window sets after the atomic one: (suffix letter in the merged name, synthesis suffix, comparison spectrum)
STAGES = [("h", "h", "crires"), ("c", "cno", "optical"), ("k", "k", "crires")]
L = {k: [] for k in ("synth", "h", "cno", "k", "merge", "cmp", "cmp_h", "cmp_cno", "cmp_k",
                     "cmpmerge_h", "cmpmerge_cno", "cmpmerge_k")}
for st in cfg["stars"]:
    old = st["cur"].split("_v")[0]; v = st["cur"].split("_v")[1].split("_")[0]; d = st["dir"]; n = st["name"]
    if n == "sun":                                # atomic windows only
        st["cur"] = st["cur"].replace(old + "_v", NEW + "_v", 1); st["cmp"] = st["cmp"].replace(old + "_v", NEW + "_v", 1)
    else:
        sfx = st["cur"].rsplit("_", 1)[1].replace(".npz", "")          # e.g. amghck or amgc
        assert sfx.startswith("amg"), f"{n}: unexpected suffix {sfx}"
        b = f"{d}/{NEW}_v{v}"; tag = f"{NEW}_v{v}"
        hip, inst, cm = OBS.get(n) or (gs[n]["hip"], gs[n].get("obs", "ESPRESSO"), gs[n].get("cont", "pix"))
        optobs = os.path.join(R, "data/obs", hip + "_" + inst + ".npz")
        crobs = os.path.join(R, "data/obs", HIP[n] + "_CRIRES.npz")
        L["synth"].append(f"{d} {NEW} {v}")
        L["merge"] += [f"{b}.npz {b}_mol.npz {b}_am.npz", f"{b}_am.npz {b}_mg.npz {b}_amg.npz"]
        L["cmp"].append(f"{d} {tag}_amg {optobs} {cm}")
        cur = "amg"
        for letter, ssuf, spec in STAGES:
            if letter not in sfx[3:]:
                continue
            L[ssuf].append(f"{d} {NEW} {v}")
            L["merge"].append(f"{b}_{cur}.npz {b}_{ssuf}.npz {b}_{cur}{letter}.npz")
            L["cmp_" + ssuf].append(f"{d} {tag}_{ssuf} {crobs if spec == 'crires' else optobs} {'pix' if spec == 'crires' else cm}")
            L["cmpmerge_" + ssuf].append(f"{b}_{cur}_cmpw.json {b}_{ssuf}_cmpw.json {b}_{cur}{letter}_cmpw.json")
            cur += letter
        assert cur == sfx, f"{n}: rebuilt suffix {cur} != {sfx}"
        st["cur"] = f"{tag}_{sfx}.npz"; st["cmp"] = f"{tag}_{sfx}_cmpw.json"
    if "teff" in st and "cur" in st["teff"]:
        st["teff"]["cur"] = st["teff"]["cur"].replace(f"/{old}.mod", f"/{NEW}.mod").replace(f"_{old}.", f"_{NEW}.")
cfg["note"] = f"{NEW} iteration of {os.path.basename(CFG)}"
json.dump(cfg, open(OUT, "w"), indent=1)
stem = os.path.splitext(os.path.basename(OUT))[0]
for nm, lst in L.items():
    open(os.path.join(G, f"ia_{nm}_{stem}.txt"), "w").write("\n".join(lst) + ("\n" if lst else ""))
print({k: len(v) for k, v in L.items()}, "->", OUT)
P
# line lists of each stage (each one extends the previous, so line indices agree): optical, + H, + C/O, + K
LK=$($PY -c "import json;print(json.load(open('$C/$OUT.json'))['lines'])")     # .../sun_mol_lines_v1_mg_h_cno_k.csv
LC=${LK%_k.csv}.csv; LH=${LC%_cno.csv}.csv; LO=${LH%_h.csv}.csv
for f in $LO $LH $LC $LK; do [ -s $R/$f ] || { echo "missing line list $f"; exit 1; }; done
n() { wc -l < $G/ia_$1_$OUT.txt; }
SY="sbatch --parsable --dependency=afterok:$jm:$ja"
ms=$($SY --array=0-$(($(n synth)-1)) $F/mol/synth_mol.sbatch $G/ia_synth_$OUT.txt $R/data/linelists/mol_lines_v1.csv)
mg=$(SUF=mg $SY --array=0-$(($(n synth)-1)) $F/mol/synth_mol.sbatch $G/ia_synth_$OUT.txt data/linelists/mg_lines_v1.csv)
mh=$(SUF=h WMAX=1e9 $SY --array=0-$(($(n h)-1)) $F/mol/synth_mol.sbatch $G/ia_h_$OUT.txt data/linelists/molh_lines_v1t.csv)
mc=$(SUF=cno WMAX=9000 $SY --array=0-$(($(n cno)-1)) $F/mol/synth_mol.sbatch $G/ia_cno_$OUT.txt data/linelists/cno_lines_v1.csv)
mk=$(SUF=k WMAX=1e9 $SY --array=0-$(($(n k)-1)) $F/mol/synth_mol.sbatch $G/ia_k_$OUT.txt data/linelists/molk_lines_v1t.csv)
# all merges + the optical comparison, then the H, C/O and K comparisons and their appends, in that order
p0=$(sbatch --parsable --dependency=afterok:$ms:$mg:$mh:$mc:$mk:$s1:$s3 $F/mol/merge_cmp.sbatch $G/ia_merge_$OUT.txt $G/ia_cmp_$OUT.txt $R/$LO)
p1=$(sbatch --parsable --dependency=afterok:$p0 $F/nir/h_post.sbatch /dev/null $G/ia_cmp_h_$OUT.txt $G/ia_cmpmerge_h_$OUT.txt $R/$LH)
p2=$(sbatch --parsable --dependency=afterok:$p1 $F/nir/h_post.sbatch /dev/null $G/ia_cmp_cno_$OUT.txt $G/ia_cmpmerge_cno_$OUT.txt $R/$LC)
p3=$(sbatch --parsable --dependency=afterok:$p2 $F/nir/h_post.sbatch /dev/null $G/ia_cmp_k_$OUT.txt $G/ia_cmpmerge_k_$OUT.txt $R/$LK)
ft=$(sbatch --parsable --dependency=afterok:$p3:$c2 $F/giants/fit.sbatch $OUT)
echo $ms $mg $mh $mc $mk $p0 $p1 $p2 $p3 $ft | tee $G/jobs_ia_$NEW.txt

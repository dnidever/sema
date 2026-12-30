#!/bin/bash
# One iteration for all stars of a joint fit: models -> synthesis -> comparisons (Sun/Arcturus included).
# usage (on Tempest, login shell): iter.sh FITNAME NEW   (FITNAME: models/giants/cfg/<FITNAME>.json + fit_<FITNAME>.json)
R=/home/group/davidnidever/sema; C=$R/models/giants/cfg; G=$R/scripts/forward/giants; F=$R/scripts/forward
PY="/home/group/davidnidever/synspec/apogee2/validation/env/bin/python -I"; export PYTHONNOUSERSITE=1
export TIO=/home/group/davidnidever/synspec/linelists_src/gfTiO.20.11   # ExoMol TiO in every window (from g3 on)
FIT=$1; NEW=$2; N=$(wc -l < $R/models/giants/stars.txt)
$PY $G/iterate.py $R $C/fit_$FIT.json $C/$FIT.json $NEW || exit 1
echo $NEW > $R/models/giants/tag_$NEW.txt
jm=$(sbatch --parsable --array=0-$((N-1)) $G/models.sbatch $NEW)
js=$(sbatch --parsable $F/mkmodels.sbatch $F/sun_$NEW.json $R/models/sun_jac_w25)
ja=$(sbatch --parsable $F/mkmodels.sbatch $F/arc_$NEW.json $R/models/arc_jac_w25)
s1=$(sbatch --parsable --dependency=afterok:$jm --array=0-$((N-1)) $G/synth.sbatch $R/models/giants/synth_$NEW.txt)
s2=$(MUS= WHALF=2.5 sbatch --parsable --dependency=afterok:$js --array=0 $F/synth_windows.sbatch $R/models/sun_jac_w25 $R/models/giants/tag_$NEW.txt 1.0)
s3=$(MUS=none WHALF=2.5 WMAX=7900 sbatch --parsable --dependency=afterok:$ja --array=0 $F/synth_windows.sbatch $R/models/arc_jac_w25 $R/models/giants/tag_$NEW.txt 1.7)
c1=$(sbatch --parsable --dependency=afterok:$s1 --array=0-$((N-1)) $G/cmp.sbatch $R/models/giants/cmp_$NEW.txt)
c2=$(sbatch --parsable --dependency=afterok:$s2:$s3 --array=0-1 $F/cmp_w25.sbatch $NEW)
echo $jm $js $ja $s1 $s2 $s3 $c1 $c2 | tee $R/models/giants/jobs_$NEW.txt

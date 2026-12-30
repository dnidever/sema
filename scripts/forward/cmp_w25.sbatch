#!/bin/bash
#SBATCH -A group-davidnidever -p unsafe --requeue -c 1 --mem=8G -t 6:00:00
#SBATCH -J sema_cmpw -o /home/group/davidnidever/sema/models/logs/cmpw_%A_%a.log
# wide-window comparisons (CONT=pix). usage: sbatch --array=0-1 cmp_w25.sbatch TAG   (task 0 Sun, 1 Arcturus)
export PYTHONNOUSERSITE=1 CONT=pix
R=/home/group/davidnidever/sema; M=$R/models; PY="/home/group/davidnidever/synspec/apogee2/validation/env/bin/python -I"
T=$1
if [ $SLURM_ARRAY_TASK_ID -eq 0 ]; then
  O=$M/sun_jac_w25/${T}_v1.0_cmpw.json; [ -s $O ] || { $PY $R/scripts/forward/compare_obs.py $R $M/sun_jac_w25/${T}_v1.0.npz $O.tmp 0.25 && mv $O.tmp $O; }
else
  O=$M/arc_jac_w25/${T}_v1.7_cmpw.json; [ -s $O ] || { $PY $R/scripts/forward/compare_flux.py $R $M/arc_jac_w25/${T}_v1.7.npz $R/data/obs/HIP69673_ESPRESSO.npz $O.tmp 0.35 && mv $O.tmp $O; }
fi

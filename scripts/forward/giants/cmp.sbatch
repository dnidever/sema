#!/bin/bash
#SBATCH -A group-davidnidever -p unsafe --requeue -c 1 --mem=8G -t 3:00:00
#SBATCH -J sema_gcmp -o /home/group/davidnidever/sema/models/logs/gcmp_%A_%a.log
# CONT=pix comparison with ESPRESSO. usage: sbatch --array=0-5 cmp.sbatch LIST   (lines: DIR TAG VMICRO OBS)
export PYTHONNOUSERSITE=1
R=/home/group/davidnidever/sema; read D T V OBS CM <<< "$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" $1)"
export CONT=${CM:-pix}; O=$D/${T}_v${V}_cmpw.json; [ -s $O ] && exit 0
/home/group/davidnidever/synspec/apogee2/validation/env/bin/python -I $R/scripts/forward/compare_flux.py $R $D/${T}_v${V}.npz $OBS $O.tmp 0.35 && mv $O.tmp $O

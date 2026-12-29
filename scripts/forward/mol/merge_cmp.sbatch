#!/bin/bash
#SBATCH -A group-davidnidever -p unsafe --requeue -c 1 --mem=8G -t 3:00:00
#SBATCH -J sema_mcmp -o /home/group/davidnidever/sema/models/logs/mcmp_%j.log
# merge atomic + molecular windows for every model, then compare the current models.
# usage: sbatch merge_cmp.sbatch MERGELIST CMPLIST COMBLINES
export PYTHONNOUSERSITE=1; R=/home/group/davidnidever/sema; PY="/home/group/davidnidever/synspec/apogee2/validation/env/bin/python -I"
while read a b o; do [ -s $o ] || $PY $R/scripts/forward/mol/merge_npz.py $a $b $o || echo "merge failed $o"; done < $1
while read D T OBS CM; do O=$D/${T}_cmpw.json; [ -s $O ] && continue
  CONT=$CM LINES=$3 $PY $R/scripts/forward/compare_flux.py $R $D/$T.npz $OBS $O.tmp 0.35 && mv $O.tmp $O; done < $2

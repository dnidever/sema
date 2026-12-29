#!/bin/bash
#SBATCH -A group-davidnidever -p unsafe --requeue -c 1 --mem=8G -t 4:00:00
#SBATCH -J sema_hpost -o /home/group/davidnidever/sema/models/logs/hpost_%j.log
# merge H windows into the models' npz, compare the current models' H windows with CRIRES, append to the optical comparison.
# usage: sbatch h_post.sbatch MERGELIST CMPLIST CMPMERGELIST COMBLINES
export PYTHONNOUSERSITE=1; R=/home/group/davidnidever/sema; PY="/home/group/davidnidever/synspec/apogee2/validation/env/bin/python -I"
while read a b o; do [ -s $o ] || $PY $R/scripts/forward/mol/merge_npz.py $a $b $o || echo "merge failed $o"; done < $1
while read D T OBS CM; do O=$D/${T}_cmpw.json; [ -s $O ] && continue
  CONT=$CM LINES=$4 $PY $R/scripts/forward/compare_flux.py $R $D/$T.npz $OBS $O.tmp 0.35 && mv $O.tmp $O; done < $2
while read a b o; do $PY $R/scripts/forward/nir/merge_cmpw.py $a $b $o; done < $3

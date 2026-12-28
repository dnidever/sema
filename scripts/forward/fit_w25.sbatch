#!/bin/bash
#SBATCH -A group-davidnidever -p unsafe --requeue -c 1 --mem=8G -t 2:00:00
#SBATCH -J sema_fitw -o /home/group/davidnidever/sema/models/logs/fitw_%j.log
# usage: sbatch fit_w25.sbatch CONFIG [CONFIG ...]   (names without .json, in scripts/forward)
export PYTHONNOUSERSITE=1
R=/home/group/davidnidever/sema; F=$R/scripts/forward; PY="/home/group/davidnidever/synspec/apogee2/validation/env/bin/python -I"
cd $F
for c in "$@"; do echo "######## $c"; $PY fit_joint.py $c.json $R/models/arc_jac_w25/fit_$c; done

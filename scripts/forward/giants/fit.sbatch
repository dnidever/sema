#!/bin/bash
#SBATCH -A group-davidnidever -p unsafe --requeue -c 1 --mem=16G -t 3:00:00
#SBATCH -J sema_gfit -o /home/group/davidnidever/sema/models/logs/gfit_%j.log
# joint fit(s). usage: sbatch fit.sbatch CONFIG [CONFIG ...]   (names without .json, in models/giants/cfg/)
export PYTHONNOUSERSITE=1
R=/home/group/davidnidever/sema; C=$R/models/giants/cfg; PY="/home/group/davidnidever/synspec/apogee2/validation/env/bin/python -I"
for c in "$@"; do echo "######## $c"; $PY $R/scripts/forward/fit_joint.py $C/$c.json $C/fit_$c; done

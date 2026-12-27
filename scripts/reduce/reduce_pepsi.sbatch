#!/bin/bash
#SBATCH -A group-davidnidever -p unsafe --requeue -c 1 --mem=16G -t 4:00:00
#SBATCH -J sema_pepsi -o /home/group/davidnidever/sema/data/obs/logs/pepsi_%j.log
export PYTHONNOUSERSITE=1 PYTHONPATH=$HOME/projects/dlnpyutils
R=/home/group/davidnidever/sema
/home/group/davidnidever/synspec/apogee2/validation/env/bin/python -I $R/scripts/reduce/reduce_pepsi.py $R "$@"

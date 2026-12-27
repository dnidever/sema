#!/bin/bash
#SBATCH -A group-davidnidever -p unsafe --requeue
#SBATCH -c 1 --mem=16G -t 2:00:00 -J sema_red
#SBATCH -o /home/group/davidnidever/sema/data/obs/logs/%x_%A_%a.out
export PYTHONNOUSERSITE=1 OMP_NUM_THREADS=1
S=/home/group/davidnidever/sema
STAR=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $S/data/obs/stars.txt)
/home/group/davidnidever/synspec/apogee2/validation/env/bin/python -I $S/scripts/reduce/run_star.py $S $STAR

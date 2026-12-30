#!/bin/bash
#SBATCH -A group-davidnidever -p unsafe --requeue -c 2 --mem=48G -t 6:00:00
#SBATCH -J sema_models -o /home/group/davidnidever/sema/models/logs/models_%j.log
. /home/x51j468/giantlayers-atmos/jobs/env.sh
export NUMBA_NUM_THREADS=2 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 PYTHONUNBUFFERED=1
PYTHONPATH=$GLA/giantlayers_phys/src $GLA/env/bin/python /home/group/davidnidever/sema/scripts/forward/mkmodels.py "$@"

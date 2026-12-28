#!/bin/bash
#SBATCH -A group-davidnidever -p unsafe --requeue -c 2 --mem=24G -t 2:00:00
#SBATCH -J sema_gmod -o /home/group/davidnidever/sema/models/logs/gmod_%A_%a.log
# fixed-T model for one giant and iteration. usage: sbatch --array=0-5 models.sbatch NEW
. /home/x51j468/giantlayers-atmos/jobs/env.sh
export NUMBA_NUM_THREADS=2 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 PYTHONUNBUFFERED=1
R=/home/group/davidnidever/sema; S=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" $R/models/giants/stars.txt); D=$R/models/giants/$S
[ -s $D/spec_$1.json ] || exit 0
PYTHONPATH=$GLA/giantlayers_phys/src $GLA/env/bin/python $R/scripts/forward/mkmodels.py $D/spec_$1.json $D

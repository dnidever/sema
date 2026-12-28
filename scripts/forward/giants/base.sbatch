#!/bin/bash
#SBATCH -A group-davidnidever -p unsafe --requeue -c 2 --mem=24G -t 4:00:00
#SBATCH -J sema_gbase -o /home/group/davidnidever/sema/models/logs/gbase_%A_%a.log
# GiantLayers RE base model, then the fixed-T Jacobian models. usage: sbatch --array=0-5 base.sbatch [ITER=it0]
. /home/x51j468/giantlayers-atmos/jobs/env.sh
export NUMBA_NUM_THREADS=2 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 PYTHONUNBUFFERED=1
R=/home/group/davidnidever/sema; IT=${1:-it0}
S=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" $R/models/giants/stars.txt); D=$R/models/giants/$S
if [ ! -s $D/gl_base.mod ]; then
  PYTHONPATH=$GLA/giantlayers_phys/src $GLA/env/bin/python -m giantlayers.atmos.cli model --iterations 60 \
    --no-plane-parallel-fallback $(cat $D/base.args) --output $D/gl_base.mod.tmp > $D/gl_base.log 2>&1
  grep -qE "^converged" $D/gl_base.log || { echo "$S base NOT converged"; tail -5 $D/gl_base.log; exit 1; }
  mv $D/gl_base.mod.tmp $D/gl_base.mod
fi
PYTHONPATH=$GLA/giantlayers_phys/src $GLA/env/bin/python $R/scripts/forward/mkmodels.py $D/jac_$IT.json $D

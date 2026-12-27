#!/bin/bash
#SBATCH --job-name=glrf
#SBATCH --partition=unsafe
#SBATCH --account=group-davidnidever
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=03:00:00
#SBATCH --requeue
#SBATCH --output=/home/x51j468/giantlayers-atmos/runs/physexp/rf/slurm_%A_%a.out
# array 0..25: task 25 = base, 0..24 = depth bins (p and m)
R=/home/x51j468/giantlayers-atmos/runs/physexp/rf; GLA=/home/x51j468/giantlayers-atmos
. $GLA/jobs/env.sh; export PYTHONNOUSERSITE=1 OMP_NUM_THREADS=1
i=$SLURM_ARRAY_TASK_ID; MD=$R/mods
if [ $i = 25 ]; then T="base"; ib=-1; else T="p$(printf %02d $i) m$(printf %02d $i)"; ib=$i; fi
ok=1; for t in $T; do [ -s $MD/$t.mod ] || ok=0; done
[ $ok = 1 ] || PYTHONPATH=$GLA/giantlayers_phys/src $GLA/env/bin/python -s $R/mkpert.py $R/base_in.mod $MD $ib
md5sum ~/projects/synspec/bin/synspec54 | cut -c1-8
/home/group/davidnidever/synspec/apogee2/validation/env/bin/python $R/synth.py $MD $T

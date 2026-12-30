#!/bin/bash
#SBATCH -A group-davidnidever -p unsafe --requeue -c 1 --mem=8G -t 12:00:00
#SBATCH -J sema_synth -o /home/group/davidnidever/sema/models/logs/synth_%A_%a.log
# usage: sbatch --array=0-N synth_windows.sbatch MODELDIR TAGLIST VMICRO   (TAGLIST: file, one model tag per line)
export PYTHONNOUSERSITE=1 PATH=$HOME/bin:$PATH
R=/home/group/davidnidever/sema; MD=$1; TAG=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" $2); V=${3:-1.0}
export MUS=${MUS:-} WHALF=${WHALF:-0.6}
cd $TMPDIR 2>/dev/null || cd /tmp
/home/group/davidnidever/synspec/apogee2/validation/env/bin/python -I $R/scripts/forward/synth_windows.py $R $MD/$TAG.mod $MD/${TAG}_v${V}.npz $V

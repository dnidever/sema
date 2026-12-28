#!/bin/bash
#SBATCH -A group-davidnidever -p unsafe --requeue -c 1 --mem=8G -t 6:00:00
#SBATCH -J sema_gsyn -o /home/group/davidnidever/sema/models/logs/gsyn_%A_%a.log
# flux-only wide-window synthesis. usage: sbatch --array=0-N synth.sbatch LIST   (lines: DIR TAG VMICRO)
export PYTHONNOUSERSITE=1 PATH=$HOME/bin:$PATH MUS=none WHALF=2.5 WMAX=7900
R=/home/group/davidnidever/sema; read D T V <<< "$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" $1)"
O=$D/${T}_v${V}.npz; [ -s $O ] && exit 0
cd $TMPDIR 2>/dev/null || cd /tmp
/home/group/davidnidever/synspec/apogee2/validation/env/bin/python -I $R/scripts/forward/synth_windows.py $R $D/$T.mod $O $V

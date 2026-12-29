#!/bin/bash
#SBATCH -A group-davidnidever -p unsafe --requeue -c 1 --mem=8G -t 8:00:00
#SBATCH -J sema_msyn -o /home/group/davidnidever/sema/models/logs/msyn_%A_%a.log
# molecular-window synthesis. usage: sbatch --array=0-N synth_mol.sbatch LIST MOLLINES   (lines: DIR TAG VMICRO)
export PYTHONNOUSERSITE=1 PATH=$HOME/bin:$PATH MUS=none WHALF=2.5 WMAX=${WMAX:-7900} LINES=$2
export TIO=/home/group/davidnidever/synspec/linelists_src/gfTiO.20.11
R=/home/group/davidnidever/sema; read D T V <<< "$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" $1)"
O=$D/${T}_v${V}_${SUF:-mol}.npz; [ -s $O ] && exit 0
cd $TMPDIR 2>/dev/null || cd /tmp
/home/group/davidnidever/synspec/apogee2/validation/env/bin/python -I $R/scripts/forward/synth_windows.py $R $D/$T.mod $O $V

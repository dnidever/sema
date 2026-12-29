#!/bin/bash
#SBATCH -A group-davidnidever -p unsafe --requeue -c 1 --mem=8G -t 12:00:00
#SBATCH -J sema_molsel -o /home/group/davidnidever/sema/models/logs/molsel_%A_%a.log
# usage: sbatch --array=0-N select_synth.sbatch LIST   (lines: MODEL VMICRO OUTDIR VARIANT)
export PYTHONNOUSERSITE=1 PATH=$HOME/bin:$PATH
R=/home/group/davidnidever/sema; read M V O VAR <<< "$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" $1)"
cd $TMPDIR 2>/dev/null || cd /tmp
/home/group/davidnidever/synspec/apogee2/validation/env/bin/python -I $R/scripts/forward/mol/select_synth.py $R $M $V $O $VAR

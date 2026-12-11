#!/bin/bash
# NEMO_BACKEND=slurm
# nemo.sh supplies the allocation options and runs the generated workload.
# Keep a single submission command, with the original WorkDir.
exec sbatch --parsable nemo.sh "$1"

# For Task Spooler, remove the NEMO_BACKEND marker and use this instead:
# exec ts bash "$1"

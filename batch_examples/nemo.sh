#!/bin/bash
#SBATCH --mem=100GB
#SBATCH --time=1-0
#SBATCH -N 1
#SBATCH -n 40
#SBATCH --partition=xeon40
set -e
module load QChem/5.2-multicore

# Give this job its own Q-Chem scratch directory. Keep Slurm's output.
export QCLOCALSCR
QCLOCALSCR=$(mktemp -d "${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/nemo-qchem.XXXXXXXX")
trap 'rm -rf -- "$QCLOCALSCR"' EXIT
bash "$1"

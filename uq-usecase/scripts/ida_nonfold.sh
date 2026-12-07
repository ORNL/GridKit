#!/bin/bash
# Follow-up on non-fold IDACalcIC failures (ida_nonfold_seed.py): fault-on continuation
# (default and fine step limits) and two campaign-exact runs (case.json and solver.json
# unchanged, fault off at 1.1 s) to check reproducibility of the clearing-time IDACalcIC.
# usage: srun --partition=short --account=scidac --cpus-per-task=32 --time=02:00:00 bash scripts/ida_nonfold.sh --max-rows 120
#   or:  sbatch scripts/ida_nonfold.sh --max-rows 120
#SBATCH --job-name=ida_nonfold
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=02:00:00
#SBATCH --account=scidac
#SBATCH --partition=short
#SBATCH --output=/scratch/isatkaus/gridkit-analysis/ida_nonfold/slurm_%j.log

set -u
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

PY=/home/isatkaus/flash-w-dom/conda-envs/h-py312-basic/bin/python
S=/home/isatkaus/gridkit/uq-usecase/scripts

echo "host=$(hostname) cpus=${SLURM_CPUS_PER_TASK:-?}"
$PY -u "$S/ida_nonfold_seed.py" --jobs "${SLURM_CPUS_PER_TASK:-16}" "$@"
echo "done"

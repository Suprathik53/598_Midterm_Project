#!/bin/bash
#SBATCH --account=26fa-cs598pa-eng
#SBATCH --partition=eng-instruction
#SBATCH --nodes=2
#SBATCH --ntasks-per-node=32
#SBATCH --cpus-per-task=1
#SBATCH --constraint=amd
#SBATCH --exclusive
#SBATCH --time=00:45:00
#SBATCH --job-name=heat3d-pilot
#SBATCH --output=heat3d-pilot-%j.log
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
module load openmpi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
dir="data/pilot3d-${SLURM_JOB_ID}"
mkdir -p "$dir"
{ date -u; hostname; module list 2>&1; mpirun --version; mpicxx --version; cmake --version; env | grep '^SLURM_'; } > "$dir/environment.txt"
srun --nodes=2 --ntasks=2 --ntasks-per-node=1 bash -c 'hostname; lscpu' > "$dir/per-node-cpu.txt"
sha256sum src/3d/heat3d.hpp src/3d/main.cpp build/implicit_heat_3d scripts/run_3d_matrix.py > "$dir/source.sha256"
python3 scripts/run_3d_matrix.py --mode pilot --output-dir "$dir"

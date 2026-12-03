#!/bin/bash
#SBATCH --account=26fa-cs598pa-eng
#SBATCH --partition=eng-instruction
#SBATCH --nodes=2
#SBATCH --ntasks-per-node=32
#SBATCH --cpus-per-task=1
#SBATCH --constraint=amd
#SBATCH --exclusive
#SBATCH --time=01:00:00
#SBATCH --job-name=heat3d-supplement
#SBATCH --output=heat3d-supplement-%j.log
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
module load openmpi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
dir="data/supplement3d-${SLURM_JOB_ID}"
mkdir -p "$dir"
{ date -u; hostname; module list 2>&1; mpirun --version; mpicxx --version; cmake --version; env | grep '^SLURM_'; } > "$dir/environment.txt"
srun --nodes=2 --ntasks=2 --ntasks-per-node=1 bash -c 'hostname; lscpu' > "$dir/per-node-cpu.txt"
sha256sum src/main.cpp src/3d/heat3d.hpp src/3d/main.cpp build/implicit_heat build/implicit_heat_3d scripts/run_3d_supplement.py > "$dir/source.sha256"
python3 scripts/run_3d_supplement.py --output-dir "$dir"

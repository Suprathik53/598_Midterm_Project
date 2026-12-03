#!/bin/bash
#SBATCH --account=26fa-cs598pa-eng
#SBATCH --partition=eng-instruction
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --time=00:20:00
#SBATCH --job-name=heat3d-evolve
#SBATCH --output=heat3d-evolve-%j.log
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
module load openmpi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
dir="data/evolution3d-${SLURM_JOB_ID}"
mkdir -p "$dir"
sha256sum src/3d/heat3d.hpp src/3d/main.cpp build/implicit_heat_3d > "$dir/source.sha256"
mpirun --bind-to core --report-bindings -np 8 ./build/implicit_heat_3d \
  --Nx 64 --Ny 64 --Nz 64 --px 2 --py 2 --pz 2 --h .01 --r 2 \
  --solver cg --steps 100 --warmup-steps 1 --tol 1e-8 \
  --slice-prefix "$dir/center" --snapshot-steps 0,5,20,50,100 --output "$dir/run.json" \
  2> "$dir/launcher.stderr.txt"

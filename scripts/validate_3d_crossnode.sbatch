#!/bin/bash
#SBATCH --account=26fa-cs598pa-eng
#SBATCH --partition=eng-instruction
#SBATCH --nodes=2
#SBATCH --ntasks-per-node=4
#SBATCH --cpus-per-task=1
#SBATCH --constraint=amd
#SBATCH --exclusive
#SBATCH --time=00:10:00
#SBATCH --job-name=heat3d-crosscheck
#SBATCH --output=heat3d-crosscheck-%j.log
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
module load openmpi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
sha256sum src/3d/heat3d.hpp src/3d/main.cpp tests/test_crossnode3d.py build/implicit_heat_3d
python3 tests/test_crossnode3d.py

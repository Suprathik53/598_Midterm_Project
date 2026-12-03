#!/bin/bash
#SBATCH --account=26fa-cs598pa-eng
#SBATCH --partition=eng-instruction
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --time=00:20:00
#SBATCH --job-name=heat3d-validation
#SBATCH --output=heat3d-validation-%j.log
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
module load openmpi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j 2
sha256sum src/3d/heat3d.hpp src/3d/main.cpp tests/test_stencil3d.cpp tests/test_integration3d.py build/implicit_heat_3d
python3 tests/test_integration3d.py

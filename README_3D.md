# Rectangular 3D implicit heat: final study

The 3D implementation and experiments are separate from the existing 2D project. See `3D_FINAL_PROJECT_IMPLEMENTATION_AND_RESEARCH_PLAN.md` for design, `results/final-3d/STATUS.md` for experiment status, and `report/final-3d/final_report.md` or `.pdf` for measured findings. Pilot data are not included in the final conclusions.

## Build and validate

Use an MPI compiler and CMake in an allocated compute environment:

```bash
module load openmpi
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j 2
python3 tests/test_integration3d.py
```

The local `scripts/validate_3d.sbatch` runs this inside an eight-rank Slurm allocation; verify its account, partition and MPI module on your system. `scripts/validate_3d_crossnode.sbatch` verifies 8-rank layouts on two nodes and requires a suitable two-node allocation. Run multi-rank tests on allocated compute nodes, not the cluster login node.

## Solver options

Example inside an appropriate allocation:

```bash
mpirun -np 8 ./build/implicit_heat_3d \
  --Nx 32 --Ny 24 --Nz 16 --px 2 --py 2 --pz 2 \
  --h 0.01 --r 2 --solver cg --steps 5 --tol 1e-8
```

Specify all of `--px --py --pz` or omit them for `MPI_Dims_create`. `--auto-dims` is incompatible with manually supplied dimensions. Use equal `--h H --r R`, or `--hx HX --hy HY --hz HZ --dt DT` for unequal spacing; `--h H --dt DT` also works. The physical lengths are `(Naxis+1)*haxis`. Do not provide both `--r` and `--dt`. The default Gaussian is defined in normalized physical coordinates; `--init sine` is for validation and `--init zero` exercises zero RHS. `--solver jacobi` uses `--jacobi-check-every 10` by default. `--help` lists available options.

Each rank owns a rectangular block with one halo layer; the 7-point operator exchanges six faces using blocking MPI calls. Both solvers start each physical solve from `x=b` and require a recomputed true relative residual at or below tolerance. The timed region excludes that verification. The JSON record includes per-step per-rank elapsed/component timings, the critical rank, grid/host/neighbors, iteration counts and residuals. `other_s` is recorded separately; `compute_s` includes packing and unpacking. MPI time includes waiting and is not a direct network-only measurement.

`--dump-field PATH` is restricted to at most one million cells and intended only for small tests. For actual visualization, `--slice-prefix PREFIX --snapshot-steps 0,5,20` writes the center-z x–y slice at selected steps; `scripts/visualize_3d.py` plots actual slices with a common color scale.

## Cluster studies

`scripts/run_3d_matrix.py --mode pilot --dry-run --output-dir data/pilot` prints the pilot commands. `scripts/pilot_3d.sbatch` and `scripts/submit_3d.sbatch` are cluster-specific templates requiring verification before use; the runner uses one node for P=1 and an even two-node split for larger P, checks host placement, randomizes order with a recorded seed, and preserves existing output records. `scripts/analyze_3d.py RAW_DIR --output OUTPUT_DIR` checks records and writes summary/crossover tables and scaling graphs. Pilot has one trial per group and cannot establish a stable crossover.

MPI fraction is `(halo_s+reduction_s)/(compute_s+halo_s+reduction_s)`, computed separately for each trial from the sum of each step's critical-rank components. Compare medians and trial ranges, not independent component maxima. P=1 changes topology relative to P>=2, and trials in one allocation do not measure day-to-day variability.

## Reproduce final analysis and deliverables

With Python, NumPy and Matplotlib installed, from the project root:

```bash
python scripts/analyze_3d.py results/final-3d/data/core3d-12912831 --output results/final-3d/core-analysis-12912831
python scripts/analyze_3d_supplement.py results/final-3d/data/supplement3d-12912886 --output results/final-3d/supplement-analysis-12912886
python scripts/audit_final3d.py --output results/final-3d/audit.json
python scripts/final3d_figures.py
python scripts/make_final3d_deliverables.py --pdf
```

The last command regenerates the final report and presentation from the audited data; `--pdf` requires Chrome or Edge, or use `--browser PATH`. Omit `--pdf` to produce Markdown/HTML without rendering PDFs. The presentation is `slides/final-3d/presentation.html` or `.pdf`, with speaker notes and a Q&A guide alongside it. Open the HTML in a desktop browser and use left/right arrows to navigate; `F` requests fullscreen. The separate legacy 2D deliverables are unchanged.

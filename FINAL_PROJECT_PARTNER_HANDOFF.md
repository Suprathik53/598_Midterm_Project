# Partner handoff: 3D implicit heat final project

This document is a starting point for a teammate or coding agent. It distinguishes measured work from ideas that have **not** been run. Read `3D_FINAL_PROJECT_IMPLEMENTATION_AND_RESEARCH_PLAN.md` for the full specification and `results/final-3d/STATUS.md` for the detailed experiment status. The existing midterm's 2D code, source data, report, and presentations remain in the repository; do not overwrite or silently merge their data with the 3D study.

## 1. What the project asks

The midterm compared distributed Jacobi and conjugate gradient (CG) for implicit 2D heat diffusion and measured when MPI-call time exceeded local compute time. The final-project extension implements **3D rectangular volumes** and asks how both the shape of the global domain and the shape of the MPI Cartesian process grid—**slab, pencil, and 3D block**—affect:

1. Jacobi versus CG iterations and time to solution.
2. Strong scaling, speedup, and efficiency.
3. Halo time, reduction time, local computation, and the **communication/compute crossover** for each solver, shape, and layout.
4. Communication face geometry, neighbor counts, and rank-to-node placement.
5. Weak scaling, a carefully qualified matched-unknown 2D/3D comparison, and actual longer-time 3D heat evolution.

The required 3D core and supplemental benchmark jobs are complete. The final report and slides are **evidence-based drafts**, not a guarantee that every optional experiment or presentation refinement is finished.

## 2. Mathematical and numerical model

- 3D constant-diffusivity heat equation on a rectangular domain with zero Dirichlet temperature on all six faces.
- Backward Euler produces `A*x=b` at each physical timestep. `b` is the previous field; `x` is the new field.
- Matrix-free seven-point operator. For `rx=alpha*dt/hx²`, `ry=alpha*dt/hy²`, `rz=alpha*dt/hz²`, the diagonal is `1+2*(rx+ry+rz)` and the six neighbor coefficients are `-rx`, `-ry`, `-rz` by axis. For equal spacing all three are `r` and the diagonal is `1+6r`.
- Both solvers start each physical step from `x=b` and use the same true-relative-residual tolerance, normally `1e-8`. Jacobi checks the initial state, update 1, every 10 updates by default, and the cap. CG is unpreconditioned and ordinarily has two dot-product reductions per update. A recomputed true residual after the timed solve determines acceptance.
- A deterministic multi-feature Gaussian field is used for performance; sine and zero fields are used for validation.
- Timing uses `MPI_Wtime`: local arithmetic and packing as `compute_s`; blocking neighbor exchanges as `halo_s`; solver collective calls as `reduction_s`; residual bookkeeping as `other_s`. MPI time includes waiting and imbalance, not just network transfer.
- For each physical step, select the rank with the longest total solve time, then use that same rank's timing components. Run-level solver time and components sum each step's own critical rank, which can change between steps. This is **not** a continuously measured whole-application wall time.
- For each trial, `MPI_fraction=(halo_s+reduction_s)/(compute_s+halo_s+reduction_s)`. Other time is excluded from that fraction. Analyze the median of trial fractions, not a ratio of independently computed component medians.

## 3. Where to start

| Purpose | Path |
|---|---|
| Full final-project plan | `3D_FINAL_PROJECT_IMPLEMENTATION_AND_RESEARCH_PLAN.md` |
| 3D build/run and regeneration instructions | `README_3D.md` |
| Implemented code and record output | `src/3d/main.cpp`, `src/3d/heat3d.hpp` |
| Build targets, preserving 2D | `CMakeLists.txt`: `implicit_heat_3d`, `test_stencil3d` |
| Tests | `tests/test_stencil3d.cpp`, `tests/test_integration3d.py`, `tests/test_crossnode3d.py` |
| Results and study status | `results/final-3d/STATUS.md`, `results/final-3d/findings.md` |
| Comprehensive report draft | `report/final-3d/final_report.md`, `.html`, `.pdf` |
| 14-slide presentation draft | `slides/final-3d/presentation.html`, `.pdf` |
| Presentation support | `slides/final-3d/speaker_notes.md`, `slides/final-3d/qa.md` |
| Final-project figures and traceability tables | `figures/final-3d/` |
| Core raw records, stdout/stderr, rank binding, node metadata and source hashes | `results/final-3d/data/core3d-12912831/` |
| Supplemental raw records and metadata | `results/final-3d/data/supplement3d-12912886/` |
| Validation, two-node validation, 2D regression, pilot and evolution | `results/final-3d/` |
| Post-run audit | `results/final-3d/audit.json`; script `scripts/audit_final3d.py` |

The `slides/final-3d/presentation.html` uses left/right navigation and `F` for fullscreen. The PDF has 14 landscape pages. Speaker notes target approximately 10 minutes excluding questions; adjust to the team's actual presentation requirements. This draft has no final author names.

## 4. Implementation and CLI

The 3D executable is a separate target; it does not replace `build/implicit_heat` (2D). Cartesian decomposition uses quotient/remainder partitioning, six blocking face exchanges, nonperiodic boundaries, and one ghost layer. The equal-spacing convenience options are `--h` and `--r`; unequal spacings use `--hx`, `--hy`, `--hz`, and `--dt`. The global physical lengths are `(Nx+1)*hx`, `(Ny+1)*hy`, `(Nz+1)*hz`.

**Example only; run MPI on allocated compute nodes, not a login node:**

```bash
module load openmpi
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j 2
mpirun -np 8 ./build/implicit_heat_3d \
  --Nx 32 --Ny 24 --Nz 16 --px 2 --py 2 --pz 2 \
  --h 0.01 --r 2 --solver cg --steps 5 --tol 1e-8
```

Manually supplied `px*py*pz` must equal P; omit process-grid flags to use `MPI_Dims_create`. `--dump-field` is limited to small tests; `--slice-prefix` and `--snapshot-steps` write central-z planes. See `README_3D.md` and `--help` for details. The benchmarked 3D code was compiled in Release; the two harmless-looking `-Wmisleading-indentation` compiler warnings are recorded in the validation log. If editing source to address warnings, **rerun validation and retain the source/binary provenance of historical measurements**; do not imply a new binary produced the old results.

## 5. Validation performed

The final 3D cluster validation job **12912653** passed the direct seven-point stencil and six-face halo tests, Cartesian orientations and uneven/single-cell blocks, independent small-grid serial-reference comparisons for both solvers, independently recomputed residuals, unequal-spacing discrete sine-mode amplification, fixed-time continuous refinement, zero and initially converged states, cap/nonconvergence and invalid inputs, positive/nonincreasing maxima, timing selection, and actual slice extraction. It reproduced a CG case where the internal recursive residual passed but the independently recomputed true residual failed; the solver rejected it.

Separate cross-node job **12912808** compared both solvers to the independent serial reference using slab `8×1×1`, pencil `4×2×1`, and block `2×2×2` layouts on two nodes. The earlier 2D regression job **12912709** passed. Logs are under `results/final-3d/`. These are substantial tests, **not** a formal proof for every possible case.

## 6. Measurements collected

### Pilot

Job **12912654**: 42 one-trial cases, 0 recorded failures, all with nonzero solver work. It helped establish feasibility and is **not** the basis for final statistical claims.

### Main shape/layout strong scaling

Job **12912831**: 390 valid trial records in 78 groups of five:

| Global shape | Grid points | Physical lengths when h=0.01 |
|---|---:|---:|
| Cube `128×128×128` | 2,097,152 | `1.29×1.29×1.29` |
| Long box `256×128×64` | 2,097,152 | `2.57×1.29×0.65` |
| Thin box `512×128×32` | 2,097,152 | `5.13×1.29×0.33` |

For both Jacobi and CG, the core tests slab, pencil and block layouts at P=8,16,32,64 and a single P=1 baseline per shape/solver. Example process grids at P=64 are `64×1×1`, `8×8×1`, `4×4×4`. All use equal spacing `h=0.01`, `r=2`, `alpha=1`, `dt=0.0002`, `tol=1e-8`, one discarded/reset warm-up and five measured timesteps. Thus the core five-step physical final time is `0.001`. Global domain lengths and normalized initial fields vary across shapes, so shape comparisons are **not identical physical problems**.

The job ran sequential randomized trial order on two exclusive AMD EPYC 7713 nodes, with core binding and recorded rank-to-host mappings. P=1 necessarily uses one node; all other core counts use an even split over two nodes.

### Supplemental

Job **12912886**: 150 valid records in 30 groups of five, including:

- Matched-unknown comparisons: 2D `512²` versus 3D `64³`, and 2D `1024²` versus 3D `128×128×64`; P=1,8,64; both solvers.
- 3D weak scaling: 64³ owned cells per rank at global 64³/P1, 128³/P8, and 256³/P64, both solvers. Here h, r, dt and the five-step physical duration are fixed; physical domain size and normalized initial field change.

**Causal caution:** matching unknown counts does not match the 2D/3D operator, physical spacing, timestep, initial field, domain, solver implementation, or process-grid geometry. Do not attribute timing differences to dimensionality alone.

### Longer physical evolution

Job **12912726**: separate 64³, eight-rank CG run, 100 steps, `h=0.01`, `r=2`, `dt=0.0002`, final physical time `0.02`. Saved central-z slices at steps 0, 5, 20, 50, 100 with shared color scale: `results/final-3d/evolution3d-12912726.png`. The **slice** peak fell from about 0.4968 to 0.0700; these are not full-volume maxima. This is a single diagnostic run, not part of the repeated scaling matrix.

## 7. Main observed findings

- CG had lower **median total solve time** than Jacobi in all 39 matched core groups, including P=1 baselines. For cube/P64/block, median Jacobi was about 335.32 ms and CG 110.38 ms, a ratio of medians of about 3.04. Cube update counts over five steps were 850 Jacobi and 99 CG for the tested layouts/rank counts.
- Decomposition matters, but **no one layout wins every case**. Cube/P64 Jacobi slab/block median-time ratio is about 2.90; cube CG ratio is about 1.51. On the thin box at P64, pencil beat the tested block layout for both solvers. On the long box at P64, Jacobi's smallest median was pencil while CG's was slab. Do not turn measured rankings into universal claims.
- Cube communication crossover: slabs for both solvers between P=8–16; pencils and blocks for both between P=16–32. The full table, including long and thin boxes, is in `results/final-3d/core-analysis-12912831/crossovers.csv`. These are **first sampled median brackets**, not exact thresholds.
- Important uncertainty: thin/CG/pencil at P=32 and thin/Jacobi/pencil at P=32 have trial MPI-fraction ranges spanning the 50% threshold. Some curves are nonmonotonic. The core timing groups thin/CG/pencil/P8 and thin/Jacobi/pencil/P32 have time CV greater than 10% (about 11.9% and 13.5%). Keep all raw trials and report their ranges.
- At cube/P64 the geometry-derived directed inter-rank face-cell sends per full halo exchange are 2,064,384 (slab), 458,752 (pencil), and 294,912 (block), while directed non-null neighbor-message counts are 126, 224, and 288. These are **derived geometry counts**, not measured network bytes or latency. Recorded mapping produces 32,768 directed cross-node face cells per exchange for each of these particular cube layouts.
- Weak-scaling median five-step time rises from about 0.563 to 5.491 s for Jacobi and 0.161 to 0.550 s for CG from P=1 to P=64. Iteration counts also change, so include time per update and avoid presenting that as an isolated kernel measurement.

See the report and `findings.md` for full tables, ranges and qualifications. The 2D midterm's earlier results remain separate.

## 8. Reproduce analysis and deliverables

From the project root with Python, NumPy, and Matplotlib:

```bash
python scripts/analyze_3d.py results/final-3d/data/core3d-12912831 --output results/final-3d/core-analysis-12912831
python scripts/analyze_3d_supplement.py results/final-3d/data/supplement3d-12912886 --output results/final-3d/supplement-analysis-12912886
python scripts/audit_final3d.py --output results/final-3d/audit.json
python scripts/final3d_figures.py
python scripts/make_final3d_deliverables.py --pdf
```

The final command renders PDF using Chrome or Edge; use `--browser PATH` if automatic detection fails, or omit `--pdf` to generate Markdown/HTML only. It intentionally regenerates files **inside** `report/final-3d/`, `slides/final-3d/`, and `results/final-3d/findings.md`, so save any manual edits to those generated files first or update the generator itself.

The audit independently recalculates core/supplement summary medians and crossover brackets from records, validates the 390+150 expected trials, core 3D Cartesian partition/neighbors, rank binding and selected critical-rank timings, and source/binary hashes. It reported no errors. It cannot independently reconstruct benchmark fields that were not saved.

**Legacy caution:** older 2D generation scripts may overwrite older report/presentation files; inspect their output paths before running. In particular, `scripts/analyze.py` generates older 2D report/slide Markdown. The partner's later 2D report and self-contained presentation files are preserved. The prior locally regenerated 2D report PDF was preserved as `report/report-local-before-partner-sync.pdf` when syncing the partner's changes; the main `report/report.pdf` is the partner's newer version.

## 9. What remains / limitations

### Before presentation or submission

- Add contributor names, check technical explanations, and adjust slide pacing and formatting to the actual final presentation requirements. The 14-slide deck is a draft with approximately 10-minute speaker notes, not a guarantee it will fit every presentation format.
- Review the generated report and slides visually and scientifically, including 2D/3D comparison cautions and the two noisy groups. Open the local HTML or PDF and rehearse; add or remove slides if desired.
- Verify the team is comfortable with cluster usernames, hostnames and job metadata in this **public** repository. Do not add credentials, tokens or MFA information.

### Unrun optional or follow-up work

- Same P on one node versus two nodes; this study cannot isolate an inter-node penalty.
- Process-grid **axis-rotation** sweeps beyond the selected slab/pencil/block orientations, or a broader automatic/domain-aware grid search.
- Communication overlap or nonblocking halo exchange; the benchmark baseline is blocking.
- More than 64 ranks, more allocations/days, or additional independent replicates. Do not extrapolate a precise threshold or assume a crossover beyond the observed brackets.
- Multiple repeated long-evolution trajectories, fuller volume output, and equal-physical-time convergence/performance studies.
- Nonrectangular geometries, variable coefficients, and substantial preconditioners are outside this baseline.

## 10. Cluster and safety

Prior runs used `sv53` on the Illinois Campus Cluster, Slurm account/partition and OpenMPI settings in `scripts/*3d*.sbatch`. Those are historical examples: confirm current access, compute resources, account and launcher compatibility before submitting. Existing remote run directory: `~/implicit-heat-3d-20261202-c`; **inspect before writing and use a new unique directory for new work**. Never run heavy jobs on a login node, overwrite old raw records, or put passwords/tokens into logs or Git.

Cluster jobs continue after an SSH session closes, but retrieving their output requires authenticated access. Preserve source hashes and job IDs and avoid claiming new measurements until records are retrieved and audited.

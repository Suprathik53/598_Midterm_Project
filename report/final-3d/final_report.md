# 3D implicit heat diffusion: domain shape, MPI decomposition, and solver scaling

**Evidence-based final-project draft.** All performance results below come from the completed 3D core job 12912831 and supplemental job 12912886. The separate long-evolution diagnostic is job 12912726. Values are measured, not modeled or invented. Author names and course-specific formatting remain to be supplied by the project team.

## Abstract

We extend a 2D implicit heat study to rectangular three-dimensional domains and compare unpreconditioned conjugate gradient (CG) with Jacobi on the same matrix-free seven-point backward-Euler system. We investigate how three global shapes and three MPI process-grid families affect runtime, halo exchange, reductions, and the point where measured MPI-call time exceeds local computation. Across 390 core and 150 supplemental runs, each configuration was repeated five times. CG had lower median solve time in all 39 matched core groups. At 64 ranks on the cubic grid, Jacobi's slab median was 2.90× its block median and CG's was 1.51×; on the thin grid, the pencil layout was faster than the tested block layout for both solvers. Crossover brackets vary by shape, solver, and layout. The experiment does not isolate pure network time or establish a universally optimal decomposition.

## 1. Objective and questions

The previous 2D project found communication crossovers and a CG time-to-solution advantage for selected grids and process counts. This extension asks: (1) whether the solvers remain correct and how their work compares in 3D; (2) how slabs, pencils, and blocks behave for cubic and rectangular grids; (3) where MPI-call time first exceeds local work; (4) how face geometry, node placement, halos, and reductions help explain differences; (5) how matched-unknown 2D and 3D cases and 3D weak scaling compare; and (6) how an actual 3D temperature field evolves beyond the original five-step visualization.

## 2. Mathematical model and implementation

On a rectangular physical volume with zero-temperature Dirichlet boundaries and constant diffusivity α, solve ∂T/∂t = α(∂²T/∂x² + ∂²T/∂y² + ∂²T/∂z²). Backward Euler yields `(I − αΔt Lh)x = b` at each timestep, where b is the previous field and x the next. The seven-point matrix-free action is:

```
Ax[i,j,k] = [1 + 2(rx + ry + rz)] x[i,j,k]
  − rx [x[i−1,j,k] + x[i+1,j,k]]
  − ry [x[i,j−1,k] + x[i,j+1,k]]
  − rz [x[i,j,k−1] + x[i,j,k+1]]
```

Here `rx=αΔt/hx²` and similarly for y and z; off-domain values are zero. With equal spacing h, all three coefficients equal r and the diagonal is `1+6r`. Both solvers start each solve from `x=b` and use true relative residual `||b−Ax||₂ / max(||b||₂, 10⁻³⁰) ≤ 10⁻⁸`. Jacobi checks after its first update and every ten updates, potentially overshooting; standard CG uses two dot-product reductions in an ordinary iteration. This comparison is unpreconditioned.

![Illustrative 8-rank slabs, pencils and 3D blocks; not physical node placement.](../../figures/final-3d/decomposition_schematic.png)

## 3. Experiment design

The core study uses three global grids, each containing 2,097,152 interior unknowns:

| Label | Global grid | Physical lengths (h=0.01) |
|---|---|---|
| Cube | 128×128×128 | 1.29×1.29×1.29 |
| Long box | 256×128×64 | 2.57×1.29×0.65 |
| Thin box | 512×128×32 | 5.13×1.29×0.33 |

All core cases use α=1, h=0.01, r=2, Δt=0.0002, five measured steps, one discarded warm-up followed by a field reset, and a deterministic three-dimensional Gaussian field defined in normalized box coordinates. The five steps reach physical time 0.001. The physical lengths and normalized field vary with box shape, so equal unknown count is **not** an identical physical problem.

We test both solvers at P=8, 16, 32, 64, with slab, pencil and 3D-block layouts, plus one P=1 baseline per solver/shape: 78 groups × five trials = 390. At P=64 the respective process grids are 64×1×1, 8×8×1 and 4×4×4. The initial serial comparisons and 2D/3D supplemental study are separate; core and supplemental measurements are not pooled.

The jobs used exclusive AMD EPYC 7713 nodes ccc0391 and ccc0392, Open MPI 5.0.1, GCC 11.5.0 and CMake Release `-O3 -DNDEBUG`. P=1 used one node and P≥8 used an even two-node split with core binding. Orders were randomized using a recorded seed. Five close-in-time trials within one allocation describe short-term variation, not day-to-day variability. The solver timing is the sum of each step's slowest-rank solve time, not a continuously measured application wall clock; per-step initialization/setup, verification and output are excluded. Packing is local computation. Full-run wall time is separately recorded and includes inter-step reporting and verification.

## 4. Correctness and audit

The cluster suite checked the seven-point stencil with unequal coefficients, all six halo faces and Cartesian orientations, uneven and single-cell blocks, independent small-grid dense-reference solutions, zero and initially converged inputs, stopping/failure conditions, discrete analytic sine amplification, fixed-physical-time refinement, positivity and nonincreasing maxima, critical-rank timing selection, and actual slice extraction. An intentionally stringent CG case passed its recursive check but failed the true-residual check and was correctly rejected. A separate two-node test passed slab, pencil and block layouts for both solvers. The original 2D integration suite also passed.

An independent post-run audit checked the expected 390 core and 150 supplemental records; Cartesian coverage, all core neighbors and rank bindings; critical-rank selection; timing aggregation; source/binary hashes; and successful true residuals. The maximum core residual was 9.797e-09; the maximum supplemental residual was 9.994e-09. These checks are not a formal proof, and full benchmark fields were not retained for independent reconstruction.

## 5. Strong scaling and solver work

CG had lower median runtime in all 39 matched core groups, including the three single-rank baselines. The table gives updates summed over five physical timesteps; for a given shape and solver the same per-step update counts were observed across the measured layouts and process counts.

| Shape | Jacobi updates | CG updates |
|---|---:|---:|
| cube | 850 | 99 |
| long | 880 | 122 |
| thin | 900 | 151 |

At P=64 on the cube using 4×4×4 blocks, median Jacobi time was 335.32 ms (trial range 330.67–358.00) versus CG 110.38 ms (110.04–110.98). Their ratio is 3.04×, a ratio of independent medians—not a paired causal estimate. Fewer updates do not make an individual CG update cheaper: CG also performs global reductions and vector work.

![Five-step runtime across ranks. Bands are full min–max trial ranges; P=1 uses one node and P≥8 two.](../../figures/final-3d/strong_runtime.png)

![Speedup relative to each solver and shape’s own single-rank median.](../../figures/final-3d/strong_speedup.png)

![Strong-scaling efficiency relative to the single-rank median.](../../figures/final-3d/strong_efficiency.png)

![Total solver time divided by update count; this includes solve-level checks and is not an isolated kernel measurement.](../../figures/final-3d/time_per_update.png)

## 6. Domain shape and decomposition

At fixed P=64, slab/block Jacobi medians on the cube were 972.50/335.32 ms (2.90×), and CG slab/block medians were 166.69/110.38 ms (1.51×). On the thin box the pencil was faster than the tested block layout: block/pencil was 1.69× for Jacobi and 1.55× for CG. On the long box at P=64, the smallest median was pencil for Jacobi but slab for CG. These are observed rankings, not a universal layout rule; the tested orientations and rank placement matter.

| Shape | Solver | Layout (px×py×pz) | Median ms | Trial range ms | Median MPI share |
|---|---|---|---:|---:|---:|
| cube | JACOBI | slab (64x1x1) | 972.50 | 762.97–975.93 | 86.1% |
| cube | JACOBI | pencil (8x8x1) | 338.76 | 335.09–341.63 | 69.5% |
| cube | JACOBI | block (4x4x4) | 335.32 | 330.67–358.00 | 67.2% |
| cube | CG | slab (64x1x1) | 166.69 | 165.12–168.13 | 75.2% |
| cube | CG | pencil (8x8x1) | 140.95 | 140.33–141.96 | 76.3% |
| cube | CG | block (4x4x4) | 110.38 | 110.04–110.98 | 69.1% |
| long | JACOBI | slab (64x1x1) | 533.70 | 530.83–537.58 | 79.6% |
| long | JACOBI | pencil (8x8x1) | 302.02 | 300.12–324.30 | 65.2% |
| long | JACOBI | block (4x4x4) | 328.98 | 322.61–344.10 | 62.1% |
| long | CG | slab (64x1x1) | 124.93 | 124.16–127.94 | 68.1% |
| long | CG | pencil (8x8x1) | 141.37 | 140.80–142.58 | 72.5% |
| long | CG | block (4x4x4) | 144.74 | 144.51–145.95 | 70.7% |
| thin | JACOBI | slab (64x1x1) | 326.06 | 323.29–345.84 | 67.7% |
| thin | JACOBI | pencil (8x8x1) | 260.46 | 258.89–261.99 | 57.6% |
| thin | JACOBI | block (4x4x4) | 439.73 | 438.04–446.26 | 66.7% |
| thin | CG | slab (64x1x1) | 222.22 | 221.21–227.02 | 79.1% |
| thin | CG | pencil (8x8x1) | 151.21 | 149.40–151.92 | 70.1% |
| thin | CG | block (4x4x4) | 234.58 | 233.85–234.83 | 76.0% |

![Median five-step times at 64 ranks; error bars show minimum and maximum, not confidence intervals.](../../figures/final-3d/layout_comparison.png)

## 7. Communication and crossover

Per trial, MPI share is `(halo + reductions)/(local compute + halo + reductions)`, using the components of each step's own slowest rank; packing is in local computation. “Other” bookkeeping is shown separately and omitted from that ratio. We take the **median of trial shares**, not a ratio of independently selected component medians. MPI-call time can include synchronization, imbalance and waiting; it is not a direct network-transfer measurement or a hardware compute-vs-memory classification.

| Shape | Solver | Slab | Pencil | Block |
|---|---|---|---|---|
| cube | JACOBI | 8–16 | 16–32 | 16–32 |
| cube | CG | 8–16 | 16–32 | 16–32 |
| long | JACOBI | 16–32 | 16–32 | 16–32 |
| long | CG | 16–32 | 16–32 | 16–32 |
| thin | JACOBI | 32–64 | 16–32 * | 16–32 |
| thin | CG | 16–32 | 32–64 * | 16–32 |

Each interval brackets the first median crossing of 50% between sampled ranks. `*` indicates that at least one trial range in that curve crosses 50%; the thin-pencil cases deserve caution. Fractions are sometimes nonmonotonic even after crossing, so an interval does not assert a unique monotonic threshold. P=1 is shared as a baseline, not a distinct slab/pencil/block layout; P=1 to P=8 also changes node count. The complete per-P fractions and trial ranges are in `results/final-3d/core-analysis-12912831/crossovers.csv`.

![MPI fractions by rank, shape, solver and layout. Bands show trial min–max; dashed line is 50%.](../../figures/final-3d/communication_fraction.png)

![First observed median crossover brackets; asterisks mark trial ranges spanning 50%.](../../figures/final-3d/crossover_brackets.png)

![Each stack is one actual median-total trial; components are sums of each step’s own critical rank.](../../figures/final-3d/critical_breakdown.png)

The decomposition changes both face size and number of messages. At P=64 on the cube, the calculated number of directed inter-rank face-cell sends per complete halo exchange is 2,064,384 for the x-slab, 458,752 for the pencil, and 294,912 for the 3D block. Their corresponding directed non-null neighbor-message counts are 126, 224 and 288. The recorded rank mapping yields 32,768 directed cross-node face cells per exchange for each of these particular cube layouts. These are geometry/placement counts derived from rank metadata—not measured network transfer or per-rank critical-path bytes. More messages, local packing, machine placement, and wait can offset lower face counts.

![Total directed inter-rank face-cell sends per halo exchange and cross-node subset, derived from recorded mapping.](../../figures/final-3d/halo_geometry.png)

The recorded rank-local compute timers also allow a descriptive timing-spread diagnostic. For each step, we divide the maximum rank-local compute time by the mean across ranks, then average those ratios over the five steps; trial medians and ranges are plotted below. This reflects measured local-work timing variation, not a direct decomposition of waiting or a network-latency measurement.

![Per-trial mean of per-step maximum/mean rank-local compute time, P=64; bars are trial medians and ranges.](../../figures/final-3d/compute_imbalance.png)

## 8. Weak scaling, 2D/3D comparison, and evolving heat

The supplementary weak-scaling cases keep 64³ cells per rank: 64³/P1, 128³/P8 and 256³/P64. Spacing h=0.01, r=2 and Δt=0.0002 stay fixed, so five steps represent the same physical duration but the **physical domain and normalized initial field change** as N grows. Median Jacobi time rose from 0.563 to 5.491 s; CG rose from 0.161 to 0.550 s. CG updates changed from 135 to 68, and Jacobi from 900 to 800; time per update therefore matters.

![3D weak scaling, total solve time and total time per update; five trials per configuration.](../../figures/final-3d/weak_scaling.png)

The matched-unknown study compares 512² with 64³ and 1024² with 128×128×64 at P=1,8,64. For the larger pair at P=64, Jacobi medians were 50.05 ms in 2D and 172.05 ms in 3D; CG medians were 6.52 and 80.53 ms. This is descriptive, **not a controlled causal effect of dimensionality**: stencil, dimensionality, physical spacing/timestep, initial field, shape, implementation and decomposition differ. The two studies ran in their own supplemental allocation.

![Equal-unknown comparisons; physical fields, spacing, timestep and operators differ.](../../figures/final-3d/matched_2d_3d.png)

The separate 64³, eight-rank CG evolution used 100 steps, h=0.01 and Δt=0.0002 to reach t=0.02. The saved central-z slice's peak decreased from approximately 0.4968 initially to 0.0700 at the final snapshot. These are **slice** peaks, not full-volume maxima. CG updates per step changed as the field evolved:

| Step | Physical time | CG updates | Critical solve time (ms) | MPI share |
|---:|---:|---:|---:|---:|
| 1 | 0.0002 | 26 | 5.56 | 18.8% |
| 5 | 0.0010 | 25 | 5.32 | 18.6% |
| 20 | 0.0040 | 18 | 3.88 | 18.6% |
| 50 | 0.0100 | 12 | 2.65 | 18.7% |
| 100 | 0.0200 | 10 | 2.24 | 18.7% |

This is one diagnostic trajectory with per-step synchronization and reporting; its timings and roughly 19% sampled MPI shares are not a repeated scaling benchmark.

![Actual central-z heat slices at steps 0, 5, 20, 50 and 100; one shared color scale.](../../results/final-3d/evolution3d-12912726.png)

![Iterations, per-step critical solve time and MPI share in the separate 100-step diagnostic.](../../figures/final-3d/evolution_metrics.png)

## 9. Limitations and next work

- Two core groups exceed 10% time CV: thin/CG/pencil/P8 (11.9%) and thin/Jacobi/pencil/P32 (13.5%). Retain all trials; inspect `summary.csv` and full ranges.
- Five trials in one allocation do not measure day-to-day or cross-allocation uncertainty. Layout and actual inter-node neighbor mapping are not fully isolated.
- Only the specified x-oriented slabs and chosen pencils/blocks were tested. No same-P one-node versus two-node control, axis-rotation sweep, nonblocking overlap, or higher-than-64-rank crossover search was run.
- The shape comparison changes physical lengths and normalized initial fields even at equal h and equal unknown count; 2D/3D comparison adds more differences. Neither should be interpreted as a single-factor causal experiment.
- The evolution field is a central 2D slice of a 3D simulation; do not describe it as a full-volume maximum or a volumetric rendering.
- The planned `MPI_Wtime` instrumentation reports exposed call durations, which can include waiting, not network transfer alone. Baseline uses blocking communication.

## 10. Reproducibility and traceability

Core raw records and launch/binding logs: `results/final-3d/data/core3d-12912831/`. Supplemental records: `results/final-3d/data/supplement3d-12912886/`. Validation logs, audit results, and evolution snapshots are under `results/final-3d/`. Solver source is `src/3d/`, with validation under `tests/`. Every representative stacked bar's raw `run_id` is listed in `figures/final-3d/representative_trials.csv`; the complete crossover rows and trial ranges are in `results/final-3d/core-analysis-12912831/crossovers.csv`.

From the project root, with the required Python plotting packages installed:

```
python scripts/analyze_3d.py results/final-3d/data/core3d-12912831 --output results/final-3d/core-analysis-12912831
python scripts/analyze_3d_supplement.py results/final-3d/data/supplement3d-12912886 --output results/final-3d/supplement-analysis-12912886
python scripts/audit_final3d.py --output results/final-3d/audit.json
python scripts/final3d_figures.py
python scripts/make_final3d_deliverables.py --pdf
```

`--pdf` requires Chrome or Edge; the Markdown and HTML files can be generated without a browser. A fresh cluster run requires an appropriate allocation, compatible MPI and course account; see `README_3D.md`.

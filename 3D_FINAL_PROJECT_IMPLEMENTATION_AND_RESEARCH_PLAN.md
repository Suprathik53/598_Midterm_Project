# CS 598 Final Project — 3D Implicit Heat and MPI Decomposition Plan

## Status and purpose

**Status: proposed implementation and experiment plan, not measured results.** The existing project contains a measured 2D baseline; the 3D program, tests, experiments, and conclusions described here do not yet exist. Never present a hypothesis or proposed configuration as an observation. Confirm the final assignment's requirements, due date, cluster access, and resource limits separately; none is assumed here.

### The project in one sentence

Extend the existing implicit heat solver from a 2D plate to **rectangular 3D volumes**, then study how global domain shape and MPI decomposition—**slices, pencils, and 3D blocks**—affect Jacobi and conjugate gradient (CG) correctness, time to solution, and the balance of local computation and communication.

### Why this is a substantial extension

The work adds a new physical dimension, a seven-point operator, six-face halo exchange, general rectangular global grids, configurable 3D process grids, new validation and visualization, and a controlled geometry/decomposition performance study. It also revisits the original research question: **for each solver and tested configuration, when—if ever—does measured MPI-call time exceed local numerical work?**

### Existing project and preservation boundary

- The 2D implementation is `src/main.cpp`, using C++17, MPI, a 2D Cartesian communicator, blocking halos, Jacobi, CG, and critical-rank timing. It has a `HEAT_DIAGNOSTICS` build. It is currently largely contained in one source file.
- Existing correctness tests are `tests/test_integration.py`, `tests/test_stencil.cpp`, and `tests/test_diagnostics.py`; Slurm examples and measurement scripts live in `scripts/`.
- The original extended 2D measurements are under `results/data/extended-12312735/`; their analyses are under `results/extended-analysis-12312735/`. They are a historical dataset, not a 3D result.
- Existing presentations, reports, uncommitted edits, and raw results are user work. **Do not overwrite or discard them.** Add separate 3D executables, scripts, result directories, figures, and final-project deliverables. Record source and binary hashes. Do not push, overwrite remote files, or submit expensive jobs without the appropriate user authorization.
- Prior Campus Cluster account, partition, `module load openmpi`, Slurm and `mpirun` scripts are examples, not current guarantees. Recheck resources, credentials, configuration, core binding, and actual rank placement at run time.

---

## 1. Research questions and hypotheses

### Required questions

**Q1 — 3D correctness and solver comparison.** Can Jacobi and unpreconditioned CG solve the same 3D backward-Euler heat system to the same independently verified tolerance? For each tested configuration, which has lower *measured time to solution*, and how do iteration count and time per update explain that result?

**Q2 — Decomposition.** At fixed global grid, process count, solver, physical model, and placement policy, how do **slab/slice**, **pencil**, and **3D block** process grids affect halo time, global reduction time, total solve time, strong-scaling speedup, and efficiency?

**Q3 — Global domain shape.** How do cube-like, elongated, and thin rectangular domains affect communication and performance when the number of grid points and numerical spacing are controlled as described below? Does the best measured process grid depend on global aspect ratio?

**Q4 — Compute/communication crossover.** For **each solver, global shape, and decomposition family**, does critical-rank MPI-call time (halo + reductions) exceed measured local-kernel time as ranks increase? If both sides are observed, give the bracket between the tested rank counts. Report separately if the measurement is noisy, nonmonotonic, already above the threshold at the first usable count, or never crosses in the sampled range.

**Q5 — Why communication changes.** What fraction of the measured MPI time is halo exchange versus reductions? How do observed halo times compare with the predicted communicated face-cell counts, neighbor counts, and rank-to-node placements? Is time inside collectives or halos plausibly affected by imbalance?

**Q6 — 2D-to-3D comparison.** Under explicitly stated matched-unknown and/or matched-local-work comparisons, how do time to solution, iterations, halo/reduction costs, and crossover behavior differ between the existing 2D solver and the new 3D solver? Do not claim differences are caused by dimensionality alone: operators, geometry, initial fields, implementations, physical lengths, and decomposition also differ.

**Q7 — Physical evolution.** Does a longer 3D simulation show the expected diffusion and zero-boundary cooling? How do per-step iterations, solve time, and communication share vary as the field evolves? Use a separate fixed-physical-time visualization/diagnostic, not an unsupported claim that the scaling runs all simulate the same duration.

### Optional questions

- Can a domain-aware process grid outperform the default returned by `MPI_Dims_create`?
- For the same P and layout, how does one-node placement compare with an even two-node split? Treat this as a separate controlled topology study.
- Does Jacobi checking every 1, 5, or 10 updates change reductions, extra work, crossover, and time to solution?
- Does a carefully validated nonblocking/overlap implementation reduce exposed wait or end-to-end solve time relative to blocking halos?
- Does changing `r`, tolerance, or initial-field smoothness alter conclusions? Vary one factor at a time.

### Hypotheses—not conclusions

1. Compact 3D blocks may exchange fewer boundary cells than thin slices at the same local volume, but more neighbors/messages and packing can offset that advantage.
2. Process grids aligned with elongated global domains may outperform automatic or poorly aligned layouts.
3. CG may take fewer updates while paying for global reductions; neither ranking nor crossover is guaranteed.
4. Larger local workloads may delay an MPI-time crossover; network placement, synchronization, load imbalance, operator, and initial condition can change the result.

Report counterexamples and inconclusive data. Do not claim that a shape or layout is universally best.

---

## 2. Physical problem and numerical specification

### Domain, equation, and boundaries

Solve on a rectangular physical volume `[0,Lx] × [0,Ly] × [0,Lz]` with constant `alpha > 0`:

`dT/dt = alpha * (d²T/dx² + d²T/dy² + d²T/dz²)`.

The required baseline uses **zero Dirichlet temperature on all six faces**. The grid has `Nx × Ny × Nz` interior unknowns with

`hx=Lx/(Nx+1), hy=Ly/(Ny+1), hz=Lz/(Nz+1)`.

These equations describe rectangular **boxes**, not masked spheres or arbitrary shapes. Curved boundaries, multiple materials, variable diffusivity, and nonzero/insulated boundaries are out of baseline scope.

### Backward Euler and seven-point matrix-free operator

With previous field `b=T^n`, solve `(I - alpha*dt*L_h)x = b` for `x=T^(n+1)`. Define `rx=alpha*dt/hx²`, `ry=alpha*dt/hy²`, `rz=alpha*dt/hz²`. At an interior point:

```
Ax[i,j,k] = (1 + 2*(rx+ry+rz))*x[i,j,k]
            - rx*(x[i-1,j,k] + x[i+1,j,k])
            - ry*(x[i,j-1,k] + x[i,j+1,k])
            - rz*(x[i,j,k-1] + x[i,j,k+1]).
```

An off-domain value is exactly zero. Do not introduce periodic neighbors. The operator is symmetric positive definite for positive diffusivity, timestep, and spacings, so ordinary CG applies. Implement the operator matrix-free; do not allocate a dense global matrix.

For `hx=hy=hz=h`, `rx=ry=rz=r=alpha*dt/h²`; the diagonal is `1+6r` and all six neighbor coefficients are `-r`. In 2D the corresponding diagonal is `1+4r`, so the two operators are not identical even at the same `r`.

### Required parameter policy: no hidden spacing assumptions

Implement physical lengths/spacings and `dt` explicitly. Provide either:

1. `--hx H --hy H --hz H --dt DT` with `Lx=(Nx+1)hx`, etc.; **or**
2. `--Lx ... --Ly ... --Lz ... --dt DT`, deriving each spacing.

Support an equal-spacing convenience option `--h H --r R` with `dt=r*H²/alpha`, and reject incompatible or contradictory combinations rather than silently overriding them. For general unequal spacings accept `--dt` and report `rx,ry,rz`; never call them one common `r` unless equal within a documented numerical tolerance.

**Core shape/layout study:** choose the same `h`, `alpha=1`, `r=2`, `dt`, tolerance, steps, and initial-field rule for all shapes, so changing counts changes physical lengths. Record lengths and spacing; call this a controlled discrete geometry study, not the same physical volume. Alternatively using a fixed physical box with unequal spacings changes coefficients/conditioning and must be a separately labeled study.

**Fixed-physical-time study:** hold physical lengths, `alpha`, initial condition, and final time fixed; choose integer `steps` and `dt=final_time/steps`. Refine spatial and temporal error together. Constant `r` across a refinement sequence changes physical `dt` and requires adjusting the step count; record the actual final time.

### Initial conditions

Performance runs use a deterministic multi-feature 3D Gaussian field with a zero-boundary envelope. Specify coordinates and widths explicitly in config, including whether the Gaussian centers and widths are normalized to physical box dimensions. Example using normalized coordinates `u=x/Lx`, `v=y/Ly`, `w=z/Lz`:

```
T0 = sin(pi*u)*sin(pi*v)*sin(pi*w) *
     [0.25
      + 1.1*exp(-((u-.30)^2+(v-.35)^2+(w-.40)^2)/.012)
      + .65*exp(-((u-.74)^2+(v-.63)^2+(w-.67)^2)/.006)].
```

All decomposition/layout and solver comparisons of the same global shape use exactly the same field. Across different shapes this normalized field describes corresponding features but does **not** make the physical fields or spectra identical; report that limitation. Pilot convergence and nonzero updates: a smooth initial field at fixed `r` can make `x0=b` initially converged or runs too short. If a revision is needed, preregister it and rerun all affected comparisons; do not tune a case merely to manufacture a crossover.

Validation-only sine field:

`T0 = sin(pi*x/Lx) sin(pi*y/Ly) sin(pi*z/Lz)`.

Its continuous solution is `exp(-alpha*pi²*(1/Lx²+1/Ly²+1/Lz²)*t)*T0`. For the discrete mode, use the exact backward-Euler amplification `[1+alpha*dt*lambda_h]^(-steps)`, where

`lambda_h = 4*[sin²(pi/(2*(Nx+1)))/hx² + sin²(pi/(2*(Ny+1)))/hy² + sin²(pi/(2*(Nz+1)))/hz²]`.

---

## 3. MPI decomposition and selectable layouts

### Definitions

- Global grid: `(Nx,Ny,Nz)`.
- User-selected process grid: `(px,py,pz)` with `px*py*pz=P`.
- **Slab/slice:** exactly one process-grid dimension is greater than 1.
- **Pencil:** exactly two are greater than 1.
- **3D block:** all three are greater than 1.
- `auto` uses `MPI_Dims_create(P,3,dims)` and must record the resulting dimensions. It need not be domain-aware and may duplicate a manually tested layout; deduplicate identical comparisons.

Support optional full `--px --py --pz` selection. Treat their order as the x/y/z spatial axes; never silently sort or rotate the user request. Allow an automatic mode and optionally a domain-aware candidate selector as a distinct algorithm. Reject partial, nonpositive, incompatible or overflowing dimensions, `px*py*pz != P`, or any process dimension greater than the corresponding global grid dimension. Check integer products and allocation sizes safely.

### Cartesian communicator and uneven partitioning

Use `MPI_Cart_create` with 3 dimensions, `periods={0,0,0}`, and document rank reordering (baseline `reorder=0` for easier mapping). For each axis, compute quotient-plus-remainder local lengths and offsets:

```
local_n = N/p + (coordinate < N%p)
offset  = coordinate*(N/p) + min(coordinate, N%p)
```

Use a contiguous 3D owned block with a one-cell ghost layer on all faces and a documented row-major indexing helper. Record each rank's coordinates, local sizes, offsets, host, and binding in diagnostic metadata. Partition coverage must be exact with no gaps or overlaps.

### Six face exchanges

For each axis, use `MPI_Cart_shift` for the negative/positive neighbor. The seven-point stencil needs **face neighbors only**, not edge/corner exchanges. Use consistent direction-specific tags and blocking paired `MPI_Sendrecv` as the required interpretable baseline. Pack noncontiguous faces into preallocated buffers; contiguous faces may be sent directly if the indexing layout permits. For each physical boundary, set its halo to zero every exchange; handle `MPI_PROC_NULL`, uneven partitions, and single-cell local blocks.

Construct tests with distinct non-symmetric coordinate-dependent values; verify exact orientation and data across every face, all axis permutations, zero boundaries, single-rank and uneven cases. Check count compatibility for neighboring ranks. Do not infer correct exchange from a visually plausible heatmap.

### Layouts and interpretation

For an interior local block of size `(nx,ny,nz)`, nominal face elements per complete six-face exchange are `2*(ny*nz + nx*nz + nx*ny)`. Actual **inter-rank** sent elements omit faces whose neighbor is `MPI_PROC_NULL`; use per-rank actual counts and explain whether values count sends, receives, or both. Count distinct non-null neighbors, message counts, and intra-/inter-node neighbors from the observed rank-to-host map. Communication volume alone does not predict elapsed time: messages, packing, memory access, node mapping, contention and waiting matter.

For the required scaling matrix use the following starting candidates; all are examples with `px*py*pz=P`:

| P | slab | pencil | 3D block |
|---:|---|---|---|
| 8 | `8×1×1` | `4×2×1` | `2×2×2` |
| 16 | `16×1×1` | `4×4×1` | `4×2×2` |
| 32 | `32×1×1` | `8×4×1` | `4×4×2` |
| 64 | `64×1×1` | `8×8×1` | `4×4×4` |

All listed slab candidates split x; rotate axes deliberately in the layout-sensitivity experiment. At P=1 no decomposition distinction exists; P=2 cannot form a pencil or 3D block, and P=4 cannot form a 3D block. Do not label identical layouts as independent families. For all runs verify nonempty local blocks and actual host mapping. Physical layout and Cartesian coordinates can influence which neighbor faces cross nodes; capture and report rather than assume equivalence.

---

## 4. Solvers and stopping logic

### Shared requirements

- Both solve the identical `A`, `b`, `alpha`, `dt`, boundaries and tolerance, using `x0=b` for each physical step. Baseline `tol=1e-8`, `max_iter=10000`, double precision.
- Relative residual is `||b-Ax||₂ / max(||b||₂,1e-30)`. Dot products and norms use owned cells only and global `MPI_Allreduce(MPI_SUM)`.
- Check the initial guess before any update; zero RHS and an initially converged nonzero field must work without division by zero.
- Recompute the **true residual** from the returned iterate after the timed region. Success requires finite true residual at or below tolerance, regardless of recursive residual. Record recursive CG residual separately and flag meaningful mismatch; do not silently replace residuals.
- Return a documented nonzero status for invalid options, breakdown, true-residual failure, or cap. Preserve failed records. All ranks must reach compatible failure paths; use a test timeout to detect hangs.
- Record per-step and run-level counts: actual updates, halo exchanges, convergence checks, allreduce calls, true and recursive residuals, solver status and failure reason. State whether counts are per rank, rank sums, or representative rank.

### Jacobi

Use diagonal `D=1+2*(rx+ry+rz)`:

`x_new = x_old + (b-A*x_old)/D`.

Read old values consistently; do not update the buffer in place. Count iterations as updates actually applied. Baseline `--jacobi-check-every 10`; check `x0`, after the first update, at each multiple of the check interval, and after the final allowed update. Return the actual iterate whose residual satisfied the criterion, not an extra update. Delayed checks may overshoot the earliest acceptable update.

### CG

Implement standard unpreconditioned matrix-free CG: `q=b-Ax`, `p=q`, `qq=<q,q>`; check initial convergence; repeat `Ap=A*p`, `pAp=<p,Ap>`, `a=qq/pAp`, `x+=a*p`, `q-=a*Ap`, `qq_new=<q,q>`, check, `beta=qq_new/qq`, `p=q+beta*p`, `qq=qq_new`. Guard `pAp<=0`, nonfinite values and invalid arithmetic, and preserve a clear failure reason. Ordinary iterations use two global dot-product reductions; initial and verification reductions are counted separately.

No baseline preconditioner: constant-diagonal Jacobi preconditioning only scales the constant-coefficient system and is not a meaningful conditioning improvement in exact arithmetic. Any substantive preconditioner is a separately designed optional study.

---

## 5. Code and file deliverables

### Architecture and compatibility

Keep the original 2D executable, commands, results, figures, report, and presentations usable. Build a separate 3D executable, for example `build/implicit_heat_3d`; do not replace 2D data or infer equivalence to the older binary. Refactor shared functionality only with tests confirming 2D behavior and timing provenance; otherwise implement a clearly separated 3D path.

Recommended new source files (names may be adjusted with a documented reason):

```
src/3d/
  main.cpp                 # CLI, initialization, timestep loop, metadata and JSON output
  grid3d.hpp/.cpp          # Cartesian decomposition, indexing, face buffers, halos
  stencil3d.hpp/.cpp       # seven-point apply, owned-cell dot/update kernels
  initial3d.hpp/.cpp       # Gaussian, sine, zero; physical coordinates
  solvers3d.hpp/.cpp       # Jacobi and unpreconditioned CG
  metrics3d.hpp/.cpp       # timers, counters, per-step and rank diagnostics
  output3d.hpp/.cpp        # safe records and bounded 2D slice output
tests/
  test_stencil3d.cpp       # direct known-array and halo checks
  test_integration3d.py    # MPI, reference, analytic and edge cases
  test_diagnostics3d.py    # critical-rank timing and residual mismatch
scripts/
  validate_3d.sbatch
  pilot_3d.sbatch
  run_3d_matrix.py
  submit_3d.sbatch
  analyze_3d.py
  plot_3d.py
  visualize_3d.py
config/
  experiments_3d.json      # or YAML with explicit dependency
  cluster_3d.env.example
results/final-3d/
figures/final-3d/
report/final-3d/
slides/final-3d/
```

Update `CMakeLists.txt` to add the target without changing the 2D target. Separate Release and optional debug/sanitizer builds. Provide deterministic help, useful validation errors, consistent numerical precision, and nonzero exit on failure.

### Example CLI—design target, not a currently working command

```bash
mpirun -np 16 ./build/implicit_heat_3d \
  --Nx 256 --Ny 128 --Nz 64 --px 4 --py 2 --pz 2 \
  --h 0.01 --r 2 --alpha 1 --solver cg --tol 1e-8 \
  --steps 5 --warmup-steps 1 --trial 1 --output RUN.json
```

Include `--auto-dims`, `--jacobi-check-every`, `--max-iter`, `--init`, `--dt`, `--Lx/Ly/Lz` or per-axis spacings, `--dump-slice`, `--help`, and a runner `--dry-run`. Spell out whether manual and automatic dimensions are mutually exclusive. Validate numeric parsing, finite values, and overflow. Support configurable safe memory/output limits.

### Visualization output

Write central x/y/z slices and their physical coordinates at selected **physical times**, outside benchmark timing. Gather only the requested plane or write distributed output; do not allocate a complete global 3D field on every rank. Preserve actual initial and computed fields. Use shared color limits for comparable snapshots and clearly label `Nx,Ny,Nz`, physical lengths, `dt`, step, and time. For a box whose physical lengths differ, preserve axis aspect ratio. Avoid calling an interpolated slice an exact 3D rendering.

---

## 6. Timing and recorded data

### Timed region and components

Use `MPI_Wtime` on each rank. Allocate reusable solver/halo buffers before the timed region; use one barrier before each measured solve, not per iteration. Record:

- `solve_total_s`: local elapsed solve including necessary initial checks and convergence operations; exclude initialization, warm-up, per-step setup/copy, independent verification, reporting and output.
- `compute_s`: local stencil arithmetic, local dot arithmetic, updates, and explicitly timed packing/unpacking; either include packing here with a nested diagnostic that is **not added twice**, or keep `pack_s` separate and define local work as `compute_s+pack_s`.
- `halo_s`: wall time inside blocking MPI halo calls; this includes any waiting, including `MPI_PROC_NULL` call overhead.
- `reduction_s`: time inside solver collective calls, including synchronization/waiting.
- `other_s`: `total-compute-halo-reduction` under the chosen disjoint convention. Preserve negative or surprisingly large values as diagnostics, never silently clamp.
- Separately measure verification, output, inter-step setup and full-run wall time, clearly labeling included/excluded work.

After a step's timed region, gather per-rank summaries. `critical_rank` is the rank with maximum solve time; break ties deterministically. Save **that same rank's** component values, never add maxima from different ranks. Capture per-step critical data and selected per-rank times/means/min/max and imbalance diagnostics. Aggregate run time as sum of the per-step critical maxima, and aggregate the components of each step's own selected rank. Label this as a sum, not the continuously measured total wall time. The selected rank may differ by step.

Measure and quantify instrumentation overhead with a separate diagnostic benchmark if practical; never compare instrumented and noninstrumented times as though identical. If overlap is added later, distinguish exposed wait from in-flight communication and do not add overlapping durations as if disjoint.

### MPI fraction and crossover

For each trial:

```
communication_s = halo_s + reduction_s
mpi_fraction = communication_s / (compute_s + communication_s)
```

If packing is separate, include `pack_s` as local work in the denominator and label that convention. Handle zero/invalid denominator explicitly. `other_s` is excluded from this fraction and separately reported.

For each **solver × global shape × process-grid family × topology** and sampled P, calculate the **median of per-trial fractions** and the trial range. Communication-dominated means median MPI fraction `>0.5`; compute-dominated means `<0.5`. Mark near-50% and cases whose trial range spans 0.5 as balanced/uncertain, not a sharp result. The crossover bracket is `[last lower sampled compute-dominated P, first higher sampled communication-dominated P]`, provided a lower compute-dominated case exists. Preserve gaps and list all measured P. Label an already-above-0.5 first point, no crossover through tested maximum, and nonmonotonic/noisy cases separately; do not interpolate a made-up precise threshold.

P=1 has no inter-rank network halo traffic, but MPI calls with `MPI_PROC_NULL` and single-rank collectives still cost time. P=1 is necessarily one-node; if P>=2 uses two nodes, any P1–P2 bracket also changes topology. MPI time includes waiting and imbalance, not just network transfer. “Compute” here means local-kernel time, not proof of compute-bound versus memory-bandwidth-bound hardware.

### Per-trial machine-readable schema

Record at least:

```
run_id, study_id, timestamp_utc, status, failure_reason,
solver, init_id, init_parameters, Nx, Ny, Nz, Lx, Ly, Lz,
hx, hy, hz, alpha, dt, rx, ry, rz, steps, physical_final_time,
tol, max_iter, jacobi_check_every, warmup_steps, trial, random_order_seed,
P, px, py, pz, layout_family, axis_order, local_sizes_and_offsets,
hostname_by_rank, processor_binding_by_rank, node_count,
compiler, flags, MPI_version, job_id, allocation_id, topology_policy,
source_hash, binary_hash, launcher_command,
iteration_total, per_step_iterations, halo_calls, reduction_calls,
residual_checks, true_residual_per_step, recursive_CG_residual_per_step,
solve_total_s, compute_s, halo_s, reduction_s, pack_s_if_separate, other_s,
verification_s, full_run_wall_s, per_step_timings, critical_ranks,
per_rank_timing_summary, per_rank_neighbors, messages_and_face_cells.
```

Write JSON per run atomically to unique names; preserve stdout/stderr and failure/timeouts; use null for unavailable fields, never invent them. Validate schema, dimensions, rank mapping, decomposition coverage, successful completion, residual and finite/nonnegative measurements before analysis. Capture command, environment, module/launcher/compiler versions, `lscpu`, scheduler details, actual rank binding and hostname placement; redact credentials and private environment values. Protect original data and compare hashes.

---

## 7. Correctness gates before performance

Hard failures block the main performance matrix. Run the same tests locally if MPI is available and in a cluster compute-node allocation. Save commands, job ID, source/binary hashes, logs and results.

1. **3D stencil:** compare tiny known non-symmetric fields with an independent Python seven-point calculation, checking all six faces, edges/corners adjacent to physical boundaries and center coefficients. Test equal and unequal spacings.
2. **Every halo orientation:** coordinate-encoded values, all six directions, `MPI_PROC_NULL`, face packing/unpacking, 1-cell blocks, uneven partitions, process grids such as `2×1×1`, `1×2×1`, `1×1×2`, `2×2×1`, and `2×2×2`. Include a rectangular global domain and process-axis permutations.
3. **Partition coverage:** `Nx,Ny,Nz` not divisible by process-grid dimensions; reconstruct the global index set and show every point occurs exactly once with correct offsets. Include P=1,2,3,4,8 where resources permit.
4. **Independent serial reference:** for tiny rectangular grids construct an independent dense or sparse 3D matrix, solve several steps for both methods, compare fields and independently recomputed true residuals. Compare 1-rank and multi-rank solutions.
5. **Analytic discrete sine mode:** verify the exact amplification formula in §2 for both solvers, several steps, non-cubic grid and unequal physical lengths. Use a sufficiently strict solver tolerance.
6. **Continuous fixed-time refinement:** same physical rectangular domain, same final physical time, integer steps `dt=final_time/steps`, refine space and time together, verify decreasing error against the continuous 3D sine solution. Choose tolerance so algebraic error does not mask refinement.
7. **Physical sanity:** positive field remains finite and nonnegative within numerical tolerance; compare max temperature between every step for nonincrease, allowing and recording floating-point tolerance. Do not use a heatmap as proof.
8. **Stopping/edge cases:** zero RHS; nonzero initially converged guess; `max_iter=1`; convergence exactly at the cap; insufficient cap; recursion/true residual discrepancy; invalid/nonfinite grid, `dt`, `r`, spacing, tolerance, layouts and iteration limits; nonzero return and no hangs.
9. **Timing diagnostics:** verify per-rank timing sums and same-critical-rank selection using gathered data; compare selected output with an independent test. Validate component categories, count conventions and post-timing verification. Test one and multiple ranks.
10. **Shape/layout invariance:** for each tiny shape solve with slab, pencil, and 3D-block layouts that are valid for the same P and compare fields, true residuals, and iteration counts within justified floating-point tolerances. Include rectangular boxes and axis rotations.
11. **Visualization:** initial and final output must agree with independently extracted slices; consistent coordinates and boundary conditions; shared color scales. Test slice output limits and output-path failures without deadlock.
12. **Regression:** rerun existing 2D validation when shared code/build paths change; preserve original binaries, records and reports. Retest uninstrumented Release build used for benchmarking.

---

## 8. Experiments: pilot, required matrix, and stretch goals

### A. Cluster access and pilot (required)

1. Verify login/access through an authenticated user session; never request or log passwords or authentication codes. Inspect the remote directory before transferring; create a **new unique project/run directory**.
2. Check current Slurm allocation rules, available AMD nodes, cores and memory, constraints, `mpirun` and `srun` compatibility, CPU binding, and configured account/partition. Run benchmarks on allocated compute nodes, never the login node.
3. Build Release, run correctness gates. Run a small cross-node sanity check and verify actual hostname, rank coordinate, node placement, core binding and timings.
4. Pilot both solvers on all planned geometry families and representative P/layouts. Verify meaningful nonzero iterations and stable residuals, estimate peak per-rank and per-node memory, choose sizes and steps to yield meaningful durations, and measure job-launch overhead. The old 2D job times are not estimates for 3D.
5. Fix/freeze parameters and the analysis plan **before** the main run. Timeouts and memory estimates must include the largest rank-local block, solver vectors, halos, and visualization buffers. Obtain user approval for any substantially larger resource request.

### B. Required controlled shape × decomposition study

Proposed equal-count rectangular grids (all have 2,097,152 interior points):

| Shape label | Nx × Ny × Nz | Points |
|---|---:|---:|
| cube | `128×128×128` | 2,097,152 |
| long box | `256×128×64` | 2,097,152 |
| thin slab | `512×128×32` | 2,097,152 |

Use common `h`, `alpha`, `dt`, `r=2`, initial-field rule, `tol=1e-8`, 5 measured steps, one reset warm-up, 5 independent trials per case **if the pilot supports those choices**. The physical lengths differ by shape; state this and the normalized initial-field limitation.

For each shape, both solvers and P=`8,16,32,64`, test the three candidate layouts in §3. Add one single-rank baseline per shape and solver; P=1 is not assigned three duplicate layout families. If any layout has excessive memory, invalid dimensions, mapping issues, or unacceptably short runs, document it and select an alternative consistently rather than silently dropping the result.

Planned main matrix: `3 shapes × 4 P × 3 layouts × 2 solvers × 5 trials = 360` multi-rank trials, plus `3 shapes × 2 solvers × 5 trials = 30` P=1 baseline trials: **390 total solver invocations**. This is a proposed count, not an estimate of runtime. Failures and repeats are additional. Runner should support `--pilot`, `--core`, `--resume`, `--dry-run`, `--timeout`, deterministic order, and explicit opt-in replacement rather than overwriting outputs.

**Order and topology:** randomize/interleave solver, shape and layout order with recorded seed; use sequential experiments rather than simultaneous competing launches. Default P>=2 uses two similarly provisioned nodes, even rank distribution where possible, core binding and one MPI thread. P=1 necessarily uses one node. Preserve actual rank-to-host, CPU binding and neighbor mapping for each case. Where MPI maps multiple layouts differently to nodes, report the distinction rather than presenting layout effects as pure geometry.

### C. Crossover coverage and scaling baselines

The required P=`8,16,32,64` range samples each of the three families; add feasible P=2 and 4 cases and a second global size **if pilot time/resources permit**, noting that all families cannot exist for small P. For every family report valid tested counts and gaps. If at maximum all fractions are below 0.5, say `no crossover observed through Pmax`; do not promise a crossover or increase P without considering hardware, oversubscription, and node-count changes. If extra nodes are added, treat topology as a separate comparison and document it.

Strong-scaling speedup is `median T(P=1) / median T(P)` for the same shape, solver, numerical problem and comparable run protocol; `efficiency=speedup/P`. P=1 baseline has a different node count. If trials from multiple allocations are available, retain allocation IDs and report between-allocation variation separately.

### D. Layout orientation / domain-aware mapping

For selected high-value cases at the same shape, P, solver and placement policy, rotate slab and pencil axis choices and compare auto `MPI_Dims_create` with a feasible manual layout. Preselect candidates, report all trials and actual inter-/intra-node face mappings. Do not equate lower geometric face-cell count with guaranteed faster runtime. Count these as a separate optional extension if the core matrix is constrained.

### E. Longer physical-time evolution and 3D visuals

Use a separate, affordable rectangular 3D case. Determine integer step counts and `dt` to reach specified physical times; save initial field and middle-plane slices at several times, for example `t=0`, early, middle, and final. Pilot step counts—100 steps is an example, not a guaranteed sufficient physical duration. Record actual time and values; check that peaks change visibly without changing color scales. Use data from actual solver runs only.

Optionally sample per-step iteration count, critical-rank timing and MPI share over this longer solve, without presenting it as the five-step scaling dataset. Evaluate whether repeated per-step barriers/reporting perturb this diagnostic and label costs. Compare matched solver/shape conditions and check physical nonnegativity, boundary behavior, and cooling. This tests whether early-time solver results remain representative; it does not assume they do.

### F. 3D weak scaling (high-value optional)

Use local `64×64×64` owned cells per rank for cubic process grids, e.g. `(Nx,Ny,Nz,P)=(64,64,64,1),(128,128,128,8),(256,256,256,64)` with process grids `1×1×1`, `2×2×2`, `4×4×4`. When both `h` and `r` are fixed, `dt` is fixed, but the physical domain size and normalized initial field change as N grows. If instead physical lengths are fixed, h and dt change under fixed r. Report the actual policy, time and domain for every case; show end-to-end time, per-update time and iteration counts. Verify memory and actual process placement. A separate elongated weak-scaling series can follow if budget allows.

### G. 2D versus 3D (controlled comparison, not causal proof)

Preserve the original 2D results and compare with **new matched-protocol runs** where feasible. Example equal unknown counts: 2D `512² = 262,144`, 3D `64³ = 262,144`. A second pair is 2D `1024²` and 3D `128×128×64`, both 1,048,576 unknowns. Compare equal solver, tolerance, `r`, steps, process counts, allocations, warm-up and repetitions; record the different fields, geometry, operator, lengths, dimension and decomposition. Equal point count does not imply equal physical spacing, conditioning, work per point, or halo cost. If exact matching requires changes to the existing 2D implementation, revalidate and report those changes; never mix old and new timings without provenance.

### H. Optional controls, after baseline

If resources remain: same P on one vs two nodes; tolerance and `r` sensitivity; Jacobi check interval; nonblocking interior/halo overlap. Implement one extension at a time, keep numerical settings and placement controlled, independently validate, and compare actual end-to-end runtime. Do not jeopardize required correctness or the main matrix for optional complexity.

---

## 9. Cluster execution, preservation, and failure handling

1. Use an authenticated session or existing secure control socket; never include passwords, MFA codes, tokens, or private keys in project files. Socket and account paths in old documentation are historical, not guaranteed.
2. Stage a source archive or selected files into a **new uniquely named remote directory**; inspect remote contents before writing. Save source/runner hashes and the exact command. Avoid overwriting previous cluster outputs.
3. Slurm job scripts use configurable account, partition, constraints, node count, launcher and rank binding; set `OMP_NUM_THREADS=1` and disable unintended threaded math libraries. Capture actual CPU types, MPI and compiler versions, flags, allocation, rank/host/binding and timestamps.
4. Use a gate: `validate → pilot review → core`. Do not launch the core study after a failed correctness gate. Record reason and outputs for failed or timed-out jobs. Checkpoint each trial with unique files, use atomic writes, skip only records validated as complete, and make resubmission restartable.
5. Allocate enough time for launcher overhead and volume of individual jobs, but ask for resources based on pilot data, not guesses. Ensure one/two-node controls do not accidentally run on mixed CPU types; if heterogeneous, mark and analyze separately.
6. Retrieve the raw records, logs, metadata and checksums without deleting remote data. Verify archive integrity and expected record count. Analyze from local copies. Save explicit inventory of completed, failed, missing and repeated runs.
7. Retain original 2D datasets and uncommitted user changes. Do not overwrite the old report, figures, presentation, or legacy analysis outputs; use `final-3d` directories.

---

## 10. Analysis and statistical checks

### Validate and clean first

- Inventory all requested configurations and trials; report missing, duplicate, failed, timed-out, nonconverged or malformed cases. Exclude invalid data from performance figures but retain a failure table.
- Verify true residuals, all steps completed, nonzero update counts where expected, finite component values, sum consistency, requested/observed process grid, correct P, physical parameters and actual hosts/binding.
- Verify same global problem and tolerance within each comparison; never group different layouts, node policies, field definitions or physics accidentally. Treat allocations as separate experimental units; report order and correlated trials.
- Flag high variability, e.g. timing CV >10%, with trial-level ranges and placement. Investigate rather than silently remove. Note five close-in-time runs do not estimate independent day-to-day variability.

### Derived quantities

For each matching group compute median and min/max across valid independent trials:

- Five-step critical solver time, full-run wall time, speedup, and efficiency.
- Median iterations/step and total iterations; time per update (clearly label that it includes solve-level checks and may not be an isolated kernel).
- Critical-rank compute, packing if separate, halo, reduction, other; communication fraction and communication/compute ratio. Use actual trial components, not a sum of independently chosen component medians.
- Actual local cell counts, rank count imbalance, neighbor and message counts, sent halo cells/bytes, inter-node face count, and compute/comm imbalance summaries.
- Matched layout ratio `T(layout A)/T(layout B)` and matched Jacobi/CG ratio; define numerator and denominator. Report ranges across individual trials; if calculating ratio uncertainty, state pairing and whether trials share an allocation.
- Measured crossover status/brackets and all fractions for each solver/shape/layout/topology, with a flag where trial ranges cross 50%, ranks are missing, or behavior is nonmonotonic.
- For the longer simulation, per-step iteration, true residual, peak temperature, solver time and communication fraction versus physical time.

### Required visuals and tables

Create readable ≥200-DPI PNG and vector PDF/SVG where feasible. Label solver, global grid, physical domain/spacing, P, process-grid layout, actual node topology, units, number of trials, and what error bars mean. Save plotted data.

1. **3D domain and decomposition schematic:** show a rectangular volume cut into slabs, pencils, and 3D blocks, with a halo-face illustration. Original diagram, not fake measurements.
2. **3D strong-scaling runtime:** by solver, domain shape and layout; medians with trial ranges.
3. **Strong-scaling speedup and efficiency:** same P=1 baseline and clear topology caveat.
4. **Communication fraction:** curves by solver/shape/layout with 0.5 threshold; annotate measured brackets, not exact crossings. Include uncertainty and missing cases.
5. **Compute/halo/reduction/other breakdown:** actual representative median-total trial and its own critical components, never independent component maxima or medians stacked as a real run.
6. **Layout comparison:** matched-P and shape runtime/halo ratios for slab, pencil, block; include actual `(px,py,pz)` and rank-to-node caveats.
7. **Global shape sensitivity:** cube, long box and slab with same unknown counts and common spacing, showing layout interactions rather than asserting dimensionality alone.
8. **Iterations and time/update:** Jacobi vs CG by case; explain that time/update includes solve-level work.
9. **Geometry vs observed timing:** actual inter-rank face cells/bytes and neighbor counts alongside halo times; include cross-node face mapping and imbalance diagnostics.
10. **Physical evolution:** actual 3D central slices at initial and later physical times, shared color scale and physical coordinates; optionally plot peak temperature and iterations vs time.
11. **2D vs 3D:** matched-unknown cases, clearly disclosing field/operator/geometry differences and original versus new allocation provenance.
12. **Weak scaling, if run:** total time, time/update, iteration count and topology for each solver.

### Cross-checks

Independently recompute a representative subset of statistics from raw JSON; verify chart values and labels against CSV and raw trials. Confirm min/max contain the medians and no failed runs enter plots. A benchmark's critical-rank selection diagnostic is not the same as reconstructing absent rank-level histories. Do not make unsupported network-only or hardware compute-bound claims.

---

## 11. Final presentation, report, and Q&A

Prepare a separate final-project deliverable from actual data; do not replace the previous presentation until asked. Target the actual assigned presentation length once confirmed.

Suggested narrative:

1. **Motivation and prior work:** original 2D Jacobi/CG MPI crossover results, explicitly identified as prior data.
2. **New question:** what happens in 3D and how do global shape and process-grid shape interact?
3. **Physical/numerical model:** 3D rectangular heat domain, backward Euler, 7-point stencil, `Ax=b`, identical solver tolerance.
4. **MPI decomposition:** slabs vs pencils vs blocks; illustrative face exchanges and rank mapping.
5. **Correctness:** independent serial, analytic and MPI halo tests; true residual; explain before showing performance.
6. **Experiment design:** domains, P, layouts, hardware, warm-up, repetitions, placement; fair-comparison caveats.
7. **Time to solution:** Jacobi vs CG and effects of layouts; show iteration counts.
8. **Crossover:** communicate/compute fractions and bracketed rank counts separately for solvers/shapes/layouts; indicate no-cross and uncertainty cases.
9. **Why:** halo vs reductions, expected face-volume and message/placement effects; do not treat MPI time as pure network transfer.
10. **Physical evolution:** actual slice snapshots and long-time per-step behavior, labeled separately from scaling runs.
11. **Limitations:** fixed-r vs equal-physical-time, P1 topology, varying iteration counts, rank placement, timing noise and single-allocation limitations.
12. **Takeaways/future work:** only measured conclusions; no forced claim of universally best layout.

Provide a written short report, 3D study README, reproducible commands, speaker notes, and a question-and-answer guide covering backward Euler, stencil, Jacobi vs CG, residuals/reductions, halo geometry, timing definitions, physical versus solver time, and why equal unknown count is not identical physics. Cite raw run IDs and validation logs. PDF and/or editable presentation format depend on user preference; verify images and fonts by rendering and inspecting pages.

---

## 12. Order of work, decisions, and stop rules

### Phase 0 — Confirm design and resources

- Agree on due date, cluster access, expected final presentation/report, and resource limits.
- Preserve existing work; choose separate local and remote paths.
- Approve spacing/length policy, field rule, shapes, process-grid family and topology protocol.

### Phase 1 — 3D numerical baseline

- Build 3D CLI, rectangular decomposition, six-face halos and matrix-free stencil.
- Implement 3D Jacobi and CG, independently recomputed true residual and safe output.
- Pass correctness gates 1–8 and 10; rerun 2D regression where relevant.

### Phase 2 — Instrumentation and pilot

- Add reliable per-rank/per-step timings, mapping, counters, schema, diagnostic tests and safe slice output.
- Validate placement on a real compute allocation. Record memory/runtime and adjust the proposed matrix based on actual pilot observations.

### Phase 3 — Core experiments

- Freeze configs, collect the controlled shape×layout matrix with warm-up/reset and five trials where feasible.
- Validate expected count, residuals, metadata and failures. Investigate anomalies without selective data removal.
- Conduct crossover and solver/layout comparisons from real results; document any missing P or no observed crossover.

### Phase 4 — Physical evolution and optional studies

- Generate actual multi-time slice visualization and, if feasible, long-run per-step statistics.
- Prioritize 2D/3D matching and weak scaling next; add orientation/topology controls or overlap only if baseline is sound and resources remain.

### Phase 5 — Final analysis and deliverables

- Reproduce statistics and plots from raw records in a separate output directory.
- Write evidence-grounded report, final presentation, notes, Q&A, and `results/final-3d/STATUS.md` including failed/missing experiments and exact reproduction commands.
- Audit presentation figures and text against data; rerun a clean build and small end-to-end workflow if feasible.

### Minimum viable completion

- Correct, validated rectangular 3D Jacobi and CG.
- Valid manual slab/pencil/block decompositions for at least one common P and multiple rectangular shapes.
- Measured strong scaling and critical-rank halo/reduction/compute breakdown across multiple rank counts.
- Crossover status per tested solver/shape/layout: measured bracket **or explicitly not observed/inconclusive**.
- Real 3D heat slices at several physical times, data-backed findings, reproducible scripts, final report and presentation.

### Stop rules

- Never launch or interpret serious performance data after a failed correctness gate.
- Never fabricate a crossover, plot, hardware detail, solver ranking, speedup, or physical claim.
- Do not treat MPI time as pure network time or equate communication dominance with runtime increasing.
- Do not pool datasets across different geometry, timestep, layout, placement, field or allocation without explicit provenance and justification.
- Do not add arbitrary curved shapes, nontrivial preconditioners, GPU support, or overlap before the baseline is correct; they are separate stretch goals.
- If cluster access, time or resources are unavailable, provide source/tests, exact outstanding commands and an honest status file rather than invented results.

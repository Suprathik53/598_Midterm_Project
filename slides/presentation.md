# Parallel Implicit Heat Diffusion

Jacobi vs. conjugate gradient: computation vs. communication

CS 598 midterm project • 10-minute presentation

---

# 1. The question

We divide a heat simulation across MPI processes to make it faster.

But processes must exchange data and coordinate as well as compute.

When does communication take more time than local computation?

How do Jacobi and conjugate gradient compare on the same problem?

---

# 2. The physical problem

Imagine a square plate with warmer regions and edges held at zero temperature.

Heat spreads from warmer areas toward cooler areas over time.

We approximate the plate using a 2D grid of temperature values.

Each grid point interacts with its north, south, east and west neighbors.

---

# 3. Why an implicit solver?

Backward Euler advances the temperature field one time step at a time.

Each step requires solving a linear system: A x = b.

b = current temperature; x = temperature at the next step.

We apply the five-point stencil directly instead of storing a dense matrix.

---

# 4. Two ways to solve the same system

Jacobi: repeatedly improve each point using the previous estimate.

Conjugate gradient (CG): use search directions and global dot products.

Both use the same matrix, initial guess and true-residual tolerance: 10⁻⁸.

Jacobi checks convergence every 10 updates; CG checks each iteration.

---

# 5. How MPI shares the work

![2D block decomposition](../figures/domain_decomposition.png)

Each rank owns a grid block. Neighboring ranks exchange edge values; global reductions combine quantities such as norms.

---

# 6. What we measured

Compute: local stencil and vector operations, including halo packing.

Communication: MPI halo exchanges plus global reductions.

For each step, use the slowest rank's time and its own timing components.

Communication-dominated means MPI time > local compute time.

---

# 7. Can we trust the answers?

Both solvers passed independent serial-reference and analytic checks.

Tests covered uneven blocks, halo boundaries, zero input and stopping cases.

Diagnostic tests checked critical-rank timing and true-residual rejection.

All 280 extended-study runs passed the recorded residual checks.

---

# 8. Experimental setup

Strong scaling: N=512 and 1024; 1–64 ranks; five trials per case.

Five measured steps follow a discarded warm-up and field reset.

Two AMD EPYC nodes: one node at P=1; two nodes at P≥2.

Median times and min–max trial ranges; fixed r=2 in the main study.

---

# 9. Results: solver time and crossover

![Extended strong-scaling results](../results/extended-analysis-12312735/strong.png)

CG was faster in every tested strong-scaling case. Both solvers crossed 50% MPI time between 16–24 ranks at N=512 and 48–64 at N=1024.

---

# 10. What happens when the problem grows?

![Weak scaling](../results/extended-analysis-12312735/weak.png)

Keep 256×256 cells per rank. Total time and time per update both matter because iteration counts change with grid size.

---

# 11. What happens with a larger timestep?

![Timestep sensitivity](../results/extended-analysis-12312735/timestep.png)

At N=1024 and P=16, increasing r from 0.5 to 8 increased updates: Jacobi 150→1920, CG 11→85.

---

# 12. Conclusions and limitations

CG was faster; the larger grid reached communication dominance at more ranks.

At N=1024, runtime still improved through 64 ranks despite MPI time > compute.

MPI time includes waiting; five nearby trials do not capture day-to-day variation.

Five steps measure early-time solver performance, not long-term heat evolution.

# Speaker notes: approximately 10 minutes

Use the times as a guide, not a script to read verbatim. Values come from the extended five-trial study unless otherwise stated.

## Title — 0:10

Introduce the project: a parallel implicit heat simulation comparing Jacobi and conjugate gradient, with a focus on when MPI communication becomes larger than local computation.

## 1. The question — 0:40

Adding processes divides the work, but processes have to exchange information. As blocks get smaller, there is less local work to amortize communication. Our question is where that tradeoff crosses over and whether it differs between solvers. “Communication-dominated” means time inside MPI calls exceeds measured local computation time—not a hardware-level diagnosis.

## 2. The physical problem — 0:45

Picture a square plate with warmer areas and edges kept at zero temperature. Heat moves from hot to cold. We discretize the interior into grid points; each interacts with four immediate neighbors. The benchmark uses a smooth multi-feature field rather than a single sine wave, which could make CG unusually easy.

## 3. Why an implicit solver? — 0:50

We use backward Euler to advance the heat equation one step. Each step requires solving A x = b: b is the current field and x is the next one. We don't allocate a giant dense matrix; we apply the five-point stencil as needed. Both solvers work on the same operator.

## 4. Two solvers — 0:55

Jacobi repeatedly improves points using the previous estimate. CG uses search directions and global dot products. Both must meet the same true-residual tolerance. CG may need fewer iterations, but each iteration has different costs, including global reductions. Jacobi checks convergence every 10 updates, which can mean extra work. We compare measured total time, rather than assuming a winner.

## 5. How MPI shares the work — 0:50

Point to the four blocks. Each rank owns a rectangular region. Interior points can be computed locally, but points at block edges need neighbors' values, so ranks exchange halos. Norms and dot products also require reductions across ranks. Communication is necessary for correctness; it cannot simply be eliminated.

## 6. What we measured — 0:55

We time local work separately from MPI halo calls and collective reductions. After each step we identify the slowest rank and use that same rank's components, rather than adding maxima from different ranks. We sum those step-level values over five steps. Communication fraction is halo plus reduction time divided by compute plus those MPI times. Above 50% is communication-dominated. MPI calls include waiting for slower ranks, not just network transfer.

## 7. Can we trust the answers? — 0:45

We compared small grids against an independent serial solve, checked an analytic sine case and refinement, and tested uneven partitions, boundaries, zero input and stopping conditions. We independently recomputed true residuals. A diagnostic build checked critical-rank selection and exercised a CG case where the internal residual passed but the true residual did not; the solver rejected it. All 280 extended benchmark records passed their recorded residual checks.

## 8. Experimental setup — 0:45

The strong-scaling study uses 512- and 1024-point interior grids, 1–64 ranks, five trials per case, and five measured steps after a reset warm-up. The allocation used two AMD EPYC nodes, although one process necessarily ran on one node. Charts show medians and ranges where indicated. Fixed r=2 means the physical timestep changes with resolution, so this is solver scaling, not equal-physical-time simulation.

## 9. Results: solver time and crossover — 1:05

Point to runtime: CG is faster in every tested strong-scaling case. At N=1024 and P=64, median Jacobi time is 0.0514 s versus 0.00669 s for CG, a ratio of about 7.68. Then point to the communication panel and 50% line. For N=512 both solvers cross between 16 and 24 ranks; for N=1024 they cross between 48 and 64. These are brackets, not exact thresholds. N=1024 runtime continued falling through 64 ranks even though MPI time was the larger component.

## 10. Weak scaling — 0:45

Each rank owns 256 by 256 cells as the grid grows from 256 at one rank to 2048 at 64 ranks. Both solvers' five-step median times rise across those endpoints. Iteration counts also change with grid size, so compare the time-per-update panel too. That measure includes solve-level checks; it is not an isolated stencil-kernel benchmark. The one-rank case uses one node; the others use two.

## 11. Timestep sensitivity — 0:45

We vary r, which is proportional to physical timestep divided by grid spacing squared. At N=1024 and 16 ranks, increasing r from 0.5 to 8 raises Jacobi's updates over five steps from 150 to 1920 and CG's from 11 to 85. Median times increase too. Implicit stability does not mean the linear system is equally easy to solve; these are not equal-physical-time accuracy comparisons.

## 12. Conclusions and limitations — 0:50

CG was faster in this study; the larger grid needed more ranks before communication overtook local work; communication dominance did not immediately mean adding ranks made runtime worse. MPI time includes waiting, baseline topology changes, and five nearby trials cannot measure day-to-day variability. The five-step heatmap shows only early diffusion: the benchmark was designed for solver performance, not a long-duration physical visualization.

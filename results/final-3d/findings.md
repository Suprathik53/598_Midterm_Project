# 3D final study: measured findings

Jobs 12912831 and 12912886: 390 core and 150 supplemental records passed the recorded checks, five trials per group. Full methodology and caveats are in `../../report/final-3d/final_report.md`; summary and raw records remain separate from the original 2D study.

- CG has lower median time than Jacobi in all 39 matched core groups.
- At P=64, cube Jacobi's slab/block median-time ratio is 2.90; cube CG's is 1.51. On the thin box, the tested block/pencil ratios are 1.69 for Jacobi and 1.55 for CG. These are ratios of separate medians, not paired causal estimates.
- The lowest median at P=64 depends on shape and solver; no tested layout is universally fastest.
- The first sampled median MPI-share crossovers are below. Asterisks mark a curve with at least one trial range crossing 0.5; nonmonotonic fractions and missing intermediate process counts prevent exact threshold claims.

| Shape | Solver | Slab | Pencil | Block |
|---|---|---|---|---|
| cube | JACOBI | 8–16 | 16–32 | 16–32 |
| cube | CG | 8–16 | 16–32 | 16–32 |
| long | JACOBI | 16–32 | 16–32 | 16–32 |
| long | CG | 16–32 | 16–32 | 16–32 |
| thin | JACOBI | 32–64 | 16–32 * | 16–32 |
| thin | CG | 16–32 | 32–64 * | 16–32 |

- The core's two groups with time CV above 10% are thin/CG/pencil/P8 (11.9%) and thin/Jacobi/pencil/P32 (13.5%); retain all trials.
- The separate 100-step central slice at t=0.02 shows cooling. Its slice peak falls from about 0.4968 to 0.0700; these are not full-volume maxima.
- Weak scaling keeps 64³ cells per rank; h, r and dt are fixed but domain size and normalized field change. Matched 2D/3D cases have equal unknown counts but different physics and implementation. Neither is a clean causal isolation of dimension.

MPI time includes waiting/imbalance. P=1 uses one node; P≥8 uses two. Five trials share an allocation. Exact rank-to-node mapping, raw runs and audit are preserved alongside the results.

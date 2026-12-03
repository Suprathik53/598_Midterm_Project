# 3D final presentation — speaker notes

Suggested pacing: approximately 10 minutes (9:50 of planned speaking time). Allow extra time for questions; shorten supplemental slides if needed.

## 1. From 2D to 3D — 0:20

We extend the earlier 2D project into a rectangular volume and ask how domain shape and rank decomposition influence solve time and the MPI crossover. Our conclusions are tied to the measured cluster and workload.

## 2. The research question — 0:35

Equal unknown count makes workloads comparable in size, not identical in physical shape or spectrum. With common spacing, domain lengths and normalized initial fields change.

## 3. From plate to volume — 0:45

The 2D stencil had four neighbors; the 3D grid adds two more. Both iterative solvers start from the previous temperature field. We do not form a dense matrix.

## 4. Three MPI decompositions — 0:50

The diagrams are conceptual 8-rank process grids, not node placement. In 3D we exchange six possible faces. At P=64 the tested layouts are 64×1×1, 8×8×1 and 4×4×4.

## 5. Experiment and correctness — 0:40

The core contains 390 runs, the supplemental matched 2D/3D and weak-scaling study 150. Each trial has five physical steps after reset warm-up. Cross-node serial-reference tests covered all three layouts.

## 6. CG time to solution — 0:40

Across five steps the cube uses 850 Jacobi updates versus 99 CG updates. The ratio of medians at P64 is about 3.04. Time per update is not an isolated kernel metric. The iteration chart shows the block layout, although updates matched across the measured layouts.

## 7. Shape changes the best layout — 0:55

At P64 cube Jacobi medians are 972.5 versus 335.3 milliseconds; cube CG slab/block ratio is 1.51. Thin block/pencil ratios are 1.69 for Jacobi and 1.55 for CG. Long-box CG has the lowest median with slabs. Error bars are min/max, not confidence intervals.

## 8. Where does MPI time dominate? — 1:05

Halo plus reduction call time is compared with local computation on each step’s critical rank, summed over five steps. We calculate the fraction per trial and take its median. Some fractions are nonmonotonic, and MPI call time includes waiting. P1-to-P8 also changes topology.

## 9. Why does layout matter? — 0:45

These are face-cell counts derived from the recorded rank metadata, not a measurement of network bytes or pure network time. For the tested P64 cube, the recorded cross-node subset is 32,768 directed face cells for each layout; intra-node traffic differs. Packing and latency also matter.

## 10. Longer physical evolution — 0:45

These are measured central-z slices, not full-volume peaks. The run is a single diagnostic trajectory, not the five-trial scaling study. Per-step CG updates drop from 26 at step 1 to 10 at step 100.

## 11. Weak scaling — 0:40

Spacing and timestep stay fixed here, but the physical domain and normalized initial field change. P1 runs on one node and P8/P64 on two. Per-update time includes solve-level checks.

## 12. Equal unknowns ≠ identical physics — 0:35

For the larger equal-unknown pair at P64, CG is 6.52 ms in 2D and 80.53 ms in 3D. We cannot attribute this difference to dimension alone, since the models and implementation details differ.

## 13. Limitations and next experiments — 0:45

The thin CG pencil P8 and thin Jacobi pencil P32 groups have CV above ten percent. Several MPI fractions decrease at higher P, so do not infer a monotonic threshold. Asterisks mark ranges spanning 50 percent.

## 14. Takeaways — 0:30

Close with the controlled scope: this workload, implementation and two-node allocation. Highlight the cube/slab versus block example and thin-grid pencil example. No one layout is universally best.

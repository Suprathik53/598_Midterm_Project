# Final-project Q&A guide

## Why is this a substantial extension?
It adds a 3D seven-point operator, rectangular domains, six-face halo exchange and explicitly selectable Cartesian process grids, plus independent 3D validation and controlled decomposition experiments. The earlier study was 2D and did not compare slabs, pencils and blocks in a 3D domain.

## Does equal unknown count make the three shapes the same physical problem?
No. Core cases fix h and r, so changing counts changes physical lengths. Gaussian features are defined in normalized coordinates, so the physical fields and spectra also differ. Layout comparisons *within the same shape* provide a cleaner control than comparisons across shapes.

## What is the communication crossover?
The first sampled bracket where the median per-trial ratio `(halo+reductions)/(compute+halo+reductions)` moves from below to above 0.5. The reported interval is not an exact rank threshold; ranges spanning 0.5 and nonmonotonic curves must be disclosed. MPI call time contains waiting and imbalance.

## Does communication dominance mean the code gets slower?
No. It describes the proportion of the measured breakdown, not whether the total runtime increases. The best rank count must be determined from total solve time; do not infer it from the 50% line.

## Does a block always beat a slab?
No. At P64 for the cube, blocks outperform slabs in both measured solvers, but the tested slab has the lowest CG median for the long box; on the thin box, pencils have the lowest medians for both. Different process-to-node maps, packing, message counts, synchronization and numerical work prevent a universal claim.

## Are the halo face-cell counts network measurements?
No. They are calculated directed sends from recorded process geometry and node mapping for each exchange. They include intra-node sends; the cross-node subset is separately indicated. Timed halo calls also include waiting, while packing is counted as local computation.

## Why compare 2D and 3D with equal numbers of unknowns?
It is a useful descriptive workload match, but not a clean causal isolation of dimension. The system operators, physical spacing, timestep, initial conditions, decomposition and implementations differ.

## What does weak scaling hold fixed?
The tested cases keep 64³ owned cells per rank, h=0.01, r=2, and therefore dt=0.0002. The global physical domain and normalized initial field change as N grows. Iteration counts change, so show time per update as well as total time.

## How do we know the new 3D implementation is correct?
The cluster validation includes direct stencil/face tests, independent dense serial reference, discrete and continuous analytic checks, uneven and one-cell blocks, true-residual and critical-rank diagnostics; a separate two-node test checked slab, pencil and block solutions. Tests provide evidence for covered cases, not a formal proof.

## Was the 100-step heat plot a performance benchmark?
No. It is a separate one-run physical-evolution diagnostic using a central z slice, with t=0 to 0.02 and consistent color limits. Slice peaks are not whole-volume maxima. Its per-step times include diagnostic synchronization patterns and should not be merged with the five-trial scaling dataset.

## What are the top limitations?
Five close-in-time trials, one allocation for the core, P=1 on one node vs P≥8 on two, no isolated one-vs-two-node control, only selected layout orientations and rank counts, different physical problems across shape and dimensionality, and MPI timing that includes waiting.

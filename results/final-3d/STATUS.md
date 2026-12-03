# 3D final project status

**The planned core benchmark, supplemental analyses, and evidence-based final-project draft deliverables are complete.** The existing 2D study and deliverables are preserved. Author names, course-specific formatting and final presentation length still require the project team's review.

The new separate `implicit_heat_3d` executable implements a rectangular seven-point operator, configurable 3D Cartesian process grids, blocking face halos, Jacobi and CG, true-residual verification, per-step rank-local timings and optional bounded field/slice output. Cluster validation job `12912653` completed successfully from `~/implicit-heat-3d-20261202-c`; see `validation-12912653.log` for the exact source hashes and test results. An earlier job `12912573` exposed a test-harness grid-size reuse bug, which was corrected; job `12912621` passed the earlier suite. The final suite additionally passed physical sanity, a deliberately mismatched recursive/true CG residual, and independently verified 2D slice output.

The full research plan is `../../3D_FINAL_PROJECT_IMPLEMENTATION_AND_RESEARCH_PLAN.md`. Two-node pilot job `12912654` completed: 42 records validated, zero failures, nonzero iterations in all cases, and solve times from 0.110 to 5.944 s. All pilot runs recorded balanced host placement and binding reports. One trial per pilot case is insufficient for performance conclusions.

Independent 2D regression job `12912709` passed; its log is `heat2d-regression-12912709.log`. A separate 100-step CG visualization job `12912726` completed successfully. Its actual center slices and JSON are in `data/evolution3d-12912726/`; the figure `evolution3d-12912726.png` shows physical time 0 to 0.02 with a common color scale. This is not part of the 5-step performance study.

Two-node reference/halo-layout check `12912808` passed for both solvers and slab, pencil and block layouts; see `crossnode-validation-12912808.log`. Core job `12912831` completed in 19:36; all 390 records passed the current analysis checks, forming 78 groups of five trials. Supplemental job `12912886` completed in 6:29; all 150 records passed its current analysis checks, forming 30 groups of five. Both used two exclusive AMD nodes from `~/implicit-heat-3d-20261202-c`.

Retrieved raw data are in `data/core3d-12912831/` and `data/supplement3d-12912886/`, with source hashes, binding output, metadata, and job logs. `core-analysis-12912831/` contains initial summary, crossover, and scaling plots; `supplement-analysis-12912886/` contains matched-unknown and weak-scaling summaries/plots. The transfer archive SHA-256 matched the cluster copy. Two core groups have time CV above 10%: thin/CG/pencil/P8 and thin/Jacobi/pencil/P32. Some communication fractions are nonmonotonic; ranges and placement require discussion. The matched-unknown 2D/3D study changes dimensionality, physical spacing, fields and operators, and cannot isolate dimension as the only cause.

The separate independent audit `audit.json` recomputes core/supplement summary medians and crossover brackets from raw records, verifies all 540 expected trial records and placement/binding, and checks 3D grid neighbors/coverage, per-step critical-rank timing selection and source/binary hashes. It reports no errors. Full benchmark fields were not saved, so this audit does not independently reconstruct those fields.

Final artifacts:

- `findings.md`: concise findings and limitations.
- `../../figures/final-3d/`: scaling, efficiency, MPI fractions/brackets, layout comparison, actual-trial timing breakdown, 3D face geometry, rank compute spread, weak scaling, matched 2D/3D, and physical-evolution metrics, plus traceability CSV files.
- `../../report/final-3d/final_report.md`, `.html` and `.pdf`: comprehensive report draft.
- `../../slides/final-3d/presentation.html` and `.pdf`: 14-slide final-project presentation draft; `speaker_notes.md` and `qa.md` support presenting it. Suggested speaking time is approximately 10 minutes, excluding questions, and should be adjusted to the assignment's actual time limit.
- `../../README_3D.md`: build, run and end-to-end analysis regeneration instructions.

Intentionally unrun stretch work includes same-P one-node versus two-node controls, process-axis rotation sweeps, nonblocking overlap and ranks greater than 64. Equal-unknown 2D/3D comparisons do not isolate dimensionality; shape comparisons change physical lengths and normalized initial field. MPI call time includes waiting; the crossover is an operational timing classification, not pure network transfer. Continue to report the two high-CV groups, trial ranges, nonmonotonic behavior and topology change. The 100-step plot is one central-slice evolution diagnostic, not a repeated full-volume performance study.

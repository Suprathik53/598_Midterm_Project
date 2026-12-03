#!/usr/bin/env python3
"""Generate a traceable research report, presentation and speaker notes from audited data."""
import argparse
import csv
import html
import json
import re
import subprocess
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
RESULTS=ROOT/'results'/'final-3d'
FIG=ROOT/'figures'/'final-3d'
REPORT=ROOT/'report'/'final-3d'
SLIDES=ROOT/'slides'/'final-3d'
parser=argparse.ArgumentParser()
parser.add_argument('--pdf',action='store_true',help='Render PDFs with an installed Chrome/Edge browser')
parser.add_argument('--browser',type=Path,help='Chrome or Edge executable')
args=parser.parse_args()
audit=json.loads((RESULTS/'audit.json').read_text(encoding='utf-8'))
if audit['errors'] or (audit['core_valid_records'],audit['supplement_valid_records'])!=(390,150):
    raise SystemExit('A complete passing audit is required before generating narrative')
core=list(csv.DictReader((RESULTS/'core-analysis-12912831'/'summary.csv').open(encoding='utf-8',newline='')))
cross=list(csv.DictReader((RESULTS/'core-analysis-12912831'/'crossovers.csv').open(encoding='utf-8',newline='')))
supp=list(csv.DictReader((RESULTS/'supplement-analysis-12912886'/'summary.csv').open(encoding='utf-8',newline='')))
evo=json.loads((RESULTS/'data'/'evolution3d-12912726'/'run.json').read_text(encoding='utf-8'))
if evo['status']!='ok' or evo['steps_completed']!=100 or evo['residual_rel_max']>evo['tol']:
    raise SystemExit('Evolution run invalid')


def c(shape,solver,layout,p):
    return next(x for x in core if (x['shape'],x['solver'],x['layout'],int(x['P']))==(shape,solver,layout,p))


def s(study,pair,dim,solver,p):
    return next(x for x in supp if (x['study'],x['pair'],int(x['dimension']),x['solver'],int(x['P']))==(study,pair,dim,solver,p))


def f(row,key='median_s'):return float(row[key])


def pct(value):return f'{float(value)*100:.1f}%'


def crossing(shape,solver,layout):
    row=next(x for x in cross if (x['shape'],x['solver'],x['layout'])==(shape,solver,layout))
    if row['status']=='bracketed':
        text=f"{row['P_low']}–{row['P_high']}"
    else:text=row['status']
    return text+(' *' if row['uncertain']=='True' else '')


def md_image(name,caption):
    return f'![{caption}](../../figures/final-3d/{name}.png)'


REPORT.mkdir(parents=True,exist_ok=True);SLIDES.mkdir(parents=True,exist_ok=True)
cubej=c('cube','jacobi','block',64);cubec=c('cube','cg','block',64)
cubejs=c('cube','jacobi','slab',64);cubecs=c('cube','cg','slab',64)
thinjp=c('thin','jacobi','pencil',64);thinjb=c('thin','jacobi','block',64)
thincp=c('thin','cg','pencil',64);thincb=c('thin','cg','block',64)
ratio_j=f(cubejs)/f(cubej);ratio_c=f(cubecs)/f(cubec)
thin_j=f(thinjb)/f(thinjp);thin_c=f(thincb)/f(thincp)
matched_count=sum(1 for row in core if row['solver']=='cg')
if any(f(row)>=f(c(row['shape'],'jacobi',row['layout'],int(row['P']))) for row in core if row['solver']=='cg'):
    raise SystemExit('CG ranking claim no longer matches data')
for row in core+supp:
    if int(row['trials'])!=5:raise SystemExit('Unexpected trial count')

layout_rows=[]
for shape in ('cube','long','thin'):
    for solver in ('jacobi','cg'):
        for layout in ('slab','pencil','block'):
            row=c(shape,solver,layout,64)
            layout_rows.append(f"| {shape} | {solver.upper()} | {layout} ({row['dims']}) | {f(row)*1000:.2f} | {f(row,'min_s')*1000:.2f}–{f(row,'max_s')*1000:.2f} | {pct(row['median_mpi_fraction'])} |")
cross_rows=[]
for shape in ('cube','long','thin'):
    for solver in ('jacobi','cg'):
        cross_rows.append('| '+shape+' | '+solver.upper()+' | '+' | '.join(crossing(shape,solver,l) for l in ('slab','pencil','block'))+' |')
counts=[]
for shape in ('cube','long','thin'):
    counts.append(f"| {shape} | {float(c(shape,'jacobi','block',64)['median_iterations']):.0f} | {float(c(shape,'cg','block',64)['median_iterations']):.0f} |")
iteration_table='\n'.join(counts)
cross_table='\n'.join(cross_rows)
layout_table='\n'.join(layout_rows)
evpoints=[]
for step in (1,5,20,50,100):
    row=evo['step_timings'][step-1]
    share=(row['halo_s']+row['reduction_s'])/(row['compute_s']+row['halo_s']+row['reduction_s'])
    evpoints.append(f"| {step} | {step*evo['dt']:.4f} | {row['updates']} | {row['total_s']*1000:.2f} | {share*100:.1f}% |")
evolution_table='\n'.join(evpoints)
wjs=s('weak','local64',3,'jacobi',1);wjl=s('weak','local64',3,'jacobi',64)
wcs=s('weak','local64',3,'cg',1);wcl=s('weak','local64',3,'cg',64)
m2j=s('matched','large',2,'jacobi',64);m3j=s('matched','large',3,'jacobi',64)
m2c=s('matched','large',2,'cg',64);m3c=s('matched','large',3,'cg',64)

report=f"""# 3D implicit heat diffusion: domain shape, MPI decomposition, and solver scaling

**Evidence-based final-project draft.** All performance results below come from the completed 3D core job 12912831 and supplemental job 12912886. The separate long-evolution diagnostic is job 12912726. Values are measured, not modeled or invented. Author names and course-specific formatting remain to be supplied by the project team.

## Abstract

We extend a 2D implicit heat study to rectangular three-dimensional domains and compare unpreconditioned conjugate gradient (CG) with Jacobi on the same matrix-free seven-point backward-Euler system. We investigate how three global shapes and three MPI process-grid families affect runtime, halo exchange, reductions, and the point where measured MPI-call time exceeds local computation. Across 390 core and 150 supplemental runs, each configuration was repeated five times. CG had lower median solve time in all {matched_count} matched core groups. At 64 ranks on the cubic grid, Jacobi's slab median was {ratio_j:.2f}× its block median and CG's was {ratio_c:.2f}×; on the thin grid, the pencil layout was faster than the tested block layout for both solvers. Crossover brackets vary by shape, solver, and layout. The experiment does not isolate pure network time or establish a universally optimal decomposition.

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

{md_image('decomposition_schematic','Illustrative 8-rank slabs, pencils and 3D blocks; not physical node placement.')}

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

An independent post-run audit checked the expected 390 core and 150 supplemental records; Cartesian coverage, all core neighbors and rank bindings; critical-rank selection; timing aggregation; source/binary hashes; and successful true residuals. The maximum core residual was {audit['max_core_true_residual']:.3e}; the maximum supplemental residual was {audit['max_supplement_true_residual']:.3e}. These checks are not a formal proof, and full benchmark fields were not retained for independent reconstruction.

## 5. Strong scaling and solver work

CG had lower median runtime in all {matched_count} matched core groups, including the three single-rank baselines. The table gives updates summed over five physical timesteps; for a given shape and solver the same per-step update counts were observed across the measured layouts and process counts.

| Shape | Jacobi updates | CG updates |
|---|---:|---:|
{iteration_table}

At P=64 on the cube using 4×4×4 blocks, median Jacobi time was {f(cubej)*1000:.2f} ms (trial range {f(cubej,'min_s')*1000:.2f}–{f(cubej,'max_s')*1000:.2f}) versus CG {f(cubec)*1000:.2f} ms ({f(cubec,'min_s')*1000:.2f}–{f(cubec,'max_s')*1000:.2f}). Their ratio is {f(cubej)/f(cubec):.2f}×, a ratio of independent medians—not a paired causal estimate. Fewer updates do not make an individual CG update cheaper: CG also performs global reductions and vector work.

{md_image('strong_runtime','Five-step runtime across ranks. Bands are full min–max trial ranges; P=1 uses one node and P≥8 two.')}

{md_image('strong_speedup','Speedup relative to each solver and shape’s own single-rank median.')}

{md_image('strong_efficiency','Strong-scaling efficiency relative to the single-rank median.')}

{md_image('time_per_update','Total solver time divided by update count; this includes solve-level checks and is not an isolated kernel measurement.')}

## 6. Domain shape and decomposition

At fixed P=64, slab/block Jacobi medians on the cube were {f(cubejs)*1000:.2f}/{f(cubej)*1000:.2f} ms ({ratio_j:.2f}×), and CG slab/block medians were {f(cubecs)*1000:.2f}/{f(cubec)*1000:.2f} ms ({ratio_c:.2f}×). On the thin box the pencil was faster than the tested block layout: block/pencil was {thin_j:.2f}× for Jacobi and {thin_c:.2f}× for CG. On the long box at P=64, the smallest median was pencil for Jacobi but slab for CG. These are observed rankings, not a universal layout rule; the tested orientations and rank placement matter.

| Shape | Solver | Layout (px×py×pz) | Median ms | Trial range ms | Median MPI share |
|---|---|---|---:|---:|---:|
{layout_table}

{md_image('layout_comparison','Median five-step times at 64 ranks; error bars show minimum and maximum, not confidence intervals.')}

## 7. Communication and crossover

Per trial, MPI share is `(halo + reductions)/(local compute + halo + reductions)`, using the components of each step's own slowest rank; packing is in local computation. “Other” bookkeeping is shown separately and omitted from that ratio. We take the **median of trial shares**, not a ratio of independently selected component medians. MPI-call time can include synchronization, imbalance and waiting; it is not a direct network-transfer measurement or a hardware compute-vs-memory classification.

| Shape | Solver | Slab | Pencil | Block |
|---|---|---|---|---|
{cross_table}

Each interval brackets the first median crossing of 50% between sampled ranks. `*` indicates that at least one trial range in that curve crosses 50%; the thin-pencil cases deserve caution. Fractions are sometimes nonmonotonic even after crossing, so an interval does not assert a unique monotonic threshold. P=1 is shared as a baseline, not a distinct slab/pencil/block layout; P=1 to P=8 also changes node count. The complete per-P fractions and trial ranges are in `results/final-3d/core-analysis-12912831/crossovers.csv`.

{md_image('communication_fraction','MPI fractions by rank, shape, solver and layout. Bands show trial min–max; dashed line is 50%.')}

{md_image('crossover_brackets','First observed median crossover brackets; asterisks mark trial ranges spanning 50%.')}

{md_image('critical_breakdown','Each stack is one actual median-total trial; components are sums of each step’s own critical rank.')}

The decomposition changes both face size and number of messages. At P=64 on the cube, the calculated number of directed inter-rank face-cell sends per complete halo exchange is 2,064,384 for the x-slab, 458,752 for the pencil, and 294,912 for the 3D block. Their corresponding directed non-null neighbor-message counts are 126, 224 and 288. The recorded rank mapping yields 32,768 directed cross-node face cells per exchange for each of these particular cube layouts. These are geometry/placement counts derived from rank metadata—not measured network transfer or per-rank critical-path bytes. More messages, local packing, machine placement, and wait can offset lower face counts.

{md_image('halo_geometry','Total directed inter-rank face-cell sends per halo exchange and cross-node subset, derived from recorded mapping.')}

The recorded rank-local compute timers also allow a descriptive timing-spread diagnostic. For each step, we divide the maximum rank-local compute time by the mean across ranks, then average those ratios over the five steps; trial medians and ranges are plotted below. This reflects measured local-work timing variation, not a direct decomposition of waiting or a network-latency measurement.

{md_image('compute_imbalance','Per-trial mean of per-step maximum/mean rank-local compute time, P=64; bars are trial medians and ranges.')}

## 8. Weak scaling, 2D/3D comparison, and evolving heat

The supplementary weak-scaling cases keep 64³ cells per rank: 64³/P1, 128³/P8 and 256³/P64. Spacing h=0.01, r=2 and Δt=0.0002 stay fixed, so five steps represent the same physical duration but the **physical domain and normalized initial field change** as N grows. Median Jacobi time rose from {f(wjs):.3f} to {f(wjl):.3f} s; CG rose from {f(wcs):.3f} to {f(wcl):.3f} s. CG updates changed from {float(wcs['median_iterations']):.0f} to {float(wcl['median_iterations']):.0f}, and Jacobi from {float(wjs['median_iterations']):.0f} to {float(wjl['median_iterations']):.0f}; time per update therefore matters.

{md_image('weak_scaling','3D weak scaling, total solve time and total time per update; five trials per configuration.')}

The matched-unknown study compares 512² with 64³ and 1024² with 128×128×64 at P=1,8,64. For the larger pair at P=64, Jacobi medians were {f(m2j)*1000:.2f} ms in 2D and {f(m3j)*1000:.2f} ms in 3D; CG medians were {f(m2c)*1000:.2f} and {f(m3c)*1000:.2f} ms. This is descriptive, **not a controlled causal effect of dimensionality**: stencil, dimensionality, physical spacing/timestep, initial field, shape, implementation and decomposition differ. The two studies ran in their own supplemental allocation.

{md_image('matched_2d_3d','Equal-unknown comparisons; physical fields, spacing, timestep and operators differ.')}

The separate 64³, eight-rank CG evolution used 100 steps, h=0.01 and Δt=0.0002 to reach t=0.02. The saved central-z slice's peak decreased from approximately 0.4968 initially to 0.0700 at the final snapshot. These are **slice** peaks, not full-volume maxima. CG updates per step changed as the field evolved:

| Step | Physical time | CG updates | Critical solve time (ms) | MPI share |
|---:|---:|---:|---:|---:|
{evolution_table}

This is one diagnostic trajectory with per-step synchronization and reporting; its timings and roughly 19% sampled MPI shares are not a repeated scaling benchmark.

![Actual central-z heat slices at steps 0, 5, 20, 50 and 100; one shared color scale.](../../results/final-3d/evolution3d-12912726.png)

{md_image('evolution_metrics','Iterations, per-step critical solve time and MPI share in the separate 100-step diagnostic.')}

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
"""
(REPORT/'final_report.md').write_text(report,encoding='utf-8')
findings=f"""# 3D final study: measured findings

Jobs 12912831 and 12912886: {audit['core_valid_records']} core and {audit['supplement_valid_records']} supplemental records passed the recorded checks, five trials per group. Full methodology and caveats are in `../../report/final-3d/final_report.md`; summary and raw records remain separate from the original 2D study.

- CG has lower median time than Jacobi in all {matched_count} matched core groups.
- At P=64, cube Jacobi's slab/block median-time ratio is {ratio_j:.2f}; cube CG's is {ratio_c:.2f}. On the thin box, the tested block/pencil ratios are {thin_j:.2f} for Jacobi and {thin_c:.2f} for CG. These are ratios of separate medians, not paired causal estimates.
- The lowest median at P=64 depends on shape and solver; no tested layout is universally fastest.
- The first sampled median MPI-share crossovers are below. Asterisks mark a curve with at least one trial range crossing 0.5; nonmonotonic fractions and missing intermediate process counts prevent exact threshold claims.

| Shape | Solver | Slab | Pencil | Block |
|---|---|---|---|---|
{cross_table}

- The core's two groups with time CV above 10% are thin/CG/pencil/P8 (11.9%) and thin/Jacobi/pencil/P32 (13.5%); retain all trials.
- The separate 100-step central slice at t=0.02 shows cooling. Its slice peak falls from about 0.4968 to 0.0700; these are not full-volume maxima.
- Weak scaling keeps 64³ cells per rank; h, r and dt are fixed but domain size and normalized field change. Matched 2D/3D cases have equal unknown counts but different physics and implementation. Neither is a clean causal isolation of dimension.

MPI time includes waiting/imbalance. P=1 uses one node; P≥8 uses two. Five trials share an allocation. Exact rank-to-node mapping, raw runs and audit are preserved alongside the results.
"""
(RESULTS/'findings.md').write_text(findings,encoding='utf-8')

# Each slide has an explicit takeaway and a separate speaker note. Image paths are
# relative to slides/final-3d; source reports remain untouched.
slides=[
 ('From 2D to 3D','Implicit heat · domain shape · MPI decomposition',
  ['Jacobi vs. conjugate gradient on a rectangular 3D grid','When does measured MPI time exceed local computation?'],None,
  'We extend the earlier 2D project into a rectangular volume and ask how domain shape and rank decomposition influence solve time and the MPI crossover. Our conclusions are tied to the measured cluster and workload.'),
 ('The research question','Same number of unknowns; different shapes',
  ['Three boxes: cube, long box, thin box—2,097,152 interior points each','Test slices, pencils and 3D blocks at matching rank counts','Compare solver time, halo/reduction time and communication crossover'],None,
  'Equal unknown count makes workloads comparable in size, not identical in physical shape or spectrum. With common spacing, domain lengths and normalized initial fields change.'),
 ('From plate to volume','Backward Euler produces Ax = b at each physical step',
  ['A is the matrix-free 3D seven-point operator; six face neighbors','Equal spacing: diagonal 1 + 6r, each neighbor −r','Jacobi and CG use the same system and true residual tolerance'],None,
  'The 2D stencil had four neighbors; the 3D grid adds two more. Both iterative solvers start from the previous temperature field. We do not form a dense matrix.'),
 ('Three MPI decompositions','At fixed P, choose where to cut the volume',
  ['Slabs: one split axis; pencils: two; blocks: three','Fewer boundary values can mean more neighbors and messages'], 'decomposition_schematic',
  'The diagrams are conceptual 8-rank process grids, not node placement. In 3D we exchange six possible faces. At P=64 the tested layouts are 64×1×1, 8×8×1 and 4×4×4.'),
 ('Experiment and correctness','Five trials per configuration; 540 validated records',
  ['Core: 3 shapes × 3 layouts × 4 rank counts × 2 solvers, plus P=1','P=1 one node; P≥8 two exclusive AMD EPYC 7713 nodes','Independent stencil, serial, analytic, halo and true-residual tests passed'],None,
  'The core contains 390 runs, the supplemental matched 2D/3D and weak-scaling study 150. Each trial has five physical steps after reset warm-up. Cross-node serial-reference tests covered all three layouts.'),
 ('CG time to solution','Lower median time in all 39 matched core groups',
  [f'Cube, P=64, block: Jacobi {f(cubej)*1000:.1f} ms vs CG {f(cubec)*1000:.1f} ms',
   'Same tolerance; CG uses fewer updates but global reductions each iteration'], 'iterations',
  'Across five steps the cube uses 850 Jacobi updates versus 99 CG updates. The ratio of medians at P64 is about 3.04. Time per update is not an isolated kernel metric. The iteration chart shows the block layout, although updates matched across the measured layouts.'),
 ('Shape changes the best layout','At P=64, no one layout wins every case',
  [f'Cube Jacobi: slab/block = {ratio_j:.2f}×','Thin box: pencil faster than tested block for both solvers'], 'layout_comparison',
  f'At P64 cube Jacobi medians are {f(cubejs)*1000:.1f} versus {f(cubej)*1000:.1f} milliseconds; cube CG slab/block ratio is {ratio_c:.2f}. Thin block/pencil ratios are {thin_j:.2f} for Jacobi and {thin_c:.2f} for CG. Long-box CG has the lowest median with slabs. Error bars are min/max, not confidence intervals.'),
 ('Where does MPI time dominate?','Operational threshold: MPI / (local + MPI) > 50%',
  ['Cube: slabs cross at 8–16 ranks; pencils and blocks at 16–32','Thin and long boxes vary by solver and layout','* marks a trial range spanning 50%; intervals are sampled brackets'], 'crossover_brackets',
  'Halo plus reduction call time is compared with local computation on each step’s critical rank, summed over five steps. We calculate the fraction per trial and take its median. Some fractions are nonmonotonic, and MPI call time includes waiting. P1-to-P8 also changes topology.'),
 ('Why does layout matter?','Surface volume and message count pull in different directions',
  ['Cube/P64: slab 2.06M vs block 0.295M directed face cells per exchange','But slab has 126 vs block 288 non-null directed neighbor messages','Recorded node mapping and waiting also affect elapsed MPI time'], 'halo_geometry',
  'These are face-cell counts derived from the recorded rank metadata, not a measurement of network bytes or pure network time. For the tested P64 cube, the recorded cross-node subset is 32,768 directed face cells for each layout; intra-node traffic differs. Packing and latency also matter.'),
 ('Longer physical evolution','Separate 64³, 8-rank CG run · 100 steps',
  ['Physical time: 0 to 0.02; same color scale for all central slices','The center-slice peak decreases from about 0.497 to 0.070'],
  '../../results/final-3d/evolution3d-12912726.png',
  'These are measured central-z slices, not full-volume peaks. The run is a single diagnostic trajectory, not the five-trial scaling study. Per-step CG updates drop from 26 at step 1 to 10 at step 100.'),
 ('Weak scaling','Keep 64³ cells per rank while the global cube grows',
  [f'Jacobi: {f(wjs):.3f} s at P=1 → {f(wjl):.3f} s at P=64',
   f'CG: {f(wcs):.3f} s → {f(wcl):.3f} s; update counts also change'], 'weak_scaling',
  'Spacing and timestep stay fixed here, but the physical domain and normalized initial field change. P1 runs on one node and P8/P64 on two. Per-update time includes solve-level checks.'),
 ('Equal unknowns ≠ identical physics','2D/3D comparison is descriptive, not isolated causation',
  ['Compare 512² with 64³ and 1024² with 128×128×64','Fields, physical spacing, timestep, operators and layouts differ'], 'matched_2d_3d',
  f'For the larger equal-unknown pair at P64, CG is {f(m2c)*1000:.2f} ms in 2D and {f(m3c)*1000:.2f} ms in 3D. We cannot attribute this difference to dimension alone, since the models and implementation details differ.'),
 ('Limitations and next experiments','What these results can—and cannot—tell us',
  ['MPI calls include waiting; the timing is not pure network transfer','Two groups exceed 10% time CV; five trials share one allocation','No same-P one-vs-two-node control, axis rotations, overlap, or P>64'],None,
  'The thin CG pencil P8 and thin Jacobi pencil P32 groups have CV above ten percent. Several MPI fractions decrease at higher P, so do not infer a monotonic threshold. Asterisks mark ranges spanning 50 percent.'),
 ('Takeaways','Domain shape and decomposition interact',
  ['CG was faster in all matched core groups','The measured crossover depends on solver, domain and layout','A communication-dominated breakdown does not imply slower total runtime','Reproduce from raw records, source hashes and cluster logs'],None,
  'Close with the controlled scope: this workload, implementation and two-node allocation. Highlight the cube/slab versus block example and thin-grid pencil example. No one layout is universally best.'),
]


def image_path(name):
    return name if name.startswith('../../') else '../../figures/final-3d/'+name+'.png'


def inline_md(text):
    text=html.escape(text)
    text=re.sub(r'`([^`]+)`',r'<code>\1</code>',text)
    text=re.sub(r'\*\*(.+?)\*\*',r'<strong>\1</strong>',text)
    return text


def markdown_to_html(text):
    out=[];paragraph=[];table=[];code=[];in_code=False;ul=False
    def flushp():
        if paragraph:out.append('<p>'+inline_md(' '.join(paragraph))+'</p>');paragraph.clear()
    def flusht():
        if not table:return
        heads=[x.strip() for x in table[0].strip('|').split('|')]
        out.append('<table><thead><tr>'+''.join('<th>'+inline_md(x)+'</th>' for x in heads)+'</tr></thead><tbody>')
        for line in table[2:]:
            vals=[x.strip() for x in line.strip('|').split('|')]
            out.append('<tr>'+''.join('<td>'+inline_md(x)+'</td>' for x in vals)+'</tr>')
        out.append('</tbody></table>');table.clear()
    def closeul():
        nonlocal ul
        if ul:out.append('</ul>');ul=False
    for line in text.splitlines()+['']:
        if line.startswith('```'):
            flushp();flusht();closeul()
            if in_code:out.append('<pre>'+html.escape('\n'.join(code))+'</pre>');code=[]
            in_code=not in_code;continue
        if in_code:code.append(line);continue
        if line.startswith('|'):
            flushp();closeul();table.append(line);continue
        flusht()
        match=re.match(r'^!\[([^]]*)\]\(([^)]+)\)$',line)
        if match:
            flushp();closeul();out.append('<figure><img src="'+html.escape(match.group(2),quote=True)+'"><figcaption>'+html.escape(match.group(1))+'</figcaption></figure>');continue
        if line.startswith('#'):
            flushp();closeul();m=re.match(r'^(#+)\s+(.*)',line);level=min(len(m.group(1)),6)
            out.append(f'<h{level}>'+inline_md(m.group(2))+f'</h{level}>');continue
        if line.startswith('- '):
            flushp()
            if not ul:out.append('<ul>');ul=True
            out.append('<li>'+inline_md(line[2:])+'</li>');continue
        closeul()
        if not line.strip():flushp()
        else:paragraph.append(line.strip())
    return '\n'.join(out)


report_html='''<!doctype html><html lang="en"><head><meta charset="utf-8"><title>3D implicit heat diffusion report</title>
<style>@page{size:A4;margin:17mm}body{font:11pt/1.48 Georgia,serif;color:#202933;max-width:900px;margin:auto;padding:2em}
h1,h2,h3{font-family:Arial,sans-serif;line-height:1.15;color:#213d4b}h1{font-size:24pt}h2{font-size:16pt;margin-top:1.4em}
table{border-collapse:collapse;width:100%;font:9pt Arial,sans-serif;margin:1em 0}th,td{padding:5px 6px;border-bottom:1px solid #ccd5d8;text-align:left}
thead{display:table-header-group;background:#edf3f3}figure{margin:1.2em 0;break-inside:avoid}figure img{width:100%;height:auto}
figcaption{font:9pt Arial;color:#4b5a5d;margin-top:.4em}pre{white-space:pre-wrap;font-size:8.5pt;background:#eff3f3;padding:.7em}
code{font:9pt Consolas,monospace;overflow-wrap:anywhere}p,li{orphans:3;widows:3}@media print{body{padding:0;max-width:none}}
</style></head><body>'''+markdown_to_html(report)+'''</body></html>'''
(REPORT/'final_report.html').write_text(report_html,encoding='utf-8')

sections=[]
times=['0:20','0:35','0:45','0:50','0:40','0:40','0:55','1:05','0:45','0:45','0:40','0:35','0:45','0:30']
notes=['# 3D final presentation — speaker notes','','Suggested pacing: approximately 10 minutes (9:50 of planned speaking time). Allow extra time for questions; shorten supplemental slides if needed.','']
for index,(title,subtitle,bullets,image,note) in enumerate(slides,1):
    notes += [f'## {index}. {title} — {times[index-1]}','',note,'']
    img='<div class="visual"><img src="'+html.escape(image_path(image),quote=True)+'"></div>' if image else ''
    items=''.join('<li>'+html.escape(b)+'</li>' for b in bullets)
    sections.append(f'<section class="slide"><header><span>CS 598 · FINAL PROJECT</span><span>{index:02d} / {len(slides):02d}</span></header>'
                    f'<h1>{html.escape(title)}</h1><p class="subtitle">{html.escape(subtitle)}</p>'
                    f'<main class="{"has-image" if image else "text-only"}">{img}<ul>{items}</ul></main>'
                    f'<footer>Measured study · MPI call time includes waiting · n=5 per configuration</footer></section>')
(SLIDES/'speaker_notes.md').write_text('\n'.join(notes),encoding='utf-8')
slide_html='''<!doctype html><html lang="en"><head><meta charset="utf-8"><title>3D implicit heat final presentation</title>
<meta name="viewport" content="width=device-width,initial-scale=1"><style>
@page{size:13.333in 7.5in;margin:0}*{box-sizing:border-box}body{margin:0;background:#1b262b;font-family:Arial,sans-serif}
.slide{width:100vw;height:100vh;position:relative;padding:3.1vh 5vw;background:#f7f4ed;color:#18323b;display:none;overflow:hidden}
.slide.active{display:block}header,footer{display:flex;justify-content:space-between;color:#536d73;font-size:1.5vh;letter-spacing:.08em}
h1{font-size:4.9vh;line-height:1.05;margin:2vh 0 .5vh}.subtitle{font-size:2.3vh;color:#9f532f;margin:0 0 1vh}
main.has-image{height:70vh;display:grid;grid-template-rows:minmax(0,1fr) auto;gap:1vh}
.visual{min-height:0;text-align:center}.visual img{max-width:100%;max-height:100%;object-fit:contain}
ul{margin:1.5vh 0;padding-left:1.4em;font-size:2.3vh;line-height:1.35}li{margin:.6vh 0}
main.text-only ul{font-size:3.5vh;line-height:1.35;margin-top:7vh;max-width:86%}main.text-only li{margin:2.6vh 0}
footer{position:absolute;bottom:2vh;left:5vw;right:5vw;letter-spacing:0}
@media print{html,body{width:13.333in;height:auto;background:white}.slide,.slide.active{display:block;width:13.333in;height:7.5in;page-break-after:always;break-after:page;padding:.23in .66in}
.slide:last-child{page-break-after:auto;break-after:auto}header,footer{font-size:8pt}h1{font-size:27pt;margin:.15in 0 .04in}.subtitle{font-size:12pt;margin:0}
main.has-image{height:5.2in;gap:.05in}ul{font-size:11pt;line-height:1.3;margin:.07in 0}li{margin:.025in 0}
main.text-only ul{font-size:20pt;line-height:1.35;margin-top:.55in}main.text-only li{margin:.18in 0}
footer{bottom:.13in;left:.66in;right:.66in}}
</style></head><body>'''+''.join(sections)+'''
<script>const slides=[...document.querySelectorAll('.slide')];let current=0;
function show(i){current=Math.max(0,Math.min(slides.length-1,i));slides.forEach((s,n)=>s.classList.toggle('active',n===current));location.hash='slide-'+(current+1)}
document.addEventListener('keydown',e=>{if(['ArrowRight','PageDown',' '].includes(e.key)){e.preventDefault();show(current+1)}
if(['ArrowLeft','PageUp'].includes(e.key)){e.preventDefault();show(current-1)}
if(e.key==='Home')show(0);if(e.key==='End')show(slides.length-1);if(e.key.toLowerCase()==='f')document.documentElement.requestFullscreen?.()});
show(Math.max(0,Math.min(slides.length-1,(parseInt(location.hash.replace('#slide-',''))||1)-1)));
</script></body></html>'''
(SLIDES/'presentation.html').write_text(slide_html,encoding='utf-8')

qa="""# Final-project Q&A guide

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
"""
(SLIDES/'qa.md').write_text(qa,encoding='utf-8')

if args.pdf:
    browsers=[args.browser,Path(r'C:\Program Files\Google\Chrome\Application\chrome.exe'),
              Path(r'C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe')]
    browser=next((p for p in browsers if p and p.is_file()),None)
    if browser is None:raise SystemExit('No browser found; pass --browser or print the HTML files manually')
    import tempfile
    for source,dest in ((REPORT/'final_report.html',REPORT/'final_report.pdf'),(SLIDES/'presentation.html',SLIDES/'presentation.pdf')):
        with tempfile.TemporaryDirectory(prefix='heat3d-browser-') as profile:
            cmd=[str(browser),'--headless','--disable-gpu','--no-sandbox','--allow-file-access-from-files',
                 '--no-pdf-header-footer','--user-data-dir='+profile,'--print-to-pdf='+str(dest),source.as_uri()]
            proc=subprocess.run(cmd,capture_output=True,text=True,timeout=120)
            if proc.returncode or not dest.is_file():raise SystemExit('Browser PDF rendering failed: '+proc.stderr[-3000:])
        print('Rendered',dest)
print('Generated Markdown/HTML report, interactive presentation, speaker notes and Q&A')

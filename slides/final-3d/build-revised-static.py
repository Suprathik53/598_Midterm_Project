"""Create a revised, printable copy of the partner's slide deck.

Run from the repository root, then print the generated HTML to PDF with Chrome.
The original HTML and PDFs are not modified.
"""
from pathlib import Path
import base64
import csv
import io
import json

from bs4 import BeautifulSoup
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
SLIDES = Path(__file__).resolve().parent
soup = BeautifulSoup((SLIDES / "interactive.html").read_text(encoding="utf-8"), "html.parser")

titles = {
    1: "3D Heat Diffusion", 2: "Unsteady Heat", 3: "Domain Decomposition",
    4: "Iterative Solvers", 5: "Experiment Design", 7: "Strong Scaling",
    8: "Layout Comparison", 9: "MPI Share", 11: "Heat Evolution",
    13: "Steady vs Unsteady", 14: "Key Results",
}
for n, title in titles.items():
    slide = soup.select_one(f"#slide-{n}")
    heading = slide.select_one("h1" if n == 1 else "h2")
    heading.clear()
    heading.append(title)

def fragment(html):
    return BeautifulSoup(html, "html.parser")

slide2 = soup.select_one("#slide-2")
slide2.select_one(".subtitle").string = "Unsteady diffusion: temperatures evolve in a box with zero-temperature faces."
copy = slide2.select_one(".copy")
copy.clear()
copy.append(fragment("""
<div class="equation">∂T/∂t = α∇²T</div>
<div class="equation">A x = b, &nbsp; A = I − αΔt L<sub>h</sub></div>
<p><strong>Backward Euler:</strong> b = T<sup>n</sup>; x = T<sup>n+1</sup></p>
<p><strong>Seven-point matrix stencil:</strong><br>
center: 1 + 6r &nbsp; | &nbsp; six neighbors: −r<br>
r = αΔt/h² &nbsp; (equal spacing)</p>
<p>Matrix-free: apply the stencil without storing A.</p>
"""))

slide4 = soup.select_one("#slide-4")
slide4.select_one(".subtitle").string = "Initial guess: previous field, x⁽⁰⁾ = b = Tⁿ. Both use the same relative tolerance."
slide4.select_one(".callout").clear()
slide4.select_one(".callout").append(fragment(
    "True relative residual: ‖b − Ax‖₂ / max(‖b‖₂, 10⁻³⁰) ≤ 10⁻⁸"
))

slide13 = soup.select_one("#slide-13")
content = slide13.select_one(".slide-content")
content.clear()
content.append(fragment("""
<h2 id="title-13">Steady vs Unsteady</h2>
<p class="subtitle">How this project relates to the HW5 steady-state problem</p>
<div class="two-up"><article>
<h3>Steady state</h3>
<p>Temperature no longer changes with time.</p>
<div class="equation">∂T/∂t = 0</div>
<p>Solve for one equilibrium field, subject to the problem's sources and boundaries.</p>
</article><article>
<h3>Unsteady: this project</h3>
<p>Temperature changes at each physical time step.</p>
<div class="equation">∂T/∂t = α∇²T</div>
<p>Solve (I − αΔtL<sub>h</sub>)T<sup>n+1</sup> = T<sup>n</sup> repeatedly.</p>
</article></div>
<div class="callout">Both use iterative spatial solves; unsteady heat also follows the evolution in time.</div>
"""))

# The default static chart is the cube, block-layout strong-scaling case.
rows = list(csv.DictReader((ROOT / "results/final-3d/core-analysis-12912831/summary.csv").open(encoding="utf-8")))
fig, ax = plt.subplots(figsize=(8.0, 4.25), layout="constrained")
fig.patch.set_facecolor("#fafaf9")
ax.set_facecolor("#fafaf9")
for solver, label, color in [("jacobi", "Jacobi", "#7c3aed"), ("cg", "CG", "#2563eb")]:
    data = sorted((r for r in rows if r["shape"] == "cube" and r["solver"] == solver
                   and (r["layout"] == "block" or r["P"] == "1")), key=lambda r: int(r["P"]))
    p = [int(r["P"]) for r in data]
    median = [1000 * float(r["median_s"]) for r in data]
    lower = [m - 1000 * float(r["min_s"]) for m, r in zip(median, data)]
    upper = [1000 * float(r["max_s"]) - m for m, r in zip(median, data)]
    ax.errorbar(p, median, yerr=[lower, upper], marker="o", linewidth=2,
                capsize=3, color=color, label=label)
    ax.plot(p, [median[0] / n for n in p], linestyle="--", linewidth=1.6,
            color=color, label=f"{label} ideal 1/P")
ax.set_xscale("log", base=2)
ax.set_yscale("log")
ax.set_xticks([1, 8, 16, 32, 64], ["1", "8", "16", "32", "64"])
ax.set_xlabel("MPI ranks")
ax.set_ylabel("Five-step solve time (ms)")
ax.grid(True, which="both", alpha=.18)
ax.legend(ncol=2, fontsize=9, frameon=False)
buf = io.BytesIO()
fig.savefig(buf, format="png", dpi=150, facecolor=fig.get_facecolor())
plt.close(fig)
chart = "data:image/png;base64," + base64.b64encode(buf.getvalue()).decode()

slide7 = soup.select_one("#slide-7")
slide7.select_one(".subtitle").string = "Cube · block layout · medians and five-trial ranges"
slide7.select_one(".copy").clear()
slide7.select_one(".copy").append(fragment("""
<h3>64 ranks</h3><p>Jacobi: 335 ms<br>CG: 110 ms</p>
<h3>Ideal reference</h3><p>T(1)/P for each solver.</p>
<p class="small">P = 1 uses one node; P ≥ 8 uses two nodes.</p>
"""))

slide8 = soup.select_one("#slide-8")
slide8.select_one(".subtitle").string = "Cube · Jacobi · 64 ranks · median five-step time (ms)"
slide8.select_one(".copy").clear()
slide8.select_one(".copy").append(fragment("""
<h3>Cube</h3><p>Block and pencil medians are close; trial ranges overlap.</p>
<h3>Thin box</h3><p>Pencil has the lowest median for both solvers.</p>
<h3>Long box</h3><p>Pencil leads for Jacobi; slab leads for CG.</p>
"""))

slide9 = soup.select_one("#slide-9")
slide9.select_one(".subtitle").string = "Cube · CG · median MPI share; whiskers show five-trial ranges"
slide9.select_one(".copy").select_one("p.small").decompose()

slide14 = soup.select_one("#slide-14")
slide14.select_one(".slide-content").clear()
slide14.select_one(".slide-content").append(fragment("""
<h2 id="title-14">Key Results</h2>
<p class="subtitle">Three observations from the core experiment</p>
<div class="recap">
<article><strong>39 / 39</strong><div><h3>CG was faster</h3><p>Lower median solve time in every matched comparison.</p></div></article>
<article><strong>2.90×</strong><div><h3>Layout mattered</h3><p>Cube Jacobi: slab time divided by block time at 64 ranks.</p></div></article>
<article><strong>8–16</strong><div><h3>MPI crossover</h3><p>First median crossing for cube slabs; pencil and block: 16–32 ranks.</p></div></article>
</div>
<p class="small" style="margin-top:28px">One two-node allocation; MPI time includes waiting. Layout and solver conclusions are specific to the tested cases.</p>
"""))

style = soup.new_tag("style")
style.string = """
.slide-footer { display:none !important; }
@media print {
  #slide-6, #slide-10, #slide-12 { display:none !important; }
  .filters { display:none !important; }
  #slide-7 .split { grid-template-columns: 1.65fr 1fr; }
  #slide-7 .chart-image { width:100%; height:385px; object-fit:contain; }
  #slide-9 .axis-label { font-size:16px; font-weight:600; margin:0 0 0 28px; }
}
"""
soup.head.append(style)

# Original scripts initialize their visualizations first. Then replace the one
# chart whose ideal-reference lines are new and add the explicit MPI axis label.
script = soup.new_tag("script")
script.string = f"""
document.querySelector('#strong').innerHTML = '<img class="chart-image" alt="Cube block strong scaling, median solve times and ideal 1 over P reference" src="' + {json.dumps(chart)} + '">';
const mpiLabel = document.createElement('p');
mpiLabel.className = 'axis-label';
mpiLabel.textContent = 'MPI share (%)';
document.querySelector('#mpi').prepend(mpiLabel);
"""
soup.body.append(script)
out = SLIDES / "presentation-revised.html"
out.write_text(str(soup), encoding="utf-8")
print(out)

# Six cycles under a small change in feeding rate

**Research draft for independent mathematical review · 16 December 2026**

[Read the eight-page note](six-cycles.pdf) · [Full model and proof source](report/six.tex) · [Run the checks](verify.py) · [Questions for reviewers](REVIEW.md)

How differently can two nearly identical feeding curves behave in a mathematical predator–prey model? In this example, the reference system approaches one equilibrium from every strictly positive start. With a change of less than **0.0099%** in the feeding rate at every positive prey density, the equilibrium remains locally attracting and **at least six nested limit cycles** appear. Three attract nearby trajectories, giving at least four attracting outcomes including the equilibrium.

![The relative change in feeding rate and the six nested periodic orbits. Green solid curves attract and orange dashed curves repel.](report/overview.png)

The curves remain strictly increasing with the same inflection, limiting rate and derivatives through order four at equilibrium. The small relative change applies to the rate. The largest relative changes in its first and second derivatives are about 1.31% and 97.04%. This mathematically constructed example uses a high-degree rational function. It has no fitted population data.

## Evidence

| Claim | Verification |
|---|---|
| The reference has no closed orbit and every positive trajectory tends to equilibrium | [Weighted divergence identity and exact global signs](results/shape.log) and the compactness argument on pages 3 and 6 |
| The changed model has at least six cycles of alternating stability | [C++ chart enclosures](chartcheck/README.md) with separate [Arb calculation](results/angular.log) at the same six nominal brackets |
| The three attracting prey swings exceed 10.30%, 13.33% and 16.35% of equilibrium at the nominal parameters | [Exact audit of the finer C++ enclosures](chartcheck/audit.py) |
| The comparison persists for a continuous increase of 0 through 0.01% in the predator growth constant | [Parameter calculation](band/README.md), [two resolutions](results/band-audit.log) and [symbolic identities](results/identities.log) |
| At the first feeding interpolation parameter admitting cycles, every such orbit has multiplier one | Page 6 of the note. The actual first parameter and bifurcation type remain unknown. |

The deterministic statement requires no stochastic assumptions. The headline counts are lower bounds. The result concerns a broader class of rational responses than the [quadratic-denominator question](https://lefttosolve.com/biology/p/leslie-holling-iii-limit-cycles). Page 8 explains the difference and compares the construction with prior work. No claim of historical priority or of solving that question is made.

## Reproduce from a clean extraction

Use a Python environment with the pinned packages and a C++17 compiler. The reference run used CPython 3.9.6, python-flint 0.6.0, SymPy 1.14.0, mpmath 1.3.0 and Apple clang 21 on macOS arm64. A recent supported Python with the corresponding wheels may be easier to install elsewhere. The numerical verification itself uses no network access.

~~~sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 -B verify.py
~~~

The script checks hashes and copies the necessary inputs into a temporary directory. It rebuilds the symbolic checks, both C++ programs at two resolutions each and the Arb solver. The audits compare fresh output and parse the exact hexadecimal endpoints. The final line should read `PASS nominal and parameter-band models`. Use `--nominal-only` for just the baseline and six cycles.

The C++ code requires nearest rounding, IEEE binary64, gradual underflow and neither fast math nor floating-point contraction. Set CXX to a compatible compiler executable if needed. By default any transcript difference fails the replay. If a platform produces formatting differences, `--portable` reports these while still requiring all mathematical checks on regenerated data. Investigate differences before relying on them. Successful reproduction does not constitute independent peer review or proof-assistant verification.

The figure is illustrative. From `report/`, run `python3 figure.py` with ReportLab 4.4.9, then `pdftoppm -scale-to 1500 -singlefile -png response.pdf overview`. The note can be typeset with `tectonic six.tex`. These publishing tools are optional and unused by the proof scripts.

## Research status

OpenAI Codex assisted with development, proof writing and internal checks under human direction. The two nominal solvers share the problem specification, coefficients and starting brackets. The parameter band uses the C++ method only. The most valuable next step is independent mathematical review. Reproduction attempts and corrections are welcome.

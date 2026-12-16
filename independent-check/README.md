# Six cycles in a Leslie model

## Independent implementation, internal review

The checks here support the deterministic conclusions of [the eight-page research draft](source/six-cycles.pdf), version [v1.0-review](https://github.com/brownjasonlee/leslie-six-cycles/releases/tag/v1.0-review). In this constructed example, the reference converges globally from positive starts. The modified system retains an attracting equilibrium surrounded by at least six cycles. Three attract and three repel. A third implementation followed the differential equations in time. The published calculations used angle as their independent variable.

On the most delicate test, the inner return minus the starting radius is about −1.337901548221 × 10⁻¹¹ at the left edge and +1.337914580549 × 10⁻¹¹ at the right. The signs survive the error enclosures. All twelve direct endpoint checks pass, and all 54 comparisons with previously reported bounds overlap.

| Cycle | Behavior | Nominal prey span, approximate percent of equilibrium | Multiplier for any fixed point in the growth band, rounded outward |
|---|---|---:|---:|
| B1 | Repelling | 1.264 | 1.0002 to 1.0028 |
| B2 | Attracting | 10.306 | 0.9763 to 0.9924 |
| B3 | Repelling | 10.971 | 1.0073 to 1.0166 |
| B4 | Attracting | 13.340 | 0.9792 to 0.9898 |
| B5 | Repelling | 15.243 | 1.0066 to 1.0132 |
| B6 | Attracting | 16.354 | 0.9782 to 0.9904 |

The [growth calculation](time/band.log) includes all constant increases of 0 through 0.01% in predator growth. The three attracting prey spans exceed 10% uniformly. The [shape calculation](shape/README.md) puts the maximum relative rate change at about 98.38 parts per million. The second derivative changes by as much as 97.04%. The [analytic audit](analytic/README.md) recovers the cubic return coefficient by a different derivation and checks the reference dynamics.

## Reproduce

Use a Python environment with the pinned dependencies. The reference system used CPython 3.9.6 on macOS arm64. The computations are offline after installation. The two-job replay runs at most two solver processes at once.

~~~sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 -B verify.py --jobs 2
~~~

The final line should be "PASS full replay". For just the analytic, shape and nominal orbit checks, use python3 -B verify.py --quick. The script compares output byte for byte. Inspect differences in printed intervals on any other platform. See the [method and error bounds](time/README.md), [nominal results](time/compare.log) and [sample controls](time/control.log).

## Provenance and limits

The four source files come from [commit 8dc3a88](https://github.com/brownjasonlee/leslie-six-cycles/tree/8dc3a884da89a181fec61464c961983d3b4557b9). They are the original PDF, the text of the equations, the finer C++ chart transcript and the Arb angular transcript. The text is included for reference and coefficient comparison. The [original repository](https://github.com/brownjasonlee/leslie-six-cycles) contains the typesetting dependencies.

The implementation is separate. It shares the published equations, brackets and the Arb arithmetic library with part of the previous work. We knew the proposed answers in advance. This was an AI-assisted internal check under human direction. Independent external review remains open. This package does not test the stochastic supplement, establish priority, settle the narrower quadratic-denominator problem, or draw conclusions about measured populations.

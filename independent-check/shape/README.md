# Independent check of the response curves

This checks page 2 of `../source/six.tex` using only its printed definition and 22 decimal coefficients, taken as exact. No prior verifier, witness point, or numerical output is needed. Run `python3 -B stationary.py` here with python-flint 0.6.0. Compare the result with [stationary.log](stationary.log).

| Ratio | Interior stationary points of the signed ratio | Global maximum of the absolute ratio in ppm |
| --- | ---: | ---: |
| Rate | 29 | [98.3794902465, 98.3794902466] |
| First derivative | 34 | [13053.7841942887, 13053.7841942888] |
| Second derivative | 44 | [970447.1804872517, 970447.1804872518] |

Each absolute maximum is unique. The log gives outward bounds on its location. All three reported inequalities hold.

## Method

Use the variable \(u=(x-1)/d\). The complex number \((u+i)^2/(1+u^2)\) has modulus one and real part \(z\), so the real part of its \(j\)-th power is \(C_j(z)\). A binomial expansion gives an exact rational response. The change of variable contributes the same constant to both derivatives in each ratio.

Write each signed ratio in ppm as \(N/D\) after cancellation. A Sturm count proves that \(D\) has no roots for \(u>-125/13\), and its sign at the left endpoint is positive. Both endpoint limits of the ratio are zero. Thus a nonzero global absolute maximum occurs at an interior zero of \(N'D-ND'\). The script removes boundary and repeated roots, counts all distinct interior roots by Sturm variations, then isolates them by rational bisection. Each interval has width at most \(2^{-96}\).

For a polynomial \(f(t)=\sum c_i t^i\) on \([a,b]\), the error from replacing its value by the midpoint value is at most
\[
  \tfrac{b-a}{2}\sum_{i\ge1} i |c_i|\max(|a|,|b|)^{i-1}.
\]
Apply this separately to the numerator and denominator. The largest lower bound beats every competing upper bound. All operations, including outward decimal rounding, are exact.

## Consequences

The perturbation vanishes to orders 4 at zero, 5 at one and 3 in the variable \(1/x\) at infinity. Thus the responses agree through four derivatives at one and saturate at \(585/514\). For \(0\le\lambda\le1\) the three ratio bounds below one preserve positivity of the response and slope and the sign of the reference second derivative wherever it is nonzero.

Specifically, \(T_0'=1170x/[257(1+2x^2)^2]\) and \(T_0''=1170(1-6x^2)/[257(1+2x^2)^3]\). At \(x=1/\sqrt6\) the perturbation has a fourth-order zero, so its second derivative has a double zero. The extended second-derivative ratio has a simple zero there. The common inflection stays simple. The positive equilibrium requires \(y=x\), and the increasing response meets the decreasing line \(1-px\) exactly once, at one.

This check covers shape and equilibrium uniqueness only. Stability and cycle claims require separate arguments.

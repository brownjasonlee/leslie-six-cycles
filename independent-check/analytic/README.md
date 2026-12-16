# Independent analytic audit of the six-cycle note

**Result.** The analytic conclusions on pages 2, 3, 6 and 7 follow, conditional on the stated numerical return and span enclosures where cycles are needed. The cubic term checks by direct angular integration without the flux identity. This is an internal AI-assisted check. It does not verify the numerical solver, the sharp response bounds or priority.

The only mathematical input was `../source/six.tex`, SHA-256 `636752659e799e04cb43aab3a6111a8ffdf314ca74c34c3aa48af9f9ab7e52bf`. Run `python3 -B check.py` from this folder with SymPy 1.14.0. The script uses rational arithmetic.

## Equilibrium independent of the sharp bounds

Put \(t=|u|, D=dt, L=770(1+13D+78D^2), H=1+(12D+6D^2)/5, W=(1+t^2)^{11}\). All 22 coefficients have modulus at most 35 and every Chebyshev term has modulus at most one. Also \(x\le1+D\) and \(|6x^2-1|/5\le H\). The script checks

\[
 pW>d^2t^4L((1+D)H)^4,\qquad
 W>\frac{257}{585}d^3t^5LH^4(1+D)^2(2(1+D)^2+1).
\]

For each difference polynomial \(Q\), both \(Q(1+v)\) and \((1+v)^{22} Q(1/(1+v))\) have positive coefficients. These cover \(t\ge1\) and \(0<t\le1\), with zero checked directly. Thus \(|\Delta|<p|x-1|\) off one and \(|\Delta|<T_0\) everywhere positive. The strictly increasing \(T_0\) obeys \(T_0(1)=1-p\), so \(1-px-T_\lambda(x)\) has the sign of \(1-x\). On the positive predator nullcline \(y=x\) this gives only \((1,1)\).

## Direct cubic calculation

In the note's \((U,V)\) coordinates take \((U,V)=r(c,t)\) with \(c=\cos\theta,t=\sin\theta\) here. At nominal growth write the degree-\(j\) velocity as \(r^j(f_j,g_j)\). The perturbation starts at degree five, uniformly in \(\lambda\). Directional differentiation gives \((f_1,g_1)=\omega(-t,c)\). Set \(H_j=cf_j+tg_j, K_j=cg_j-tf_j\). Then

\[
 \frac{dr}{d\theta}=a r^2 + b r^3 + O(r^4),\qquad
 a=H_2/\omega,\quad b=H_3/\omega-H_2 K_2/\omega^2.
\]

The angular speed stays bounded away from zero and the radius stays \(r_0+O(r_0^2)\) on a turn, uniformly. With \(A,B\) the integrals from zero of \(a,b\), matching powers gives \(r=r_0+A r_0^2+(A^2+B)r_0^3+O(r_0^4)\). Odd total degree gives \(A(2\pi)=0\). Exact circle moments give

\[
 B(2\pi)/\pi=-5717/3120+617437/673920=-9499/10368.
\]

This confirms the return coefficient independently. In the flux calculation the closing segment runs from the return to the start. Outward flux there is \(-M\dot V\,dU\), giving the printed sign. An \(O(r^2)\) radial error changes area by \(O(r^3)\) against a quadratic integrand. The uniform cubic decrease in small positive return radii and the one-turn radius estimate give stability and a common attracting neighborhood.

## Global behavior and the first parameter

Write \(\sigma=s(1+\eta), h=k\sigma=-1105/3084-1\). Direct differentiation for the reference and completion of the square give

\[
 M^{-1}\operatorname{div}(M\mathcal X_0)
 = T_0F'+F-hF/x-F^2/x+h-\sigma-(y-F)^2/x.
\]

The first five terms minus \(s\) reduce to the printed \(-(x-1)^2 A(x)\). A direct positivity certificate for its numerator is

\[
\begin{aligned}
P={}&x^4(31613056x^2-49714080x+20000000)\\
 &+ x^2(3413944x^2-6847230x+4000000)\\
 &+360000000(x^2-1/10)^2\\
 &+93743252x^2-106895295x+64298372.
\end{aligned}
\]

All three quadratics have negative discriminant and positive leading coefficient. The extra term is \(-s\eta\). A closed orbit and its interior are compactly inside the open quadrant, where the weight is smooth. Green's theorem excludes any reference cycle.

For finite-time existence use upper logistic bounds enlarged to cover the initial point, then bound \(\dot x/x\) below using bounded \(T_\lambda/x\). The finite-time positive lower bound on \(x\) gives one on \(y\). The same upper comparisons eventually give fixed \(Y>X>1/p\). Uniform \(T_\lambda/x=O(x)\) gives \(\dot x/x>1/2\) below a fixed \(\delta\), followed by \(\dot y/y\ge s/2\) below \(\delta/2\). These strict inward inequalities give a common compact trapping rectangle. A reference limit set either meets the attracting equilibrium and forces convergence or produces a forbidden cycle by Poincaré–Bendixson.

At nominal growth all cycles avoid the common open attracting neighborhood. Their points therefore lie in a compact equilibrium-free set. For converging parameters, extract a convergent subsequence of orbit points. At each fixed positive time continuous dependence keeps the limiting trajectory in the same set. Its limit set yields a cycle, proving closedness without any period bound. The reference excludes zero and the certified hyperbolic endpoint gives parameters below one by persistence. At the minimum any hyperbolic orbit would continue to smaller parameters. Since the transverse multiplier is the exponential of a real divergence integral, it must equal one there.

## Growth interval

The Jacobian has trace \(-s\eta\) and determinant \(64s\sigma\), giving a sink for \(\eta>0\). The transformed extra velocity is \(\eta s y(8U-V)/x\), which gives the printed term after division by radius. Thus global reference convergence extends throughout the interval. At the modified endpoint the two variational equations and midpoint mean-value enclosure follow by differentiation along the segment in initial radius and parameter. Uniform opposite endpoint signs and transverse derivatives strictly to one side of one in each disjoint bracket suffice for six nested hyperbolic cycles at every parameter, provided the stated positivity and span enclosures hold. Persistence alone supplies no quantitative interval of width \(10^{-4}\). This last numerical obligation is separate.

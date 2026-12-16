# Verifying one revolution in time

The purpose is to check the six-cycle comparison with different mathematics and software. Neither of the released orbit programs is run or imported. The section at positive U and its six starting brackets are deliberately those printed in the paper. This is a check of that particular construction.

## Time equations

Let $U=x-1$, $q=\sqrt{1+\eta}$, $V=(65(y-1)-U)/(8q)$ and $\tau=qt$. At $q=1$ this is ordinary physical time. The constant rescaling in the band case removes the leading change in frequency. Put $X=1+U$, $Y=1+(U+8qV)/65$, $W=8U-qV$ and $s_0=3/257$. Let $T$ be the modified rate from page 2. Define

$$
 A=X(1-62X/257)-(1+U/65)T(X),\qquad B=-8T(X)/65.
$$

The two velocities in scaled time are

$$
 f=A/q+BV,\qquad g=s_0YW/X-f/(8q).
$$

This follows by substitution into the original two equations. In particular the return section $V=0,\ U>0$ still uses $y=1+U/65$ at every parameter.

## Spatial expansion and its remainder

[flow.py](flow.py) constructs exact rational polynomials in $U$ using the homogeneous Chebyshev recurrence, then uses Arb balls at 192 bits. At every step, first translate the rational numerator and denominator to the real midpoint $m$ of the incoming $U$ and divide as series through degree 95. The code guards against a smaller series limit. The resulting polynomial supplies local coefficients even if the expansion point lies anywhere in the tube. A tail bound is essential here.

On the complex disk $|U-m|\le 1/16$ with $|m|\le 1/5$, we have $|U|<0.27$, $|X|<1.27$, $\operatorname{Re}(2X^2+1)>1$, $|w|<3$ for $w=U/d$ and $\operatorname{Re}(1+w^2)>1/2$ from the bound on the imaginary part. Thus $|z|<5$ and the Chebyshev recurrence gives $|C_j(z)|\le11^j$. The magnitude of the fourth-power base in the perturbation is below 3. The perturbation is bounded by

$$
 d^3\,3^4\cdot11\cdot3^5\cdot2^{11}\cdot22\cdot35\cdot11^{21}.
$$

In particular $10^{36}$ bounds both analytic functions $A,B$. Cauchy's estimate bounds their degree-$k$ coefficients by $10^{36}16^k$. At a displacement of modulus at most $1/128$, the omitted terms of the translated coefficient of order $j\le31$ are bounded in modulus by

$$
 2\cdot10^{36}16^j {96\choose j}8^{-(96-j)} .
$$

The majorant ratio after its first term is at most $97/(8(97-j))<1/2$. The code adds that error at every such translation. Each use checks the disk restrictions. All divisions use positive real denominators in the integration domain.

## Time Taylor steps and return

For each step form a rectangle $B$ about the center trajectory. The check that the incoming set plus $[0,h]\,(f,g)(B)$ is strictly inside $B$ proves inclusion by first exit. It also verifies positive populations and $Ug-Vf>0$ on the entire rectangle. Formal Picard iteration determines one new time coefficient per iteration. At the incoming center compute through order $n-1$. Recompute coefficient $n$ on the full step rectangle. Taylor's theorem with remainder then encloses the solution for every time in the step. Integrate the divergence in the same way.

When the tube can intersect the positive section, require strictly positive $g$ and certify which side the entire set occupies at both ends. If necessary shorten that step. The first positive return must follow a passage on the negative side. For the center, intersect the time interval repeatedly with $m_t-V(m_t)/g(B)$ using a verified interior time. This is the mean value theorem. Monotonicity in the tube makes the crossing unique. Strict angular increase excludes a return on the wrong revolution.

## Nearby initial radii and growth constants

The center solves the exact equations for the center of the $q$ interval. Write $J$ for the state Jacobian of $(f,g)$. On each tube use $L$ bounding the largest eigenvalue of $(J+J^T)/2$ and $K$ bounding the Euclidean norm of the parameter derivative of the velocity. If the current Euclidean distance is bounded by $e$, then throughout a step of length $h$ it is bounded by

$$
 e_*=(e+hK\,\operatorname{rad}(q))\exp(h\max(0,L)).
$$

Indeed the distance derivative is at most $Le+K\operatorname{rad}(q)$ at positive distance, with the same upper right derivative bound at zero. The tube is convex. Carry the upper bound forward. For divergence $D=\operatorname{tr}J$ the integrated error in a step is at most

$$
 h\left(\sup\|\nabla D\|e_*+\sup|D_q|\operatorname{rad}(q)\right).
$$

At the final step the separation of hitting times is at most $e_*/\inf_B g$. Add this time bound times $\sup_B |D|$ to the integral error and times $\sup_B |f|$ to the radius error. Periods in the logs are in original time.

For a planar flow, taking determinants of the section variation and flow direction gives

$$
 R'(r)=\frac{g(r,0)}{g(R(r),0)}\exp\!\left(\int D\,d\tau\right).
$$

The determinant of the fundamental matrix obeys the scalar divergence equation. The moving-time correction is parallel to the velocity and drops out of the determinant. At a fixed point the velocity ratio equals one.

## Checks and interpretation

* [compare.py](compare.py) tests the entire nominal bracket twice, using orders 16 and 18 with time steps 1/4 and 1/8. It bounds the endpoint signs by the mean value theorem from the center and the whole-bracket derivative. It also integrates each of the 12 endpoints directly at order 18 with step 3/16. For an upper span bound, monotone steps use endpoint hulls. Steps allowing a zero horizontal velocity use 128 interval slices. Lower bounds use attained values before the return. The [transcript](compare.log) reports the span as a percentage of equilibrium.
* Only after the six computations does the script read the earlier logs. It compares the second run's center, derivative and span and the direct endpoint values with 30 chart and 24 angular intervals. The chart endpoints are parsed as exact hexadecimal dyadics. The angular comparison uses the printed balls. Overlap is a consistency test. The new sign tests do not depend on it.
* [band.py](band.py) independently checks the larger half-width 0.00045 at order 14 with step 1/4. It covers every growth change from 0 through 0.01%. At the 12 ends, it partitions the parameter interval further if necessary. Across each bracket it partitions the initial radius and encloses the divergence integral throughout the parameter interval. Every possible fixed point in a given bracket has the same strict sign of the integral. Opposite endpoint displacements imply existence by continuity. Each zero is simple with the same crossing orientation, so there is only one in that bracket. This says nothing about gaps between brackets. For the three attracting cycles the [band transcript](band.log) bounds spans from below using attained values in units of equilibrium.
* [control.py](control.py) returns to the $x,y$ equations and evaluates the ordinary Chebyshev recurrence at 480 bits. It checks time expansion coefficients and ambient derivatives at six sample states. These samples are regression tests. The all-parameter argument comes from the interval bounds.

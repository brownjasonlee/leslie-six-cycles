# Six periodic orbits of the constructed Leslie Model B

Run `python3 -B replay.py` here with Python 3.9 or later and clang++ supporting strict C++17 binary64. This checks the input and code hashes, compiles [six.cpp](six.cpp) in a temporary directory and compares both calculations and the [exact rational audit](audit.py) byte for byte with the logs. Keep nearest rounding, gradual underflow and no contraction, excess precision or fast math. Hexadecimal endpoints are exact. Inspect compiler and platform differences before accepting any changed output.

This solver checks six fixed brackets. It shares the model and centers with the Arb method, using a separate chart, arithmetic and derivative proof. The [512-step](primary.log) and [1024-step](refined.log) runs both prove strict endpoint and multiplier inequalities. The table rounds the latter bounds outwards. Signs refer to return minus initial radius at the left and right endpoints, respectively.

| Orbit | Center | Signs | Return derivative | Prey span as % of equilibrium |
|---|---:|---|---|---|
| B1 | 0.0063436122771 | − + | [1.0013374, 1.0013384] | [1.26370, 1.26374] |
| B2 | 0.0529999966939 | + − | [0.9843876, 0.9843893] | [10.30619, 10.30652] |
| B3 | 0.0564835960069 | − + | [1.0121486, 1.0121503] | [10.97091, 10.97128] |
| B4 | 0.0689999994638 | + − | [0.9843878, 0.9843892] | [13.33945, 13.33994] |
| B5 | 0.0790714730752 | − + | [1.0100642, 1.0100659] | [15.24266, 15.24332] |
| B6 | 0.0850000015258 | + − | [0.9843877, 0.9843893] | [16.35361, 16.35436] |

## Exact model and proof

Take U=x−1, V=(65(y−1)−U)/8, d=13/125 and u=U/d. P is the Chebyshev sum of the 22 exact decimal coefficients in [model8_16.json](model8_16.json), starting at degree zero. The B values in [roots.json](roots.json) specify the centers. Each physical section interval at V=0 has half-width 10⁻⁸ in U.

    Δ = d³ [x(6x²−1)/5]⁴ (1−13U+78U²) u⁵ P((u²−1)/(u²+1)) / (1+u²)¹¹
    T = 585 x² / [257(2x²+1)] + Δ
    ẋ = x(1−62x/257) − yT,     ẏ = (3/257)y(1−y/x)

On each quadrant rotate (c,s)=((1−t²)/(1+t²),2t/(1+t²)) by the quadrant angle, with 0 ≤ t ≤ 1. Write (U,V)=r(c,s), ω=24/257, A=U̇+ωV, B=V̇−ωU. Then

    dr/dt = 2r(cA+sB) / [(1+t²)(rω+cB−sA)].

All elementary floating-point operations on interval endpoints are enclosed by outward rounding. On each dyadic step a strict enclosure test bounds r and the derivative of its local flow with respect to the incoming radius. The code requires positive populations, radius and angular speed throughout this tube. The Taylor polynomial uses orders zero through ten at the incoming section and the order-eleven coefficient on the full tube for the remainder. Dual arithmetic propagates the variational equation. The mean value theorem encloses a subinterval from its center and the accumulated derivative. The two closed halves cover the bracket. Bounding the radial slope over each full step encloses x over 256 time slices for the extrema.

Endpoint signs force a fixed point. The derivative stays strictly to one side of 1 on each bracket, proving uniqueness there and hyperbolicity. Positive angular speed and one full turn ensure distinct closed orbits. B2, B4 and B6 attract. The other three repel. This proves a lower bound on cycle count. The argument makes no global exclusion, noise or empirical claim. The rational perturbation lies outside the original quadratic-denominator question.

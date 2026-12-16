# Uniform increase in predator growth

This verification concerns the two endpoint feeding curves on page 7. The single constant η lies in [0, 0.0001] and multiplies the predator growth constant by 1+η. The program propagates that entire interval. Both the density and its parameter derivative are enclosed, with η held constant across all steps.

[64 steps per quadrant](../results/band.log) · [128 steps per quadrant](../results/band-fine.log) · [Agreement checks](../results/band-audit.log)

The [symbolic identities](identities.py) verify the divergence with the adjusted weight, the linearization and the rotated velocity residuals divided by r. The extra term in the second residual is η times 3y(8 cos θ − sin θ)/(257x). Both residuals are divided by r before forming the quotient. This simplifies interval dependence. The domain checks require positive r, x, y and angular speed.

Each initial bracket has radius 0.00045 and is covered by 18 pieces, or 54 for B1. The code propagates the midpoint at the central parameter. For every step it also encloses the radial derivative on the whole piece and the total derivative with respect to η, using the same chart variable for every trajectory. The latter derivative starts at zero on the initial section and is carried through each step. The initial-radius sensitivity of an individual step starts at one and is composed by multiplication. The mean value theorem along the segment in initial-radius and parameter space bounds the deviation from the midpoint at every step. Both boundary displacements are propagated directly, each over the full parameter band.

The [audit](audit.py) reads the exact binary64 interval endpoints and checks the two computations for compatibility, signs, stability and the three 10% span inequalities. The finer C++ run alone gives lower bounds 10.22%, 13.25% and 16.26% for the attracting spans over the whole band. The independent Arb implementation tests η = 0 only.

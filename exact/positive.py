"""Exact Bernstein positivity test from the reviewed package."""
from math import comb, factorial
from fractions import Fraction
def bernstein(poly, d, negative):
    """Signed half-axis in u, mapped to [0,1], scaled by degree factorial."""
    n = len(poly)-1
    facts = [factorial(i) for i in range(n+1)]
    if not negative:
        # u=t/(1-t), clear (1-t)^n
        return [a*facts[i]*facts[n-i] for i, a in enumerate(poly)]
    # u=-q*t/(p+q-q*t), clear (p+q-q*t)^n
    p, q = d.numerator, d.denominator
    out = [0]*(n+1)
    for i, a in enumerate(poly):
        factor = a*(-q)**i
        for j in range(i, n+1):
            out[j] += factor * comb(n-i, j-i) * p**(j-i)
    return [v*(p+q)**(n-j)*facts[j]*facts[n-j] for j, v in enumerate(out)]


def certify(poly, d, negative):
    """Scale by positive powers of two instead of dividing during subdivision."""
    stack = [(bernstein(poly, d, negative), 0, 0)]
    leaves = depth = 0
    while stack:
        a, k, level = stack.pop()
        depth = max(depth, level)
        if min(a) > 0:
            leaves += 1
            continue
        for i, z in enumerate((a[0], a[-1])):
            if z <= 0:
                t = Fraction(k+i, 2**level)
                if negative:
                    u = -t / (d+1-t)
                elif t < 1:
                    u = t / (1-t)
                else:
                    raise ArithmeticError("nonpositive compactified endpoint")
                raise ArithmeticError(f"nonpositive test polynomial at x={1+d*u} (u={u})")
        if level >= 100:
            raise ArithmeticError("unresolved positivity at subdivision limit")
        left, right = [], []
        while a:
            left.append(a[0] << (len(a)-1))
            right.append(a[-1] << (len(a)-1))
            a = [x+y for x, y in zip(a, a[1:])]
        stack.append((right[::-1], 2*k+1, level+1))
        stack.append((left, 2*k, level+1))
    return leaves, depth

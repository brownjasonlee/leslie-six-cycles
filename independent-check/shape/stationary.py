"""Exact stationary-point audit of page 2. Run with Python 3 and python-flint."""
from math import comb, gcd
from fractions import Fraction

from flint import fmpq as Q, fmpq_poly as P


if not __debug__:
    raise RuntimeError("Assertions must be enabled")

# Transcribed from the statement. The independent variable for all algebra is u.
C = """
-35  35  -35  35  21.2959434
30.6341955  35  -35  33.9252067  -33.7845638
35  -35  35  -25.1822162  6.589936
-35  18.0162673  13.6404752  35  9.7567048
5.4043348  -5.0997111
"""
coeff = [Q(v.numerator, v.denominator) for v in map(Fraction, C.split())]
assert len(coeff) == 22
d = Q(13, 125)
u = P([0, 1])
U = d * u
x = 1 + U
left = -1/d
w = 1 + u**2
h = 6*x**2 - 1
r = 1 + 2*x**2


def reduce_pair(n, den):
    g = n.gcd(den)
    return n / g, den / g


def deriv(pair):
    # Return d/du. Factors d^j from changing variables cancel in a ratio.
    n, den = pair
    return reduce_pair(n.derivative()*den - n*den.derivative(), den**2)


def same(pair, n, den):
    assert pair[0]*den == n*pair[1]


def order(n, factor):
    assert n
    k = 0
    while not (n % factor):
        n = n / factor
        k += 1
    return k


# C_j(z) = Re[(u + i)^(2j)] / (1 + u^2)^j, since (u+i)^2/w is
# a point on the unit circle with real part z. Use the binomial formula.
series = P()
for j, cj in enumerate(coeff):
    re = sum((-1)**k * comb(2*j, 2*k) * u**(2*j-2*k) for k in range(j+1))
    series += cj * re * w**(21-j)
delta = reduce_pair(d**3 * (x*h)**4 * (1 - 13*U + 78*U**2) * u**5 * series,
                    5**4 * w**32)
base = (585*x**2, 257*r)

n, den = delta
assert den == 5**4 * w**32
orders = (order(n, x), order(n, u), order(n, h), den.degree() - n.degree())
assert orders == (4, 5, 4, 3)
assert base[0](0)/base[1](0) == 1 - Q(62, 257)
same(deriv(base), 1170*d*x, 257*r**2)
same(deriv(deriv(base)), -1170*d**2*h, 257*r**3)
print("Delta orders at x=0, x=1, 6x^2=1, infinity:", orders)
print("T0(1)=1-p and the two reference derivative identities verified")


def primitive(f):
    """Clear denominators and remove content by a strictly positive factor."""
    a = f.numer()
    return P(a) / gcd(*(int(v) for v in a.coeffs()))


def sturm(f):
    """Signed Euclidean remainder chain of a squarefree polynomial."""
    f = primitive(f / f.gcd(f.derivative()))
    if f.degree() == 0:
        return [f.numer()]
    seq = [f, primitive(f.derivative())]
    while seq[-1].degree():
        seq.append(primitive(-(seq[-2] % seq[-1])))
    return [p.numer() for p in seq]


def variations(seq, t):
    # None means +infinity. Root counts below use nonroot endpoints.
    vals = [p[p.degree()] if t is None else p(t) for p in seq]
    assert vals[0]
    signs = [v > 0 for v in vals if v]
    return sum(a != b for a, b in zip(signs, signs[1:]))


def stationary_intervals(n, den):
    f = n.derivative()*den - n*den.derivative()
    while f(left) == 0:
        f = f / x
    seq = sturm(f)
    g = seq[0]
    vl = variations(seq, left)
    vr = variations(seq, None)
    limit = Q(1)
    while g(limit) == 0 or variations(seq, limit) != vr:
        limit *= 2

    def split(a, b, va, vb):
        if va == vb:
            return []
        if va - vb == 1:
            fa, fb = g(a), g(b)
            assert fa * fb < 0
            while b - a > Q(1, 2**96):
                m = (a+b)/2
                v = g(m)
                if not v:
                    return [(m, m)]
                if (fa > 0) == (v > 0):
                    a = m
                else:
                    b = m
            return [(a, b)]
        m = (a+b)/2
        while g(m) == 0:
            m = (a+m)/2
        vm = variations(seq, m)
        assert va >= vm >= vb
        return split(a, m, va, vm) + split(m, b, vm, vb)

    roots = split(left, limit, vl, vr)
    assert len(roots) == vl-vr
    print("  critical polynomial squarefree degree", g.degree(),
          "Sturm variations at x=0,+infinity", (vl, vr),
          "distinct interior critical points", len(roots))
    return roots


def envelope(f, a, b):
    # For each point t in [a,b], |f(t)-f(m)| <= (b-a)/2 * sum_i i |c_i| R^(i-1).
    m = (a+b)/2
    R = max(abs(a), abs(b))
    bound = P([abs(c) for c in f.derivative().coeffs()])(R) * (b-a)/2
    return f(m)-bound, f(m)+bound


def absolute_bounds(n, den, a, b):
    l, h = envelope(n, a, b)
    L, H = envelope(den, a, b)
    assert L > 0
    return max(Q(0), l, -h) / H, max(-l, h) / L


def decimal_interval(a, b, k):
    # Outward decimal enclosure for positive endpoints, without floats.
    scale = 10**k
    def fmt(n):
        whole, part = divmod(int(n), scale)
        return f"{whole}.{part:0{k}d}"
    return "[" + fmt((scale*a).floor()) + ", " + fmt((scale*b).ceil()) + "]"


for j, (low, high) in enumerate([(98, 99), (13053, 13054), (970447, 970448)]):
    # Work in parts per million throughout.
    n, den = reduce_pair(10**6 * delta[0]*base[1], delta[1]*base[0])
    if den(left) < 0:
        n, den = -n, -den
    print(f"E{j} (ppm) reduced degrees", (n.degree(), den.degree()))
    seq = sturm(den)
    assert den(left) > 0 and variations(seq, left) == variations(seq, None)
    assert n(left) == 0 and n.degree() < den.degree()
    print("  denominator positive throughout, both endpoint limits zero")
    if j == 2:
        assert order(delta[0], h) == 2 and order(n, h) == 1
        print("  extended ratio has a simple zero at the inflection")
    roots = stationary_intervals(n, den)
    bracket = [absolute_bounds(n, den, *i) for i in roots]
    winner = max(range(len(roots)), key=lambda i: bracket[i][0])
    lo, hi = bracket[winner]
    other = max(v[1] for i, v in enumerate(bracket) if i != winner)
    assert 0 < lo and other < lo
    assert low < lo <= hi < high
    a, b = roots[winner]
    print("  unique maximizer x in", decimal_interval(x(a), x(b), 15))
    print("  supremum (ppm) in", decimal_interval(lo, hi, 10))
    print("  other stationary values, absolute (ppm) less than", int(other.floor())+1)
    print(f"  PASS: {low} < 10^6 E{j} < {high}")
    if j < 2:
        base, delta = deriv(base), deriv(delta)

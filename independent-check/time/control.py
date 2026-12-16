"""Sampled regression checks from the original x,y equations on page 2."""
from flint import arb as R, arb_series as S, ctx
import flow

ORDER = 16
CASES = [  # U, scaled V, eta
    (".0063436122771", "0", "0"),
    (".0850000015258", "0", "0"),
    ("-.0652", "-.017", ".0001"),
    ("0", ".04", ".000027"),
    (".0063436122771", "0", ".0001"),
    (".0850000015258", "0", ".0001"),
]
DECIMALS = """
    -35 35 -35 35 21.2959434
    30.6341955 35 -35 33.9252067 -33.7845638
    35 -35 35 -25.1822162 6.589936
    -35 18.0162673 13.6404752 35 9.7567048
    5.4043348 -5.0997111
""".split()


def solver_outputs(case):
    u, v, eta = map(R, case)
    q = (1 + eta).sqrt()
    m = u.mid()
    data = flow.local(m)
    rad = R(".0003")
    jets = []
    for x, y in [(u, v), (R(m, rad), R(v, rad))]:
        series = flow.jet(data, m, x, y, q, ORDER)
        jets.append([[p[j] for j in range(ORDER+1)] for p in series])
    return jets, flow.ambient(data, m, u, v, q)


def rate(x, c):
    # Direct Chebyshev evaluation at z, retaining the original denominators.
    d = R(13)/125
    u = x - 1
    w = u * (R(125)/13)
    z = (w*w - 1)/(w*w + 1)
    a, b = S([1]), z
    total = c[0] + c[1]*z
    for cj in c[2:]:
        a, b = b, 2*z*b - a
        total += cj*b
    delta = (d**3 * (x*(6*x*x-1)/5)**4 * (1-13*u+78*u*u)
             * w**5 * ((1+w*w)**11).inv() * total)
    return 585*x*x/(257*(2*x*x+1)) + delta


def direct_jets(u, v, eta, c):
    # Integrate x,y in scaled time, then transform the coefficients.
    q = (1+eta).sqrt()
    s = R(3)/257 * (1+eta)
    x0 = 1+u
    y0 = 1+(u+8*q*v)/65
    x, y = S([x0]), S([y0])
    for _ in range(ORDER):
        dx = x*(1-62*x/257) - y*rate(x, c)
        dy = s*y*(1-y/x)
        x, y = x0 + dx.integral()/q, y0 + dy.integral()/q
    # The constant of x - x0 is exactly zero.
    offset = S([0] + [x[j] for j in range(1, ORDER+1)])
    tp = rate(S([x0, 1]), c).derivative()(offset)
    divergence = 1-124*x/257-y*tp+s*(1-2*y/x)
    return x-1, (65*(y-1)-(x-1))/(8*q), divergence.integral()/q


def direct_ambient(u, v, eta, c):
    # Differentiate the original equations along each coordinate direction.
    derivs = []
    for j in range(3):
        U = S([u, int(j == 0)])
        V = S([v, int(j == 1)])
        q = S([(1+eta).sqrt(), int(j == 2)])
        x = 1+U
        y = 1+(U+8*q*V)/65
        f = (x*(1-62*x/257) - y*rate(x, c))/q
        dy = R(3)/257*q*y*(1-y/x)
        g = (65*dy-f)/(8*q)
        tp = rate(S([x[0], 1]), c).derivative()
        if j != 0:  # x is constant along V and q.
            tp = S([tp[0]])
        tr = (1-124*x/257-y*tp)/q + R(3)/257*q*(1-2*y/x)
        derivs.append((f[1], g[1], tr[1]))
    (fu, gu, tu), (fv, gv, tv), (fq, gq, tq) = derivs
    if not (fu+gv).overlaps(tr[0]):
        raise ArithmeticError(("trace", u, v, eta))
    mu = (fu+gv+((fu-gv)**2+(fv+gu)**2).sqrt())/2
    return (f[0], g[0], mu, (tu**2+tv**2).sqrt(), (fq**2+gq**2).sqrt(),
            abs(tq), abs(tr[0]))


def compare():
    results = [solver_outputs(case) for case in CASES]
    ctx.prec = 480
    c = list(map(R, DECIMALS))
    count = ambient_count = 0
    for case, (jets, bounds) in zip(CASES, results):
        u, v, eta = map(R, case)
        ctx.cap = ORDER+1
        reference = direct_jets(u, v, eta, c)
        # Test each point against both the point jet and its enclosing box jet.
        for label, sample in zip(("point", "box"), jets):
            for name, got, ref in zip(("U", "V", "integral"), sample, reference):
                for j in range(ORDER+1):
                    if not got[j].overlaps(ref[j]):
                        raise ArithmeticError((case, label, name, j, got[j], ref[j]))
                    count += 1
        ctx.cap = 3
        reference = direct_ambient(u, v, eta, c)
        for j, (got, ref) in enumerate(zip(bounds, reference)):
            ok = got.overlaps(ref)
            if j >= 2:  # The last five outputs are scalar upper bounds.
                ok = (ok or got > ref) and (got-ref).abs_upper() < R("1e-35")
            if not ok:
                raise ArithmeticError((case, "ambient", j, got, ref))
            ambient_count += 1
        print("PASS U=%s V=%s eta=%s" % case)
    if (count, ambient_count) != (612, 42):
        raise ArithmeticError(("coverage", count, ambient_count))
    print("PASS", count, "coefficient overlaps and", ambient_count, "ambient checks")


def main():
    settings = ctx.prec, ctx.cap
    try:
        compare()
    finally:
        ctx.prec, ctx.cap = settings


if __name__ == "__main__":
    main()

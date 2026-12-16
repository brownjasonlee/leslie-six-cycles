"""Guarded scalar polar return, using python-flint. See the accompanying research note."""
from fractions import Fraction
from flint import arb, arb_poly, arb_series, ctx

def require(test, message):
    if not test:
        raise ArithmeticError(message)

def check_order(order):
    # python-flint 0.6.0 can silently truncate any expression at the
    # *global* cap, even if a higher precision was requested explicitly.
    require(type(order) is int and order >= 3, 'invalid Taylor order')
    require(ctx.prec >= 64, 'insufficient working precision')
    require(ctx.cap >= order, 'series cap below Taylor order')

def turn_step(steps, order):
    check_order(order)
    require(type(steps) is int and steps > 0, 'invalid step count')
    h = 2*arb.pi()/steps
    require(h.is_finite() and h > 0, 'invalid turn step')
    return h

def stored(series, terms):
    # Out-of-range subscripts return zero. Requiring a stored coefficient
    # is conservative even when the true trailing terms vanish exactly.
    require(len(series) >= terms, 'missing series coefficient')
    return series

def rational(s):
    require(isinstance(s, str), 'rational inputs must be strings')
    t = Fraction(s)
    return arb(t.numerator)/t.denominator

def cheb(coeff):
    p, q = arb_poly([1]), arb_poly([0,1])
    value = arb_poly()
    for c in coeff:
        value += c*p
        p,q = q, arb_poly([0,2])*q-p
    return value

def local(poly, z):
    # Shift the whole polynomial to avoid evaluating Chebyshev recurrences on wide balls.
    a = z.mid()
    return a, poly(arb_poly([a,1])).coeffs()[::-1]

def slope(d, c, s, r, model, check=False, clock=False):
    # Polar radius in units d. Parameters are exact fractions.
    u,v = r*c,r*s
    U=d*u
    Y=(u+8*v)/65
    x=1+U
    y=1+d*Y
    den=1+u*u
    z=1-2/den
    a,coeff=model
    dz=z-a
    g=arb(0)
    for val in coeff:
        g=g*dz+val
    w=x*(6*x*x-1)/5
    e=u/den/den
    delta_d=d*d*(w*w)*(w*w)*(1-13*U+78*U*U)*(e*e)*(e*e)*e*g/den
    # Cancel the linear rotation before enclosing interval expressions.
    A=d*(-62*u*u-130*u*Y+65*u*u*(5+4*U)*y/(2*x*x+1))/257-delta_d*y
    B=(-195*d*(u-Y)*(u-Y)/(257*x)-A)/8
    speed=24*r/257+c*B-s*A
    if check:
        require(r[0]>0 and x[0]>0 and y[0]>0 and den[0]>0 and speed[0]>0,'failed polar domain')
    if clock:return r*(c*A+s*B)/speed,speed[0]/r[0]
    return r*(c*A+s*B)/speed

def jet(r, d, theta, model, order):
    # j-th coefficient obtained from order j-1 slope by integration.
    require(type(order) is int and 1 <= order <= ctx.cap, 'invalid jet precision')
    sn,co = arb_series([theta,1],prec=order).sin_cos()
    # At theta=0, one of sin and cos ends in an exact zero term.
    require(min(len(sn),len(co)) >= order-1 and max(len(sn),len(co)) >= order,
            'truncated angular series')
    a = [r]
    for j in range(1, order+1):
        rhs = slope(d, co, sn, arb_series(a,prec=j), model)
        a.append(stored(rhs,j)[j-1]/j)
    return a

def advance(r, d, poly, theta, h, order):
    # Tube and Taylor remainder bound on one angle step.
    check_order(order)
    require(h.is_finite() and h > 0, 'invalid angle increment')
    zero = arb(0)
    time = theta+zero.union(h)
    sn,co = time.sin_cos()
    u = r.mid()*co.mid()
    model = local(poly, 1-2/(1+u*u))
    pad = 2*h*d*r.mid()**2
    for _ in range(6):
        R = r+arb(0,pad.abs_upper())
        Y = slope(d, co, sn, arb_series([R,1],prec=2), model, check=True)
        stored(Y,2)
        excursion = (Y[0]*h).abs_upper()
        if R.contains_interior(r+arb(0,excursion)):
            break
        pad = 2*excursion
    else:
        raise ArithmeticError('tube too narrow')
    err = r.rad()*(h*Y[1]).exp()
    rem = jet(R, d, time, model, order)[-1].abs_upper()*h**order
    # Midpoint initial value and an independent initial-error bound.
    mid = jet(r.mid(),d,theta,model,order-1)
    p = zero
    for b in reversed(mid):
        p = p*h+b
    out = p+arb(0,(err+rem).abs_upper())
    require(out.is_finite() and out>0,'invalid radius')
    return out

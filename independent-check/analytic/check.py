"""Exact arithmetic for the analytic audit. Sole mathematical input is six.tex."""
from math import factorial
from sympy import Matrix, Poly, Rational as Q, cancel, diff, expand, symbols

if not __debug__:
    raise RuntimeError("Assertions required")

x, y, eta = symbols("x y eta")
p, s, d = Q(62,257), Q(3,257), Q(13,125)
sigma, omega = s*(1+eta), 8*s
T = 585*x**2/(257*(2*x**2+1))
F = cancel(x*(1-p*x)/T)
X, Y = x*(1-p*x)-y*T, sigma*y*(1-y/x)

# Every coefficient in the list has modulus <=35. Bound the Chebyshev sum by 770.
t = symbols("t")
D = d*t
L = 770*(1+13*D+78*D**2)
H = 1+(12*D+6*D**2)/5
W = (1+t*t)**11
def positive(expr):
    poly = Poly(expr,t)
    rev = Poly.from_list(poly.all_coeffs()[::-1],t)
    assert min(poly.shift(1).all_coeffs()) > 0  # t >= 1
    assert min(rev.shift(1).all_coeffs()) > 0   # 0 < t <= 1
    assert poly.eval(0) > 0
positive(p*W - d**2*t**4*L*((1+D)*H)**4)
positive(W - Q(257,585)*d**3*t**5*L*H**4*(1+D)**2*(2*(1+D)**2+1))
assert T.subs(x,1)==1-p and F.subs(x,1)==1 and diff(F,x).subs(x,1)==Q(1,65)
print("T > 0 and |Delta| < p |x-1| away from x=1. Unique equilibrium.")

J = Matrix([X,Y]).jacobian([x,y]).subs({x:1,y:1})
assert cancel(J.trace()-s+sigma)==cancel(J.det()-64*s*sigma)==0
S = Matrix([[1,0],[-Q(1,8),Q(65,8)]])
assert S*J.subs(eta,0)*S.inv()==Matrix([[0,-omega],[omega,0]])
assert cancel(Q(65,8)*(Y-Y.subs(eta,0))-eta*s*y*(8*(x-1)-(65*(y-1)-(x-1))/8)/x)==0
print("Trace, determinant, nominal rotation and extra band term verified.")

# General logarithmic derivatives at k*sigma=h. Keep h constant for all eta.
h = Q(-1105,3084)-1
assert h/s==Q(-4189,36)
mx = (-h/x + 1-2*F/x-diff(T,x))/T
my = (h/sigma-2)/y + 1/sigma
div = diff(X,x)+diff(Y,y)+X*mx+Y*my
profile = T*diff(F,x)+F-h*F/x-F**2/x+h-sigma
assert cancel(div-profile+(y-F)**2/x)==0
P = expand(cancel(-(profile+s*eta)*351807300*x**3*(2*x**2+1)/(x-1)**2))
assert Poly(P,x).all_coeffs()==[31613056,-49714080,383413944,-6847230,25743252,-106895295,67898372]
def posquad(a,b,c):
    assert a>0 and 4*a*c>b*b
    return a*x*x+b*x+c
assert expand(P - (x**4*posquad(31613056,-49714080,20000000)
                 + x**2*posquad(3413944,-6847230,4000000)
                 + 360000000*(x*x-Q(1,10))**2
                 + posquad(93743252,-106895295,64298372)))==0
print("Weighted divergence and positive polynomial decomposition verified.")

# Obtain c,t angular components of homogeneous Taylor terms by directional
# differentiation at the equilibrium. This calculation never uses the weight.
c = symbols("c")
def directional(expr):
    return c*diff(expr,x)+(c+8*t)/65*diff(expr,y)
def jets(expr):
    terms=[]
    deriv=expr.subs(eta,0)
    for i in range(1,4):
        deriv=directional(deriv)
        terms.append(expand(deriv.subs({x:1,y:1})/factorial(i)))
    return terms
f1,f2,f3=jets(X)
g1,g2,g3=jets((65*Y-X)/8)
assert (f1,g1)==(-omega*t,omega*c)
a=(c*f2+t*g2)/omega
b=(c*f3+t*g3)/omega-a*(c*g2-t*f2)/omega
def integral_over_pi(expr):
    total=0
    for (i,j), coeff in Poly(expr,c,t).terms():
        if i%2 or j%2:
            continue
        n=(i+j)//2
        total+=coeff*Q(2*factorial(i)*factorial(j),
                     4**n*factorial(i//2)*factorial(j//2)*factorial(n))
    return total
assert integral_over_pi(a)==0
radial=integral_over_pi(c*f3+t*g3)/omega
angular=-integral_over_pi(a*(c*g2-t*f2))/omega
assert integral_over_pi(b)==radial+angular==Q(-9499,10368)
A1=P.subs(x,1)/(351807300*3)
assert -(A1+Q(64,65**2))/(4*omega)==integral_over_pi(b)
print("Return cubic / pi =",radial,"+",angular,"=",radial+angular)
print("A(1) =",A1,". Flux calculation agrees.")

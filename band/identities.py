"""Exact checks of the analytic parameter extension and chart numerator."""
from pathlib import Path
import re
from sympy import Rational as Q, cancel, symbols, diff, Matrix
root=Path(__file__).resolve().parent
src=(root/'band.cpp').read_text()
control=(root.parent/'chartcheck'/'six.cpp').read_text()
def need(b,msg):
    if not b:raise ArithmeticError(msg)
for key in ['coef','roots']:
    pat=r'\b'+key+r'\[\d+\]=\{([^}]+)\}'
    need(re.search(pat,src)[1]==re.search(pat,control)[1],key)
print('PASS coefficient and center equality')
p,s0,b=Q(62,257),Q(3,257),-Q(1105,3084)
x,y,s,r,c,t,E=symbols('x y s r c t E')
T=Q(585,257)*x**2/(2*x**2+1)
g=x*(1-p*x)
F=g/T
kx=(b-1)/s
logx=-T.diff(x)/T-kx*s/(x*T)+(1-2*F/x)/T
logy=(kx-2)/y+1/s
f=g-T*y
h=s*y*(1-y/x)
D=T*F.diff(x)-s+(b+F-1)*(1-F/x)
need(cancel(f.diff(x)+h.diff(y)+logx*f+logy*h-D+(y-F)**2/x)==0,'Dulac identity')
J=Matrix([f,h]).jacobian([x,y]).subs({x:1,y:1})
need(cancel(J.trace()-(s0-s))==0 and cancel(J.det()-64*s0*s)==0,'linearization')
print('PASS symbolic divergence and equilibrium for variable s')
eta=symbols('eta')
U,V=r*c,r*t
X,Y=1+U,1+(U+8*V)/65
d=Q(13,125)
om=Q(24,257)
drift=(f-E*y).subs({x:X,y:Y})
grow=h.subs({x:X,y:Y,s:s0*(1+eta)})
a=-U*(c*(U*(124*U-9)+24*V-133)+48*t)/(257*(2*U**2+4*U+3))-Y*E/r
z=-192*r*(8*c-t)**2/(16705*(1+U))
bb=(z-a)/8+eta*3*Y*(8*c-t)/(257*X)
need(cancel((drift+om*V)/r-a)==0,'horizontal')
need(cancel(((65*grow-drift)/8-om*U)/r-bb)==0,'vertical')
need(d**3==Q(2197,1953125) and cancel(U/d/r-125*c/13)==0,'scale')
print('PASS both divided velocity identities for arbitrary additive rate and eta')

"""Exact integer proof of global shape, contact, and no cycles for the reference."""
from positive import certify
from fractions import Fraction
from pathlib import Path
import json,hashlib
from sympy import symbols,Rational as Q,Poly,cancel,diff,factor,QQ

def check(test):
    if not test:raise ArithmeticError("failed exact check")
data=Path(__file__).with_name('model8_16.json').read_bytes()
check(hashlib.sha256(data).hexdigest()=='49a683d2745e7dcf07ac9ec92cc4bdd19e4d981055b8323ef9d95eaf4004bf5d')
obj=json.loads(data)
p,t,s=Q(62,257),Q(1,2),Q(3,257)
a=(1-p)*(1+t)
x,y,u,v=symbols("x y u v")
T=a*x**2/(x**2+t); g=x*(1-p*x); F=g/T
w=Q(24,257)
b=cancel(-(T*F.diff(x)).diff(x).subs(x,1)/(1-F/x).diff(x).subs(x,1))
k=(b-1)/s
Lx=-T.diff(x)/T-k*s/(x*T)+(1-2*F/x)/T
Ly=(k-2)/y+1/s
f=g-T*y;h=s*y*(1-y/x)
D=T*F.diff(x)-s+(b+F-1)*(1-F/x)
check(cancel(f.diff(x)+h.diff(y)+Lx*f+Ly*h-D+(y-F)**2/x)==0)
print("Reference b",b,"k",k,"D",factor(D))
# Prove negative away from 1 using the two compactifications of U=x-1.
pos=cancel(-D/(x-1)**2)
# Flux coefficient for the common weak focus.
check(F.subs(x,1)==1 and F.diff(x).subs(x,1)==Q(1,65))
gamma=cancel((pos.subs(x,1)+Q(64,65**2))/(4*w))
check(gamma==Q(9499,10368))
print("Common cubic displacement coefficient is -pi times",gamma)
for poly in pos.as_numer_denom():
    while poly.subs(x,0)==0:poly=cancel(poly/x)
    P=Poly(poly.subs(x,u+1),u,domain=QQ)
    P=P.clear_denoms(convert=True)[1]
    print("baseline",P.as_expr(),[certify([int(c) for c in P.all_coeffs()[::-1]],Fraction(1),neg) for neg in (False,True)])
# Verify both polar residuals with an arbitrary additive change in feeding.
d=Q(obj['d']);U=d*u;Y=(u+8*v)/65
X=1+U;Z=1+d*Y;E=symbols("E")
A=d*(-62*u*u-130*u*Y+65*u*u*(5+4*U)*Z/(2*X*X+1))/257-E*Z/d
B=(-195*d*(u-Y)**2/(257*X)-A)/8
check(cancel((f.subs({x:X,y:Z})-E*Z)/d+w*v-A)==0)
check(cancel((65*h.subs({x:X,y:Z})/d+w*v-A)/8-w*u-B)==0)
print("Both polar residuals cancel exactly.")
W=Poly(1+u**2,u,domain=QQ);D0=Poly(u**2-1,u,domain=QQ)
prev,cur=Poly(1,u,domain=QQ),D0
c=list(map(Q,obj['coeff']))
total=prev*c[0]
for val in c[1:]:
    total=W*total+cur*val
    prev,cur=cur,2*D0*cur-W**2*prev
A=total*Poly(d**3*(X*(6*X*X-1)/5)**4*(1-13*U+78*U**2)*u**5,u,domain=QQ)
H=W**(11+len(c)-1)
check(A.degree()<=H.degree()-3)
check(A.rem(Poly(u**5*X**4*(6*X*X-1)**4,u,domain=QQ)).is_zero)
print('Contact and decay passed. Numerator and denominator degrees',A.degree(),H.degree())
# Independently check the narrow relative-error ranges stated in the note.
witnesses = [Q(9616,8875),Q(688,625),Q(251952,244625)]
for j,ppm in enumerate([99,13054,970448]):
    eps=Q(ppm,1000000)
    num,den=cancel(diff(T,x,j).subs(x,X)).as_numer_denom()
    num=Poly(num,u,domain=QQ);den=Poly(den,u,domain=QQ)
    # delta^(j)/T0^(j) after cancellation
    ratio_a=A*den
    ratio_b=H*num*d**j
    G=ratio_a.gcd(ratio_b)
    C=ratio_a.exquo(G);B=ratio_b.exquo(G)
    if B.eval(0)<0:B,C=-B,-C
    # Both signed tests imply B>0. A rational point supplies the opposite bound.
    point=(witnesses[j]-1)/d
    check(abs(C.eval(point)/B.eval(point))>Q(ppm-1,1000000))
    print('order',j,'relative absolute maximum in ppm between',ppm-1,'and',ppm,'witness x',witnesses[j])
    for sign in (-1,1):
        P=(B*eps+sign*C).clear_denoms(convert=True)[1]
        nums=[int(c) for c in P.all_coeffs()[::-1]]
        print(j,eps,sign,P.degree(),[certify(nums,Fraction(obj['d']),neg) for neg in (False,True)])
    A=A.diff()*H-A*H.diff()
    H=H**2
    G=A.gcd(H); A,H=A.exquo(G),H.exquo(G)
print('All exact checks passed.')

"""Independent physical-time enclosures for the Leslie example. No study code imported."""
from flint import fmpq as Q, fmpq_poly as Poly, arb as R, arb_series as S, arb_poly as P, ctx
from decimal import Decimal
import argparse
from math import comb
ctx.prec = 192
ctx.cap = 96
def must(ok,info):
    if not ok: raise ArithmeticError(info)
def rat(s):
    return Q(*Decimal(s).as_integer_ratio())
def pos(a): return a.abs_upper()
def ball(a): return R(0,pos(a))
zero=R(0)
one=R(1)
def model():
    # Page 2. Polynomial fractions in U, exact before shifting into each step.
    c=[rat(t) for t in """-35 35 -35 35 21.2959434
        30.6341955 35 -35 33.9252067 -33.7845638
        35 -35 35 -25.1822162 6.589936
        -35 18.0162673 13.6404752 35 9.7567048
        5.4043348 -5.0997111""".split()]
    u=Poly([0,1]); x=1+u; d=Q(13,125)
    w=u/d
    H=w*w+1
    Z=w*w-1
    a,b=Poly([1]),Z
    # Homogeneous Chebyshev recurrence, then collect over H^21.
    C=c[0]*H**21+c[1]*Z*H**20
    for j in range(2,22):
        a,b=b,2*Z*b-H**2*a
        C+=c[j]*b*H**(21-j)
    L=257*(2*x*x+1)
    denom=L*H**32
    top=585*x*x*H**32+L*d**3*(x*(6*x*x-1)/5)**4*(1-13*u+78*u*u)*w**5*C
    # U'=A(U)+B(U)V. y=1+(U+8V)/65.
    A=x*(1-Q(62,257)*x)*denom-(1+u/65)*top
    B=-8*top/65
    must(A[0]==0 and A[1]==0 and B[0]/denom[0]==-Q(24,257),'linearization')
    return tuple(P(q) for q in (A,B,denom))
BASE=model()
s0=R(3)/257
RADII='.0063436122771 .0529999966939 .0564835960069 .0689999994638 .0790714730752 .0850000015258'.split()
def local(mid):
    must(ctx.cap>=96 and ctx.prec>=192,"insufficient series precision")
    must(pos(mid)<R('0.2'),'disk center')
    x=P([mid,1])
    a,b,d=[S(q(x).coeffs(),prec=96) for q in BASE]
    return P((a/d).coeffs()),P((b/d).coeffs())
def shift(data,off,n):
    # First translation was by an exact mid-point. The second, if needed,
    # allows every expansion point in a small real interval.
    if not off.is_zero():
        z=P([off,1])
        data=[q(z) for q in data]
    must(n<=32 and pos(off)<=R(1)/128,'Cauchy disk')
    return tuple(S([q[j]+TAIL[j] for j in range(n)],prec=n) for q in data)

TAIL=[ball(R(2*10**36*16**j*comb(96,j))/8**(96-j)) for j in range(32)]
def dynamics(u,v,q,a,b):
    # q=sqrt(1+eta). Clock is q times physical time, V uses scale 1/q.
    y=1+(u+8*q*v)/65
    f=a/q+b*v
    g=s0*y*(8*u-q*v)/(1+u)-f/(8*q)
    return f,g
def ambient(data,mid,u,v,q):
    a,b=shift(data,u-mid,3)
    f,g=dynamics(u,v,q,a[0],b[0])
    F1=a[1]/q+b[1]*v
    F2=b[0]
    X=1+u
    Y=1+(u+8*q*v)/65
    W=8*u-q*v
    H=8*W/65-Y
    G1=s0*((W/65+8*Y)/X-Y*W/(X*X))-F1/(8*q)
    G2=s0*q*H/X-F2/(8*q)
    tr=F1+G2
    L=(tr.upper()+(pos(F1-G2)**2+pos(F2+G1)**2).sqrt())/2
    du=2*(a[2]/q+b[2]*v)+s0*q*(R(63)/65/X-H/X**2)-b[1]/(8*q)
    dv=b[1]-s0*q*q*16/65/X
    grad=(pos(du)**2+pos(dv)**2).sqrt()
    Fq=-a[0]/q**2
    Gq=s0*v*H/X+a[0]/(4*q**3)+F2*v/(8*q**2)
    force=(pos(Fq)**2+pos(Gq)**2).sqrt()
    Jq=-a[1]/q**2+s0*(H-16*q*v/65)/X+F2/(8*q**2)
    return f,g,L.upper(),grad.upper(),force.upper(),pos(Jq),pos(tr)
def jet(data,mid,u,v,q,n):
    # Formal Picard iteration. The constant of the inner series is exactly zero.
    a,b=shift(data,u-mid,n+1)
    f0,g0=dynamics(u,v,q,a[0],b[0])
    du=S([0,f0])
    V=S([v,g0])
    for j in range(1,n):
        f,g=dynamics(u+du,V,q,a(du),b(du))
        du=f.integral()
        V=v+g.integral()
    trace=a.derivative()(du)/q+b.derivative()(du)*V+s0*q*((63*(u+du)-16*q*V)/65-1)/(1+u+du)-b(du)/(8*q)
    return u+du,V,trace.integral()
def timepoly(c,w,n):
    return P([c[j] for j in range(n)]+[w[n]])
def step(u,v,q,Qbox,e,h,n):
    mid=u.mid()
    data=local(mid)
    seg=R(h/2,h/2)
    radius=(pos(u)**2+pos(v)**2).sqrt()
    # Strict inclusion, so no solution can exit before h.
    tube=ball(radius*h*R('0.16')+2*e)
    U,V=u+tube,v+tube
    must(U>-1 and 65+U+8*Qbox*V>0,'positive domain')
    bound=ambient(data,mid,U,V,Qbox)
    f,g=bound[:2]
    must(tube.contains_interior(ball(e)+seg*f) and tube.contains_interior(ball(e)+seg*g),('tube',U,V,tube,seg*f,seg*g))
    must(U*g-V*f>0,('angle',U,V,f,g))
    a=jet(data,mid,u,v,q,n-1)
    b=jet(data,mid,U,V,q,n)
    return [timepoly(x,y,n) for x,y in zip(a,b)],(U,V,*bound)
def cross_interval(p,I,der,z):
    for _ in range(14):
        m=I.mid()
        must(m>=0 and m<=z,'Newton midpoint outside step')
        I=I.intersection(m-p(m)/der)
    must(I>=0 and I<=z,'event not interior to step')
    return I
def rate_at_section(u,q):
    a,_=shift(local(u.mid()),u-u.mid(),1)
    return s0*(1+u/65)*8*u/(1+u)-a[0]/(8*q**2)
def follow(r,width,qs,n=16,h=R('0.25'),extrema=False):
    must(5<=n<=30 and h.is_exact() and h>0 and width.lower()>=0 and qs>0,'inputs')
    q=qs.mid(); dq=qs.rad()
    u=r;v=zero
    start=rate_at_section(r+ball(width),qs)
    must(start>0,'orientation')
    e=width.upper()
    D=E=t=zero
    minpos=r+ball(width)
    maxpos=minpos
    allpos=minpos
    past=False
    for j in range(2000):
        ps,info=step(u,v,q,qs,e,h,n)
        a,b,d=ps
        U,V,f,g,L,grad,force,Jq,trace_abs=info
        hit=False
        for z in (h,h/2,h/4):
            spread=((e+z*force*dq)*(L.max(zero)*z).exp()).upper()
            ee=ball(spread)
            un,vn=a(z),b(z)
            if V.contains(0) and U.upper()>0:
                must(U>0 and g>0,'positive section transversality')
                if v+ball(e)<0:
                    if vn+ee>0:
                        hit=True
                    elif not vn+ee<0:
                        continue
                else:
                    must((j==0 and v.is_zero()) or v+ball(e)>0,('intermediate section',j,v,e))
            break
        else: raise ArithmeticError(('ambiguous crossing',j,v,vn,spread))
        total=(E+z*(grad*spread+Jq*dq)).upper()
        if extrema:
            # For monotone steps only the two ends can be extreme.
            # If zero velocity is possible, enclose the whole continuous path.
            allpos=allpos.union(un+ee)
            if f.contains(0):
                for m in range(128):
                    sub=(2*m+1)*z/256
                    allpos=allpos.union(a(R(sub,z/256))+ee)
                    if not hit:
                        sample=a(sub)+ee
                        minpos=minpos.min(sample)
                        maxpos=maxpos.max(sample)
        if hit:
            must(past,'missed half turn')
            ti=cross_interval(b,R(z/2,z/2),g,z)
            dt=(spread/g.lower()).upper()
            rt=a(ti)
            result=rt+ball(spread+pos(f)*dt)
            tr=D+d(ti)+ball(total+trace_abs*dt)
            finish=rate_at_section(result,qs)
            must(finish>0,'return orientation')
            slope=start/finish*tr.exp()
            return dict(steps=j+1,time=(t+ti+ball(dt))/qs,center=rt-r,
                        displacement=result-r+ball(width),slope=slope,trace=tr,
                        swing=(maxpos.lower()-minpos.upper()).lower(),
                        upper=(allpos.upper()-allpos.lower()).upper() if extrema else None)
        if un+ee<0:past=True
        minpos=minpos.min(un+ee)
        maxpos=maxpos.max(un+ee)
        D+=d(z)
        E=total
        t+=z;u=un;v=vn;e=spread
    raise ArithmeticError('return not reached')
def prove(i,n=16,h=R('0.25'),width=R('1e-8')):
    r=R(RADII[i-1])
    d=follow(r,width,one,n,h,True)
    slope=d['slope']
    left=d['center']-(slope-1)*width
    right=d['center']+(slope-1)*width
    swing=d['swing']
    print('B',i,'steps',d['steps'],'time',d['time'],'center D',d['center'],'left',left,'right',right,'slope',slope,'span percent', (100*swing).str(10),(100*d['upper']).str(10),flush=True)
    if i%2:
        must(left<0 and right>0 and slope>1,'repeller')
    else:
        must(left>0 and right<0 and slope>0 and slope<1 and swing>R('0.1'),'attractor')
    return {**d,'left':left,'right':right}
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('orbits',nargs='*',type=int)
    p.add_argument('--order',type=int,default=16)
    p.add_argument('--step',default='0.25')
    a=p.parse_args()
    for i in a.orbits or range(1,7):
        prove(i,n=a.order,h=R(a.step))

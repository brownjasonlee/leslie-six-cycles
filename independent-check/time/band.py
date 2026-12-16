"""Uniform certificate for the growth band, by direct time integrations."""
from flow import R,one,zero,follow,must,RADII
import argparse
WIDTH=R('.00045')
ETA=R('.0001')
def cover(a,b):
    return a.union(b)
def bounds(x):
    return '('+x.lower().str(10)+', '+x.upper().str(10)+')'
def check(i,n=14,h=R('0.25')):
    r=R(RADII[i-1]); sign=1 if i%2 else -1
    print('B',i,'order',n,'scaled time step',h,'r half-width',WIDTH.str(5),flush=True)
    # eta partitions used only for fixed-end signs
    for side in [-1,1]:
        parts=[]
        def test(eta1,eta2,depth):
            interval=cover((1+eta1).sqrt(),(1+eta2).sqrt())
            d=follow(r+side*WIDTH,zero,interval,n,h)['displacement']
            if d*(sign*side)>0:
                parts.append(d)
                return
            must(depth<7,('endpoint',i,side,d,eta1,eta2))
            mid=(eta1+eta2)/2
            test(eta1,mid,depth+1)
            test(mid,eta2,depth+1)
        test(zero,ETA,0)
        print('B',i,'side',side,'cells',len(parts),'displacement',bounds(hull(parts)),flush=True)
    q=cover(one,(1+ETA).sqrt())
    cells=[]
    def visit(offset,rad,depth):
        try:
            d=follow(r+offset,rad,q,n,h)
            if sign*d['trace']>0 and (sign>0 or d['swing']>R('.1')):
                cells.append(d)
                return
            failure=('inconclusive',i,d['trace'],d['swing'])
        except ArithmeticError as e:
            if 'ambiguous crossing' not in str(e):raise
            failure=str(e)
        must(depth<6,(i,failure,offset,rad))
        visit(offset-rad/2,rad/2,depth+1)
        visit(offset+rad/2,rad/2,depth+1)
    N=[72,10,16,12,22,20][i-1]
    for j in range(N):
        visit(WIDTH*(2*j+1-N)/N,WIDTH/N,0)
    t=hull([d['trace'] for d in cells])
    period=hull([d['time'] for d in cells])
    low=min(d['swing'].lower() for d in cells)
    must(t*sign>0 and (sign>0 or low>R('.1')),'band conclusion')
    print('PASS B',i,'cells',len(cells),'integral',bounds(t),'fixed point multiplier',bounds(t.exp()),'period',bounds(period),'span lower',low.str(9),flush=True)
def hull(values):
    z=values[0]
    for a in values[1:]:z=z.union(a)
    return z
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('orbits',nargs='*',type=int)
    args=p.parse_args()
    for i in args.orbits or range(1,7):check(i)

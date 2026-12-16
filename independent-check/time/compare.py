"""Run the test before opening the two archived tables for comparison."""
from flow import R, Q, RADII, must, follow, one, zero, prove
from pathlib import Path
import re
def recorded():
    where=Path(__file__).resolve().parent.parent/'source'
    chart=(where/'refined.log').read_text().split('bracket ')[1:]
    angular=[l for l in (where/'angular.log').read_text().splitlines() if l.startswith('B ')]
    must(len(chart)==len(angular)==6,'tables')
    for i,(c,w) in enumerate(zip(chart,angular),1):
        must(int(c.split()[0])==int(w.split()[1])==i,'table order')
        # Hex endpoints are exact dyadics. Decimal radii in Arb display
        # enclose the published values and have less resolution than binary data.
        boxes=[]
        for lo,hi in re.findall(r'\[(-?0x[^, ]+), (-?0x[^\]]+)\]',c):
            a,b=[R(Q(*float.fromhex(t).as_integer_ratio())) for t in (lo,hi)]
            boxes.append((a,b))
        other=[R(a) for a in re.findall(r'\[[^\]]+\]',w)]
        must(len(boxes)==5 and len(other)==4,'interval counts')
        yield boxes,other
def test(i):
    print('Nominal, order 16 at 1/4 and order 18 at 1/8')
    a=prove(i)
    b=prove(i,18,R('0.125'))
    for k in ('center','left','right','time','slope'):
        must(a[k].overlaps(b[k]),(i,'repeat',k))
    must(a['upper']>=b['swing'] and b['upper']>=a['swing'],(i,'spans'))
    ds=[]
    for side,name in [(-1,'left'),(1,'right')]:
        r=R(RADII[i-1])+side*R('1e-8')
        d=follow(r,zero,one,18,R('0.1875'))
        x=d['center']
        must(x*side*(1 if i%2 else -1)>0 and x.overlaps(b[name]) and x.overlaps(a[name]),(i,name,x))
        must(b['slope'].overlaps(d['slope']) and b['time'].overlaps(d['time']),(i,'derivative or time'))
        ds.append(x)
        print('Direct',i,name,x.str(13),'physical time',d['time'].str(14),flush=True)
    return [b['center'],*ds,b['slope'],100*b['swing'].union(b['upper'])]
def main():
    new=[test(i) for i in range(1,7)]
    print('PASS all six orbits, two full bracket resolutions and twelve direct endpoint tests')
    for i,(w,(charts,angular)) in enumerate(zip(new,recorded()),1):
        for j,(x,(a,b)) in enumerate(zip(w,charts)):
            must(x.lower()<=b and x.upper()>=a,(i,j,x,a,b))
        for j,(x,y) in enumerate(zip(w[1:],angular)):
            must(x.overlaps(y),(i,j,x,y))
    print('PASS 30 chart and 24 angular table comparisons')
if __name__=='__main__':main()

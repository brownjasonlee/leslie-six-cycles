"""Read exact hexadecimal endpoints and check every rounded interval in the note."""
from pathlib import Path
import re
from fractions import Fraction as Q
base=Path(__file__).resolve().parent.parent

def need(ok,msg):
    if not ok:raise ArithmeticError(msg)

def read(path,steps):
    raw=(base/path).read_text()
    if steps:
        need(f'order 11, {steps} steps per quadrant, half-width 450e-6, eta from 0 to 100 ppm, 18 pieces (triple on first orbit)' in raw,'settings')
    need(raw.endswith('PASS six disjoint brackets including three attractors above 10 percent prey span\n'),'incomplete')
    blocks=raw.split('bracket ')[1:]
    need(len(blocks)==6,'all brackets')
    def value(block,key):
        line=next(s for s in block.splitlines() if s.startswith(' '+key+' ['))
        intervals=re.findall(r'\[([^]]+)\]',line)
        need(len(intervals)==2,'intervals')
        x,y=map(Q,intervals[0].split(','))
        a,b=(Q(float.fromhex(s.strip())) for s in intervals[1].split(','))
        need(x<=a<=b<=y,'decimal hull')
        return a,b
    return [[value(block,k) for k in ('center displacement','left displacement','right displacement','return derivative','prey peak-to-peak (%)')] for block in blocks]
a=read('results/band.log',64)
b=read('results/band-fine.log',128)
c=read('chartcheck/refined.log',0)
def overlap(u,v):return max(u[0],v[0])<=min(u[1],v[1])
for j,(left,right,ref) in enumerate(zip(a,b,c)):
    for row in (left,right):
        mid,l,r,der,span=row
        if j%2:
            need(l[0]>0>r[1] and 0<der[0]<=der[1]<1 and span[0]>10,'attraction')
        else:
            need(l[1]<0<r[0] and der[0]>1,'repulsion')
        for idx in (0,3,4):
            need(overlap(row[idx],ref[idx]),'reference conflict')
    need(all(overlap(l,r) for l,r in zip(left,right)),'resolution conflict')
    print(f'PASS B{j+1} band signs, derivative, span and intersections')
print('PASS both grids on the full parameter band')

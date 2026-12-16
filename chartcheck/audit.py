"""Cross-check the exact rational input, scaled ODE and hexadecimal enclosures."""
import hashlib, json, re
from fractions import Fraction as Q
from pathlib import Path

here=Path(__file__).resolve().parent
def need(ok,msg):
    if not ok: raise ArithmeticError(msg)

data=(here/'model8_16.json').read_bytes()
digest=hashlib.sha256(data).hexdigest()
need(digest=='49a683d2745e7dcf07ac9ec92cc4bdd19e4d981055b8323ef9d95eaf4004bf5d','unexpected input')
j=json.loads(data)
source=(here/'six.cpp').read_text()
def ints(key):
    raw=re.search(r'\b'+key+r'\[\d+\]=\{([^}]+)\}',source)[1]
    return list(map(int,raw.replace('LL','').split(',')))
need(j['m']==8 and Q(j['d'])==Q(13,125) and [Q(c) for c in j['coeff']]==[Q(c,10**7) for c in ints('coef')],'input coefficients')
roots=(here/'roots.json').read_bytes()
need(hashlib.sha256(roots).hexdigest()=='c0125ed49f3acce6994eddda4ae1054a26d17ad136b0231747b2f1ab4aa84ca1','changed centers')
centers=list(map(Q,json.loads(roots)['B']))
need(len(centers)==6 and centers==[Q(c,10**13) for c in ints('roots')],'printed centers')
need(all(y-x>Q(2,10**8) for x,y in zip(centers,centers[1:])),'overlap')
need(all(abs(x-Q(y))+Q(1,10**8)<Q(1,10**7) for x,y in zip(centers[1::2],j['r'])),'wider brackets')
print('Model 8 SHA-256',digest)
print('Scale, 22 exact decimal response coefficients and 6 bracket centers match.')

for i in range(-2,3):
    for k in range(-2,3):
        u,v=Q(i,10),Q(k,10)
        x,y=1+u,1+(u+8*v)/65
        A=x*(1-Q(62,257)*x)-Q(585,514)*x*x*y/(Q(1,2)+x*x)+Q(24,257)*v
        Z=65*Q(3,257)*y*(1-y/x)-Q(24,257)*(8*u-v)
        need(A==-u*(u*(u*(124*u-9)+24*v-133)+48*v)/(257*(2*u*u+4*u+3)),'A')
        need(Z==-192*(8*u-v)**2/(16705*(1+u)),'Z')
print('Both baseline field identities pass exact rational interpolation.')
# Independently check the decimal summary of the refined run.
slopes=[(10013374,10013384),(9843876,9843893),(10121486,10121503),
        (9843878,9843892),(10100642,10100659),(9843877,9843893)]
spans=[(126370,126374),(1030619,1030652),(1097091,1097128),
       (1333945,1333994),(1524266,1524332),(1635361,1635436)]
first={}
for name,count,pieces in [('primary',128,2),('refined',256,2)]:
    text=(here/(name+'.log')).read_text()
    need(f'order 11, {count} steps per quadrant' in text and 'half-width 1e-8' in text and f'{pieces} pieces' in text and 'PASS six' in text,'run settings or exit')
    blocks=text.split('bracket ')[1:]
    need(len(blocks)==6,'incomplete run')
    for i,block in enumerate(blocks):
        need(block.startswith(f"{i+1} centered at {ints('roots')[i]} / 10000000000000\n"),'center')
        def bounds(label):
            match=re.search(' '+re.escape(label)+r' \[([^,]+), ([^\]]+)\]  \[([^,]+), ([^\]]+)\]',block)
            lower,upper=map(Q,match.groups()[:2])
            a,b=(Q(float.fromhex(z)) for z in match.groups()[2:])
            need(lower<=a<=b<=upper,'inward print')
            return a,b
        bounds('center displacement')
        m,p=bounds('left displacement'),bounds('right displacement')
        a,b=bounds('return derivative')
        low,high=bounds('prey peak-to-peak (%)')
        if i%2:
            need(m[0]>0>p[1] and 0<a<=b<1 and low>10,'attractor')
            need(2*a**44>1>2*b**45,'local contraction')
        else:
            need(m[1]<0<p[0] and a>1,'repeller')
        intervals=(m,p,(a,b),(low,high))
        if name=='primary':
            first[i]=intervals
        else:
            for (l,h),(l1,h1) in zip(intervals,first[i]):
                need(max(l,l1)<=min(h,h1),'disjoint enclosures')
            need(slopes[i][0]<a*10**7<=b*10**7<slopes[i][1],'slope rounding')
            need(spans[i][0]<low*10**5<=high*10**5<spans[i][1],'span rounding')
    print(name,'all six endpoint signs, amplitudes and derivative bounds pass.')
print('PASS')

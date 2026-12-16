"""Arb return enclosures in polar coordinates and cross-check with rational charts."""
from pathlib import Path
import hashlib,json
from flint import ctx,arb,arb_series
import validatedB
root=Path(__file__).resolve().parent
shaB='49a683d2745e7dcf07ac9ec92cc4bdd19e4d981055b8323ef9d95eaf4004bf5d'
from validatedB import rational,require,cheb,turn_step,stored,local
def certify(letter,idx,C,d,poly):
    v=validatedB
    orient=(-1)**idx
    n=320 if idx<2 else 512
    order=12
    h=turn_step(n,order)
    center=rational(C)/d
    half=rational('1e-8')/d
    lo=left=center-half;hi=right=center+half
    widthlog=arb(0)
    lows=[];highs=[];high_min=[];low_max=[]
    for j in range(n):
        t=h*j
        sn,co=(t+arb(0).union(h)).sin_cos()
        initial=left.union(right)
        u=initial.mid()*co.mid()
        model=local(poly,1-2/(1+u*u))
        pad=2*h*d*initial.mid()**2
        for _ in range(8):
            R=initial+arb(0,pad.abs_upper())
            Y=v.slope(d,co,sn,arb_series([R,1],prec=3),model,check=True)
            stored(Y,3)
            excursion=(Y[0]*h).abs_upper()
            if R.contains_interior(initial+arb(0,excursion)):break
            pad=2*excursion
        else:raise ArithmeticError("family enclosure")
        widthlog+=h*(right-left).abs_upper()*(h*Y[1].abs_upper()).exp()*2*Y[2].abs_upper()
        for i in range(16):
            tau=(i*h/16).union((i+1)*h/16)
            X=1+d*(initial+tau*Y[0])*(t+tau).cos()
            highs.append(X.upper());lows.append(X.lower())
            high_min.append(X.lower());low_max.append(X.upper())
        left=v.advance(left,d,poly,t,h,order)
        right=v.advance(right,d,poly,t,h,order)
        require(right>left,"endpoint enclosure overlap")
    mult=(right-left)/(hi-lo)*arb(0,widthlog.abs_upper()).exp()
    da=d*(left-lo); db=d*(right-hi)
    # Outer ranges from substep enclosures, inner ranges from their opposite ends.
    spanlo=(max(high_min)-min(low_max))*100
    spanhi=(max(highs)-min(lows))*100
    require(spanhi>spanlo>0,'prey range')
    if idx%2:require(spanlo>10,'prey span lower bound')
    print(letter,idx+1,C,'steps',n,'displacements',da.str(10),db.str(10),'multiplier',mult.str(11),'prey span (%)',spanlo.union(spanhi).str(10),flush=True)
    require(da*orient<0 and db*orient>0,'signs')
    require(mult>0 and (mult-1)*orient>0,'multiplier')
    return da,db,mult,spanlo.union(spanhi)

def main():
    ctx.prec=224
    ctx.threads=1
    ctx.cap=16
    folder=root.parent/'chartcheck'
    raw=(root.parent/'exact'/'model8_16.json').read_bytes()
    require(hashlib.sha256(raw).hexdigest()==shaB and (folder/'model8_16.json').read_bytes()==raw,'response')
    data=json.loads(raw)
    d=rational(data['d'])
    poly=cheb([rational(z) for z in data['coeff']])
    centers=json.loads((folder/'roots.json').read_bytes())['B']
    require(len(centers)==6,'centers')
    prev=arb(0)
    bounds=[]
    for i,c in enumerate(centers):
        require(prev+rational('2e-8')<rational(c),'disjoint brackets')
        bounds.append(certify('B',i,c,d,poly))
        prev=rational(c)
    print('PASS all six Model B brackets, signs, derivatives and three span tests')
    # The two independent methods must not give disjoint enclosures.
    for file in ['primary.log','refined.log']:
        sections=(folder/file).read_text().split('bracket ')[1:]
        require(len(sections)==6,'bracket logs')
        for block,vals in zip(sections,bounds):
            for label,value in zip(['left displacement','right displacement','return derivative','prey peak-to-peak (%)'],vals):
                line=next(l for l in block.splitlines() if l.strip().startswith(label+' ['))
                a,b=[arb(float.fromhex(h)) for h in line.split('[')[-1][:-1].split(',')]
                require(a<=b and a.union(b).overlaps(value),'disjoint methods '+label)
        print('PASS all 24 enclosure intersections with',file)
if __name__=='__main__':
    main()

"""Vector figures for the six-cycle example, using ReportLab 4.4.9."""
from pathlib import Path
from math import cos,sin,pi
import json, reportlab
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
fonts=Path(reportlab.__file__).resolve().parent/'fonts'
for font,face in [('Vera','Vera.ttf'),('Vera-Bold','VeraBd.ttf')]:
    pdfmetrics.registerFont(TTFont(font,str(fonts/face)))
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
here=Path(__file__).resolve().parent
import csv
ink='#142F49'
pine='#007566'
slate='#51677a'
edge='#d8e4e9'
rust='#b94725'
def page(name,height):
    global c
    c=canvas.Canvas(str(here/(name+'.pdf')),pagesize=(480,height),invariant=1)
    c.setTitle(name.capitalize())
def line(x,y,u,v,fg=edge,w=.7):
    c.setStrokeColor(HexColor(fg));c.setLineWidth(w);c.line(x,y,u,v)
def text(x,y,s,size=9,fg=ink,b=False,align='left'):
    c.setFillColor(HexColor(fg));c.setFont('Vera-Bold' if b else 'Vera',size)
    {'left':c.drawString,'center':c.drawCentredString,'right':c.drawRightString}[align](x,y,s)
def rect(x,y,w,h,fg):
    c.setFillColor(HexColor(fg));c.rect(x,y,w,h,stroke=0,fill=1)
def curve(points,fg,width,dash=False):
    c.setLineWidth(width)
    c.setStrokeColor(HexColor(fg))
    c.setDash([3,2] if dash else [])
    p=c.beginPath()
    for i,xy in enumerate(points):
        if i:p.lineTo(*xy)
        else:p.moveTo(*xy)
    c.drawPath(p)
    c.setDash([])
coeff=list(map(float,json.loads((here.parent/'exact/model8_16.json').read_bytes())['coeff']))
def delta(x):
    U=x-1
    u=U/.104
    z=(u*u-1)/(u*u+1)
    p,q=1,z
    out=0
    for a in coeff:
        out+=a*p
        p,q=q,2*z*q-p
    return .104**3*(x*(6*x*x-1)/5)**4*(1-13*U+78*U*U)*u**5*out/(1+u*u)**11
def base(x):return (585/257)*x*x/(2*x*x+1)
def slope(t,r):
    a,b=cos(t),sin(t)
    x=1+r*a
    y=1+r*(a+8*b)/65
    f=x*(1-(62/257)*x)-y*(base(x)+delta(x))
    g=(65*(3/257)*y*(1-y/x)-f)/8
    return r*(a*f+b*g)/(a*g-b*f)
def orbit(r):
    n=1536
    h=2*pi/n
    start=r
    for i in range(n+1):
        t=i*h
        yield 368+1000*r*cos(t),117+1000*r*sin(t)
        if i==n:break
        a=h*slope(t,r)
        b=h*slope(t+h/2,r+a/2)
        d=h*slope(t+h/2,r+b/2)
        e=h*slope(t+h,r+d)
        r+=(a+2*b+2*d+e)/6
    assert abs(r-start)<1.e-9
page('response',232)
text(0,218,'A    Relative change in feeding rate',10,ink,True)
text(0,201,'Parts per million of the reference rate',8.8,slate)
text(246,218,'B    Six nested periodic orbits',10,ink,True)
for v in range(-100,101,50):
    y=116+v*.664
    line(31,y,219,y,slate if v==0 else edge,.62)
    text(26,y-3,str(v),8,slate,align='right')
for v in range(5):
    x=31+188*v/4
    line(x,48,x,184,edge,.45)
    text(x,34,f'{.8+.1*v:.1f}',8.3,slate,align='center')
xvals=[.8+.4*i/2400 for i in range(2401)]
curve([(31+188*(x-.8)/.4,116+1e6*delta(x)/base(x)*.664) for x in xvals],ink,1.12)
text(125,13,'Prey density x',9,slate,align='center')
line(236,3,236,205)
line(269,117,467,117)
line(368,22,368,207)
for j,v in enumerate(json.loads((here.parent/'chartcheck/roots.json').read_bytes())['B']):
    curve(orbit(float(v)),pine if j%2 else rust,1.5 if j%2 else .94,not j%2)
c.setFillColor(HexColor(ink))
c.circle(368,117,2,fill=1,stroke=0)
text(470,115,'U',8,slate)
text(374,207,'V',8,slate)
line(260,8,280,8,pine,1.6)
text(286,5,'Attracting',8.4,ink)
curve([(350,8),(371,8)],rust,1,True)
text(377,5,'Repelling',8.4,ink)
c.showPage()
c.save()

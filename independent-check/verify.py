"""Clean replay of the Leslie model recheck. No network, no prior verifier."""
import argparse, hashlib, subprocess, sys, re
from pathlib import Path
from fractions import Fraction
from concurrent.futures import ThreadPoolExecutor

root = Path(__file__).resolve().parent

def require(ok,what):
    if not ok: raise ArithmeticError(what)

def inputs():
    if not __debug__: raise RuntimeError("Enable assertions")
    for row in (root/'SHA256SUMS').read_text().splitlines():
        h,k = row.split(None,1)
        require(hashlib.sha256((root/k).read_bytes()).hexdigest()==h,k)
    print('PASS manifest',flush=True)
    text=(root/'source/six.tex').read_text()
    block=text.split(r'\begin{array}{rrrrr}')[1].split(r'\end{array}')[0]
    terms=[Fraction(v) for v in re.findall(r'-?[0-9.]+',block)]
    require(len(terms)==22,'paper coefficient count')
    for path,head in [('time/flow.py','c=[rat(t) for t in '),('time/control.py','DECIMALS = '),('shape/stationary.py','C = ')]:
        data=(root/path).read_text().split(head)[1].split('"""')[1]
        require([Fraction(v) for v in data.split()]==terms,path+' decimals')
    centers=re.findall(r'^B\d & (\.[0-9]+) &',text,re.M)
    radii=(root/'time/flow.py').read_text().split("RADII='")[1].split("'")[0].split()
    require(len(centers)==6 and centers==radii,'radii')
    print('PASS 22 exact coefficients in three transcriptions and all six section centers',flush=True)

def run(task):
    path,output,*args=task
    source=root/path
    cmd=[sys.executable,'-B',source.name,*args]
    got=subprocess.check_output(cmd,cwd=source.parent)
    if output:
        require(got==(source.parent/output).read_bytes(),'changed result for '+path)
        print('PASS',path,'matches',output,flush=True)
    return got

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--quick',action='store_true',help='omit the full growth interval')
    p.add_argument('--jobs',type=int,choices=[1,2],default=1)
    a=p.parse_args()
    inputs()
    for task in [('analytic/check.py','check.log'),('shape/stationary.py','stationary.log'),
                 ('time/control.py','control.log'),('time/compare.py','compare.log')]:
        run(task)
    if not a.quick:
        pieces=[('time/band.py',None,'1','2'),('time/band.py',None,'3','4','5','6')]
        with ThreadPoolExecutor(max_workers=a.jobs) as pool:
            transcript=b''.join(pool.map(run,pieces))
        require(transcript==(root/'time/band.log').read_bytes(),'changed band result')
        print('PASS complete interval and 6 periodic orbit multiplier tests',flush=True)
    print('PASS nominal checks' if a.quick else 'PASS full replay')

if __name__=='__main__':main()

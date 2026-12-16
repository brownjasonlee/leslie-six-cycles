"""One command to rebuild the finite evidence without downloading anything."""
import argparse
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import os, shutil, subprocess, sys

root=Path(__file__).resolve().parent
def require(ok,msg):
    if not ok:raise ArithmeticError(msg)
def manifest():
    files=[]
    for line in (root/'SHA256SUMS').read_text().splitlines():
        digest,f=line.split(None,1)
        p=root/f
        require(not Path(f).is_absolute() and '..' not in Path(f).parts and not p.is_symlink(),f)
        require(sha256(p.read_bytes()).hexdigest()==digest,'changed file '+f)
        files.append(f)
    require(len(set(files))==len(files),'duplicate manifest entries')
    print('PASS',len(files),'file hashes',flush=True)
    return files

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--nominal-only',action='store_true',help='skip the growth-rate interval extension')
    parser.add_argument('--portable',action='store_true',help='allow logged display differences after rerunning the numerical audits')
    args=parser.parse_args()
    require(__debug__,'run Python without -O')
    files=manifest()
    changes=[]
    py=[sys.executable,'-B']
    with TemporaryDirectory() as t:
        work=Path(t)
        for f in files:
            if f.endswith(('.json','.cpp','.py')):
                (work/f).parent.mkdir(exist_ok=True,parents=True)
                shutil.copyfile(root/f,work/f)
        def run(cmd,path):
            actual=subprocess.check_output(cmd,cwd=work)
            (work/path).parent.mkdir(exist_ok=True,parents=True)
            (work/path).write_bytes(actual)
            if actual!=(root/path).read_bytes():
                changes.append(path)
                print('DIFFERENCE',path,flush=True)
            else:print('PASS',path,flush=True)
        def build(name):
            exe=work/('check-'+Path(name).stem)
            subprocess.run([os.environ.get('CXX','clang++'),'-std=c++17','-O3','-Wall','-Wextra',
                            '-fno-fast-math','-ffp-contract=off',name,'-o',str(exe)],cwd=work,check=True)
            return str(exe)
        run(py+['exact/shape.py'],'results/shape.log')
        exe=build('chartcheck/six.cpp')
        run([exe],'chartcheck/primary.log')
        run([exe,'--refined'],'chartcheck/refined.log')
        run(py+['chartcheck/audit.py'],'chartcheck/audit.log')
        run(py+['angular/check.py'],'results/angular.log')
        if not args.nominal_only:
            run(py+['band/identities.py'],'results/identities.log')
            exe=build('band/band.cpp')
            run([exe],'results/band.log')
            run([exe,'--refined'],'results/band-fine.log')
            run(py+['band/audit.py'],'results/band-audit.log')
    if changes:
        require(args.portable,'transcripts differ, inspect results or use --portable')
        print('Numerical tests passed, but these transcripts differed from the reference:',*changes,sep='\n')
    print('PASS', 'nominal model only' if args.nominal_only else 'nominal and parameter-band models')
if __name__=='__main__':main()

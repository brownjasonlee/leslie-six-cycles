"""Check the archive, then regenerate both interval proofs and the rational audit."""
from pathlib import Path
from hashlib import sha256
from tempfile import TemporaryDirectory
import sys, subprocess
base=Path(__file__).resolve().parent
for line in (base/'SHA256SUMS').read_text().splitlines():
    digest,f=line.split(None,1)
    if sha256((base/f).read_bytes()).hexdigest()!=digest:
        raise ArithmeticError(f+' checksum')
def match(command,f):
    output=subprocess.check_output(command,cwd=base)
    if output!=(base/f).read_bytes():
        raise ArithmeticError(f+' changed, inspect platform or numerical differences')
    print('PASS',f,flush=True)
with TemporaryDirectory(dir=base) as tmp:
    exe=str(Path(tmp)/'six')
    subprocess.run(['clang++','-std=c++17','-O3','-fno-fast-math','-ffp-contract=off',
                    '-Wall','-Wextra','six.cpp','-o',exe],cwd=base,check=True)
    match([exe],'primary.log')
    match([exe,'--refined'],'refined.log')
    match([sys.executable,'-B','audit.py'],'audit.log')

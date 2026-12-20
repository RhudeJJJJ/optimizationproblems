"""GNU C++17 and GMP check. Also compare every coefficient with five NTTs."""
import subprocess, gzip, tempfile
from pathlib import Path
from struct import iter_unpack
from fractions import Fraction

root=Path(__file__).resolve().parent
raw=gzip.decompress((root/'data'/'F.gz').read_bytes())
a=[v for v, in iter_unpack('<Q',raw)]
if len(a)!=989586: raise ValueError('length')
with tempfile.TemporaryDirectory() as work:
    place=Path(work)
    (place/'heights').write_bytes(raw)
    subprocess.run(['g++','-std=c++17','-O3',str(root/'audit.cpp'),'-lgmpxx','-lgmp','-o','audit'],cwd=work,check=True)
    stats=subprocess.check_output(['./audit','heights',str(len(a)),'-'],cwd=work)
s,m,i,count,j,gap=map(int,stats.split())
if s!=sum(a) or count!=1 or gap<=0: raise ValueError('peak')
q=Fraction(2*len(a)*m,s*s)
if not Fraction('1.502640214269640709')<q<Fraction('1.502640214269640710'):raise ValueError('quotient')
print('F stats',stats.decode().strip())
print('Q',q)
print('PASS independent arithmetic for F')

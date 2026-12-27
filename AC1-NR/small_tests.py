from random import Random
from fractions import Fraction
from subprocess import run
r = Random(13417777)
vectors = [[1],[0,1],[42,0,42],[1,1,1,0,1],[1,0,0,0,1,0,0,0,1],[1,1,2],[0,2**80,2**200,0]]
for n in [2,3,5,8,17,29,100,257]:
    for bits in (1,2,7,8,9,23,60,63,64,65,125,179):
        v = [r.randrange(2**bits) for _ in range(n)]
        if any(v): vectors.append(v)
for a in vectors:
    p=run(['./check','--dump'],input=' '.join(map(str,a)),text=True,capture_output=True,check=True)
    c = [0]*(2*len(a)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(a): c[i+j] += x*y
    assert list(map(int,p.stderr.split()))==c
    row=dict(line.split('=',1) for line in p.stdout.splitlines())
    indices=sorted(range(len(c)),key=c.__getitem__, reverse=True)
    assert int(row['peak_index'])==indices[0]
    assert int(row['peak_multiplicity'])==c.count(max(c))
    if len(c)>1:
        assert int(row['second_index'])==indices[1]
        assert int(row['gap'])==max(c)-c[indices[1]]
    q=Fraction(2*len(a)*max(c),sum(a)**2)
    assert Fraction(row['ratio'])==q
    assert 0<=Fraction(row['ceiling_18'])-q<Fraction(1,10**18)
for v in ['','0 0','1 -2','1.5','2 3 x']:
    assert run(['./check'],input=v,text=True,capture_output=True).returncode
print(len(vectors),'valid small vectors cross-checked, plus 5 invalid inputs')

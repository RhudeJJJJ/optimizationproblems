"""Finite exact cross-checks for the two descent lemmas. No numerical packages."""
from itertools import product
from fractions import Fraction


def square(a):
    b=[0]*(2*len(a)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(a):
                b[i+j]+=x*y
    return b


def check(ok):
    if not ok: raise ArithmeticError('failed test')


def test(a):
    n=len(a)
    c=square(a)
    m=max(c)
    N=n-1
    r=10*N**2
    b=[a[i]*(r+sign*(2*N-i)) for i in range(n) for sign in [1,-1]]
    check(min(b)>=0 and all(b[2*i]+b[2*i+1]==2*r*a[i] for i in range(n)))
    check(max(square(b))*100*N*N <= 2*r*r*m*(100*N*N-1))
    if c.count(m)>1:
        return 'tied'
    k=c.index(m)
    rev=lambda i:a[k-i] if 0<=k-i<n else 0
    p=max((i for i in range(n) if a[i]),key=rev)
    q=min(range(n),key=rev)
    g=rev(p)-rev(q)
    if g==0:
        check(k==n-1 and len(set(a))==1)
        p,q=0,n-1
    A=max(a)
    gap=m-max(c[:k]+c[k+1:])
    steps=[Fraction(a[p],2),Fraction(gap,8*A),Fraction(A,8)]
    if g: steps.append(Fraction(g,2))
    for t in (Fraction(1,8*A),min(steps)):
        v=[x*t.denominator for x in a]
        v[p]-=t.numerator
        v[q]+=t.numerator
        cc=square(v)
        check(min(v)>=0 and sum(v)==t.denominator*sum(a))
        check(cc.count(max(cc))==1 and max(cc)==cc[k]<m*t.denominator**2)
    return 'positive' if g else 'constant'


counts={'tied':0,'constant':0,'positive':0}
for n in range(2,8):
    for a in product(range(4),repeat=n):
        if any(a): counts[test(a)]+=1
print('n=2..7, heights 0..3',counts,'total',sum(counts.values()))
check(all(counts.values()))
print('PASS small exact tests')

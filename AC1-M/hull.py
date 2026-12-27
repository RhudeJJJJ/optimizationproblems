"""Exact minimax on the segment from V back to Zwischenstufe. Run after generating *.dat."""
from pathlib import Path
from fractions import Fraction
from decimal import Decimal as D, getcontext
import sys
getcontext().prec=55
n=989586
S=8913398255101964381833
K=2*n-1
def read(name):
    z=Path(name+'.dat').read_bytes()
    assert len(z)==K*18
    return z
z1,z2,z3=map(read,['V-V','V-Zwischenstufe','Zwischenstufe-Zwischenstufe'])
def poly(k):
    pos=18*k
    a,b,c=(int.from_bytes(z[pos:pos+18],'little') for z in (z1,z2,z3))
    return a,2*(b-a),a-2*b+c
def at(p,u,d):
    a,b,c=p
    return (a*d+b*u)*d+c*u*u
def q(v,d):
    return D(2*n*v)/D((d*S)**2)
j=941389
p=poly(j)
assert p[0]==60319549799642520826349052484408128028 and p[1]<0
d=1<<96
# For discovery, find the row attaining the maximum just after the guessed switch.
if len(sys.argv)>1:
    u=int(D(sys.argv[1])*d)
    print(max((at(poly(i),u,d),i) for i in range(K)))
    quit()
h=349872
r=poly(h)
print('polynomials from V toward Zwischenstufe',j,p,h,r,flush=True)
assert r[1]>0 and r[1]+2*r[2]>0
lo=0;hi=d
assert at(p,lo,d)>at(r,lo,d) and at(p,hi,d)<at(r,hi,d)
while hi-lo>1:
    m=(lo+hi)//2
    if at(p,m,d)>at(r,m,d):lo=m
    else:hi=m
assert p[1]*d+2*p[2]*hi<0
low=at(p,hi,d)
top=at(p,lo,d)
print('lo hi d',lo,hi,d,'fraction from V toward Zwischenstufe',D(lo)/d,D(hi)/d,flush=True)
print('Q range',q(low,d),q(top,d),'gain at least',q(p[0]*d*d-top,d),flush=True)
# At any u in [lo,hi], 4*d^2*q_i(u/d) <= 4*max(endpoint values scaled by d^2) + abs(c_i).
other=-1
for i in range(K):
    if i==j or i==h:continue
    f=poly(i)
    v=4*max(at(f,lo,d),at(f,hi,d))+abs(f[2])
    if v>other:other=v;idx=i
print('other row',idx,'strict separation',4*low-other)
assert other<4*low
print('PASS unique optimum on the full segment')

"""Offline integer certificates, 64-bit CPython with the standard C decimal extension."""
from decimal import Decimal as D, localcontext, MAX_PREC, MAX_EMAX, Inexact, Rounded
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
from struct import iter_unpack
from math import isqrt
import gzip,sys

DIR = Path(__file__).resolve().parent
N = 989586
BASE = '29d822ed276e1c23ff824838dfee1ce36c61e07d13530c385920cc164b73a742'
def need(b,why):
    if not b:
        raise ValueError(why)
def data(name,digest,signed=False):
    with gzip.open(DIR/'data'/(name+'.gz'),'rb') as f:
        b=f.read(8*N+1)
    need(len(b)==8*N and sha256(b).hexdigest()==digest,'wrong input '+name)
    return [v for v, in iter_unpack('<q' if signed else '<Q',b)]
def show(r):
    with localcontext() as c:
        c.prec=48
        return str(D(r.numerator)/r.denominator)
def upward(r,d=18):
    j=10**d
    u=-(-r.numerator*j//r.denominator)
    need((u-1)*r.denominator<j*r.numerator<=u*r.denominator,'rounding')
    return str(u//j)+'.'+str(u%j).zfill(d)
def square(a):
    n=len(a)
    need(min(a)>=0 and max(a)>0,'invalid height')
    bound=n*max(a)**2
    w=len(str(bound))
    size=2*n-1
    with localcontext() as c:
        c.prec,c.Emax=MAX_PREC,MAX_EMAX
        c.traps[Inexact]=c.traps[Rounded]=True
        p=D(''.join(str(t).zfill(w) for t in a))
        b=format(p*p,'f')
    need(len(b)<=size*w,'overflow')
    b=b.zfill(size*w)
    total=0
    for j in range(0,len(b),w):
        x=int(b[j:j+w])
        total+=x
        yield x
    need(total==sum(a)**2,'square total')
def score(name,a,keep=False):
    m=second=k=j=-1
    c=[] if keep else None
    for i,x in enumerate(square(a)):
        if keep:
            c.append(x)
        if x>m:
            second,j,m,k=m,k,x,i
        elif x>second:
            second,j=x,i
    n=len(a)
    need(m>second and m==sum(a[i]*a[k-i] for i in range(max(0,k+1-n),min(k+1,n))),'peak')
    s=sum(a)
    r=F(2*n*m,s*s)
    print(name,'cells',n,'S',s,'M',m,'peak',k,'runner-up',j,'gap',m-second)
    print('Q',r,'~',show(r),'upper',upward(r),flush=True)
    return r,c
def uniform(c,q):
    # All even coefficients except for a single critical adjacent pair are
    # excluded on [-1/728102, 1/728102] by their summed deficits.
    m=max(c)
    crit=1194138
    u,v=c[crit],c[crit-1]
    need(0<u<v<m,'orientation')
    d=2*m-u-v
    second=min(2*m-c[i]-c[i-1] for i in range(1,len(c)) if i!=crit)
    second=min(second,2*m-c[0],2*m-c[-1])
    need(second*(728102-1)**2>4*m,'second pair')
    A=2*m+u+v
    b=v-u
    def poly(t): return A*t*t-2*b*t-d
    need(poly(F(1,728103))<0<poly(F(1,728102)),'root bracket')
    need(F(b,u+v)<F(1,728103),'increasing even envelope')
    def odd(t): return q*(1-t*t)
    def even(t): return q*F(1,2*m)*(u*(1+t)**2+v*(1-t)**2)
    down=even(F(1,728102))
    up=odd(F(1,728103))
    need(down<up,'integer optimum')
    scale=10**40
    a=(b*scale+isqrt((b*b+A*d)*scale**2))//A
    lo,hi=F(a,scale),F(a+1,scale)
    need(poly(lo)<=0<poly(hi),'irrational optimum bracket')
    need(odd(hi)<odd(lo)<down,'ordering')
    print('critical pair',crit-1,crit,'deficits',m-v,m-u,'next summed deficit',second)
    print('R=728103 odd peak',show(up))
    print('R=728102 even peak',show(down),'gain',show(q-down))
    print('optimal t in [',show(lo),',',show(hi),')')
    print('optimal Q in (',show(odd(hi)),',',show(odd(lo)),']')
    return odd(hi),odd(lo)

def pareto(c):
    # A pair whose two entries are both below h is dominated.
    h=max(min(c[i],c[i+1]) for i in range(len(c)-1))
    candidates=[(0,c[0]),(c[-1],0)]
    candidates.extend((c[i],c[i+1]) for i in range(len(c)-1)
                      if c[i]>=h or c[i+1]>=h)
    best=-1
    front=[]
    for x,y in sorted(candidates,reverse=True):
        if y>best:
            front.append((x,y))
            best=y
    return front
def profile(c,q,name):
    new=name=='J'
    path=DIR/'data'/('b.txt' if new else 'profile.txt')
    digest='8b6b871719752f5c0d5f4f170e5813126ada9fc5ab09dc4fd0ef5170bbf3b2b0' if new else 'bb2881a7c26ca0f6e1b761d6d02f4e67044d19ebff62e488231b426f5e5eb6db'
    need(sha256(path.read_bytes()).hexdigest()==digest,'profile digest')
    b=list(map(int,path.read_text().split()))
    l=len(b)
    need(l==4096 and min(b)>0 and sum(b)==4096*10**15+2*int(new),'profile')
    d=[0]+list(square(b))+[0]
    pairs=pareto(c)
    need(len(pairs)==(23 if new else 42),'frontier')
    best=adj=0
    for i,(x,y) in enumerate(pairs):
        vals=[x*d[l+r]+y*d[r] for r in range(l+1)]
        peak=max(vals)
        if peak>best:
            k,r0,best=i,vals.index(peak),peak
        adj=max(adj,max(min(a,b) for a,b in zip(vals,vals[1:])))
    pos=next(i for i in range(len(c)-1) if c[i]==pairs[k][0] and c[i+1]==pairs[k][1])
    need(0<r0<l,'endpoint')
    f=q*F(l,max(c)*sum(b)**2)
    result=f*best
    cap=f*(best-adj)
    print(name,'cells',2*N*l,'profile sum',sum(b),'frontier',len(pairs))
    print('peak pair',pos,pos+1,'phase',r0,'index',(pos+1)*l+r0-1)
    print('M',best,'adjacent floor',adj,'gap',best-adj)
    print('Q',result,'~',show(result),'upper',upward(result))
    print('profile gain',show(q-result),'further common-profile cap',show(cap))
    lo,hi=('1.502640214129079530','1.502640214129079531') if new else ('1.502640244451308521','1.502640244451308522')
    need(F(lo)<result<F(hi),name)
    need(0<=cap<F(17 if new else 14,10**25),'further profile cap')
    guaranteed=result/(100*(2*N*l-1)**2)
    need(guaranteed>F(228,10**24),'universal split')
    print('guaranteed heterogeneous gain on',name,show(guaranteed),flush=True)
    return result

def split(a,d):
    b=[]
    for h,v in zip(a,d,strict=True):
        need(abs(v)<=h,'negative child')
        b.extend((h+v,h-v))
    need(sum(b)==2*sum(a) and max(b)<2**64,'split mass or range')
    return b
def compare_W():
    a=split(data('B','6f3f2d58d0c4da319f759e117b7bcf95662c2932e0f103d92e8fa78a8db03d89'),
            data('DB','0af93b1e0ede8260bdaedb18a072024b06a22b31c12cb356d00f1dea69689968',True))
    q,c=score('Z',a,True)
    return profile(c,q,'W')

def eliminate(a,c):
    import tempfile,subprocess
    from struct import pack
    with tempfile.TemporaryDirectory() as d:
        path=Path(d)
        (path/'y').write_bytes(pack('<%dQ'%N,*a))
        with (path/'c').open('wb') as f:
            for j in range(0,len(c),32768):
                f.write(b''.join(v.to_bytes(16,'little') for v in c[j:j+32768]))
        subprocess.run(['g++','-std=c++17','-O3',str(DIR/'eliminate.cpp'),'-o','eliminate'],cwd=d,check=True)
        subprocess.run(['./eliminate','y','c'],cwd=d,check=True)

def transfers():
    from struct import pack
    a=data('Y',BASE)
    y,c=score('Y',a,True)
    low,high=uniform(c,y)
    p,q=584266,31115
    i,j=891063,350234
    def h(k): return a[k] if 0<=k<N else 0
    def slope(k): return 2*(h(k-p)-h(k-q))
    u,v=slope(i),slope(j)
    need(u>0>v and not {i,j}&{2*p,p+q,2*q},'linear pieces')
    r=F(c[i]-c[j],u-v)
    t=r.numerator//r.denominator
    need(t==4580971992 and 0<t<r<a[p],'bracket')
    T=c[i]-t*u
    need(c[j]-(t+1)*v>T,'integer rounding')
    E=c[i]-u*r
    need(E==c[j]-v*r,'intersection')
    # Evaluate ALL coefficients at the real optimum and at the integer optimum.
    s,d=r.numerator,r.denominator
    kmax=E*d*d
    need(kmax.denominator==1,'scaled maximum')
    kmax=int(kmax)
    ar,ai=[],[]
    for k,b in enumerate(c):
        slope_k=slope(k)
        w=int(k==2*p)+int(k==2*q)-2*int(k==p+q)
        value=b*d*d-slope_k*s*d+w*s*s
        vint=b-slope_k*t+w*t*t
        need(value<=kmax and vint<=T,'larger peak')
        if value==kmax: ar.append(k)
        if vint==T: ai.append(k)
    need(ar==[j,i] and ai==[i],'ties')
    b=a.copy()
    b[p]-=t
    b[q]+=t
    need(min(b)>=0 and sum(b)==sum(a),'transfer')
    print('integer witness sha256',sha256(pack('<%dQ'%N,*b)).hexdigest())
    scale=F(2*N,sum(a)**2)
    real_q,integer_q=scale*E,scale*T
    print('p q',p,q,'a[p] a[q]',a[p],a[q])
    print('linear pieces',i,c[i],u,j,c[j],v)
    print('real optimum t',r,'~',show(r),'active',ar)
    print('real Q',real_q,'~',show(real_q),'gain',show(y-real_q))
    print('integer optimum t',t,'T',T,'active',ai)
    print('integer Q',integer_q,'~',show(integer_q),'gain',show(y-integer_q))
    need(real_q<integer_q<low<high<y,'split comparison')
    print('ratio to common split at least',show((y-integer_q)/(y-low)),flush=True)
    eliminate(a,c)
    print('PASS globally optimal real and integer one-pair transfers')
def final():
    a=data('F','cff44efbaae42fa963028ec891a91a1d5f53501d93458f44d35eef591da0b9cf')
    q,_=score('F',a)
    need(F('1.502640214269640709')<q<F('1.502640214269640710'),'F endpoint')
    d=data('DF','6243c061107cf4e099ca03c174b63b70d3bbe1740bb24a2cf4c188a18f0cccc2',True)
    g,c=score('G',split(a,d),True)
    need(F('1.502640214135758724')<g<F('1.502640214135758725'),'G endpoint')
    j=profile(c,g,'J')
    print('F minus G',show(q-g))
    need(j<g<q,'ordering')
    print('PASS final bound',flush=True)
    return q,j

def run():
    task=sys.argv[1:] or ['all']
    if task==['final']:
        final()
    elif task==['transfer']:
        transfers()
    elif task==['all']:
        f,j=final()
        w=compare_W()
        need(f<w,'previous bound')
        print('W minus F',show(w-f),'W minus J',show(w-j),flush=True)
        transfers()
        print('PASS all certificates')
    else:
        raise SystemExit('usage: python3 -I check.py [final|transfer|all]')

if __name__=='__main__':
    run()

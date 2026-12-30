from itertools import product
from math import prod
from pathlib import Path
import sys
dir=Path('daten/rahmen/l3')
def gl(b,q=2):return prod(q**b-q**j for j in range(b))
def xor(xs):
    z=0
    for a in xs:z^=a
    return z
def act(g,x):
    return xor(a for j,a in enumerate(g) if x>>j&1)
def compose(x,y):return tuple(act(x,k) for k in y)
def diagonal(*blocks):
    a=()
    for b in blocks:a+=tuple(x<<len(a) for x in b)
    return a
def types(p):
    # primitive Polynome über F2
    pol={3:7,5:19,7:11,17:285}[p]
    f=pol.bit_length()-1
    t=1; log=[]
    for i in range((1<<f)-1):
        log.append(t)
        t*=2
        if t>>f:t^=pol
    assert t==1 and len(set(log))==len(log)
    irr=[]
    for i in range(1,p):
        if not any(i in a for a in irr):irr.append([i*2**j%p for j in range(f)])
    assert all(len(set(a))==f for a in irr)
    return f,log,irr
def multiplicities(p,maximum):
    f,l,o=types(p)
    for t in product(range(1+maximum//f),repeat=len(o)):
        if sum(t)*f<=maximum:yield t
def perm(p,a):
    o=types(p)[2]
    return tuple(next(j for j,s in enumerate(o) if x[0]*a%p in s) for x in o)
def canonical(p,t):return not any(tuple(t[i] for i in perm(p,a))>t for a in range(1,p))
def module(p,t):
    f,lg,irr=types(p)
    q=2**f;d=f*sum(t)
    def mul(i):return tuple(lg[(i+j)%(q-1)] for j in range(f))
    z=diagonal(*(mul((q-1)//p*irr[j][0]) for j,x in enumerate(t) for _ in range(x)))
    size=prod(gl(x,q) for x in t)
    gens=[];unit=tuple(1<<j for j in range(d))
    def block(i):return f*sum(t[:i])
    for i,b in enumerate(t):
        if not b:continue
        r=block(i)
        def new(mat):
            g=list(unit);g[r:r+len(mat)]=[x<<r for x in mat];gens.append(tuple(g))
        new(mul(1))
        if b>1:
            new(tuple(1<<((u+f)%(f*b)) for u in range(f*b)))
            new(tuple((1+(1<<f))<<u for u in range(f)))
    autos={}
    for a in range(1,p):
        pi=perm(p,pow(a,-1,p))
        if any(t[i]!=t[j] for i,j in enumerate(pi)):continue
        g=[]
        for i,j in enumerate(pi):
            s=irr[i].index(a*irr[j][0]%p)
            for k in range(t[i]):
                g.extend(lg[(u*(1<<s))%(q-1)]<<(block(j)+k*f) for u in range(f))
        w=unit
        for _ in range(a):w=compose(z,w)
        assert compose(g,z)==compose(w,g)
        autos[a]=tuple(g)
    return z,size,gens,autos
if __name__=='__main__':
    cap=int(sys.argv[1])
    if cap!=10: raise ValueError("L3 benoetigt genau cap=10")
    with (dir/'norm.in').open('w') as f:
        for p in (3,5,7,17):
            for t in multiplicities(p,cap):
                if not any(t):continue
                z,size,G,A=module(p,t)
                print(p,*t,len(z),size*len(A),*z,*[u for g in G+list(A.values()) for u in g],file=f)

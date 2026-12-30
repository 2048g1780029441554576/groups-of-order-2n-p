"""Klasse 2 durch Rangzerlegung und e=1 durch Radikalrechnung."""
from steuer import *
from math import prod
from functools import cache
sys.path.insert(0,'basis4096/basis2048')
from zentral.zentral import (types,centralizer,matrix,symmetric,quotient,rank,act,compose,unit,evaluate)
def exact(a,b):
    v,r=divmod(a,b)
    assert r==0 and v>=0
    return v
@cache
def gl(d):return prod(2**d-2**i for i in range(d))
@cache
def classes(d):return tuple(types(d))
@cache
def quotients(t):
    # # Quotienten vom Typ s ist # Einbettungen s -> t / |Aut(s)|.
    a,_=matrix(t)
    return tuple((s,exact(x,centralizer(s))) for s,x in inject(a,len(a)-1) if x)
def inject(a,k):
    @cache
    def nullities(f,m):
        u=evaluate(f,a);v=u
        for _ in range(m-1):v=compose(v,u)
        return len(a)-rank(v)
    cnt={}
    for size in range(k+1):
        for t in classes(size):
            h=1<<sum(nullities(f,m) for f,p in t for m in p)
            cnt[t]=h-sum(c*cnt[s] for s,c in quotients(t))
            assert cnt[t]>=0
    return cnt.items()
@cache
def class2(d,e):
    if e==1:return 1
    k=e-1; mass=ans=0
    for t in classes(d):
        w=exact(gl(d),centralizer(t))
        mass+=w
        g,_=matrix(t)
        S=symmetric(g)
        for l in range(1,1<<d):
            if act(g,l)!=l:continue
            u=quotient(S,l)
            ans+=w*sum(exact(x,centralizer(s)) for s,x in inject(u,k)
                       if sum((f.bit_length()-1)*sum(p) for f,p in s)==k)
    assert mass==gl(d)
    return exact(ans,mass)
def cyclic(d,c,j):
    assert c>=2 and j>=2
    if j>c:return 0
    if c==j:return 1
    m=d-1
    total=0
    for r in range(m//2+1):
        b=m-2*r
        total+=(1+(r>0))*(1+(b>0))+(b>0)*(2+(b>1))
    return total
if __name__=='__main__':
    for n in range(2,int(sys.argv[1])+1):
        v=soll(n,2)
        for p in profile(n):
            if len(p)!=2:continue
            x=class2(*p)
            if v:assert x==v.get(name(p),0),(p,x,v)
            print(n,name(p),x,flush=True)

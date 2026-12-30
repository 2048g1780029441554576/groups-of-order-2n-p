from module import *
from collections import Counter,defaultdict
from functools import lru_cache as memo
from ast import literal_eval
def ident(d):return tuple(1<<j for j in range(d))
def parts(a,b):
    if not a:yield ()
    for i in range(1,min(a,b)+1):
        for v in parts(a-i,i):yield (i,)+v
def eins(p,n,j):
    m=2**j
    if (p-1)%m:return
    r=next(i for i in range(1,p) if pow(i,m,p)==1 and (m==1 or pow(i,m//2,p)!=1))
    f=types(p)[0]
    for t in multiplicities(p,n-j):
        if not any(t) or not canonical(p,t) or tuple(t[i] for i in perm(p,r))!=t:continue
        a=n-j-sum(t)*f
        yield n-j,a,sum(1+len(set(l)-{m}) for l in parts(a,m))
GL={}
for line in Path('daten/rahmen/m4/vertreter.txt').read_text().splitlines():
    key,s=line.split(' := ')
    GL[key[4:]]=literal_eval(s)
def load():
    global M
    M={}
    with (dir/'paar.norm').open() as r:
        for p in (3,5,7,17):
            for t in multiplicities(p,10):
                z,o,_,A=module(p,t)
                cls=defaultdict(list)
                if any(t):
                    key,k=next(r).split()
                    assert key=='P'
                    for _ in range(int(k)):
                        a,w,*g=map(int,next(r).split())
                        assert a in A and len(g)==len(z)
                        cls[a].append((w,tuple(g)))
                else:
                    for a in A:cls[a].append((1,()))
                assert all(sum(x for x,g in cls[a])==o for a in A)
                M[p,t]=(z,o,tuple(A),cls)
        assert not r.read()
@memo(None)
def lin(a):
    cl=list(zip(GL['weights'+str(a)],map(tuple,GL['matrices'+str(a)])))
    assert gl(a)==sum(x for x,g in cl)
    return cl
@memo(None)
def sym(g):
    d=len(g)
    pairs=[(i,j) for i in range(d) for j in range(i,d)]
    def val(x):
        return sum(1<<k for k,(i,j) in enumerate(pairs) if x>>i&x>>j&1)
    return tuple(val(g[i]) if i==j else val(g[i]^g[j])^val(g[i])^val(g[j]) for i,j in pairs)
@memo(None)
def matrix(g,h):
    e=len(h)
    return tuple((x<<(len(g)*j)) ^ (sum(1<<(len(g)*k) for k,v in enumerate(h) if v>>j&1)<<i)
                 for j in range(e) for i,x in enumerate(g))
def hom(R,S):
    piv=[0]*(len(R)+1);m=len(R)
    for L in (R,S):
        for x in L:
            while x:
                k=x.bit_length()
                if not piv[k]:
                    piv[k]=x;m-=1;break
                x^=piv[k]
    return 1<<m
@memo(None)
def images(p,a,cap):
    out=[]
    for t in multiplicities(p,cap):
        z,o,K,C=M[p,t]
        if a not in K:continue
        for b in range(cap+1-len(z)):
            typ=(b,)+t
            if not any(typ):continue
            u=ident(len(z));zs=set()
            for h in range(1,p):
                u=compose(z,u)
                if h in K:zs.add(diagonal(ident(b),u))
            hs=[(w*v,diagonal(g,h)) for v,g in lin(b) for w,h in C[a]]
            out.append((b+len(z),typ,zs,hs,gl(b)*o*len(zs)))
    return sorted(out)
def zwei(p,d,cap):
    for t in multiplicities(p,d):
        if not any(t) or not canonical(p,t):continue
        s,o,K,C=M[p,t];b=d-len(s);z=sym(diagonal(ident(b),s))
        count=Counter()
        for a in K:
            for w,g0 in lin(b):
                for v,g1 in C[a]:
                    g=sym(diagonal(g0,g1))
                    prev={(0,)*(len(t)+1):1}
                    for e,y,zs,hs,den in images(p,a,min(cap,d*(d+1)//2)):
                        k=sum(val*hom(matrix(z,r),matrix(g,h)) for r in zs for val,h in hs)
                        assert k%den==0
                        k=k//den-sum(x for u,x in prev.items() if all(i<=j for i,j in zip(u,y)))
                        assert k>=0
                        prev[y]=k
                        count[e,y[0]]+=w*v*k
        for (e,i),k in count.items():
            den=o*gl(b)*len(K)
            assert k%den==0
            if k:yield e,b,i,k//den
def run(lo,hi,filename,prime=0):
    if not (2<=lo<=hi<=11) or prime not in (0,3,5,7,17) or (hi>10 and prime!=3):
        raise ValueError("n=11 nur p=3, keine Freigabe für weitere Indizes von p=5,17")
    load()
    results=Counter()
    for p in ((prime,) if prime else (3,5,7,17)):
        for n in range(lo,hi+1):
            for j in range(5):
                for d,b,value in eins(p,n,j):results[n,p,1<<j,str(d),str(b)]+=value
        for d in range(2,hi):
            if d<types(p)[0]:continue
            for e,b,i,value in zwei(p,d,hi-d):
                if lo<=d+e:results[d+e,p,1,f'{d},{e}',f'{b},{i}']+=value
    with (dir/filename).open('w') as f:
        for k,v in sorted(results.items()):print(*k,v,file=f)
if __name__=='__main__':run(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3],int(sys.argv[4]) if len(sys.argv)>4 else 0)

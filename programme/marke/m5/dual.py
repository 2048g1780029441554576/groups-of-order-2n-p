"""Klasse 3 mit dim(Q/E) <= 1. Duale Fixpunktformel ohne Schleife über h-Räume."""
import sys
from itertools import product,combinations
from functools import cache
from pathlib import Path
from kontrolle import D,ref
sys.path.insert(0,'programme/marke')
from m3_klein import birk,divide,rank,act,quotient,symmetric,profile
from klasse2_birkhoff import bits
from k3_schicht import kernel,transpose

def par(x):return x.bit_count()&1

@cache
def stable(g,h):
    return birk(g,h) if 0<=h<=len(g) else 0
def project(y,b):
    k=b.bit_length()-1
    if y>>k&1:y^=b
    return (y&((1<<k)-1))|((y>>(k+1))<<k)
def weights(R,h,y):
    if not y:return stable(R,h)
    return stable(quotient(R,y),h-1)

class Space:
    def __init__(self,d,E):
        self.d=d;self.e=e=len(E);self.E=E
        self.u=tuple(1<<i for i in range(d))
        self.pts=[(i,i) for i in range(d)]+list(combinations(range(d),2))
        D=len(self.pts)
        self.index={a:i for i,a in enumerate(self.pts)}
        self.v=tuple(1<<j for j in range(e))
        self.coords={act(E,x):x for x in range(1<<e)}
        assert len(self.coords)==1<<e and D-e in (0,1)
        self.rel=transpose(E,D)
        ann=kernel(transpose(E,D))
        assert len(ann)==D-e
        self.f=ann[0] if ann else 0
        # Unknown B_1,...,B_d,S are rows on W. Use the polar identity
        # on all x in V, y a basis vector, to build T.
        eq=[]
        for x in range(1<<d):
            a=self.q(x)
            for i,y in enumerate(self.u):
                b=self.q(x^y)^a^self.q(y)
                val=(a<<(i*e))^(b<<(d*e))
                for j in bits(x):val^=b<<(j*e)
                eq.append(val)
        self.T=kernel(transpose(eq,(d+1)*e))
        self.back={act(self.T,x):x for x in range(1<<len(self.T))}
        self.beta=[(l,self.coords[l]) for l in range(1,1<<d) if l in self.coords]
        self.shift=[self.shear(y) for y in self.T]
    def q(self,x):
        a=0
        for k,(i,j) in enumerate(self.pts):
            if (x>>i)&(x>>j)&1:a^=self.rel[k]
        return a
    def coordsT(self,y,i):return (y>>(i*self.e))&((1<<self.e)-1)
    def row(self,y,v):
        b=0
        for i in bits(v):b^=self.coordsT(y,i)
        return b
    def shear(self,t):
        out=0
        for k in bits(self.f):
            i,j=self.pts[k]
            if i==j:out^=(self.coordsT(t,self.d)^self.coordsT(t,i))<<(i*self.e)
            else:out^=(self.coordsT(t,i)<<(j*self.e))^(self.coordsT(t,j)<<(i*self.e))
        return out
    def square(self,t,g,a):
        # Addition in the central extension of W, with chosen lifts.
        S=self.coordsT(t,self.d)
        def add(m,n):
            u,v=m;x,y=n
            return u^x,v^y^par(u&x&S)
        def B(x,w):return par(self.row(t,x)&w)
        @cache
        def r(x):
            if x.bit_count()<=2:return self.q(x),0
            j=x.bit_length()-1;b=1<<j;u=x^b
            prev=0;p=(0,0)
            for i in bits(u):
                v=1<<i;l=self.rel[self.index[i,j]]
                h=par(self.q(v)&self.q(b)&S)^par((self.q(v)^self.q(b))&l&S)^B(v,l)
                p=add(p,(l,h^B(prev,l)));prev^=v
            w,c=add(add(r(u),r(b)),p)
            assert w==self.q(x)
            return w,c^B(u,p[0])
        def val(i,j):
            x=(1<<i)|(1<<j);y=act(g,x);w,c=r(y)
            old=(0,0)
            for l in bits(self.q(x)):old=add(old,(a[l],0))
            assert w==old[0]
            c^=old[1]
            if i!=j:
                l=0
                for u in bits(g[i]):
                    for v in bits(g[j]):
                        if u>=v:l^=self.rel[self.index[v,u]]
                c^=par(S&l)^B(y,l)
            return c
        out=0
        for k in bits(self.f):
            i,j=self.pts[k]
            out^=val(i,j)
            if i!=j:out^=val(i,i)^val(j,j)
        return out
    def compute(self,h):
        d,e=self.d,self.e
        count=total4=total8=0
        for g in product(range(1,1<<d),repeat=d):
            if rank(g)!=d:continue
            gg=transpose(g,d)
            q=symmetric(gg)
            aa=[self.coords.get(act(q,x)) for x in self.E]
            if None in aa:continue
            count+=1
            marks=[(l,b) for l,b in self.beta if act(gg,l)==l]
            if not marks:continue
            a=transpose(aa,e)
            def change(t):
                v=act(aa,self.coordsT(t,d))<<(d*e)
                for i,x in enumerate(g):v^=act(aa,self.row(t,x))<<(i*e)
                return self.back[v]
            R=tuple(map(change,self.T));assert rank(R)==len(R)
            corrections=tuple(self.square(t,g,a) for t in self.T)
            for l,beta in marks:
                b=self.back[beta<<(d*e)]
                F=quotient(R,b)
                total4+=stable(R,h)
                total8+=stable(F,h-1)
                if not self.f:continue
                carry=0
                for k in bits(self.f):carry^=((self.rel[k]&beta).bit_count()>>1)&1
                u=beta&-beta
                s=sum((u<<(i*e)) for i,x in enumerate(g) if (x&l).bit_count()&2)
                # All y annihilating the fixed-mark shear space, with
                # (R-I)y in the distinguished line b.
                def test(y):
                    val=0
                    for i in range(d):
                        v=self.coordsT(y,i)
                        if v&u:v^=beta
                        val^=v<<(i*e)
                    return val
                ker=kernel(tuple(test(s0)|(project(x^(1<<i),b)<<(d*e))
                                 for i,(s0,x) in enumerate(zip(self.shift,R))))
                for i in range(1,1<<len(ker)):
                    y=act(ker,i)
                    t=act(R,y)^y
                    assert t in (0,b)
                    sign=act(corrections,y)^par(s&act(self.shift,y))
                    if not t:total4+=(-1)**sign*weights(R,h,y)
                    if y<(y^b):
                        total8+=(-1)**(sign^(carry if t else 0))*weights(F,h-1,project(y,b))
        return count,divide(total4,count),divide(total8,count)

def run(n,probe=False):
    wanted=[p for p in profile(n) if len(p)==3 and p[1]>=2 and p[0]*(p[0]+1)//2-p[1]<=1]
    result={}
    for d,e,h in wanted:
        p=f'{d}{e}{h}'
        src=D.parent/'m3_neun' if d+e==9 else Path('basis4096/basis2048/eltern/klein.txt')
        a=b=0
        for line in src.read_text().splitlines():
            size,i,r,*E=map(int,line.split())
            if (size,r)!=(d+e,d):continue
            X=Space(d,E)
            if not X.beta or len(X.T)<h:continue
            w,x,y=X.compute(h)
            print(p,i,w,x,y,flush=True)
            result[p,i]=(w,x,y)
            a+=x;b+=y
            if probe:return
        if n<=10:
            assert (a,b)==(ref(n)[p,2],ref(n)[p,3]),(n,p,a,b)
    if n==11:
        ids={(z[0],int(z[1])):tuple(map(int,z[2:])) for z in map(str.split,(D/'d11.txt').read_text().splitlines()) if tuple(map(int,z[0])) in wanted}
        assert result==ids,(result,ids)
if __name__=='__main__':
    assert __debug__
    for n in sys.argv[1:]:run(abs(int(n)),int(n)<0)

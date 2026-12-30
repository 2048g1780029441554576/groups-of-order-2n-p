"""Koordinator-Weg. Liefert Zentralisator, Markenzahl und Birkhoff-Koeffizienten pro Klasse."""
from fractions import Fraction
from functools import lru_cache
def deg(a):return a.bit_length()-1
def pmul(a,b):
    r=0
    while b:
        if b&1:r^=a
        a<<=1;b>>=1
    return r
def pdivmod(a,b):
    q=0;d=deg(b)
    while a and deg(a)>=d:s=deg(a)-d;q|=1<<s;a^=b<<s
    return q,a
@lru_cache(None)
def irr(n):
    return tuple(f for f in range(1<<n,2<<n) if all(pdivmod(f,g)[1] for k in range(1,n//2+1) for g in irr(k)))
def parts(n,m=None):
    if m is None:m=n
    if n==0:yield ();return
    for i in range(min(n,m),0,-1):
        for r in parts(n-i,i):yield (i,)+r
def conj(l):return [sum(x>i for x in l) for i in range(l[0])] if l else []
def klassen(d):
    F=[f for k in range(1,d+1) for f in irr(k) if f!=2]
    def rec(i,rest):                           # nächster vorkommender Faktor F[j], j>=i
        if rest==0:yield ();return
        for j in range(i,len(F)):
            g=deg(F[j])
            if g>rest:return                  # F nach Grad sortiert
            for m in range(1,rest//g+1):
                for r in rec(j+1,rest-m*g):
                    for l in parts(m):yield ((F[j],l),)+r
    return rec(0,d)
def zentral(c):
    z=1
    for f,l in c:
        q=2**deg(f);e=sum(x*x for x in conj(l));v=Fraction(q**e)
        for i in set(l):
            for j in range(1,l.count(i)+1):v*=1-Fraction(1,q**j)
        z*=v
    assert z.denominator==1;return int(z)
def matrix(c,d):                               # Bild von x_i als Bitmaske
    M=[];o=0
    for f,l in c:
        for k in l:
            p=1
            for _ in range(k):p=pmul(p,f)
            n=deg(p)
            for i in range(n-1):M.append(1<<(o+i+1))
            M.append((p&((1<<n)-1))<<o);o+=n
    assert len(M)==d;return M
def sym2(M,d):
    ix={};k=0
    for i in range(d):
        for j in range(i,d):ix[i,j]=k;k+=1
    R=[]
    for i in range(d):
        for j in range(i,d):
            v=0
            for a in range(d):
                if M[i]>>a&1:
                    for b in range(d):
                        if M[j]>>b&1:v^=1<<ix[min(a,b),max(a,b)]
            R.append(v)
    return R
def app(M,v):
    r=0
    while v:
        b=v&-v;r^=M[b.bit_length()-1];v^=b
    return r
def mm(A,B):return [app(B,x) for x in A]
def rang(M):
    P={}
    for v in M:
        while v:
            h=v.bit_length()
            if h in P:v^=P[h]
            else:P[h]=v;break
    return len(P)
def poly(M,f):
    n=len(M);R=[0]*n
    for i in range(deg(f),-1,-1):
        R=mm(R,M)
        if f>>i&1:R=[x^(1<<k) for k,x in enumerate(R)]
    return R
def ordnung_faktoren(c):
    # Eigenwerte auf Sym^2 sind Produkte zweier Eigenwerte: Grad teilt kgV zweier Grade bzw. ist deren Teiler
    g={deg(f) for f,_ in c};from math import lcm
    D=set()
    for a in g:
        for b in g:
            L=lcm(a,b);D|={t for t in range(1,L+1) if L%t==0}
    return sorted(D)
def teiler(M,grade):
    """irreduzible Faktoren des Minimalpolynoms mit Vielfachheitstyp, über Minimalpolynome von Vektoren (Krylov)"""
    n=len(M);erg=[];fertig=0;kand=set()
    basis=[]
    red={}
    def span_add(v):
        while v:
            h=v.bit_length()
            if h in red:v^=red[h]
            else:red[h]=v;return True
        return False
    for s in range(n):
        v=1<<s
        w=v
        for h in sorted(red,reverse=True):
            if w>>(h-1)&1:w^=red[h]
        if not w:continue
        P={};x=v;k=0
        while True:                            # Minimalpolynom von v
            y=x;t=1<<k
            while y:
                h=y.bit_length()
                if h in P:y^=P[h][0];t^=P[h][1]
                else:P[h]=(y,t);break
            if not y:break
            span_add(x);x=app(M,x);k+=1
        kand|=faktoren(t)
    return kand
@lru_cache(None)
def faktoren(p):
    F=set()
    def powmod(e,f):                           # t^(2^e) mod f
        r=2
        for _ in range(e):r=pdivmod(pmul(r,r),f)[1]
        return r
    def gcd(a,b):
        while b:a,b=b,pdivmod(a,b)[1]
        return a
    k=1
    while deg(p)>0:
        if 2*k>deg(p) and k>1 and False:break
        g=gcd(p,(powmod(k,p)^2) if deg(p)>1 else p)
        if deg(p)==1:g=p
        if deg(g)>0:
            for f in split(g,k):
                F.add(f)
                while True:
                    q,r=pdivmod(p,f)
                    if r:break
                    p=q
        k+=1
    return frozenset(F)
def split(g,k):
    import random
    rnd=random.Random(g)
    if deg(g)==k:return [g]
    def gcd(a,b):
        while b:a,b=b,pdivmod(a,b)[1]
        return a
    while True:
        a=rnd.randrange(2,1<<deg(g));s=0;x=a
        for _ in range(k):s^=x;x=pdivmod(pmul(x,x),g)[1]
        h=gcd(g,pdivmod(s,g)[1])
        if 0<deg(h)<deg(g):return split(h,k)+split(pdivmod(g,h)[0],k)
@lru_cache(None)
def gauss(n,k,q):
    if k<0 or k>n:return 0
    a=b=1
    for i in range(k):a*=q**(n-i)-1;b*=q**(i+1)-1
    assert a%b==0
    return a//b
@lru_cache(None)
def unter(lam,q):                              # lam = konjugierter Typ (Spaltenlängen); Anzahl Untermoduln je Länge
    N=sum(lam);r=len(lam);tab={}
    @lru_cache(None)
    def rec(i,vor):                            # mu_i<=vor ; liefert dict Länge->Anzahl für Spalten i..r-1 mit mu_{i-1}=vor
        if i==r:return {0:1}
        out={}
        for m in range(min(vor,lam[i])+1):
            nxt={0:1} if m==0 else None
            for m2,sub in ([(0,{0:1})] if m==0 else [(None,None)]):
                pass
            for L,z in stufe(i,m).items():out[L]=out.get(L,0)+z
        return out
    @lru_cache(None)
    def stufe(i,m):                            # Spalte i hat genau mu_i=m
        out={}
        for m2 in (range(min(m,lam[i+1])+1) if i+1<r else [0]):
            f=q**(m2*(lam[i]-m))*gauss(lam[i]-m2,m-m2,q)
            for L,z in (stufe(i+1,m2).items() if i+1<r else {0:1}.items()):out[L+m]=out.get(L+m,0)+f*z
        return out
    out={}
    for m in range(lam[0]+1):
        for L,z in stufe(0,m).items():out[L]=out.get(L,0)+z
    return [out.get(i,0) for i in range(N+1)]
def beitrag(a):
    c,d,es=a;S=sym2(matrix(c,d),d);D=len(S);pol=[1]
    tot=0
    for f in teiler(S,None):
        g=deg(f);A=poly(S,f);B=A;k=[D-rang(A)]
        while True:
            B2=mm(B,A);r=D-rang(B2)
            if r==k[-1]:break
            k.append(r);B=B2
        typ=[k[0]]+[k[i]-k[i-1] for i in range(1,len(k))]
        assert all(x%g==0 for x in typ);typ=tuple(x//g for x in typ);tot+=g*sum(typ)
        u=unter(typ,2**g);neu=[0]*(len(pol)+g*(len(u)-1))
        for i,x in enumerate(pol):
            if x:
                for j,y in enumerate(u):neu[i+g*j]+=x*y
        pol=neu
    assert tot==D,(c,tot,D)
    z=zentral(c);w=2**sum(len(l) for f,l in c if f==3)-1
    return z, w, [pol[e] for e in es]

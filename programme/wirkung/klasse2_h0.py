"""Gegenrechnung H_0, p=3, Klasse 2 (Profile (d,e)): Burnside über GL_a(2) x GammaL_b(4) auf sigma-stabilen Teilräumen von S^2(V*).
Unabhängig von wirkung.cpp (keine Bahnen, keine Überlagerungsgruppen). Aufruf: klasse2_h0.py n [n ...]"""
import sys,itertools
from fractions import Fraction
from functools import lru_cache
from multiprocessing import get_context
# F4 = {0,1,w,w+1} als 0,1,2,3
M4=[[0]*4,[0,1,2,3],[0,2,3,1],[0,3,1,2]];INV4=[0,1,3,2]
def tr(p):
    p=list(p)
    while p and p[-1]==0:p.pop()
    return tuple(p)
def pmul(a,b):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):r[i+j]^=M4[x][y]
    return tuple(r)
def pmod(a,b):
    a=list(a);n=len(b)-1
    while len(a)>n:
        c=a[-1]
        if c:
            for i in range(n+1):a[len(a)-1-n+i]^=M4[c][b[i]]
        a.pop()
    return tr(a)
@lru_cache(None)
def irr(q,n): # normierte irreduzible Polynome vom Grad n über F_q (q=2,4), Koeffizienten aufsteigend
    return tuple(f for c in itertools.product(range(q),repeat=n) for f in [c+(1,)] if all(pmod(f,g) for k in range(1,n//2+1) for g in irr(q,k)))
def parts(n,m=None):
    if m is None:m=n
    if n==0:yield ();return
    for i in range(min(n,m),0,-1):
        for r in parts(n-i,i):yield (i,)+r
def konj(l):return [sum(x>i for x in l) for i in range(l[0])] if l else []
def klassen(q,d):
    F=[f for k in range(1,d+1) for f in irr(q,k) if f!=(0,1)]
    def rec(i,rest):
        if rest==0:yield ();return
        for j in range(i,len(F)):
            g=len(F[j])-1
            if g>rest:return
            for m in range(1,rest//g+1):
                for r in rec(j+1,rest-m*g):
                    for l in parts(m):yield ((F[j],l),)+r
    return list(rec(0,d))
def zentral(q0,c):
    z=Fraction(1)
    for f,l in c:
        q=q0**(len(f)-1);z*=q**sum(x*x for x in konj(l))
        for i in set(l):
            for j in range(1,l.count(i)+1):z*=1-Fraction(1,q**j)
    assert z.denominator==1;return int(z)
def matrix(c,d): # Zeilen: Bild von e_i, Einträge in F4
    M=[[0]*d for _ in range(d)];o=0
    for f,l in c:
        for k in l:
            p=(1,)
            for _ in range(k):p=pmul(p,f)
            n=len(p)-1
            for i in range(n-1):M[o+i][o+i+1]=1
            for i in range(n):M[o+n-1][o+i]=p[i]
            o+=n
    assert o==d;return M
def mm4(A,B):
    n=len(A);R=[[0]*n for _ in range(n)]
    for i in range(n):
        for k in range(n):
            if A[i][k]:
                for j in range(n):R[i][j]^=M4[A[i][k]][B[k][j]]
    return R
def quer(A):return [[M4[x][x] for x in z] for z in A]
def f2(A,semi): # F4^b -> F2^{2b}, Basis (e_i, w e_i); semi: x -> quer(x) A
    b=len(A);R=[]
    for i in range(b):
        for s in (1,2):
            c=M4[s][s] if semi else s;v=0
            for j in range(b):v|=M4[c][A[i][j]]<<(2*j)
            R.append(v)
    return R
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
def ap(M,v):
    r=0
    while v:
        b=v&-v;r^=M[b.bit_length()-1];v^=b
    return r
def mul(A,B):return [ap(B,x) for x in A] # erst A, dann B
def add(A,B):return [x^y for x,y in zip(A,B)]
def basis(R):
    B={}
    for v in R:
        while v:
            h=v.bit_length()
            if h in B:v^=B[h]
            else:B[h]=v;break
    return B
def rang(R):return len(basis(R))
def einschr(M,B): # Matrix von M auf dem Teilraum mit Basis B (Liste)
    E={}
    for i,v in enumerate(B):
        t=1<<i
        while v:
            h=v.bit_length()
            if h in E:v^=E[h][0];t^=E[h][1]
            else:E[h]=(v,t);break
        assert v
    R=[]
    for b in B:
        v=ap(M,b);t=0
        while v:
            h=v.bit_length();x=E[h];v^=x[0];t^=x[1]
        R.append(t)
    return R
def kern(M):
    E={};K=[]
    for i,v in enumerate(M):
        t=1<<i
        while v:
            h=v.bit_length()
            if h in E:v^=E[h][0];t^=E[h][1]
            else:E[h]=(v,t);break
        if not v:K.append(t)
    return K
@lru_cache(None)
def gb(q,n,k):
    if k<0 or k>n:return 0
    a=b=1
    for i in range(k):a*=q**(n-i)-1;b*=q**(i+1)-1
    assert a%b==0;return a//b
def unter(lk,q,j): # Untermoduln der Länge j in einem Modul mit konjugierter Partition lk
    s=0
    for mu in parts(j):
        mk=konj(mu)
        if len(mk)>len(lk) or any(x>y for x,y in zip(mk,lk)):continue
        mk=mk+[0]*(len(lk)+1-len(mk));t=1
        for i in range(len(lk)):t*=q**(mk[i+1]*(lk[i]-mk[i]))*gb(q,lk[i]-mk[i+1],mk[i]-mk[i+1])
        s+=t
    return s
def zaehl(M,q0,kmax,om=None,halb=False): # Zahl der M-stabilen Teilräume der F_q0-Dimension 0..kmax; om: Matrix von w (q0=4); halb: Typ halbieren
    n=len(M);E=[1<<i for i in range(n)];r=[1]+[0]*kmax
    for g in range(1,kmax+1):
        for f in irr(q0,g):
            if f==(0,1):continue
            P=[0]*n;X=E
            for c in f:
                if c==1:P=add(P,X)
                elif c==2:P=add(P,mul(X,om))
                elif c==3:P=add(P,add(X,mul(X,om)))
                X=mul(X,M)
            lk=[];Y=E;ra=n
            while 1:
                Y=mul(Y,P);rb=rang(Y)
                if rb==ra:break
                x=ra-rb;y=g*(2 if (q0==4 or halb) else 1);assert x%y==0;lk.append(x//y);ra=rb
            if not lk:continue
            u=[unter(lk,q0**g,j) for j in range(kmax//g+1)]
            r=[sum(r[i-j*g]*u[j] for j in range(i//g+1)) for i in range(kmax+1)]
    return r
def wurzel(h): # B in F4[h] mit B*quer(B)=h
    b=len(h);P=[[[int(i==j) for j in range(b)] for i in range(b)]]
    for _ in range(b-1):P.append(mm4(P[-1],h))
    for c in itertools.product(range(4),repeat=b):
        B=[[0]*b for _ in range(b)]
        for x,Q in zip(c,P):
            for i in range(b):
                for j in range(b):B[i][j]^=M4[x][Q[i][j]]
        if mm4(B,quer(B))==h:return B
    raise AssertionError
def aufgabe(x):
    a,b,ca,cb,semi,e=x;d=a+2*b;A=matrix(ca,a) if a else [];z=zentral(2,ca)
    if semi:h=matrix(cb,b);B=wurzel(h);z*=zentral(2,cb)
    else:B=matrix(cb,b);z*=zentral(4,cb)
    V=[sum(A[i][j]<<j for j in range(a)) for i in range(a)]+[v<<a for v in f2(B,semi)]
    S=[1<<i for i in range(a)]+[v<<a for v in f2([[2*int(i==j) for j in range(b)] for i in range(b)],False)]
    G=sym2(V,d);O=sym2(S,d);n=len(G);E=[1<<i for i in range(n)]
    D=kern(add(O,E));W=list(basis(add(O,E)).values());assert len(D)+len(W)==n
    g1=einschr(G,D);k=e//2
    n1=zaehl(g1,2,min(e,len(D)))+[0]*(e+1)
    if W:
        gw=einschr(G,W);ow=einschr(O,W)
        nw=zaehl(mul(gw,gw),2,k,halb=True) if semi else zaehl(gw,4,k,ow)
    else:nw=[1]
    nw=nw+[0]*(k+1)
    return [(e-2*j,Fraction(n1[e-2*j]*nw[j],2*z)) for j in range(k+1)]
def main():
    soll=0
    with get_context('fork').Pool(4) as pool:
        for n in map(int,sys.argv[1:]):
            for d in range(2,n):
                e=n-d
                if e>d*(d+1)//2:continue
                for b in range(1,d//2+1):
                    a=d-2*b;L=[(a,b,ca,cb,s,e) for ca in klassen(2,a) for s in (0,1) for cb in klassen(2 if s else 4,b)]
                    R={}
                    for r in pool.imap_unordered(aufgabe,L,chunksize=4):
                        for s1,v in r:R[s1]=R.get(s1,0)+v
                    for s1,v in sorted(R.items()):
                        assert v.denominator==1
                        if v:print(f'{3<<n};H1;{d},{e};{a},{s1};{int(v)}',flush=True)
main()

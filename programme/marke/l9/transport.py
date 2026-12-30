"""Direkt aus der Gruppenmultiplikation im zentralen Produkt, ohne a, b oder mu.
Satz5_pruef der Kopie liefert die zu testende Koordinatenformel und Basen von L und theta.
"""
import sys, random, itertools
from collections import Counter
from pathlib import Path
assert __debug__
P,J=map(int,sys.argv[1:3])
probe='probe' in sys.argv
sys.path.insert(0,str(Path('daten/marke/l9/test/programme/wirkung').resolve()))
sys.argv=['k',str(P),str(J),'10']
import satz5_pruef as ref
k=ref.k
Q=k.Q
ap,comp,I=k.ap,k.nach,k.E
rng=random.Random(137718)
cnt=Counter()
def direkt(L,g,h,zs):
    C=L.C
    ga,z,i,om=g
    assert C.o(h,C.sg)==C.o(C.sp[i],h) and C.w(C.sg,zs)==zs and zs[0]==z
    # Überlagerung mit der im Zähler verwendeten Spaltenreihenfolge.
    def beta(a,b):
        x=0
        while a:
            r=a&-a;j=r.bit_length()-1
            x|=(b%(2*r))<<(j*(j+1)//2)
            a-=r
        return x
    def bild(h,x):
        v,r=x;w=0;t=ap(h[2],r)
        for j in range(L.d):
            if (v>>j)&1:
                t^=h[1][j]^beta(w,h[0][j])
                w^=h[0][j]
        return w,t
    gi=k.inv(ga);mi=k.inv(h[2]);ti=k.inv(L.T)
    def back(x):
        v=ap(gi,x[0])
        return v,ap(mi,x[1]^bild(h,(v,0))[1])
    w=z,zs[1]^beta(z,z)
    def run(x):
        pi,de,m=x
        def mul(x,y):
            a,r=x;b,s=y
            return a^b,r^s^ap(pi,beta(a,b))
        def inv(x):return x[0],x[1]^ap(pi,beta(x[0],x[0]))
        def tau(x):
            v,b=x
            u,c=bild(C.ta,(v,0))
            return u,ap(pi,c)^ap(L.TW,b)^ap(de,u)
        def new(x): # lambda' in den alten Koordinaten für V und W
            v,c=back(x)
            return v,ap(pi,c)
        def differ(a,b):
            assert a[0]==b[0]
            return ap(om,a[1]^b[1])
        u=new(w)
        p2=[ap(om,new((0,r))[1]) for r in I(C.D)]
        d2=[]
        for r in ti:
            y=new((r,0))
            newtau=mul(inv(u),mul(tau(y),u))
            d2.append(differ(newtau,new(bild(C.ta,(r,0)))))
        # (t u)^q bei Rechtskonjugation. Das Wort wird links um tau^j(u) verlängert.
        prod=(0,0);r=u
        for _ in range(Q):
            prod=mul(r,prod)
            r=tau(r)
        cq=C.cs[0],ap(pi,C.cs[1])^m
        m2=differ(mul(cq,prod),new(C.cs))
        return p2,d2,m2
    return run
def elements(L):
    # Alle Paare in den gewählten kleinen Fällen. Vollständige Lösung der Normbedingung.
    def maps(S,T,i):
        H=k.homs(S,k.pot(S,i),T,T)
        for u in range(1<<len(H)):
            h=k.kombm(u,H,len(S))
            if k.rang(h)==len(S):yield h
    Z=[x for x in range(1<<L.d) if ap(L.S,x)==x]
    N=k.nu(L.T)
    for i in range(1,P):
        O=list(maps(L.SW,L.TW,i))
        for g in maps(L.S,L.T,i):
            for z in Z:
                if ap(N,z)==ap(g,L.c)^L.c:
                    for om in O:yield g,z,i,om
def fall(m,c,mw,bw):
    L=ref.Lage(m,(1,),c,mw,(bw,))
    C=L.C
    G=list(elements(L))
    Z=k.kern(k.plus(C.SM,I(C.D)))
    H=k.homs(L.S,C.SM)
    def anysum(F,n):
        return k.kombm(rng.randrange(1<<len(F)),F,n)
    def modtheta(x,y):return k.rest(L.TH,L.enc(x)^L.enc(y))==0
    F=[]
    for g in G:
        ga,z,i,om=g;h=C.mittel(ga,i);zs=C.fest(z)
        h2=ga,k.plus(h[1],comp(anysum(H,L.d),ga)),h[2]
        zs2=z,zs[1]^k.komb([rng.randrange(1<<len(Z))],Z)[0]
        A=direkt(L,g,h,zs)
        B=direkt(L,g,h2,zs2)
        cand=L.F(g)
        F.append(cand)
        for x in L.L:
            y=A(x);b=B(x)
            assert L.inL(x) and L.inL(y) and L.inL(b) and y==cand(x)
            assert modtheta(y,b)
            cnt['echte Änderungen der Koordinaten']+=int(y!=b)
            cnt['Basistests']+=1
            cnt['davon nicht surjektiv']+=int(k.rang(x[0])<L.e)
        for ep,y in [(q,0) for q in L.HS]+[([0]*L.d,w) for w in L.WS]:
            e2=comp(om,comp(ep,k.inv(ga)))
            assert A(L.theta(ep,y))==L.theta(e2,ap(om,y)^ap(e2,z))
            cnt['theta']+=1
        cnt['Gruppenelemente']+=1
        cnt['inhomogen']+=int(ap(ga,L.c)!=L.c)
    if len(G)<=128:
        def key(g):return tuple(g[0]),g[1],g[2],tuple(g[3])
        den={key(g):A for g,A in zip(G,F)}
        assert len(den)==len(G)
        for (g,A),(h,B) in itertools.product(zip(G,F),repeat=2):
            D=den[key(L.mal(g,h))]
            diff=False
            for x in L.L:
                y=A(B(x));b=D(x)
                assert modtheta(y,b)
                diff|=y!=b
            cnt['alle Paare kleiner Fälle']+=1
            cnt['davon verschieden auf L']+=int(diff)
    print(P,J,m,c,mw,bw,'dimL',len(L.L),'G',len(G),dict(cnt),flush=True)
if probe:
    fall((1,)+(0,)*(Q-1),1,(1,)+(0,)*(Q-1),0)
elif (P,J)==(3,1):
    for mw,bw in [((1,0),0),((0,1),0),((0,0),1)]:fall((1,1),1,mw,bw)
else:
    assert (P,J)==(5,2)
    fall((1,0,0,0),1,(0,1,0,0),0)
    fall((0,1,0,0),2,(1,0,0,0),0)
    fall((1,0,0,1),1,(1,0,0,0),0)

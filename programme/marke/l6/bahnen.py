"""Alle kleinen Tripel und Einzelwechsel. Kein Burnside, keine Inversion zum Zählen.
Verwendet die Überlagerungskoordinaten des geprüften Moduls. Unabhängige Kontrolle in klein.g.
"""
from functools import lru_cache
from collections import Counter
import itertools,sys
from pathlib import Path
assert __debug__
P,J,cap=map(int,sys.argv[1:4])
root=Path(__file__).resolve().parents[3]
data=root/'daten/marke/l6'
sys.path.insert(0,str(data/'test/programme/wirkung'))
sys.argv=['k',str(P),str(J),str(cap-J)]
import klasse2_hj as k
E,ap,comp,powm=k.E,k.ap,k.nach,k.pot
assert k.NO==1 # genau eine bewegte Sorte in diesem Test
stats=Counter()
Q=k.Q

def span(L):
    a=[0]
    for v in L:a+=[x^v for x in a]
    return frozenset(a)

@lru_cache(None)
def gl(n):
    return [list(G) for G in itertools.permutations(range(1,1<<n),n) if len(span(G))==1<<n]

@lru_cache(None)
def fixed(m,c):
    T=k.jordan(m);n=len(T)
    def norm(x):
        y=0
        for _ in range(Q):
            y^=x;x=ap(T,x)
        return y
    K=[x for x in range(1<<n) if not norm(x)]
    out=[]
    for g in gl(n):
        if comp(g,T)!=comp(T,g):continue
        L=[z for z in range(1<<n) if norm(z)==ap(g,c)^c]
        if not L:continue
        assert len(L)==len(K)
        delta={ap(g,x)^x for x in K}
        # Prüfe jeden Rest und jede Fasergröße der z-Reduktion.
        KS=k.stufen([ap(g,x)^x for x in k.kern(k.nu(T))])
        part=Counter(k.rest(KS,x) for x in K)
        assert set(part)=={k.rest(KS,z^L[0]) for z in L}
        assert set(part.values())=={len(delta)} and len(K)==len(part)*len(delta)
        stats['Normfasern']+=1
        stats['echte Reduktionen']+=int(len(delta)>1)
        stats['inhomogen']+=int(0 not in L)
        out.extend((g,z) for z in L)
    return out

@lru_cache(None)
def moving(b):
    S,T=k.modul((0,)*Q,(b,))
    return [(g,i) for i in range(1,P) for g in gl(len(S))
            if comp(g,T)==comp(T,g) and comp(g,S)==comp(powm(S,i),g)]

@lru_cache(None)
def mobius(S,T,om):
    # Vollständiger Verband im Dualraum einschließlich aller nicht halbeinfachen Räume.
    e=len(S);allsubs={frozenset([0])}
    for x in range(1,1<<e):
        allsubs|={U|frozenset(y^x for y in U) for U in allsubs}
    def dual(A,x):
        return sum(((x&v).bit_count()%2)<<j for j,v in enumerate(A))
    mu={}
    for Y in sorted(allsubs,key=len):
        if all(dual(A,x) in Y for A in (S,T,om) for x in Y):
            mu[Y]=1 if len(Y)==1 else -sum(w for Z,w in mu.items() if Z<Y)
    want={Y:z for Y,z in mu.items() if z}
    got={span(Y):z for Y,z in k.halbeinfach(S,T,om)}
    assert want==got
    stats['Verbände']+=1;stats['Nullkoeffizienten']+=len(mu)-len(got)

def do(d,e,m,b,l,mw,bw):
    S,T=k.modul(m,(b,));s,t=k.modul(mw,(bw,))
    c=k.cvek(m,l);C=k.Cover(S,T,c)
    sw=[x for x in range(1<<e) if ap(s,x)==x]
    HS=[list(A) for A in itertools.product(range(1<<e),repeat=d) if comp(A,S)==comp(s,A)]
    # Vollständige Liste der Verschiebungen ohne Rangformel.
    Tinv=powm(T,Q-1)
    theta={(tuple(k.plus(v,comp(t,comp(v,Tinv)))),ap(v,c)^ap(k.nu(t),y)) for v in HS for y in sw}
    def red(v,u):
        return min((tuple(k.plus(v,r)),u^z) for r,z in theta)
    W0=[h for h,z in fixed(mw,0) if z==0]
    oms={i:[k.summe(h,w) for h in W0 for w,j in moving(bw) if i==j] for i in range(1,P)}
    AW=k.autx(mw)*k.gl(bw,k.KO)
    for L in oms.values():
        assert len(L)==AW
        for h in L:mobius(tuple(s),tuple(t),tuple(h))
    # Alle pi aus einer Hom-Basis einzeln auf Vollheit prüfen.
    PI=k.homs(C.SM,s,C.TM,t)
    triples=set()
    expected=0
    for bit in range(1,1<<len(PI)):
        pi=k.kombm(bit,PI,C.D)
        if len(span(pi))!=1<<e:continue
        assert comp(pi,C.SM)==comp(s,pi) and comp(pi,C.TM)==comp(t,pi)
        for de in HS:
            lhs=[0]*d
            for i in range(Q):
                lhs=k.plus(lhs,comp(powm(t,i),comp(de,powm(T,(-i)%Q))))
            if lhs!=comp(pi,C.Delta):continue
            for mm in sw:
                if ap(de,c)^ap(t,mm)^mm!=ap(pi,C.kappa):continue
                expected+=1
                triples.add((tuple(pi),*red(de,mm)))
    assert expected==len(triples)*len(theta)
    stats['surjektive Tripel']+=expected;stats['Restklassen']+=len(triples)
    if not triples:return 0
    G=[]
    for g0,z in fixed(m,c):
        for g1,i in moving(b):
            g=k.summe(g0,g1)
            h,a,beta,w=C.alpha(g,z,i)
            inv=k.inv(g)
            G.append((i,inv,k.inv(h[2]),comp(a,comp(inv,Tinv)),beta,[ap(powm(T,l),w) for l in range(1,Q)]))
    assert len(G)*k.beta(m,l)==k.autx(m)*(1<<len(k.kern(k.nu(k.jordan(m)))))*k.gl(b,k.KO)*(P-1)
    # Jeden Gruppenwechsel auf einem Startpunkt ausführen, alle z ohne Bündelung.
    left=triples.copy();num=0
    while left:
        pi,de,mm=min(left);orb=set()
        for i,inv,invM,a,beta,L in G:
            q=comp(pi,invM)
            v=k.plus(comp(q,a),comp(de,inv))
            u=ap(q,beta)^mm
            mu=0
            for w in L:mu=ap(t,mu)^ap(v,w);u^=mu
            for h in oms[i]:
                orb.add((tuple(comp(h,q)),*red(comp(h,v),ap(h,u))))
        assert (pi,de,mm) in orb and orb<=left
        assert len(G)*AW%len(orb)==0
        stats['Einzelwechsel']+=len(G)*AW
        left-=orb;num+=1
    return num

out=Counter()
for n in range(1,cap+1):
    for d in range(2,n-J):
        e=n-J-d
        if e>d*(d+1)//2:continue
        for b in range(1,d//k.DW+1):
            for m in k.typen(d-b*k.DW):
                for l in range(Q):
                    if l and not m[l-1]:continue
                    for bw in range(1+e//k.DW):
                        for mw in k.typen(e-bw*k.DW):
                            v=do(d,e,m,b,l,mw,bw)
                            if v:out[n,d,e,d-b*k.DW,e-bw*k.DW]+=v
    if n>J:
        ref={}
        for line in (data/f'k2_{P}_{J}_{n}.txt').read_text().splitlines():
            if line.startswith('#'):continue
            o,h,v,w,a=line.split(';')
            ref[n,*map(int,v.split(',')+w.split(','))]=int(a)
        assert ref=={key:z for key,z in out.items() if key[0]==n},(ref,out)
    print(P,J,n,sum(x for key,x in out.items() if key[0]==n),flush=True)
print('ALLE',len(out),sum(out.values()),dict(stats))

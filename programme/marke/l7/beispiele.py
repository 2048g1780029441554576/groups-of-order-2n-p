"""Kleine vollständige Rechnungen zu 1.16, 1.17, 2.20, 2.21 und 3.16 ohne Import der Zähler."""
from itertools import product,combinations,permutations
from collections import Counter
import sys
assert __debug__
probe='probe' in sys.argv
def bits(n):return range(1<<n)
def span(cols):
    S={0}
    for v in cols:S|={y^v for y in S}
    return S
def xor(items):
    a=0
    for v in items:a^=v
    return a
def linear(A,x):
    return xor(a for i,a in enumerate(A) if x>>i&1)
def marke():
    # W=C2^2, q=(lambda^2,X4^2), g e3=e3+e1+e2, lambda=X1+X2.
    # Quadriken als Funktionstabellen auf V. Erster/zweiter möglicher Träger.
    def tab(f):return sum(f(i)<<i for i in bits(4))
    X=[tab(lambda v:v>>i&1) for i in range(4)]
    lam=X[0]^X[1]
    E=span([lam,X[3]])
    Q=span([x&y for x in X for y in X])
    def red(x):return min(x^e for e in E)
    G=[x^(3 if x&4 else 0) for x in bits(4)]
    g=lambda L:tab(lambda i:L>>G[i]&1)
    Y={red(x) for x in Q}
    V=span(X)
    assert len(Y)==256 and len(V)==16 and g(lam)==lam
    eta=X[2]
    # Scherungen in Quellkoordinaten, beta=(1,0).
    for inside in [False,True]:
        # Cg durch Quadrieren der Bilder: nur e3 nimmt zusätzlich y1^2 auf.
        S=(1,0) if inside else (0,1)
        C=eta if S[0] else 0
        assert red(eta)!=0
        # Volle und normierte Lösungen. B=0, daher J_s=S s als Quadrik.
        cnt=Counter((a,red(a if S[0] else b)) for a in V for b in V)
        full=norm=bad=0
        for L in Y:
            k=red(g(L)^L^C)
            for x in V:full+=cnt[eta^g(x)^x,k]
            norm+=cnt[eta,k]
            bad+=cnt[0,k]
        assert full==16*norm and full%256==0
        assert bool(cnt[eta,red(C)]) and (not inside or cnt[0,red(C)]==0)
        print('1.16', 'innen' if inside else 'außen', 'alle',full,'normiert',norm,'Mittel',full//256,'J(ker beta)',len({b for a,b in cnt if not a}),'L=0 ohne eta',cnt[0,red(C)])
    # Oberraummittel in F2^3, g(v)=v+v_2 e1, affine Faser mit Versatz e1.
    def g3(y):return y^((y>>1)&1)
    prev=0
    for l in range(3):
        gl=[h for h in product(bits(l),repeat=l) if len(span(h))==1<<l]
        total=0;direct={}
        for A in product(bits(3),repeat=l):
            I=frozenset(span(A))
            if not all(g3(x) in I for x in I):continue
            cnt=sum(all(linear(A,h[i])==g3(A[i]) for i in range(l)) for h in gl)
            fixes=sum((g3(v)^v^1) in I for v in bits(3))
            assert fixes%len(I)==0
            direct[I]=fixes//len(I)
            total+=cnt*direct[I]
        assert total==len(gl)*sum(direct.values())
        mean=total//len(gl)
        assert mean-prev==sum(v for I,v in direct.items() if len(I)==1<<l)
        print('1.17 l',l,'Mittel',mean,'Differenz',mean-prev)
        prev=mean
    for t in range(17):assert (t//2)%2==((t*(t-1)//2)%2)
    # [2,1,1,1], C16 x C2. Letztes Bit der 3 unteren Relationen.
    # x1 geht auf 1, x2 auf 0, höhere Basis auf 2,4,8.
    wanted=(2,0,0)
    def good(lo,hi):
        return all((2*u+8*v)%16==w for u,v,w in zip(lo,hi,wanted))
    free=over=0
    for lo in product(range(4),repeat=3):
        hi=tuple(((w-2*u)%16)//8 for u,w in zip(lo,wanted))
        for h in product(range(2),repeat=3):
            free+=good(lo,h);over+=good(lo,hi)
    assert over==8*free
    print('1.17 Ziel 16',free,over,'Faktor 8')
def quotient():
    # V=1+U, p=3, j=1, c=e0, W=1+1. pi durch die Werte a,h der zwei
    # invarianten Quadriken. Delta und kappa projizieren auf 0, delta=0.
    # Vier Elternwechsel (tau^i,z), z=0,e0. Auf m addiert z den Wert a.
    gl=list(permutations((1,2,3),2))
    ans=0;full=0
    for i,z,w in product(bits(1),bits(1),gl):
        inv=[{0},*[{0,v} for v in (1,2,3) if linear(w,v)==v],set(bits(2))]
        mu=[len(inv)-2-1]+[-1]*(len(inv)-2)+[1]
        term=direct=0
        for a,h in product(bits(2),repeat=2):
            if (linear(w,a),linear(w,h))!=(a,h):continue
            for m,eps,y in product(bits(2),repeat=3):
                if linear(w,m^(z*a))^m!=eps:continue
                term+=sum(q for U,q in zip(inv,mu) if a in U and h in U)
                direct+=len(span([a,h]))==4
        assert direct==term
        full+=int(bool(term));ans+=term
    assert ans==384 and full==4 and ans//(4*6*16)==1
    print('2.20 Mobius',ans,'positive Wechsel',full,'Nenner',4*6*16)
def norm():
    # F4=F2[w]/(w²+w+1), 2x2-Matrizen spaltenweise als zwei Vektoren.
    def mul(x,y):
        v=x*(y&1)^((x<<1) if y&2 else 0)
        return v^7 if v&4 else v
    def sc(a,v):return mul(a,v&3)^(mul(a,v>>2)<<2)
    def bar(x):return (x^((x&10)>>1))
    def ap(g,x):return sc(x&3,g[0])^sc(x>>2,g[1])
    def comp(g,h):return tuple(ap(g,x) for x in h)
    def conj(g):return tuple(map(bar,g))
    one=(1,4)
    # H=I+w E12 ist nicht binaer. Koeffizientenkonjugation haelt H fest.
    M=(1,10);H=comp(M,conj(M));assert H==(1,6)
    B=(1,7);Bbar=(1,5)
    assert comp(B,Bbar)==H and comp(B,conj(B))==(1,5)
    GL=[g for g in product(range(1,16),repeat=2) if all(sc(x,g[0])!=g[1] for x in range(4))]
    lines={frozenset(sc(a,v) for a in range(4)) for v in range(1,16)}
    counts=Counter()
    for M in GL:
        H=comp(M,conj(M))
        # Normlösung in F4[H], auch bei nilpotentem Anteil.
        B=next(B for a,b in product(range(4),repeat=2) for B in [tuple(sc(a,x)^sc(b,y) for x,y in zip(one,H))] if comp(B,tuple(sc(bar(a),x)^sc(bar(b),y) for x,y in zip(one,H)))==H)
        C=next(C for C in GL if comp(B,C)==M)
        assert comp(C,conj(C))==one
        F=[v for v in range(16) if ap(C,bar(v))==v]
        assert len(F)==4
        central=sum(comp(X,M)==comp(M,conj(X)) for X in GL)
        stable=[L for L in lines if all(ap(M,bar(v)) in L for v in L)]
        assert len(stable)==sum(ap(H,v)==v for v in F if v)
        assert all(len(L.intersection(F))==2 for L in stable)
        counts[central,len(stable)]+=1
    assert counts=={(6,3):30,(2,1):90,(3,0):60}
    print('2.21 (Zentralisator,Geraden)',dict(counts))
marke();quotient();norm()

# N=C2^2 + C8, V=U+1, W=Z=1. Teilfall mit festen abelschen Relationen.
# Endgleichungen auf x in 11 Bits. Alle Bilder einzeln auf den Generatoren.
def rahmen():
    D,T=(2,3),(2,1)
    def morph(M,h,lin):
        return tuple(linear(M,v&3)+4*((h*(v>>2)+4*((lin&v&3).bit_count()%2))%8) for v in range(32))
    P={}
    for M in (D,T,(1,2)):
        for h in (1,3,5,7):
            for l in bits(2):P[M,h,l]=morph(M,h,l)
    def wert(t,x):
        a,b,u,z,w=x&7,(x>>3)&7,(x>>6)&7,x>>9&1,x>>10&1
        A=P[D,1+4*(a>>2),a&3]
        B=P[T,1+2*(t&1)+4*(b>>2),b&3]
        M=P[(1,2),1+2*(t>>2&1)+4*(u>>2),u&3]
        Z=8*(t>>1&1)+16*z;W=8*(t>>3&1)+16*w
        # Auf C8^fix sind Potenz- und Wechselwort additiv.
        Y=[A[Z]^Z,B[Z]^Z,A[W]^W,M[Z]^((W+B[W]+Z)%32)]
        for i in [1,2,4]:
            Y += [A[A[A[i]]]^i,B[A[i]]^A[A[B[i]]],B[B[i]]^i,M[A[i]]^A[M[i]],M[B[i]]^B[M[i]]]
        assert all(y in (0,16) for y in Y)
        return sum((y>>4)<<j for j,y in enumerate(Y))
    L=[wert(0,1<<i) for i in range(11)]
    assert wert(0,0)==0
    Im=span(L)
    P0=[wert(t,0) for t in bits(4)]
    pairs={(i,j):P0[(1<<i)|(1<<j)]^P0[1<<i]^P0[1<<j] for i,j in combinations(range(4),2)}
    assert all(P0[t]==linear([P0[1<<i] for i in range(4)],t)^xor(v for (i,j),v in pairs.items() if t>>i&t>>j&1) for t in bits(4))
    print('3.16 Rang L',len(Im).bit_length()-1,'P',P0,'gemischte Koeffizienten', {k:v for k,v in pairs.items() if v})
    if probe:
        assert all(wert(t,x)==linear(L,x)^P0[t] for t in bits(4) for x in range(12))
        return
    cnt=Counter()
    for x in bits(11):
        y=linear(L,x)
        for t in bits(4):
            w=wert(t,x)
            assert w==y^P0[t]
            if not w:cnt[t&3]+=1
    # Unabhängige Klassenbildung auf den möglichen Objekten nach Normierung von alpha.
    # Die Hom(U,C8)-Scherungen beseitigen den Zusatz von alpha, da D-1 bijektiv.
    # Der Zusatz von beta muss dann D-invariant und folglich null sein.
    # h,z -> h,a*z-(1+h)*b im abelschen Kern.
    odd,ev=range(1,8,2),range(0,8,2)
    objs={(h,z) for h in odd for z in ev if (h-1)*z%8==0}
    left=objs.copy();orbits=Counter()
    while left:
        h,z=min(left)
        C={(h,(a*z-(1+h)*b)%8) for a in odd for b in ev}
        assert C<=left
        left-=C;orbits[(h%4,z%4,len(C))]+=1
    assert sum(cnt.values())==64*sum(orbits.values())
    print('3.16 Paare',cnt,'Stabilisatoren je nach Vorgänger, Bahnen',dict(orbits),'Teiler 64, Zahl',sum(orbits.values()))
    # Auch über alle 2^2 Charaktere im Quotienten, unabhängig von der Paarzählung.
    vals=[((t&1)*(t>>1&1), (t>>2&1)*(t>>1&1)^((1^(t&1))*(t>>3&1))) for t in bits(4)]
    assert all((P0[t] in Im)==(v==(0,0)) for t,v in enumerate(vals))
    sums=[sum((-1)**(a*x+b*y) for x,y in vals) for a,b in product(bits(1),repeat=2)]
    assert sum(sums)*2048==4*sum(cnt.values())*len(Im)
    print('3.16 Charaktersummen',sums)
rahmen()

def kerne():
    # Q von U ueber C3. Basis x^2,y^2,[y,x], D=(y,x+y), auf Q=(2,7,4).
    D=(2,7,4)
    for G in ((1,2,4),(2,1,4)):
        nu={}
        for i,j in product(range(2),repeat=2):
            W=((1,) if i else ())+ (tuple(x<<i for x in (2,3)) if j else ())
            n=i+2*j
            # G ist Identität oder ein Invertierer. GL(W) direkt auflisten.
            total=den=0;direct=set()
            A=[P for P in product(bits(n),repeat=3) if all(linear(P,x)==linear(W,y) for x,y in zip(D,P))]
            for h in product(bits(n),repeat=n):
                if len(span(h))!=1<<n:continue
                if all(linear(h,x)==linear(W,y) for x,y in zip(W,h)):den+=1
                T=W if G[0]==1 else tuple(linear(W,x) for x in W)
                if any(linear(h,x)!=linear(T,y) for x,y in zip(W,h)):continue
                for P in A:
                    if all(linear(P,x)==linear(h,y) for x,y in zip(G,P)):
                        total+=1
                        if len(span(P))==1<<n:direct.add(tuple(v for v in bits(3) if not linear(P,v)))
            assert total%den==0
            nu[i,j]=total//den-sum(t for (a,b),t in nu.items() if a<=i and b<=j)
            assert nu[i,j]==len(direct)==1
            print('3.17/19',G,(i,j),total,den,nu[i,j])
    # Relative Potenzen. Spaltenbilder auf Gamma^2 und volle q explizit.
    p=5
    D=(2,4,8,15)
    mon=[(i,j) for i in range(4) for j in range(i,4)]
    def sq(v):
        return sum(1<<l for l,(i,j) in enumerate(mon) if v>>i&v>>j&1)
    Q=[sq(D[i]) if i==j else sq(D[i]^D[j])^sq(D[i])^sq(D[j]) for i,j in mon]
    for k in range(1,5):
        h=(1,2,4,8)
        for _ in range(k):h=tuple(linear(D,x) for x in h)
        # 40 binäre Variablen, jede Nichtnull-Lösung ist voll, da h irreduzibel.
        mat=[]
        for i in range(10):
            for j in range(4):
                mat.append(sum(1<<(4*l+j) for l in range(10) if Q[i]>>l&1)^sum(1<<(4*i+l) for l in range(4) if h[l]>>j&1))
        piv={}
        for v in mat:
            while v and v.bit_length() in piv:v^=piv[v.bit_length()]
            if v:piv[v.bit_length()]=v
        assert (1<<(40-len(piv)))-1==255
    for p,A in [(5,[1,2,4,3]),(7,[0,1,2,4]),(31,[1,2,4,8,16,-1,-2,-4,-8,-16])]:
        z=sum((x+y)%p==0 for i,x in enumerate(A) for y in A[i:])
        assert z=={5:2,7:1,31:5}[p]
        print('3.19',p,'triviale Vielfachheit',z)
    print('3.19 p=5 für alle vier relativen Potenzen je 255')
kerne()

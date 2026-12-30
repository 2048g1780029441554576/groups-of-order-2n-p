"""klasse2_hj.py P J M [NP] : Zahl der Operatordaten (N,sigma,tau,c), G/N=C_p:C_{2^j}, j>=1, mit N von Klasse genau 2 und |N|=2^M (also Ordnung 2^(M+J)*P),
nach Profil (d,e) und festen Punkten. Burnside mit linearen Gleichungssystemen, keine Bahnenaufzählung. Unabhängig von wirkung.cpp und von programme/rahmen.

Satz (Beweis in bericht_wirkung.md, Teil IV). D=(V,sigma,tau,c) elementarabelsch, W ein A-Modul, A=F2[C_p:C_q]. L(W) = Raum aller (pi,delta,m), pi in Hom_A(M,W) (M=2-Überdeckungskern),
delta in Hom_sigma(V,W), m in W^sigma mit (I) Summe tau^l delta tau^-l = pi Delta und (II) delta(c)+tau m+m = pi kappa. Diese Gleichungen sind linear in (pi,delta,m).
Kinder von D mit letzter Schicht ~ W  <->  Bahnen von (A(D) x_I Aut(W)) und den Verschiebungen theta(eps,y) auf {pi surjektiv}. Also
Zahl = Summe_W 1/(|A(D)| |Aut_A(W)| |T|) Summe_{alpha,omega mit gleichem i} Summe_{W'<=W} mu(W',W) #{(x,t): x in L(W), Bild pi in W', (alpha,omega)x+x=theta(t)}.
Konjugationsklassen liefert GAP; geprüft werden Gruppenordnung (Formel) und Klassengleichung."""
import sys,os,subprocess,itertools,random
from fractions import Fraction
from functools import lru_cache
from multiprocessing import get_context
P,J,MT=map(int,sys.argv[1:4]);NP=int(sys.argv[4]) if len(sys.argv)>4 else 1;Q=2**J
assert J>=1 and (P-1)%Q==0
R=next(r for r in range(2,P) if pow(r,Q,P)==1 and pow(r,Q//2,P)!=1)
HIER=os.path.dirname(os.path.abspath(__file__));DAT=os.path.join(HIER,'../../daten/wirkung/k2')
GAP=os.path.expanduser('~/.local/share/gruppen-lean/ketten/gap/gaprun')
# ---- Matrizen: Liste der Bilder der Basisvektoren (int) ----
def ap(M,v):
    r=0
    while v:
        b=v&-v;r^=M[b.bit_length()-1];v^=b
    return r
def nach(A,B):return [ap(A,x) for x in B] # A o B (erst B)
def E(n):return [1<<i for i in range(n)]
def pot(A,k):
    r=E(len(A))
    for _ in range(k):r=nach(A,r)
    return r
def plus(A,B):return [x^y for x,y in zip(A,B)]
def summe(A,B):n=len(A);return list(A)+[x<<n for x in B]
def inv(A):
    n=len(A);S={}
    for i,v in enumerate(A):
        t=1<<i
        while v:
            h=v.bit_length()
            if h in S:v^=S[h][0];t^=S[h][1]
            else:S[h]=(v,t);break
        assert v
    r=[]
    for k in range(n):
        v=1<<k;t=0
        while v:x=S[v.bit_length()];v^=x[0];t^=x[1]
        r.append(t)
    return r
def kern(L): # L: Bilder; Kombinationen mit Summe 0
    S={};K=[]
    for i,v in enumerate(L):
        t=1<<i
        while v:
            h=v.bit_length()
            if h in S:v^=S[h][0];t^=S[h][1]
            else:S[h]=(v,t);break
        if not v:K.append(t)
    return K
def rang(L,S=None):
    S=dict(S) if S else {};n=0
    for v in L:
        while v:
            h=v.bit_length()
            if h in S:v^=S[h]
            else:S[h]=v;n+=1;break
    return n
def stufen(L):
    S={}
    for v in L:
        while v:
            h=v.bit_length()
            if h in S:v^=S[h]
            else:S[h]=v;break
    return S
def rest(S,v):
    o=0
    while v:
        h=v.bit_length()
        if h in S:v^=S[h]
        else:o|=1<<(h-1);v^=1<<(h-1)
    return o
def komb(K,B):
    r=[]
    for k in K:
        v=0
        while k:
            b=k&-k;v^=B[b.bit_length()-1];k^=b
        r.append(v)
    return r
def loese(L,ziel): # Kombination t mit Summe = ziel oder None
    S={}
    for i,v in enumerate(L):
        t=1<<i
        while v:
            h=v.bit_length()
            if h in S:v^=S[h][0];t^=S[h][1]
            else:S[h]=(v,t);break
    t=0
    while ziel:
        h=ziel.bit_length()
        if h not in S:return None
        ziel^=S[h][0];t^=S[h][1]
    return t
# ---- einfache Moduln W_O ----
def rot(f,k):k%=P;return ((f<<k)|(f>>(P-k)))&((1<<P)-1)
def pmal(f,g):
    r=0
    for i in range(P):
        if f>>i&1:r^=rot(g,i)
    return r
def sub(f,k):
    r=0
    for i in range(P):
        if f>>i&1:r^=1<<(i*k%P)
    return r
def bahnen():
    da=set();o=[]
    for x in range(1,P):
        if x in da:continue
        B={x}
        while 1:
            N=B|{2*y%P for y in B}|{R*y%P for y in B}
            if N==B:break
            B=N
        da|=B;o.append(frozenset(B))
    return o
BO=bahnen();DW=len(BO[0]);GO=DW//Q;KO=2**GO
def einfache():
    # primitive Idempotente von F2[x]/(x^p-1) ohne das triviale, zu <2,r>-Summen vereinigt
    cl=[];s=set()
    for x in range(P):
        if x in s:continue
        B=[];y=x
        while y not in B:B.append(y);y=2*y%P
        s|=set(B);cl.append(sum(1<<y for y in B))
    at=[1]
    for c in cl:
        n=[]
        for e in at:
            a=pmal(e,c)
            for z in (a,e^a):
                if z:n.append(z)
        at=n
    at=[e for e in at if bin(e).count('1')%2==0]
    un=set()
    for e in at:un.add(frozenset(sub(e,pow(R,k,P)) for k in range(Q)))
    r=[]
    for U in un:
        S=0
        for x in U:S^=x
        r.append(S)
    return sorted(r)
WE=[]
for S in einfache():
    B=list(stufen([rot(S,k) for k in range(P)]).values());assert len(B)==DW
    WE.append((B,[loese(B,rot(v,1)) for v in B],[loese(B,sub(v,R)) for v in B]))
NO=len(WE);assert NO==len(BO)
def zuperm(i): # W_O verdreht mit i: Bild unter x->x^i
    r=[]
    for B,_,_ in WE:
        S=stufen([sub(v,i) for v in B]);r.append(next(q for q in range(NO) if all(rest(S,v)==0 for v in WE[q][0])))
    return r
PERM={i:zuperm(i) for i in range(1,P)}
def jordan(m): # m[l-1] Blöcke der Länge l, tau e_k=e_k+e_{k+1}
    T=[];o=0
    for l in range(1,Q+1):
        for _ in range(m[l-1]):
            for k in range(l):T.append(1<<(o+k)|(1<<(o+k+1) if k+1<l else 0))
            o+=l
    return T
def modul(m,b):
    S=E(sum((l+1)*x for l,x in enumerate(m)));T=jordan(m)
    for o in range(NO):
        for _ in range(b[o]):S=summe(S,WE[o][1]);T=summe(T,WE[o][2])
    return S,T
def cvek(m,l0): # Fixvektor im ersten Block der Länge l0
    if not l0:return 0
    return 1<<(sum((l+1)*x for l,x in enumerate(m[:l0-1]))+l0-1)
def gl(n,q):
    r=1
    for i in range(n):r*=q**n-q**i
    return r
def autx(m):
    r=2**(sum(min(k,l)*m[k-1]*m[l-1] for k in range(1,Q+1) for l in range(1,Q+1))-sum(x*x for x in m))
    for x in m:r*=gl(x,2)
    return r
def beta(m,l0):return 1 if not l0 else (2**m[l0-1]-1)*2**sum(m[l-1] for l in range(l0+1,Q))
def nu(T):
    n=len(T);r=[0]*n
    for k in range(Q):r=plus(r,pot(T,k))
    return r
def homs(S1,S2,T1=None,T2=None): # Basis der X mit X S1 = S2 X (und X T1 = T2 X), X: F2^n1 -> F2^n2, als Listen
    n1,n2=len(S1),len(S2);G=[]
    for k in range(n1):
        for l in range(n2):
            X=[0]*n1;X[k]=1<<l;z=0;o=0
            for A,B in ((S1,S2),(T1,T2)):
                if A is None:continue
                for q in range(n1):z|=(ap(X,A[q])^ap(B,X[q]))<<o;o+=n2
            G.append(z)
    r=[]
    for t in kern(G):r.append([t>>(k*n2)&((1<<n2)-1) for k in range(n1)])
    return r
def inde(b):return [i for i in range(1,P) if all(b[PERM[i][o]]==b[o] for o in range(NO))]
# ---- Klassenlisten ----
def zufall(B,n,rng,fest=None):
    while 1:
        X=list(fest) if fest else [0]*n
        for b in B:
            if rng.random()<.5:X=plus(X,b)
        if rang(X)==n:return X
def gruppe0(m,l0): # Aut_tau(X) mit gamma c - c in nu X
    n=sum((l+1)*x for l,x in enumerate(m));T=jordan(m);B=homs(T,T);c=cvek(m,l0);rng=random.Random(5);o=autx(m)//beta(m,l0);assert autx(m)%beta(m,l0)==0
    if l0: # Eins + lineare Lösungen von gamma c in nu X
        N=stufen(nu(T));K=kern([rest(N,ap(b,c)) for b in B]);B=[kombm(k,B,n) for k in K]
        return [zufall(B,n,rng,E(n)) for _ in range(12)],o
    return [zufall(B,n,rng) for _ in range(12)],o
def kombm(k,B,n):
    X=[0]*n
    while k:
        b=k&-k;X=plus(X,B[b.bit_length()-1]);k^=b
    return X
def gruppe1(b):
    S,T=modul([0]*Q,b);n=len(S);rng=random.Random(6);I=inde(b);o=1
    for x in b:o*=gl(x,KO)
    G=[];Ti={}
    for i in I:
        B=homs(S,pot(S,i),T,T);k=6 if i==1 else 2
        L=[zufall(B,n,rng) for _ in range(k)];G+=L;Ti[i]=L[0] if i>1 else E(n)
    return G,o*len(I),Ti
def index(S,g):
    a=nach(g,S)
    for i in range(1,P):
        if a==nach(pot(S,i),g):return i
    raise AssertionError
def gapklassen(auf): # auf: {Schlüssel: (n,Erzeuger,Ordnung,ob Zentralisatoren)}
    fn=f'{DAT}/kl_p{P}_j{J}.txt';da={}
    if os.path.exists(fn):
        for z in open(fn):
            x=z.rstrip('\n').split('|');da[x[0]]=x[1]
    neu=[k for k in auf if k not in da]
    if neu:
        g=f'{DAT}/tmp_{os.getpid()}.g';out=f'{DAT}/tmp_{os.getpid()}.txt'
        with open(g,'w') as f:
            f.write('w:=function(x) return Concatenation("[",JoinStringsWithSeparator(List(x,r->String(Sum([1..Length(r)],i->2^(i-1)*IntFFE(r[i])))),","),"]");end;;\n')
            f.write('ma:=function(l) local n;n:=Length(l);return List(l,x->List([1..n],i->Z(2)^0*(QuoInt(x,2^(i-1)) mod 2)));end;;\n')
            for k in neu:
                n,G,o,z=auf[k]
                f.write(f'G:=Group(List({[list(x) for x in G]},ma));; C:=ConjugacyClasses(G);;\n')
                f.write(f'if Size(G)={o} and Sum(C,Size)=Size(G) then AppendTo("{out}","{k}|",JoinStringsWithSeparator(List(C,c->Concatenation(w(Representative(c)),"*",String(Size(c)),"*",'+('JoinStringsWithSeparator(List(GeneratorsOfGroup(Centralizer(c)),w),"&")' if z else '""')+')),";"),"\\n"); fi;;\n')
            f.write('QUIT;\n')
        r=subprocess.run([GAP,'-q',g],stdin=subprocess.DEVNULL,capture_output=True,text=True)
        L=open(out).read().replace('\\\n','').replace(' ','').split('\n') if os.path.exists(out) else [];L=[x for x in L if x]
        assert len(L)==len(neu),('GAP',r.stdout[-500:],r.stderr[-300:])
        for x in L:a,c=x.split('|');da[a]=c
        with open(fn,'a') as f:
            for x in L:f.write(x+'\n')
        os.remove(g);os.remove(out)
    r={}
    for k,(n,G,o,z) in auf.items():
        L=[]
        for c in da[k].split(';'):
            a,s,ze=c.split('*');L.append((eval(a),int(s),[eval(x) for x in ze.split('&')] if ze else []))
        assert sum(x[1] for x in L)==o and all(rang(x[0])==n for x in L);r[k]=L
    return r
def typen(a): # Jordantypen (m_1..m_Q) der Dimension a
    def rec(l,left):
        if l==0:
            if left==0:yield ()
            return
        for x in range(left//l+1):
            for r in rec(l-1,left-l*x):yield r+(x,)
    return list(rec(Q,a))
def btypen(n):return [b for b in itertools.product(range(n+1),repeat=NO) if sum(b)==n]
KL0={};KL1={};TI={}
def schl0(m,l0):return 'x'+'_'.join(map(str,m))+f'_c{l0}'
def schl1(b):return 'w'+'_'.join(map(str,b))
def tafeln(Dl,Wl):
    auf={}
    for (m,l0) in {(D[0],D[2]) for D in Dl}|{(w[0],0) for w in Wl}:
        n=sum((l+1)*x for l,x in enumerate(m))
        if n:G,o=gruppe0(m,l0);auf[schl0(m,l0)]=(n,G,o,False)
        else:KL0[m,l0]=[([],1)]
    b1={D[1] for D in Dl}|{w[1] for w in Wl}
    for b in b1:
        if sum(b):G,o,Ti=gruppe1(b);TI[b]=Ti;auf[schl1(b)]=(DW*sum(b),G,o,len(inde(b))>1)
        else:KL1[b]=[(i,[],1) for i in range(1,P)]
    r=gapklassen(auf)
    for (m,l0) in {(D[0],D[2]) for D in Dl}|{(w[0],0) for w in Wl}:
        if (m,l0) not in KL0:
            T=jordan(m);N=stufen(nu(T));c=cvek(m,l0);L=[(g,s) for g,s,_ in r[schl0(m,l0)]]
            for g,s in L:assert nach(g,T)==nach(T,g) and rest(N,ap(g,c)^c)==0
            KL0[m,l0]=L
    for b in b1:
        if b in KL1:continue
        S,T=modul([0]*Q,b);I=inde(b);L=[]
        for g,s,ze in r[schl1(b)]:
            assert nach(g,T)==nach(T,g);i=index(S,g);iz={1}
            if len(I)>1:
                ez={index(S,z) for z in ze}
                while 1:
                    n=iz|{x*y%P for x in iz for y in ez}
                    if n==iz:break
                    iz=n
            rep=[];offen=set(I)
            while offen:
                x=min(offen);offen-={x*y%P for y in iz};rep.append(x)
            assert s%len(rep)==0
            for x in rep:t=TI[b][x];L.append((i,nach(t,nach(g,inv(t))),s//len(rep)))
        KL1[b]=L
# ---- Überdeckung von V: Paare (x,t), Produkt mit bilinearem Kozykel ----
class Cover:
    def __init__(s,S,T,c):
        d=s.d=len(S);s.ix=[[0]*d for _ in range(d)];k=0
        for i in range(d):
            for j in range(i+1):s.ix[i][j]=1<<k;k+=1
        s.D=k;s.Z=[[0]*(1<<0)]
        s.zeile=[[sum(s.ix[i][j] for j in range(i+1) if y>>j&1) for y in range(1<<d)] for i in range(d)] # beta(e_i,y)
        s.S,s.T,s.c0=S,T,c
        h=(S,[0]*d,s.aufM(S));a=h
        for _ in range(P):a=s.o(a,h)
        s.sg=a;s.sp=[(E(d),[0]*d,E(s.D))]
        for _ in range(P-1):s.sp.append(s.o(a,s.sp[-1]))
        e=s.o(a,s.sp[-1]);assert e[0]==E(d) and not any(e[1])
        s.SM=a[2];s.ta=s.mittel(T,R);s.TM=s.ta[2];s.cs=s.fest(c)
        q=s.ta
        for _ in range(Q-1):q=s.o(s.ta,q)
        s.Delta=[]
        for k in range(d):
            y=(1<<k,0);w=s.konj(y,s.cs);z=(q[0][k],q[1][k]);assert w[0]==z[0];s.Delta.append(w[1]^z[1])
        z=s.w(s.ta,s.cs);assert z[0]==c;s.kappa=z[1]^s.cs[1];assert ap(s.SM,s.kappa)==s.kappa
    def b(s,x,y):
        r=0
        while x:
            l=x&-x;r^=s.zeile[l.bit_length()-1][y];x^=l
        return r
    def m(s,a,b):return (a[0]^b[0],a[1]^b[1]^s.b(a[0],b[0]))
    def i(s,a):return (a[0],a[1]^s.b(a[0],a[0]))
    def konj(s,y,c):return (y[0],y[1]^s.b(y[0],c[0])^s.b(c[0],y[0])) # c^-1 y c
    def aufM(s,G):
        r=[0]*s.D
        for i in range(s.d):
            for j in range(i+1):r[s.ix[i][j].bit_length()-1]=s.b(G[i],G[i]) if i==j else s.b(G[i],G[j])^s.b(G[j],G[i])
        return r
    def w(s,h,a):
        r=(0,ap(h[2],a[1]));x=a[0]
        while x:
            l=x&-x;k=l.bit_length()-1;r=s.m(r,(h[0][k],h[1][k]));x^=l
        return r
    def o(s,g,h): # g o h
        L=[s.w(g,(x,t)) for x,t in zip(h[0],h[1])];return ([x[0] for x in L],[x[1] for x in L],nach(g[2],h[2]))
    def mittel(s,G,i): # Hebung mit g sg = sg^i g
        h=(G,[0]*s.d,s.aufM(G));T=[0]*s.d;l=s.sp[(-i)%P]
        for _ in range(P):T=plus(T,h[1]);h=s.o(l,s.o(h,s.sg))
        assert h[0]==G and not any(h[1]);h=(G,T,h[2]);x=s.o(h,s.sg);y=s.o(s.sp[i%P],h);assert x==y;return h
    def fest(s,x):
        a=(x,0);t=0
        for _ in range(P):t^=a[1];a=s.w(s.sg,a);assert a[0]==x
        r=(x,t);assert s.w(s.sg,r)==r;return r
    def alpha(s,g,z,i): # a (auf der Basis von V) und b
        h=s.mittel(g,i);zs=s.fest(z);w=s.i(zs);a=[]
        for k in range(s.d):
            v=(1<<k,0);x=s.w(s.ta,s.w(h,v));y=s.w(h,s.w(s.ta,v));y=s.m(s.m(zs,y),w) # inn_w(y)=w^-1 y w, w=z*^-1
            assert x[0]==y[0];a.append(x[1]^y[1])
        W=w;pr=w
        for _ in range(Q-1):W=s.m(s.m(w,s.w(s.ta,W)),zs);pr=s.m(W,pr)
        e=s.m(s.m(s.i(s.cs),s.w(h,s.cs)),pr);assert e[0]==0;return h,a,e[1],w[0]
# ---- Zählung zu D und W ----
def enc(pi,de,m,D,d,e):
    r=0;o=0
    for x in pi:r|=x<<o;o+=e
    for x in de:r|=x<<o;o+=e
    return r|m<<o
def halbeinfach(SW,TW,om): # Teilräume Y des Dualraums von W, stabil und halbeinfach, mit mu(0,Y); Y als Liste von Funktionalen
    e=len(SW);tr=lambda A:[sum((A[i]>>k&1)<<i for i in range(e)) for k in range(e)];Op=[tr(SW),tr(TW),tr(om)]
    def huelle(v):
        S={};st=[v]
        while st:
            x=st.pop();y=x
            while y:
                h=y.bit_length()
                if h in S:y^=S[h]
                else:S[h]=y;st+=[ap(A,x) for A in Op];break
        return S
    def norm(S):
        B=sorted(S.values(),reverse=True);r=[]
        for i,v in enumerate(B):
            for u in B[i+1:]:
                if v>>(u.bit_length()-1)&1:v^=u
            r.append(v)
        # vollständig reduziert von unten
        T={}
        for v in sorted(S.values()):
            for h in sorted(T,reverse=True):
                if v>>(h-1)&1:v^=T[h]
            T[v.bit_length()]=v
        for h in sorted(T):
            for g in T:
                if g>h and T[g]>>(h-1)&1:T[g]^=T[h]
        return tuple(sorted(T.values()))
    zy={}
    for v in range(1,1<<e):zy[norm(huelle(v))]=1
    zy=sorted(zy,key=len);ein=[]
    for Y in zy:
        S=stufen(Y)
        if not any(all(rest(S,x)==0 for x in Z) for Z in ein):ein.append(Y)
    alle={():1};front=[()];ordn=[()]
    while front:
        n=[]
        for Y in front:
            for Z in ein:
                U=norm(stufen(Y+Z))
                if U not in alle:alle[U]=None;n.append(U);ordn.append(U)
        front=n
    ordn.sort(key=len);MU={}
    for Y in ordn:
        S=stufen(Y);MU[Y]=1 if not Y else -sum(MU[Z] for Z in ordn if len(Z)<len(Y) and all(rest(S,x)==0 for x in Z))
    return [(Y,MU[Y]) for Y in ordn if MU[Y]]
def spur(Y,pi): # Bits phi(pi(s)) für phi in Y
    r=0;o=0
    for f in Y:
        for x in pi:
            if bin(f&x).count('1')&1:r|=1<<o
            o+=1
    return r
HE={}
def aufgabe(x):
    (m,b,l0),e,gi=x;a=sum((l+1)*y for l,y in enumerate(m));S,T=modul(m,b);d=len(S);c=cvek(m,l0);C=Cover(S,T,c);D=C.D
    g0,s0=KL0[m,l0][gi];I=inde(b);NX=nu(jordan(m));K=kern(NX) if a else [] # Kern der Norm auf V^sigma
    cx=c;zg=loese(NX,ap(g0,cx)^cx) if a else 0;assert zg is not None
    KS=stufen([ap(g0,k)^k for k in K]);zr=[];ges=set()
    for t in range(1<<len(K)):
        z=komb([t],K)[0] if K else 0;q=rest(KS,z)
        if q not in ges:ges.add(q);zr.append(zg^z)
    AD=autx(m)//beta(m,l0)
    al=[]
    for i,g1,s1 in KL1[b]:
        if i not in I:continue
        g=summe(g0,g1);assert all(ap(g,S[k])==ap(pot(S,i),g[k]) for k in range(d))
        for z in zr:al.append((i,g,Fraction(s0*s1,len(zr)),C.alpha(g,z,i)))
    G1=1
    for y in b:G1*=gl(y,KO)
    nenn=AD*G1*len(I);erg={}
    # Dimensionen der Moduln in M
    msig=len(kern(plus(C.SM,E(D))))
    Ti=pot(T,Q-1)
    for (mw,bw) in WT[e]:
        aw=sum((l+1)*y for l,y in enumerate(mw))
        if aw>msig or DW*sum(bw)>D-msig:continue
        SW,TW=modul(mw,bw);PI=homs(C.SM,SW,C.TM,TW)
        if rang([v for pi in PI for v in pi])<e:continue
        HS=homs(S,SW);WS=komb(kern(plus(SW,E(e))),E(e));nW=nu(TW)
        # Gleichungen (I),(II)
        TP=[pot(TW,l) for l in range(Q)];TV=[pot(T,(Q-l)%Q) for l in range(Q)]
        def lhs(pi,de,mm):
            z=0;o=0
            for k in range(d):
                y=ap(pi,C.Delta[k]) if pi else 0
                if de:
                    for l in range(Q):y^=ap(TP[l],ap(de,TV[l][k]))
                z|=y<<o;o+=e
            return z|((ap(de,c) if de else 0)^ap(TW,mm)^mm^(ap(pi,C.kappa) if pi else 0))<<o
        n0=[0]*D;n1=[0]*d;roh=[(pi,n1,0) for pi in PI]+[(n0,de,0) for de in HS]+[(n0,n1,mm) for mm in WS]
        L=[]
        for t in kern([lhs(*x) for x in roh]):
            pi,de,mm=n0,n1,0
            while t:
                y=t&-t;q=roh[y.bit_length()-1];pi=plus(pi,q[0]);de=plus(de,q[1]);mm^=q[2];t^=y
            L.append((pi,de,mm))
        th=[enc(n0,plus(ep,nach(TW,nach(ep,Ti))),ap(ep,c),D,d,e) for ep in HS]+[enc(n0,n1,ap(nW,y),D,d,e) for y in WS]
        TH=stufen(th);nT=len(th);kT=nT-len(TH);Lc=[enc(*x,D,d,e) for x in L]
        oms=[(i,summe(o0,o1),so*s1) for o0,so in KL0[mw,0] for i,o1,s1 in KL1[bw]]
        AW=autx(mw)
        for y in bw:AW*=gl(y,KO)
        tot=Fraction(0)
        for i,om,so in oms:
            A_=[x for x in al if x[0]==i]
            if not A_:continue
            key=(mw,bw,tuple(om))
            if key not in HE:HE[key]=halbeinfach(SW,TW,om)
            Yl=HE[key];sp=[[spur(Y,pi) for pi,_,_ in L] for Y,_ in Yl]
            for _,g,ge,(h,av,bv,wb) in A_:
                gin=inv(g);gM=inv(h[2]);bild=[];tb=nach(gin,Ti) # u -> gamma^-1 tau^-1 u
                gt=[ap(gin,ap(Ti,1<<k)) for k in range(d)]
                avu=[ap(av,x) for x in gt];tw=[ap(TV[0],wb)]
                tws=[];y=wb
                for l in range(1,Q):y=ap(T,y);tws.append(y)
                for pi,de,mm in L:
                    p2=nach(om,nach(pi,gM));d2=[ap(p2,avu[k])^ap(om,ap(de,gin[k])) for k in range(d)]
                    m2=ap(p2,bv)^ap(om,mm);mu=0
                    for y in tws:mu=ap(TW,mu)^ap(d2,y);m2^=mu
                    bild.append(enc(p2,d2,m2,D,d,e))
                f=[rest(TH,x^y) for x,y in zip(bild,Lc)]
                sh=(D+d+1)*e
                for (Y,mu),s_ in zip(Yl,sp):
                    r=rang([x|z<<sh for x,z in zip(f,s_)] if Y else f)
                    # Lösungen (x,t): 2^(dim L - r) * 2^(kT); geteilt durch 2^nT
                    tot+=ge*so*mu*Fraction(2**(len(L)-r+kT),2**nT)
        k=(aw,);erg[k]=erg.get(k,0)+tot/(nenn*AW)
    return (d,e,a),erg
def main():
    global WT
    MA=MT;Dl=[]
    for d in range(2,MA):
        e=MA-d
        if e>d*(d+1)//2:continue
        for nb in range(1,d//DW+1):
            for b in btypen(nb):
                if any(tuple(b[PERM[i][o]] for o in range(NO))>b for i in range(1,P)):continue
                for m in typen(d-DW*nb):
                    for l0 in range(Q):
                        if l0 and not m[l0-1]:continue
                        Dl.append((m,b,l0,e))
    es=sorted({x[3] for x in Dl});WT={e:[(m,b) for nb in range(e//DW+1) for b in btypen(nb) for m in typen(e-DW*nb)] for e in es}
    # Moduln, die nicht in M liegen, brauchen keine Klassen
    dm=max([x for x in [0]+[d for d in range(2,MA) if MA-d<=d*(d+1)//2]])
    tafeln(Dl,[w for e in es for w in WT[e]])
    L=[((m,b,l0),e,k) for m,b,l0,e in Dl for k in range(len(KL0[m,l0]))];R_={}
    L.sort(key=lambda x:-x[1])
    with get_context('fork').Pool(NP) as pool:
        for k,v in pool.imap_unordered(aufgabe,L,chunksize=1):
            for w,z in v.items():R_[k+w]=R_.get(k+w,0)+z
    s=0
    for (d,e,a,aw),v in sorted(R_.items()):
        assert v.denominator==1,('nicht ganz',d,e,a,aw,v)
        if v:print(f'{P<<(MT+J)};H{Q};{d},{e};{a},{aw};{int(v)}',flush=True);s+=int(v)
    print(f'# p={P} j={J} |N|=2^{MT}, Klasse 2: {s}')
if __name__=='__main__':main()

"""Verifiziere die Klassendatei von Weg A für p=3,j=1 ohne GAP.
Fester Teil: Anzahlen invertierbarer Intertwiner über Gleichungen für X.
Bewegter Teil: alle 2*GL_b(2) einzeln unter Konjugation.
"""
import ast,itertools,re,sys
from collections import Counter,defaultdict
from pathlib import Path
assert __debug__
cap=int(sys.argv[1])
file=Path('daten/marke/l9/stand/k2_p3_j1/daten/wirkung/k2/kl_p3_j1.txt')
def bits(x):
    while x:
        a=x&-x;yield a.bit_length()-1;x^=a
def app(m,x):
    r=0
    for i in bits(x):r^=m[i]
    return r
def comp(a,b):
    return tuple(app(a,x) for x in b)
def extend(rows,x):
    while x:
        i=x.bit_length()-1
        if not rows[i]:
            rows[i]=x;return 1
        x^=rows[i]
    return 0
def span(B):
    L=[0]
    for x in B:L+=[y^x for y in L]
    return set(L)
def mask(B):
    return sum(1<<x for x in B)
def gl(n):
    v=1
    for i in range(n):v*=2**n-2**i
    return v
def check_moving(b,cls):
    # tau auf einem einfachen Summanden hat in diesen Koordinaten Spalten 1,3.
    tw=tuple(x<<(2*i) for i in range(b) for x in (1,3))
    def block(g):
        return tuple(sum(1<<(2*i+j) for i in bits(x)) for x in g for j in (0,1))
    G=set()
    for B in itertools.permutations(range(1,1<<b),b):
        if len(span(B))==1<<b:
            a=block(B)
            G.update((a,comp(tw,a)))
    assert len(G)==2*gl(b)
    todo=G.copy()
    gens=[block([1<<k if k!=i else (1<<k)^(1<<j) for k in range(b)])
            for i,j in itertools.permutations(range(b),2)]
    for h,size,central in cls:
        assert h in todo;todo.remove(h)
        # GL wird von den elementaren Scherungen erzeugt. Der zweite Faktor ist zentral.
        orbit=[h]
        for x in orbit:
            for a in gens:
                y=comp(a,comp(x,a))
                if y in todo:todo.remove(y);orbit.append(y)
        assert len(orbit)==size
        assert all(z in G and comp(h,z)==comp(z,h) for z in central)
        assert any(z!=block(tuple(sum(1<<i for i in range(b) if x>>(2*i)&1) for x in z[::2])) for z in central)
    assert not todo

def kernel_terms(t,g):
    # Nichtnullkern trifft Fix(t), da t unipotent. Darin enthält er
    # mindestens einen minimalen g-stabilen Teilraum.
    n=len(t)
    cyclic={}
    for x in range(1,1<<n):
        if app(t,x)!=x:continue
        L=[0]*n
        while extend(L,x):x=app(g,x)
        B=[x for x in L if x]
        cyclic[mask(span(B))]=B
    atoms=[]
    for y in sorted(cyclic,key=int.bit_count):
        if not any(z&y==z for z in atoms):atoms.append(y)
    # Koeffizientensammlung der Inklusion-Exklusion über die Minimalräume.
    coeff={1:1};basis={1:()}
    for y in atoms:
        delta=defaultdict(int)
        for z,a in coeff.items():
            if not a:continue
            u=z
            if z&y!=y:
                vs=tuple(bits(z));w=0
                for i in bits(y):
                    for j in vs:w|=1<<(i^j)
                u=w;basis[u]=basis[z]+tuple(cyclic[y])
            delta[u]-=a
        for z,a in delta.items():coeff[z]=coeff.get(z,0)+a
    return [(basis[y],v) for y,v in coeff.items() if v]

def iso(t,g,h,flag,terms):
    # Variablen in den n Zeilen von X, letzter Platz als Konstante.
    n=len(t);m=n*n
    rows=[0]*(m+1);rank=0
    for a,b in [(t,t),(g,h)]:
        for i in range(n):
            for j in range(n):
                y=a[j]<<(n*i)
                for k in range(n):
                    if b[k]>>i&1:y^=1<<(n*k+j)
                rank+=extend(rows,y)
    if flag:
        for i in range(n):
            if t[i]!=1<<i:continue
            # Auslassen der Bildbasisvektoren von t-1.
            if any((v^(1<<j))==1<<i for j,v in enumerate(t)):continue
            rank+=extend(rows,(1<<(n*i)) | (int(i==0)<<m))
        for i in range(n):
            if t[i]!=1<<i:rank+=extend(rows,1<<(n*i))
    def bad(R):
        x=1<<m
        while x:
            r=R[x.bit_length()-1]
            if not r:return False
            x^=r
        return True
    if bad(rows):return 0
    total=0
    for B,mu in terms:
        a=rank;L=rows.copy()
        for v in B:
            for i in range(n):a+=extend(L,v<<(n*i))
        if not bad(L):total+=mu*(1<<(m-a))
    return total

def check_fixed(a,b,flag,cls):
    n=a+2*b;id=tuple(1<<i for i in range(n))
    t=tuple((1<<i)^((1<<(i+1)) if i>=a and (i-a)%2==0 else 0) for i in range(n))
    order=gl(a)*gl(b)*2**(2*a*b+b*b)
    if flag:assert order%(2**a-1)==0;order//=2**a-1
    im=span([x^y for x,y in zip(t,id)])
    assert sum(s for g,s,c in cls)==order
    same=defaultdict(list);pairs=0
    for g,s,central in cls:
        assert len(g)==n and len(span(g))==2**n and max(g)<1<<n
        assert comp(g,t)==comp(t,g) and (not flag or (g[0]^1) in im)
        if g==id:assert s==1 and not same[s]
        else:
            terms=kernel_terms(t,g)
            assert iso(t,g,g,flag,terms)*s==order,(a,b,flag,g,s)
            for h in same[s]:
                assert iso(t,g,h,flag,terms)==0,(g,h)
                pairs+=1
        same[s].append(g)
    return pairs

total=0;z=0;q=0
for line in file.read_text().splitlines():
    key,s=line.split('|')
    L=[]
    for entry in s.split(';'):
        g,b,h=entry.split('*')
        L.append((tuple(ast.literal_eval(g)),int(b),[tuple(ast.literal_eval(x)) for x in h.split('&') if x]))
    n=len(L[0][0])
    if n>cap:continue
    if key[0]=='w':check_moving(int(key[1:]),L)
    else:
        a,b,flag=map(int,re.fullmatch(r'x(\d+)_(\d+)_c(\d+)',key).groups())
        q+=check_fixed(a,b,flag,L)
    print(key,len(L),flush=True)
    total+=len(L);z+=1
print('Tabellen',z,'Klassen',total,'zusätzliche Transportertests',q)

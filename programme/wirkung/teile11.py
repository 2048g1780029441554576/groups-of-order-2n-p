"""teile11.py DATEI... : fügt die Teile eines Laufs von wirkung11 zusammen. Klasse 1 und 2 und die Zeilen '# KIND' müssen in allen Teilen gleich sein,
Klasse >=3 wird addiert. Bricht ab, wenn ein Teil fehlt oder doppelt ist. Ausgabe wie wirkung (ohne Klasse 2 der größten Ordnung)."""
import sys,re,collections
D=collections.defaultdict(list)
for f in sys.argv[1:]:
    t=open(f).read(); m=re.search(r'^# GEBAUT (\d+) TEIL (\d+)/(\d+) D (\d+)$',t,re.M); assert m,('unvollständig',f)
    D[int(m[4])].append((int(m[2]),int(m[3]),int(m[1]),t))
if 0 not in D: # nach d geteilt: alle d von 2 bis |N| müssen da sein (|N| aus '# ACHTUNG')
    M={int(re.search(r'\|N\|=2\^(\d+)',x[3])[1]) for L in D.values() for x in L};assert len(M)==1 and sorted(D)==list(range(2,min(M)+1)),('d fehlt',sorted(D),M)
erg=collections.Counter();kind={};gebaut=0
for d,L in sorted(D.items()):
    T=L[0][1]; assert sorted(x[0] for x in L)==list(range(T)) and all(x[1]==T for x in L),('Teile fehlen',d,T,sorted(x[0] for x in L))
    fest=None
    for k,_,g,t in L:
        gebaut+=g; a={};kk={}
        for z in t.split('\n'):
            if z.startswith('# KIND'):_,_,p,n=z.split();kk[p]=int(n)
            elif z and z[0]!='#':
                o,ty,p,fx,n=z.split(';')
                if p.count(',')<2:a[o,ty,p,fx]=int(n)
                else:erg[o,ty,p,fx]+=int(n)
        kind.setdefault(d,collections.Counter()).update(kk)
        assert fest is None or fest==a,('Klasse 1/2 ungleich',d,k); fest=a
    erg.update(fest)
K=collections.Counter()
for d in kind:K.update(kind[d])
c2=collections.Counter(); omax=max([int(o) for o,_,_,_ in erg],default=0)
for (o,ty,p,fx),n in erg.items():
    if p.count(',')==1 and int(o)<omax:c2[p]+=n
assert dict(c2)=={p:n for p,n in K.items()},('Kinderzahl ungleich Klasse-2-Zahl',{p:(c2[p],K[p]) for p in set(c2)|set(K) if c2[p]!=K[p]})
for (o,ty,p,fx),n in sorted(erg.items(),key=lambda x:(int(x[0][0]),x[0][1],[int(y) for y in x[0][2].split(',')],[int(y) for y in x[0][3].split(',')])):print(o,ty,p,fx,n,sep=';')
print('# Teile vollständig, gebaute Gruppen',gebaut,'Kinder elementarabelscher Eltern',sum(K.values()))

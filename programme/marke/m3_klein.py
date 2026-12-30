"""Klasse 2 und zyklische Frattinigruppe mit höherer Marke."""
from lauf import profile, D, fmt
import csv, sys
from collections import Counter
from functools import cache
from klasse2_rang import gl_classes, nullity_kronecker
from klasse2_birkhoff import act, rank, symmetric
from zyklisch_burnside import alternating
from zentral.zentral import primary, shape, irreducibles, quotient

def divide(a,b):
    v,r=divmod(a,b)
    assert r==0
    return v

def birk(s,k):
    coeff=[1]+[0]*k
    for f in irreducibles(k):
        typ=shape(s,f,k)
        if typ:
            v=primary(typ,f.bit_length()-1,k)
            coeff=[sum(v[j]*coeff[i-j] for j in range(i+1)) for i in range(k+1)]
    return coeff[k]

def maps(s,k):
    if k<0:return 0
    den,cls=gl_classes(k)
    return divide(sum(w<<nullity_kronecker(s,h) for w,h in cls),den)

def fix(a):
    return len(a)-rank(v^(1<<i) for i,v in enumerate(a))

@cache
def small(d,e):
    den,cls=gl_classes(d)
    total=central=0
    for w,g in cls:
        s=symmetric(g)
        b=fix(alternating(g)) if e==1 else 0
        for ell in range(1,1<<d):
            if act(g,ell)!=ell:continue
            u=quotient(s,ell)
            x=birk(u,e-1)
            assert x==maps(u,e-1)-maps(u,e-2)
            total+=w*x
            if e==1:central+=w<<(b+fix(quotient(g,ell)))
    if e==1:
        analytic=0
        for r in range(d//2+1):
            l=d-2*r
            if l:analytic+=1+(r>0)+(l>=2)
            if r:analytic+=2+(r>1)+(l>0)
        assert divide(central,den)==analytic
    return divide(total,den),divide(central,den)

def low(n):
    rows={}
    for p in profile(n):
        if len(p)==2:rows[2,p]=small(*p)[0]
        if len(p)>2 and p[1]==1:
            for j in range(2,len(p)+1):
                rows[j,p]=1 if j==len(p) else small(p[0],1)[1]
    return rows

def gap(o):
    n=(o&-o).bit_length()-1
    if o in [80,160,320,640]:
        files=[D.parent/'eichung'/f'soll_{o}.csv']
    else:
        first,last={272:(1,54),544:(1,246),1552:(1,54),1280:(1083473,1116308)}[o]
        files=[D/f'gap_{o}_{a}_{min(a+3999,last)}.txt' for a in range(first,last+1,4000)]
    rows=Counter()
    for path in files:
        count=0
        for a,b,s,k,v in csv.reader(path.open(),delimiter=';'):
            assert int(a)==o
            count+=int(v)
            if o==1280:assert b=='B4'
            if not b.startswith('B') or b=='B2':continue
            p=tuple(map(int,s.split(',')))
            j=int(b[1:]).bit_length()-1
            assert k=='' and sum(p)==n and b==f'B{1<<j}' and 2<=j<=len(p)
            rows[j,p]+=int(v)
        if path.name.startswith('gap_'):
            _,_,x,y=path.stem.split('_')
            assert count==int(y)-int(x)+1
    sums=Counter()
    for (j,p),v in rows.items():sums[j]+=v
    if o in (80,160,320,640,1280):assert sums=={2:{80:9,160:40,320:243,640:2183,1280:32836}[o]}
    r=o>>n
    js=range(2,min(n,((r-1)&(1-r)).bit_length()-1)+1)
    assert set(sums)==set(js)
    return n,js,rows

def compare(data,partial=False):
    for o in (80,160,320,640,1280,272,544,1552):
        n,js,rows=gap(o)
        if n not in data:continue
        real={(j,p):v for (j,p),v in rows.items() if not partial or len(p)==2 or p[1]==1}
        pred={(j,p):v for (j,p),v in data[n].items() if j in js and v}
        assert real==pred,(o,Counter(real)-Counter(pred),Counter(pred)-Counter(real))
        print(o,'Teilabgleich' if partial else 'alle',len(pred),'positive Profile und Ziele',*[sum(v for (i,p),v in real.items() if i==j) for j in js])
if __name__=='__main__':
    assert __debug__
    data={n:low(n) for n in map(int,sys.argv[1:])}
    compare(data,True)
    for n,r in data.items():
        print(n,len(r),'Klasse 2',sum(v for (j,p),v in r.items() if len(p)==2))

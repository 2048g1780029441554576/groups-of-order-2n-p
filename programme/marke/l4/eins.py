"""Unabhängige Kontrolle der Elementarprofile durch zwei Burnside-Summen."""
from math import comb,gcd,lcm
from collections import Counter
import sys
from auswertung import cases,data,compare,elementary
from modules0 import trivial,power,eye,rank
from module import gl,act,compose

def exact(a,b):
    v,r=divmod(a,b)
    assert not r
    return v

def typ(t,m):
    v=list(range(1<<len(t)))
    shape=[]
    for i in range(m):
        v=[act(t,x)^x for x in v]
        shape.append(len(set(v)))
    assert shape[-1]==1
    return tuple(shape)

def fixed():
    # Alle möglichen T aus GL-Klassen, Vergleich der Klassenlängen.
    expected={}
    for d,cls in trivial():
        if not d:continue
        for m in (2,4):
            if d>7-m.bit_length()+1:continue
            for w,g in cls:
                if power(g,m)==eye(d):
                    tag=(m,d,typ(g,m))
                    assert tag not in expected
                    expected[tag]=w
    vals=Counter()
    with (data/'paar.dir').open() as f, (data/'dir.in').open() as inp:
        for line,src in zip(f,inp,strict=True):
            p,m,d,o,n,*cols=map(int,line.split())
            pp,mm,dd,order,*raw=map(int,src.split())
            assert (p,m,d)==(pp,mm,dd) and cols==raw[:2*d] and order%o==0
            rows=[list(map(int,next(f).split())) for _ in range(n)]
            if p!=1:continue
            t=tuple(cols[d:])
            assert power(t,m)==eye(d)
            assert expected.pop((m,d,typ(t,m)))==exact(gl(d),o)
            ker={x for x in range(1<<d) if act(t,x)==x}
            im=set()
            for x in range(1<<d):
                y=0
                for _ in range(m):
                    y^=x
                    x=act(t,x)
                im.add(y)
            assert im<=ker
            total=mass=0
            for a,w,*g in rows:
                assert a==1 and compose(g,t)==compose(t,g) and rank(g)==d
                mass+=w
                total+=w*sum((x^act(g,x)) in im for x in ker)
            assert mass==o
            vals[m,d]+=exact(total,o*len(im))
    assert not expected
    return vals

def alternate(n,vals):
    out=Counter()
    for p,f,j in cases(n):
        m=1<<j
        u=lcm(f,m)
        k=exact(p-1,u)
        for t in range(1,(n-j)//u+1):
            # Rotation von k Stellen mit Summenwert t.
            num=0
            for shift in range(k):
                cycles=gcd(k,shift)
                length=k//cycles
                if t%length==0:num+=comb(t//length+cycles-1,cycles-1)
            a=n-j-u*t
            x=1 if not a or not j else vals[m,a]
            assert x>0
            out[n,p,j,(n-j,),(a,)]=exact(num,k)*x
    return out

if __name__=='__main__':
    vals=fixed()
    print('Burnside für den Fixteil',sorted(vals.items()))
    for n in range(3,int(sys.argv[1])+1):
        a=alternate(n,vals)
        compare(elementary(n),a)
        print(n,len(a),sum(a.values()))

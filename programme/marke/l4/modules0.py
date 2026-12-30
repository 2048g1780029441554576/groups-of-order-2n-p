"""Normalisatoren auf Einzelschichten. Keine quadratischen Eltern als Eingabe."""
from pathlib import Path
from ast import literal_eval
from collections import Counter
from module import gl, module, canonical, types, multiplicities, diagonal, compose

data = Path('daten/marke/l4')
op = Path('daten/rahmen/op')
primes = (3, 5, 7, 17, 31)


def eye(d):
    return tuple(1 << i for i in range(d))


def power(g, i):
    x = eye(len(g))
    for _ in range(i):
        x = compose(g, x)
    return x


def rank(cols):
    piv = {}
    for y in cols:
        while y:
            b = y.bit_length()
            if b not in piv:
                piv[b] = y
                break
            y ^= piv[b]
    return len(piv)


def bewegte():
    # Die Einträge sind geordnet wie in norm.in. Die Klassen auf der
    # bewegten Schicht kommen aus der GAP-Rechnung für n <= 10.
    with (op/'paar.norm').open() as f:
        for p in primes[:-1]:
            for t in multiplicities(p, 9):
                if not any(t):
                    continue
                s, order, _, A = module(p, t)
                tag, n = next(f).split()
                assert tag == 'P'
                rows = []
                for _ in range(int(n)):
                    a, w, *g = map(int, next(f).split())
                    rows.append((a, w, tuple(g)))
                if p == 3 or not canonical(p, t):
                    continue
                assert Counter({a: sum(w for b, w, g in rows if a == b) for a in A}) == {
                    a: order for a in A}
                weights = [x for count, orbit in zip(t, types(p)[2]) for _ in range(count) for x in orbit]
                yield p, s, weights, order*len(A), rows
        assert not f.read().strip()


def trivial():
    lines = Path('daten/rahmen/m4/vertreter.txt').read_text().splitlines()
    table = {k[4:]: literal_eval(s) for k, s in (line.split(' := ') for line in lines)}
    for d in range(8):
        rows = list(zip(table['weights'+str(d)], map(tuple, table['matrices'+str(d)]), strict=True))
        assert sum(w for w, g in rows) == gl(d)
        assert all(rank(g) == len(g) == d for w, g in rows)
        yield d, rows


def field(f):
    for pol in range(2**f+1, 2**(f+1), 2):
        a=[]
        t=1
        for _ in range(2**f-1):
            a.append(t)
            t *= 2
            if t >> f: t ^= pol
        if t==1 and len(set(a))==len(a):
            return a
    raise AssertionError(f)

def rare():
    # Normalisator von F_{2^f}^* auf einem irreduziblen p-Modul:
    # Paare (i,k) entsprechen x -> X^i x^(2^k).
    for p,f in ((11,10),(31,5),(73,9),(127,7)):
        log=field(f)
        N=len(log)
        def mul(i,k):
            return tuple(log[(i+(j<<k))%N] for j in range(f))
        s=mul(N//p,0)
        rows=[]
        seen=set()
        for k in range(f):
            for i in range(N):
                if (i,k) in seen:continue
                q=[i]
                seen.add((i,k))
                for b in q:
                    for j in ((b+1-(1<<k))%N, (2*b)%N):
                        if (j,k) not in seen:
                            seen.add((j,k))
                            q.append(j)
                rows.append((pow(2,k,p),len(q),mul(i,k)))
        assert len(seen)==N*f
        orbit=[pow(2,k,p) for k in range(f)]
        yield p,s,orbit,N*f,rows
        if p==31:
            # Bei d=10, e=1 kann nur das duale Paar auf eine
            # nichtverschwindende triviale Quadrik führen.
            rows=[]
            for k in range(f):
                for i in range(N):
                    for j in range(N):
                        b,c=mul(i,k),mul(j,k)
                        rows.append((pow(2,k,p),1,diagonal(b,c)))
                        rows.append((-pow(2,k,p)%p,1,tuple(x<<f for x in b)+c))
            yield p,diagonal(s,power(s,p-1)),orbit+[p-v for v in orbit],2*f*N*N,rows

def records():
    cls=dict(trivial())
    for d in range(1,8):
        yield 1,d,[0]*d,eye(d),gl(d),[(0,w,g) for w,g in cls[d]]
    for s0 in (bewegte(),rare()):
        for p,s,eigen,o,rows in s0:
            assert power(s,p)==eye(len(s)) and rank([x^y for x,y in zip(eye(len(s)),s)])==len(s)
            assert sum(w for a,w,g in rows)==o
            pp={a:power(s,a) for a in {a for a,w,g in rows}}
            for a,w,g in rows:
                assert w>0 and o%w==0 and rank(g)==len(s)
                assert compose(g,s)==compose(pp[a],g)
            for f in range(11-len(s)):
                allrows=[(a,v*w,diagonal(h,g)) for v,h in cls[f] for a,w,g in rows]
                yield p,f,[0]*f+eigen,diagonal(eye(f),s),o*gl(f),allrows

def mass(V, W, k):
    """Surjektionen Γ²V → W mit der vorgegebenen C_p-Wirkung."""
    p, _, ev, *_ = V
    ew = W[2]
    source = Counter((x+y) % p for i, x in enumerate(ev) for y in ev[i:])
    target = Counter((x*k) % p for x in ew)
    done = set()
    result = 1
    for a in range(p):
        if a in done:
            continue
        orb = set()
        b = a
        while b not in orb:
            orb.add(b)
            b = (2*b) % p
        done.update(orb)
        for t in (source, target):
            assert all(t[x] == t[a] for x in orb)
        q = 2**len(orb)
        for i in range(target[a]):
            result *= q**source[a] - q**i
    return result


def masses(M,lo,hi):
    for i,V in enumerate(M):
        p,_,ev,*_=V
        d=len(ev)
        if p==1:continue
        for j,W in enumerate(M):
            e=len(W[2])
            if W[0] not in (1,p) or not lo<=d+e<=hi or e>d*(d+1)//2: continue
            for k in range(1,p if W[0]!=1 else 2):
                yield (i,j,k),mass(V,W,k)

if __name__=='__main__':
    M=list(records())
    with (data/'mod.txt').open('w') as f:
        for i,(p,b,eigen,s,order,rows) in enumerate(M):
            assert len(s)==len(eigen)
            print(i,p,len(s),b,order,len(rows),*s,file=f)
            for a,w,g in rows: print(a,w,*g,file=f)
    with (data/'masses').open('w') as f:
        for tag,v in masses(M,3,11):
            print(*tag,v,file=f)
    print(len(M),'Module')

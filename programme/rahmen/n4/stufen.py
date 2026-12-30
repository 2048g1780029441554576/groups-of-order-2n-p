"""Direkter Test von c2:lem:stufen anhand der mit auszug.g exportierten Gruppen."""
from pathlib import Path
from collections import Counter
from itertools import product
from functools import cache
from json import loads
from sys import argv

root = Path(__file__).resolve().parents[3]
data = (root/'daten/rahmen/n4/auszug.txt').read_text().replace('\n ', ' ')
lines = iter(map(loads, data.splitlines()))
def comp(a,b):
    return b.translate(a.ljust(256,b'\0'))

@cache
def inv(a):
    t = bytearray(len(a))
    for x,y in enumerate(a):
        t[y] = x
    return bytes(t)

def conj(g,t):
    return comp(g,comp(t,inv(g)))

def power(t,q):
    u = bytes(range(len(t)))
    for i in range(q):
        u = comp(t,u)
    return u

def orbits(X,H,act):
    todo = set(X)
    while todo:
        a = min(todo)
        orb = {act(g,a) for g in H}
        assert orb <= todo and a in orb and len(H)%len(orb) == 0
        todo -= orb
        yield a

def test(info,table,layers,sigma,gens,q):
    o,num,p,order = info
    r = p-1 if q==2 else 2
    gamma = [bytes(range(len(table)))]
    seen = set(gamma)
    for a in gamma:
        for b in gens:
            h = comp(a,bytes(b))
            if h not in seen:
                gamma.append(h)
                seen.add(h)
    assert len(gamma) == order
    old = None
    tests = [0,0,0,0,0,0]
    for layer in layers[1:]:
        reps = sorted({min(table[x][z] for z in layer) for x in range(len(table))})
        ix = [reps.index(min(row[z] for z in layer)) for row in table]
        def restrict(a): return bytes(ix[a[x]] for x in reps)
        G = sorted({restrict(g) for g in gamma})
        S = restrict(sigma)
        C = sorted({ix[x] for x,y in enumerate(sigma) if x==y})
        n = len(reps)
        assert C == [x for x in range(n) if S[x] == x]
        B = [[ix[table[x][y]] for y in reps] for x in reps]
        I = [row.index(0) for row in B]
        inn = [bytes(B[B[I[z]][x]][z] for x in range(n)) for z in range(n)]
        H = list(product(G,C))
        X = {(t,c) for t,c in H if conj(t,S)==power(S,r) and power(t,q)==inn[c] and t[c]==c}
        def act(pair,point):
            g,z = pair
            t,c = point
            T = conj(g,t)
            v = 0
            for i in range(q): v = B[T[v]][z]
            return comp(inn[z],T), B[g[c]][v]
        O = list(orbits(X,H,act))
        if old is not None:
            rep0,ix0,prevX,prevO,prevH = old
            def down(a):
                t,c = a
                return bytes(ix0[reps[t[ix[x]]]] for x in rep0),ix0[reps[c]]
            raw = {}
            for a in H: raw.setdefault(down(a),[]).append(a)
            assert set(raw)==set(prevH) and set(map(down,X))<=prevX
            K = raw[(bytes(range(len(rep0))),0)]
            M = {i for i,x in enumerate(reps) if ix0[x]==0}
            assert {y for _,y in K}==M.intersection(C)
            count = 0
            tests[0] += len(prevX)
            tests[1] += len(prevX-set(map(down,X)))
            for x in prevO:
                R = raw[x]
                t,c = R[0]
                St = [a for a in H if down(act(a,(t,c)))==x]
                F = X.intersection(R)
                count += len(list(orbits(F,St,act)))
                for u,v in R:
                    d,m = comp(u,inv(t)), B[I[c]][v]
                    assert (d,m) in K
                    D = power(t,q)
                    for i in range(q): D=comp(conj(power(t,i),d),D)
                    # (I) und (II) als Vergleich der Defekte in der Gruppe
                    assert D == power(u,q)
                    assert B[I[v]][u[v]] == B[B[I[c]][t[c]]][B[B[I[c]][d[c]]][B[t[m]][m]]]
                    assert ((D==inn[c] and u[v]==v) == ((u,v) in F))
                    tests[2] += 1
                    for g,z in St:
                        T,e = conj(g,t),conj(g,d)
                        a,b = act((g,z),(t,c))
                        y,w = act((g,z),(u,v))
                        h = s = 0
                        zz = z
                        for i in range(q):
                            s = B[s][h]
                            zz = T[zz]
                            h = B[T[h]][B[I[zz]][e[zz]]]
                            assert h in M
                        assert y == comp(e,a) and w == B[b][B[g[m]][s]]
                        tests[3] += 1
                        tests[4] += int(s!=0)
                        if (g,z) in K:
                            norm,zz = 0,z
                            for i in range(q): norm,zz=B[norm][zz],t[zz]
                            assert comp(y,inv(u))==comp(g,conj(t,g))
                            assert B[I[v]][w] == B[B[I[c]][g[c]]][norm]
                            tests[5] += 1
            assert count == len(O)
        old = (reps,ix,X,O,H)
    if q==2:
        rows = (root/f'daten/wirkung/index2_{o}.txt').read_text().splitlines()
        assert [(int(a[-2]),int(a[-1])) for a in map(lambda x:x.split(';'),rows) if int(a[0])==num] == [(len(O),order)]
    print(o,num,q,len(X),len(O),*tests,flush=True)
    if o in (48,320,448) and O:
        def dims(sizes):
            return ','.join(str(a.bit_length()-b.bit_length()) for a,b in zip(sizes,sizes[1:]))
        profile = dims(list(map(len,layers)))
        fixed = dims([len(set(P).intersection(C)) for P in layers])
        found[o,q,profile+'|'+fixed] += len(O)

found = Counter()
print('L id q X Bahnen untere_Punkte leere_Fasern Gleichungen affine_Tests Summe_nichtnull Kern')
for j,info in enumerate(lines):
    args = [next(lines) for _ in range(4)]
    if j >= int(argv[1]): break
    for q in ([2,4] if info[2]==5 else [2]):
        test(info,*args,q)
if int(argv[1])==22:
    expected = {}
    for row in (root/'ergebnisse/wirkung.csv').read_text().splitlines()[1:]:
        n,h,profile,value,*_ = row.split(';')
        if not h.startswith('H') or profile=='SUMME': continue
        h,p = h.split(' p=')
        q = 2**int(h[1:])
        o = int(p)*2**int(n)//q
        if (o,q) in [(48,2),(320,2),(320,4),(448,2)]:
            expected[o,q,profile] = int(value)
    assert dict(found)==expected

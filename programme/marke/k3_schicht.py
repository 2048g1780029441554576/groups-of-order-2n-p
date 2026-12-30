"""Dualer Weg für [d,e,1] aus neon. Erstes Argument ist n.
Liest nur die Klassenlisten, berechnet beide Gewichtungen neu und prüft
die unmarkierten Anteile nach Typ und Trägerdimension bis n=11.
"""
from collections import Counter
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
import csv
import sys

sys.path.insert(0, "basis4096/basis2048")
from zentral.zentral import (
    bits, act, unit, rank, symmetric, compose, evaluate, irreducibles,
    gaussian, primary
)
from stabilisatoren import group, normal, name

BASE_KLASSEN = Path("basis4096/basis2048/klassen")
NEW_KLASSEN = Path("basis4096/daten/neon/klassen")


def configs(d, max_e):
    for r in range(d + 1):
        for kind in (["a"] if not r else ["n"] if r % 2 else ["a", "n"]):
            for k in range(1, min(d + 1, max_e) + 1):
                t = d - r
                if 2 <= k <= t:
                    yield (d, r, kind, "A", k)
                if kind == "a" and k <= t + 1:
                    yield (d, r, kind, "B", k)
                if k <= t + (kind == "n"):
                    yield (d, r, kind, "C", k)


def find_class_file(c):
    nm = name(c)
    p1 = BASE_KLASSEN / f"{nm}.txt"
    if p1.exists():
        return p1
    p2 = NEW_KLASSEN / f"{nm}.txt"
    if p2.exists():
        return p2
    raise FileNotFoundError(f"Klassenliste fehlt: {nm}.txt")


def kernel(cols):
    pivots = {}
    out = []
    for i, w in enumerate(cols):
        x = 1 << i
        while w:
            j = w.bit_length()
            if j not in pivots:
                pivots[j] = (x, w)
                break
            u, v = pivots[j]
            x ^= u
            w ^= v
        if not w:
            out.append(x)
    return tuple(out)


def transpose(cols, n):
    t = [0] * n
    for i, v in enumerate(cols):
        for j in bits(v):
            t[j] |= 1 << i
    return tuple(t)


def perp(vectors, n):
    return kernel(transpose(vectors, n))


@cache
def setup(c):
    d, r, kind, typ, k = c
    y, L = normal(c)
    mon = tuple((i, i) for i in range(d)) + tuple(combinations(range(d), 2))
    loc = {p: i for i, p in enumerate(combinations_with_replacement(range(d), 3))}

    def cubic(i, j, h):
        return 1 << loc[tuple(sorted((i, j, h)))]

    m0 = len(mon)
    p = y.bit_length() - 1
    indices = tuple(i for i in range(m0) if i != p)
    D = tuple((1 << i) ^ ((1 << p) if y >> i & 1 else 0) for i in indices)
    eq = []
    for v in L:
        images = []
        for i, j in mon:
            val = 0
            for h in bits(v & ((1 << d) - 1)):
                val ^= cubic(i, j, h)
            if v >> d:
                val ^= cubic(i, i, j) ^ cubic(i, j, j)
            images.append(val)
        eq.extend(act(images, z) for z in D)
    syz = kernel(eq)
    m = len(D)
    mask = (1 << m) - 1
    blocks = tuple(tuple((v >> (i * m)) & mask for i in range(k)) for v in syz)
    lookup = {act(L, z): z for z in range(1 << k)}
    return y, L, p, D, syz, blocks, lookup


def fixed_maps(c, g):
    d, r, kind, typ, k = c
    y, L, p, D, syz, blocks, lookup = setup(c)
    m = len(D)
    h = symmetric(g)
    if p < 0:
        a = h
    else:
        def project(v):
            assert (v & y).bit_count() % 2 == 0
            return (v & ((1 << p) - 1)) | ((v >> (p + 1)) << p)
        a = tuple(project(act(h, v)) for v in D)
    Lg = tuple(lookup[act(g + (1 << d,), v)] for v in L)
    dual = transpose(Lg, k)
    inv = {act(dual, x): x for x in range(1 << k)}
    src = tuple(inv[x] for x in unit(k))
    diff = []
    for old, b in zip(syz, blocks):
        v = old
        for i, w in enumerate(b):
            q = act(a, w)
            for j in bits(Lg[i]):
                v ^= q << (j * m)
        diff.append(v)
    fb = tuple(act(syz, v) for v in kernel(diff))
    mask = (1 << m) - 1
    maps = tuple(tuple((v >> (i * m)) & mask for i in range(k)) for v in fb)
    return a, src, maps


@cache
def spaces(n):
    ans = [()]
    for r in range(1, n + 1):
        for piv in combinations(range(n), r):
            rows = [
                tuple(
                    (1 << p) ^ act([1 << j for j in range(p + 1, n) if j not in piv], x)
                    for x in range(1 << (n - p - 1 - (r - i - 1)))
                )
                for i, p in enumerate(piv)
            ]
            ans.extend(product(*rows))
    return tuple(ans)


def complement(cols, n):
    b = list(cols)
    r = rank(b)
    ans = []
    for x in unit(n):
        if rank(b + [x]) > r:
            r += 1
            b.append(x)
            ans.append(x)
    return tuple(ans)


@cache
def modules(types_arg, t):
    counts = (1,) + (0,) * t
    for deg, part in types_arg:
        a = primary(part, deg, t)
        counts = tuple(sum(a[j] * counts[i - j] for j in range(i + 1)) for i in range(t + 1))
    return counts


def tests_for(a, src, t):
    m, k = len(a), len(src)
    tests = []
    factors = []
    for f in irreducibles(t):
        deg = f.bit_length() - 1
        h = evaluate(f, a)
        if rank(h) == m:
            continue
        u = evaluate(f, src)
        ta, tb = unit(m), unit(k)
        info = []
        for j in range(1, t // deg + 1):
            pa = compose(h, ta)
            pb = compose(u, tb)
            if rank(pa) == rank(ta):
                break
            da = m - rank(pa)
            db = k - rank(pb)
            idx = -1
            if db and rank(compose(h, pa)) < rank(pa):
                idx = len(tests)
                tests.append((complement(pb, k), perp(pa, m)))
            info.append((da, db, idx))
            ta, tb = pa, pb
        factors.append((deg, info))
    return tests, factors


def weight(factors, dims, t):
    ty = []
    for deg, info in factors:
        prev = 0
        part = []
        for da, db, idx in info:
            z = da - db + (dims[idx] if idx >= 0 else 0)
            if (z - prev) % deg or z < prev:
                return (0,) * (t + 1)
            part.append((z - prev) // deg)
            prev = z
        if any(x < y for x, y in zip(part, part[1:])):
            return (0,) * (t + 1)
        if part[0]:
            ty.append((deg, tuple(part)))
    return modules(tuple(ty), t)


def brute(maps, k, tests):
    freq = Counter()
    v = [0] * k
    for i in range(1, 1 << len(maps)):
        b = maps[(i & -i).bit_length() - 1]
        for j in range(k):
            v[j] ^= b[j]
        if rank(v) < k:
            continue
        dims = tuple(
            len(comp)
            - rank(
                [
                    sum(((act(v, x) & q).bit_count() % 2) << j for j, q in enumerate(perp_v))
                    for x in comp
                ]
            )
            for comp, perp_v in tests
        )
        freq[dims] += 1
    return freq


def moments(maps, k, m, tests):
    n = len(maps)
    mom = Counter()

    def choices(comp, ann, inj):
        r = len(comp)
        eqs = [()]
        for x in range(1, 1 << r):
            w = act(comp, x)
            cols = [act(z, w) for z in maps]
            tr = transpose(cols, m)
            eqs.append(tuple(set(act(tr, q) for q in ann) - {0}))

        def options():
            for rows in spaces(r):
                j = len(rows)
                factor = (-1) ** j * 2 ** (j * (j - 1) // 2) if inj else 1
                yield j, factor, tuple(z for x in rows for z in eqs[x])

        return list(options())

    injchoices = choices(unit(k), unit(m), True)
    rest = [choices(comp, ann, False) for comp, ann in tests]
    for opts in product(*rest):
        key = tuple(o[0] for o in opts)
        extra = tuple(x for o in opts for x in o[2])
        if rank(extra) == n:
            continue
        for _, mu, eq in injchoices:
            mom[key] += mu * ((1 << (n - rank(extra + eq))) - 1)
    for axis, (comp, _) in enumerate(tests):
        out = Counter()
        for key, v in sorted(mom.items(), key=lambda z: -z[0][axis]):
            for h in range(key[axis] + 1, len(comp) + 1):
                larger = key[:axis] + (h,) + key[axis + 1:]
                v -= gaussian(h, key[axis], 2) * out[larger]
            assert v >= 0
            out[key] = v
        mom = out
    return mom


def fixed(c, g, max_sum=11, check=False):
    d, r, kind, typ, k = c
    m = d * (d + 1) // 2 - int(bool(r))
    t = min(max_sum - d, m) - k
    if t < 0:
        return ()
    a, src, maps = fixed_maps(c, g)
    if not maps:
        return (0,) * (t + 1)
    tests, factors = tests_for(a, src, t)
    if len(maps) <= 8:
        freq = brute(maps, k, tests)
        if check:
            other = moments(maps, k, m, tests)
            assert freq == other, (c, g, freq, other)
    else:
        freq = moments(maps, k, m, tests)
        if check and len(maps) <= 13:
            assert brute(maps, k, tests) == freq
    counts = [0] * (t + 1)
    for dims, n in freq.items():
        if not n:
            continue
        weights = weight(factors, dims, t)
        assert weights[0] == 1
        for i, w in enumerate(weights):
            counts[i] += n * w
    return counts


def orbit(c, n):
    d, r, kind, typ, k = c
    e = n-d-1
    mass = a = b = 0
    for line in find_class_file(c).read_text().splitlines():
        size, *g = map(int,line.split())
        assert rank(g) == d
        mass += size
        mark = (1 << (d-rank([x ^ (1 << j) for j,x in enumerate(g)]))) - 1
        v = fixed(c, tuple(g), max_sum=n-1, check=d<=4)
        if len(v)>e-k:
            a += size*v[e-k]
            b += size*v[e-k]*mark
    assert group(c)[1] == mass and a % mass == b % mass == 0
    return a//mass, b//mass

def run(n):
    for d in range(1,n-1):
        e = n-1-d
        if e > d*(d+1)//2 or d>9:
            continue  # d=10,e=1 uses the cyclic model instead
        totals = Counter()
        for c in configs(d,e):
            a,b = orbit(c,n)
            totals['A'] += a
            totals['B'] += b
            totals[c[3], c[4]] += a
        if n<=11:
            ref = Counter({(ty,int(k)):int(w) for m,x,y,ty,k,w in
                list(csv.reader(open('basis4096/basis2048/Schichten.csv')))[1:]
                if (int(m),int(x),int(y)) == (n,d,e)})
            assert ref == Counter({j:x for j,x in totals.items() if isinstance(j,tuple)})
        print(f'{d},{e},1',totals['A'],totals['B'],flush=True)

if __name__ == '__main__':
    for n in map(int,sys.argv[1:]):
        run(n)

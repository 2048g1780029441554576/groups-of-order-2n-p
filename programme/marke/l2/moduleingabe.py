"""Normalisatoren auf Einzelschichten. Keine quadratischen Eltern als Eingabe."""
from pathlib import Path
from ast import literal_eval
from collections import Counter
import sys
sys.path.insert(0, 'programme/rahmen/op')
from module import gl, module, canonical, types, multiplicities, diagonal, compose, act

data = Path('daten/marke/l2')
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
                if not canonical(p, t):
                    continue
                assert Counter({a: sum(w for b, w, g in rows if a == b) for a in A}) == {
                    a: order for a in A}
                weights = [x for count, orbit in zip(t, types(p)[2]) for _ in range(count) for x in orbit]
                yield p, s, weights, order*len(A), rows
        assert not f.read().strip()
    # Bis d+e=9 nur ein einfacher nichttrivialer Summand bei p=31.
    # Multiplikation mit X modulo X^5+X^2+1 und die fünf Frobeniuspotenzen.
    s = (2, 4, 8, 16, 5)
    assert power(s, 31) == eye(5)
    rows = []
    for a in (1, 2, 4, 8, 16):
        for i in range(31):
            rows.append((a, 1, tuple(act(power(s, (i+a*j) % 31), 1) for j in range(5))))
    assert len({g for a, w, g in rows}) == 155
    yield 31, s, [1, 2, 4, 8, 16], 155, rows


def trivial():
    lines = Path('daten/rahmen/m4/vertreter.txt').read_text().splitlines()
    table = {k[4:]: literal_eval(s) for k, s in (line.split(' := ') for line in lines)}
    for d in range(8):
        rows = list(zip(table['weights'+str(d)], map(tuple, table['matrices'+str(d)]), strict=True))
        assert sum(w for w, g in rows) == gl(d)
        assert all(rank(g) == len(g) == d for w, g in rows)
        yield d, rows


def records():
    cls = dict(trivial())
    for d in range(1, 7):
        yield 1, d, [0]*d, eye(d), gl(d), [(0, w, g) for w, g in cls[d]]
    for p, s, eigen, o, rows in bewegte():
        assert power(s, p) == eye(len(s)) and rank([x^y for x, y in zip(eye(len(s)), s)]) == len(s)
        assert sum(w for a, w, g in rows) == o
        for a, w, g in rows:
            assert w > 0 and o % w == 0 and rank(g) == len(s)
            assert compose(g, s) == compose(power(s, a), g)
        cap = 9 if p == 3 else 8
        for f in range(cap - len(s)+1):
            allrows = [(a, v*w, diagonal(h, g)) for v, h in cls[f] for a, w, g in rows]
            yield p, f, [0]*f+eigen, diagonal(eye(f), s), o*gl(f), allrows


if __name__ == '__main__':
    with (data/'mod.txt').open('w') as f:
        for i, (p, b, eigen, s, order, rows) in enumerate(records()):
            assert len(s) == len(eigen)
            print(i, p, len(s), b, order, len(rows), *s, file=f)
            for a, w, g in rows:
                print(a, w, *g, file=f)
            print(i, p, len(s), b, order, len(rows))

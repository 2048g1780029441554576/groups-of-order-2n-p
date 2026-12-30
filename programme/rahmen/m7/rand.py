"""Direktzerlegung bei höchstens zwei bewegten einfachen Faktoren.

Das Modul berücksichtigt bei n=2f die beiden zusätzlichen Familien.
Die letzte Familie benutzt Vielfachheitsfreiheit der Quadriken, die hier
für jede Eingabe geprüft wird. Die Zeilen verwenden j, nicht 2**j.
"""
from collections import Counter
import csv
from functools import lru_cache
from itertools import combinations_with_replacement
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[3]
DIR = ROOT / 'daten/rahmen/m7'
PRIMES = (11, 31, 73, 127)


def factors(m):
    q = 2
    while q*q <= m:
        if m % q == 0:
            yield q
            while m % q == 0:
                m //= q
        q += 1
    if m > 1:
        yield m


def possible(n):
    first = {}
    for d in range(1, n+1):
        for p in factors((1 << d)-1):
            first.setdefault(p, d)
    return dict(sorted(first.items()))


def orbit(p, i):
    o = set()
    while i not in o:
        o.add(i)
        i = 2*i % p
    return tuple(sorted(o))


@lru_cache(None)
def profiles(a):
    if a == 0:
        return {(0,): 1}
    if not 1 <= a <= 5:
        raise ValueError('Für diese Größe fehlt die vollständige Profilliste')
    answer = {}
    with (ROOT / 'daten/marke/profile.csv').open() as f:
        for r in csv.DictReader(f, delimiter=';'):
            if int(r['n']) == a:
                key = tuple(map(int, r['Profil'].split(',')))
                assert sum(key) == a and key not in answer and r['Status'] == 'bestätigt'
                answer[key] = int(r['A'])
    assert sum(answer.values()) == (1, 1, 2, 5, 14, 51)[a]
    return answer


def both_moving(p):
    # Burnside auf ungeordneten Paaren von einfachen Typen, Wiederholung erlaubt.
    simples = sorted({orbit(p, i) for i in range(1, p)})
    pairs = list(combinations_with_replacement(range(len(simples)), 2))
    hits = 0
    for a in range(1, p):
        perm = [simples.index(orbit(p, a*u[0] % p)) for u in simples]
        hits += sum(tuple(sorted((perm[i], perm[j]))) == (i, j) for i, j in pairs)
    assert hits % (p-1) == 0
    return hits // (p-1)


def moving_square(p):
    # Γ²U über dem Zerfällungskörper. Jedes Gewicht eines Typs
    # muss genau einmal vorkommen, sonst ist diese Abkürzung unzulässig.
    weights = Counter((a+b) % p for a, b in combinations_with_replacement(orbit(p, 1), 2))
    assert 0 not in weights and set(weights.values()) == {1}
    types = {orbit(p, w) for w in weights}
    assert sum(map(len, types)) == sum(weights.values())
    return len(types)


def count(n, p):
    f = len(orbit(p, 1))
    if n < f:
        return Counter()
    if n > 2*f or (n > f and f % 2 == 0):
        raise ValueError('Außerhalb des Zerlegungssatzes')
    rows = Counter()
    for v, value in profiles(n-f).items():
        rows[n, p, 0, (v[0]+f,)+v[1:], v] = value
    if n == 2*f:
        rows[n, p, 0, (n,), (0,)] = both_moving(p)
        rows[n, p, 0, (f, f), (0, 0)] = moving_square(p)
    return rows


def vec(v):
    return ','.join(map(str, v))


def check():
    files = sorted(DIR.glob('gap*.csv')) + sorted((ROOT/'daten/eichung').glob('soll_*.csv'))
    for path in files:
        want = Counter()
        for line in path.read_text().splitlines():
            order, typ, profile, fix, number = line.split(';')
            p = int(order)
            n = (p & -p).bit_length()-1
            p >>= n
            if typ.startswith('H'):
                j = int(typ[1:]).bit_length()-1
                want[n, p, j, tuple(map(int, profile.split(','))), tuple(map(int, fix.split(',')))] += int(number)
        f = len(orbit(p, 1))
        if n > 2*f or (n > f and f % 2 == 0):
            continue
        have = count(n, p)
        assert have == want, (path, have-want, want-have)
        print('Eichung', n, p, len(have), sum(have.values()))


def run(hi):
    assert 1 <= hi <= 10
    check()
    print('Primteiler mit kleinstem Grad', possible(hi))
    with (DIR/f'rand{hi}.csv').open('w') as f:
        print('n;p;j;Profil;Fix;Anzahl', file=f)
        for n in range(1, hi+1):
            for p in PRIMES:
                c = count(n, p)
                for (_, _, j, v, w), k in sorted(c.items()):
                    print(n, p, j, vec(v), vec(w), k, sep=';', file=f)
                if c:
                    print('Summe', n, p, len(c), sum(c.values()))


if __name__ == '__main__':
    run(int(sys.argv[1]))

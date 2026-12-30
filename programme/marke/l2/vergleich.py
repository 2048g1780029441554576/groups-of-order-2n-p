"""Eichung der Rangformel. Liest nur Referenzen mit n <= 10."""
import csv
from collections import Counter
import sys
from pathlib import Path
from moduleingabe import data, op, primes, records


def equal(label, expected, actual):
    if expected != actual:
        raise ValueError(f'{label} Soll {expected}, Ist {actual}')


def compare(label, ref, got):
    for k in sorted(ref.keys() | got.keys()):
        equal(f'{label} {k}', ref.get(k, 0), got.get(k, 0))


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


def files():
    for name in ('klein2', 'gross2', 'klein9', 'h30', 'h5', 'h7', 'h17'):
        for line in (op/name).read_text().splitlines():
            n, p, m, s, t, v = line.split()
            assert int(n) <= 10
            if m == '1':
                yield int(n), int(p), s, t, int(v)
    # 31 gehört zu den Randfällen, daher im separaten Datenbestand.
    with (op.parent/'m7/rand10.csv').open() as f:
        for r in csv.DictReader(f, delimiter=';'):
            if r['p'] == '31':
                assert int(r['n']) <= 10 and r['j'] == '0'
                yield int(r['n']), 31, r['Profil'], r['Fix'], int(r['Anzahl'])


def reference(lo, hi, prime=0):
    parent, final = {}, {}
    for n, p, s, t, v in files():
        if prime and p != prime:
            continue
        prof = tuple(map(int, s.split(',')))
        fix = tuple(map(int, t.split(',')))
        if not (len(prof) == 2 or len(prof) == 3 and prof[2] == 1):
            continue
        d, e = prof[:2]
        if not lo <= d+e <= hi:
            continue
        key = (p, d, e, *fix[:2])
        out = parent if len(prof) == 2 else final
        assert n == sum(prof) and len(fix) == len(prof) and key not in out
        if out is final:
            assert fix[-1] == 1
        out[key] = v
    return parent, final


def read(path, lo, hi, prime):
    M = list(records())
    pairs = {}
    check = {}
    for i, V in enumerate(M):
        p, f, ev, s, o, rows = V
        d = len(s)
        if p == 1 or prime and prime != p:
            continue
        for j, W in enumerate(M):
            e = len(W[3])
            if W[0] not in (1, p) or not lo <= d+e <= hi or e > d*(d+1)//2:
                continue
            pairs[i, j] = (p, d, e, f, W[1])
            for k in range(1, 2 if W[0] == 1 else p):
                check[i, j, k] = mass(V, W, k)
    parent, final = Counter(), Counter()
    stats = Counter()
    for line in path.read_text().splitlines():
        tag, *fields = line.split()
        if tag == 'I':
            i, j, k, v = map(int, fields)
            equal(f'Identitätsmasse {(i,j,k)}', check.pop((i, j, k)), v)
            stats['Massen'] += 1
            continue
        assert tag == 'R'
        i, j, p, d, e, f, b, x, y, den, *metrics = map(int, fields[:-1])
        key = (p, d, e, f, b)
        equal((i, j), pairs.pop((i, j)), key)
        equal(key, M[i][4]*M[j][4], den)
        for value, result in [(x, parent), (y, final)]:
            v, r = divmod(value, den)
            equal(f'Rest {key}', 0, r)
            if v:
                result[key] += v
        for name, a in zip(('Paare', 'aktiv', 'Zeilen', 'Teilbahnen', 'gültig', 'Tests', 'maxq', 'maxl'),
                           metrics, strict=True):
            if name.startswith('max'):
                stats[name] = max(stats[name], a)
            else:
                stats[name] += a
    assert not pairs and not check, (pairs, check)
    print(path, dict(stats))
    return dict(parent), dict(final)


def run(path, lo, hi, prime):
    assert __debug__ and 3 <= lo <= hi <= 10
    assert not prime or prime in primes
    assert hi < 10 or lo == 10 and prime == 3
    a, b = read(path, lo, hi, prime)
    parent, final = reference(lo, hi, prime)
    compare('Klasse 2', parent, a)
    if hi <= 9:
        compare('Klasse 3', final, b)
    else:
        equal('Summe Eltern', 310860, sum(a.values()))
    for p in (primes if not prime else [prime]):
        for n in range(lo, hi+1):
            def subtotal(t):
                vals = [v for (q, d, e, f, h), v in t.items() if q == p and d+e == n]
                return len(vals), sum(vals)
            print(p, n+1, *subtotal(a), *subtotal(b))
    return a, b


def export(b, write):
    path = Path('ergebnisse/marke11_h0.csv')
    rows = [('n', 'Teil', 'Profil', 'Anzahl', 'Status', 'Weg')]
    for (p, d, e, f, h), v in sorted(b.items()):
        assert d+e == 10 and p == 3 and v > 0
        rows.append((11, 'H0 p=3', f'{d},{e},1|{f},{h},1', v, 'vorläufig',
                     'Rangformel mit Kopplung und Möbiusinversion'))
    for d in range(4, 10):
        vals = [v for (_, x, e, f, h), v in b.items() if d == x]
        assert vals
        print('Profil', d, 10-d, 1, len(vals), sum(vals))
    print('Teilwert', len(b), sum(b.values()))
    target = data/'export.tmp' if write else path
    if write:
        with target.open('w') as f:
            csv.writer(f, delimiter=';', lineterminator='\n').writerows(rows)
    with target.open() as f:
        equal(str(target), [list(map(str, r)) for r in rows], list(csv.reader(f, delimiter=';')))
    if write:
        target.replace(path)


if __name__ == '__main__':
    lo, hi, prime = map(int, sys.argv[2:5])
    a, b = run(data/sys.argv[1], lo, hi, prime)
    if len(sys.argv) > 5:
        assert sys.argv[5:] in (['--export'], ['--check'])
        assert lo == 10
        _, verified = run(data/'eich9.txt', 3, 9, 0)
        assert verified
        export(b, sys.argv[5] == '--export')

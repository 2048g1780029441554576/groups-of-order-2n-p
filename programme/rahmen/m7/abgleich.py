"""Vergleiche M6+M7 für alle n bis 10. Ergänze auf Wunsch gezielt die M7-Zeilen."""
import csv
from collections import Counter
import sys
from rand import ROOT, DIR, PRIMES


def distinct(data, key, value):
    if key in data or value <= 0:
        raise ValueError((key, value))
    data[key] = value


def own():
    rows = {}
    for file in ('klein2', 'klein9', 'gross2', 'h30', 'h31', 'h5', 'h7', 'h17'):
        with (ROOT / 'daten/rahmen/op' / file).open() as f:
            for line in f:
                n, p, m, s, t, value = line.split()
                j = int(m).bit_length() - 1
                assert int(m) == 1 << j
                distinct(rows, (int(n), int(p), j, s+'|'+t), int(value))
    with (DIR / 'rand10.csv').open() as f:
        for r in csv.DictReader(f, delimiter=';'):
            key = int(r['n']), int(r['p']), int(r['j']), r['Profil']+'|'+r['Fix']
            distinct(rows, key, int(r['Anzahl']))
    sums = Counter()
    for (n, p, j, s), v in rows.items():
        sums[n, p, j] += v
    return rows, sums


def foreign(file, first=0, status=False):
    cells, sums = {}, {}
    with file.open() as f:
        for r in csv.DictReader(f, delimiter=';'):
            n = int(r['n'])
            if not first <= n <= 10 or not r['Teil'].startswith('H'):
                continue
            ty, p = r['Teil'].split(' p=')
            k = n, int(p), int(ty[1:])
            if status:
                assert r['Status'] == 'bestätigt'
            s = r['Profil']
            if s == 'SUMME':
                distinct(sums, k, int(r['Anzahl']))
            else:
                distinct(cells, (*k, s), int(r['Anzahl']))
    return cells, sums


def identical(left, right):
    if left != right:
        raise ValueError([(k, left.get(k), right.get(k))
                          for k in sorted(left.keys() | right.keys()) if left.get(k) != right.get(k)][:10])


def subset(values, primes):
    return {k: v for k, v in values.items() if k[0] == 10 and k[1] in primes}


def verify(write=False):
    rows, sums = own()
    wc, ws = foreign(ROOT/'ergebnisse/wirkung.csv')
    identical(rows, wc)
    identical(sums, ws)
    print('Bis n=10 vollständig gleich', len(rows), 'Einzelwerte und', len(sums), 'Summen')
    new = subset(rows, PRIMES)
    plus = subset(sums, PRIMES)
    assert len(new) == 15 and len(plus) == 4
    path = ROOT/'ergebnisse/rahmen.csv'
    current, cs = foreign(path, 10, True)
    main = (3, 5, 7, 17)
    identical(subset(rows, main), subset(current, main))
    identical(subset(sums, main), subset(cs, main))
    if write and not (subset(current, PRIMES) or subset(cs, PRIMES)):
        old = path.read_bytes()
        assert old.endswith(b'\n')
        with path.open('a') as f:
            for (n, p, j, s), v in sorted(new.items()):
                print(n, f'H{j} p={p}', s, v, 'bestätigt', 'Zerlegung und Burnside M7 + wirkung', sep=';', file=f)
            for (n, p, j), v in sorted(plus.items()):
                print(n, f'H{j} p={p}', 'SUMME', v, 'bestätigt', 'Zerlegung und Burnside M7 + wirkung', sep=';', file=f)
        assert path.read_bytes().startswith(old)
        current, cs = foreign(path, 10, True)
    if write or subset(current, PRIMES) or subset(cs, PRIMES):
        identical(subset(rows, main+PRIMES), current)
        identical(subset(sums, main+PRIMES), cs)
        print('Export vollständig geprüft für n=10', len(current), 'Einzelwerte und', len(cs), 'Summen')
    print('M7', len(new), 'Einzelwerte', plus)
    return sums


if __name__ == '__main__':
    verify('--schreiben' in sys.argv)

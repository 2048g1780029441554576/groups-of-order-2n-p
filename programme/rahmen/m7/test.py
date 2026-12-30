"""Verifikation der im Einzelprogramm gespeicherten Tabellen und aller Katalogwerte."""
import csv
import json
from collections import Counter
from math import gcd
import os
import subprocess
import sys
from abgleich import verify, identical
from rand import ROOT, possible

sys.path.insert(0, str(ROOT / 'programme'))
import anzahl


def records(path):
    with (ROOT / path).open() as f:
        for r in csv.DictReader(f, delimiter=';'):
            if int(r['n']) > 10 or r['Profil'] == 'SUMME':
                continue
            assert 'Status' not in r or r['Status'] == 'bestätigt'
            part = r.get('Teil', '')
            j = int(part[1:].split()[0]) if part.startswith('H') else 0
            assert sum(map(int, r['Profil'].split('|')[0].split(','))) == int(r['n']) - j
            yield r


def tables():
    ab = {}
    for path in ('daten/marke/profile.csv', 'daten/rahmen/kontrolle.csv'):
        for r in records(path):
            for j, field in enumerate(('A','B1')):
                key = (int(r['n']), j, r['Profil'])
                value = int(r[field])
                assert ab.setdefault(key, value) == value
    def higher(path):
        result = {}
        for r in records(path):
            n, j = int(r['n']), int(r['Teil'][1:])
            key = n, j, r['Profil']
            assert 2 <= j <= n and key not in result
            result[key] = int(r['Anzahl'])
        return result
    h = higher('daten/rahmen/epi/bestaetigt.csv')
    identical(h, higher('daten/marke/m3.csv'))
    assert len(h) == 561
    ab.update(h)
    export = {}
    for path in ('ergebnisse/marke.csv','ergebnisse/rahmen.csv'):
        for r in records(path):
            if r['Teil'].startswith('B'):
                key = int(r['n']), int(r['Teil'][1:]), r['Profil']
                assert key not in export
                export[key] = int(r['Anzahl'])
    identical(export, {k:v for k,v in ab.items() if k[0]==10 and k[1]>=1 or k[0]==9 and k[1]>=2})
    from rahmen.l5.werte import normal, operators
    ab.update(normal())
    sums = Counter({(0,0): 1})
    for (n,j,_),v in ab.items():
        sums[n,j] += v
    identical(sums, {(n,j):v for n,row in enumerate(anzahl.AB) for j,v in enumerate(row)})
    print('A und B geprüft', len(sums), 'Tabelleneinträge, davon A(0)=1 direkt')
    totals = Counter(verify())
    for (n,p,j,pr),v in operators().items():
        totals[n,p,j]+=v
    identical(totals, {(n,p,j):v for (p,j),seq in anzahl.H.items() for n,v in enumerate(seq) if v})
    assert all(len(seq)==12 for seq in anzahl.H.values())
    degrees = possible(11)
    assert degrees.keys() == {p for p,j in anzahl.H}
    for p, f in degrees.items():
        for n in range(12):
            parts = anzahl.summanden(n,p)
            for j in range(12):
                m = 1 << j
                exists = (p-1) % m == 0 and n-j >= f*m // gcd(f,m)
                assert (totals[n,p,j] > 0) == exists, (n,p,j)
                assert parts.get('H'+str(j), 0) == totals[n,p,j]
    print('Existenzkriterium für alle 10 Primzahlen und 0 ≤ n,j ≤ 11 geprüft')
    for n in range(12):
        assert tuple(anzahl.summanden(n,65537)[f'B{j}'] for j in range(1,n+1)) == anzahl.AB[n][1:]


def external(limit):
    data = json.loads((ROOT / 'daten/extern/grps_quendi.json').read_text())['data']
    assert len(data) >= limit
    # Unabhängige Auswahl der Ordnungen durch Sieb und vollständiges Abspalten der 2.
    prime = [True]*(limit+1)
    prime[:2] = [False,False]
    for i in range(2,limit+1):
        if prime[i]:
            for j in range(i*i,limit+1,i):
                prime[j] = False
    known, unknown = Counter(), Counter()
    for order, entry in enumerate(data[:limit],1):
        p, n = order, 0
        while p % 2 == 0:
            n += 1
            p //= 2
        if n>11 or not prime[p]:
            continue
        if min(entry[:2]) < 0:
            unknown[n] += 1
            continue
        got = anzahl.anzahl(n,p)
        assert got == entry[0]+entry[1], (order,n,p,entry,got)
        known[n] += 1
    print('n, Übereinstimmungen, unbekannte Katalogwerte')
    for n in range(12):
        print(n, known[n], unknown[n])
    print('bis',limit,'gleich',sum(known.values()),'unbekannt',sum(unknown.values()))


def command():
    def run(*args):
        return subprocess.run([sys.executable,str(ROOT/'programme/anzahl.py'),*map(str,args)],
                              cwd=ROOT.parent, env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1'),
                              capture_output=True, text=True, timeout=5)
    for n,p in ((11,3),(11,17),(11,23),(11,65537),(0,3),(1,3),(2,5),(10,3),(10,31),(10,17),(10,65537),
                (10,1000000007),(10,2**61-1),(10,2**127-1)):
        proc = run(n,p)
        assert proc.returncode == 0, proc.stderr
        assert bool(proc.stderr) == (p>=anzahl.GRENZE)
        expected = anzahl.summanden(n,p)
        assert str(p<<n) in proc.stdout.splitlines()[0]
        rows = [line.split() for line in proc.stdout.splitlines()[2:] if not line.startswith('B_j ')]
        assert all(r[2]=='bestätigt' for r in rows)
        assert {k:int(v) for k,v,_ in rows[:-1]} == expected
        assert rows[-1][:2] == ['Gesamt', str(sum(expected.values()))]
        assert ('B_j und H_j' in proc.stdout) == (anzahl.v2(p-1)>n)
    for args in ((),(10,),('x',5),(-1,3),(12,3),(10,1),(3,2),(4,9),(3,-7),
                 (3,341550071728321),(3,318665857834031151167461)):
        r = run(*args)
        assert r.returncode==2 and not r.stdout and 'Traceback' not in r.stderr, args
    print('CLI geprüft, 14 gültige und 11 ungültige Aufrufe')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Mit aktivierten Assertions ausführen.')
    tables()
    external(int(sys.argv[1]) if len(sys.argv)>1 else 50000)
    command()

"""Profilweiser Abgleich der beiden Rechnungen und ihrer Summen für n=11."""
import csv
from collections import Counter
from pathlib import Path
import runpy

ROOT = Path(__file__).resolve().parents[3]
E = ROOT/'ergebnisse'
M = ROOT/'daten/marke'
R = ROOT/'daten/rahmen/m4'
prof = runpy.run_path(str(ROOT/'basis4096/profile.py'))['profile']
profiles = {','.join(map(str, p)): p for p in prof(11)}


def rows(f):
    with open(f) as stream:
        for r in csv.DictReader(stream, delimiter=';'):
            if int(r['n']) == 11:
                yield r['Teil'], r['Profil'], int(r['Anzahl'])


def put(d, k, v, f):
    if k in d or v < 0:
        raise ValueError(f'{f} doppelter Schlüssel oder negativer Wert {k} {v}')
    d[k] = v


def compare(label, left, right):
    for k in sorted(left.keys() | right.keys()):
        x, y = left.get(k, 'fehlt'), right.get(k, 'fehlt')
        if x != y:
            raise ValueError(f'{label} {k} {x} ≠ {y}')


def small(path, data):
    for line in path.read_text().splitlines():
        p, a, b = line.split()
        for j, v in enumerate([a,b]):
            if data.setdefault((11,j,p), int(v)) != int(v):
                raise ValueError(f'{path} {p} {j} {v} ≠ {data[11,j,p]}')


def normal():
    ab = {}
    for f in ('klein','e_eins','eltern'):
        small(M/(f+'.11'), ab)
    for f in ('vier', 'k5', 'hoch'):
        for line in (R/(f+'.11.txt')).read_text().splitlines():
            p,a,b,*_ = line.split()
            for j,v in enumerate([a,b]):
                key = 11,j,','.join(p)
                assert ab.setdefault(key,int(v)) == int(v), key
    for t,p,v in rows(M/'m5/m5.csv'):
        put(ab,(11,int(t[1:]),p),v,'m5.csv')
    keys = {(11,j,p) for p,d in profiles.items() for j in range(len(d)+1)}
    compare('Profilregeln',dict.fromkeys(keys),dict.fromkeys(ab))
    table = {}
    for name in ('marke','rahmen'):
        for t,p,v in rows(E/(name+'.csv')):
            if t.startswith('B'):
                j = int(t[1:])
                assert (j==1 and len(profiles[p])>=4) == (name=='rahmen')
                put(table,(11,j,p),v,name)
    compare('Normale Beiträge', {k:v for k,v in ab.items() if k[1]}, table)
    assert sum(v for (_,j,p),v in ab.items() if not j) == 1780029441554576
    return ab


def operators(base=ROOT):
    data, sums = {}, {}
    for name in ('wirkung','wirkung11','rahmen11','marke11_h0','marke11_p'):
        side = int(not name.startswith('wirkung'))
        values, totals = data.setdefault(side,{}), sums.setdefault(side,{})
        for t,pr,v in rows(base/'ergebnisse'/(name+'.csv')):
            typ, prime = t.split(' p=')
            k = 11,int(prime),int(typ[1:])
            assert typ[0]=='H' and v>0
            assert (k[1]==3)==(name in ('wirkung11','rahmen11','marke11_h0'))
            if pr == 'SUMME':
                put(totals,k,v,name)
            else:
                x,y = [tuple(map(int,s.split(','))) for s in pr.split('|')]
                assert sum(x)==11-k[2] and min(x)>0 and x[0]>y[0]
                assert all(0<=b<=a for a,b in zip(x,y,strict=True))
                assert (name=='marke11_h0') == (side==1 and k[1:]==(3,0) and len(x)==3 and x[2]==1)
                put(values,(*k,pr),v,name)
    compare('Aufbau und Fixpunkte',data[0],data[1])
    cells = data[0]
    totals = Counter()
    for k,v in cells.items():
        totals[k[:3]] += v
    compare('Aufbau Summen',totals,sums[0])
    compare('Fixpunkte Summen',{(11,3,1):totals[11,3,1]},sums[1])
    counts=Counter(j if p==3 else 'p≥5' for _,p,j,s in cells)
    if counts!={0:271,1:161,'p≥5':191} or counts[0]+counts[1]!=432:
        raise ValueError(f'Einzelwerte ohne Summenzeilen bei n=11: {counts}')
    return cells


def totals(ab,h):
    a=tuple(sum(v for (_,i,p),v in ab.items() if i==j) for j in range(12))
    b=Counter()
    for (_,p,j,s),v in h.items():
        b[p,j]+=v
    return a,dict(sorted(b.items()))


if __name__=='__main__':
    ab,h=normal(),operators()
    print(len(ab),len(h),totals(ab,h))

"""Vergleich M1/M2, mit Trennung nach Klassen und ohne Doppelzählung."""
from plan import profile,src
from pruefen import validate
import sys,csv
from pathlib import Path
D=Path('daten/marke')
def marke(n,parts):
    seen={}
    for part in parts:
        path=D/f'{part}.{n}'
        if not path.exists():continue
        for line in path.read_text().splitlines():
            p,a,b=line.split()
            p=tuple(map(int,p.split(',')))
            assert sum(p)==n and seen.setdefault(p,(int(a),int(b)))==(int(a),int(b)),(part,p,a,b,seen[p])
    return seen
def gesamt(n,high):
    m=marke(n,['klein','e_eins','dual','eltern','tafel','zwei','omega','vier','ketten'])
    low={p:v for p,v in m.items() if len(p)<4}
    if n==10:
        assert {p for p in profile(n) if len(p)==4}<=m.keys()
    for p,v in m.items():
        if len(p)>=4:assert v==high[''.join(map(str,p))],(p,v)
    k3={tuple(map(int,l[1:4])):int(l[4]) for l in list(csv.reader((src/'Klasse3.csv').open()))[1:] if int(l[0])==2**n}
    assert {p:x for p,(x,y) in low.items() if len(p)==3 and x}==k3
    assert {p for p in profile(n) if len(p)<3}<=low.keys()
    if n==10:assert set(low)=={p for p in profile(n) if len(p)<4}
    for c in (1,2,3):
        print('M1',n,c,*map(sum,zip(*(v for p,v in low.items() if len(p)==c))))
    x,y=map(sum,zip(*low.values(),*high.values()))
    assert x=={8:56092,9:10494213,10:49487367289}[n],x
    if n<10:assert y=={8:1027380,9:398032384}[n],y
    print('M1 + M2',n,x,y)
    return x,y
if __name__=='__main__':
    for s in sys.argv[1:]:
        n=int(s)
        gesamt(n,validate(n)[0])

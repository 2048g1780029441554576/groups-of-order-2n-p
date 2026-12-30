"""Lese die ausgelieferte Tabelle erneut und prüfe Profilabdeckung und Status."""
import csv
from collections import Counter
from decimal import Decimal
from pathlib import Path
import sys
sys.path.insert(0,'basis4096')
from profile import profile
D=Path('daten/marke/m5')
def table(path):
    with open(path) as f:
        rows=list(csv.reader(f,delimiter=';'))
    assert rows[0]==['n','Teil','Profil','Anzahl','Status','Weg']
    assert all(len(r)==6 for r in rows)
    return rows[1:]
def inspect():
    main=table('ergebnisse/marke.csv')
    assert len(main)==len(set(tuple(r[:3]) for r in main))==845
    old=[r for r in main if r[0]!='11' or r[1]=='B1']
    assert len(old)==430
    assert [r for r in old if r[1]!='B1']==[r for r in table(D.parent/'m3.csv') if r[0] in ('9','10')]
    fresh=[r for r in main if r[0]=='11' and r[1]!='B1']
    assert fresh==table(D/'m5.csv')
    keys=set()
    totals=Counter();counts=Counter();conf=Counter()
    for n,t,p,x,status,method in fresh:
        j=int(t[1:]);s=tuple(map(int,p.split(',')))
        assert t==f'B{j}' and status in {'bestätigt','vorläufig'} and method and int(x)>=0
        assert (s,j) not in keys
        keys.add((s,j));totals[j]+=int(x);counts[j]+=1
        if status=='bestätigt':conf[j]+=1
    assert keys=={(s,j) for s in profile(11) for j in range(2,len(s)+1)}
    for j in sorted(totals):
        print(f'| {j} | {counts[j]} | {conf[j]} | {totals[j]} |')
    print('M5',len(fresh),sum(conf.values()),sum(totals.values()))
    print('CSV',len(main),'Zeilen',Counter(r[4] for r in main))
    if '--voll' in sys.argv:assert conf==counts
def times():
    cpu=Decimal(0);rss=0
    for p in sorted(D.glob('*.zeit')):
        if p.name.startswith('test_') or p.name=='innen.zeit':continue
        lines=p.read_text().splitlines()
        if not lines:continue
        u,s,w,m=lines[-1].split()
        cpu+=Decimal(u)+Decimal(s);rss=max(rss,int(m))
    print('M5.2 protokolliert',cpu,'CPU-s, max. RSS',rss,'KiB')
if __name__=='__main__':
    assert __debug__
    if '--nurzeit' not in sys.argv:inspect()
    times()

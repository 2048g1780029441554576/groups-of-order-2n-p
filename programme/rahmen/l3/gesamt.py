"""Erst nach Fixierung von L3. Nur lesender Abgleich mit den getrennten Anteilen."""
import csv, re
from collections import Counter
from pathlib import Path
from hashlib import sha256
from summen import unique, exact

def cells(path, part):
    out={}; totals={}
    with path.open() as f:
        for r in csv.DictReader(f,delimiter=';'):
            assert r['n']=='11' and r['Teil'] in ('H0 p=3','H1 p=3')
            j=int(r['Teil'][1]);s=r['Profil'];value=int(r['Anzahl'])
            if s=='SUMME':
                unique(totals,j,value)
                continue
            x,y=[tuple(map(int,t.split(','))) for t in s.split('|')]
            assert sum(x)==11-j and len(x)==len(y) and min(x)>0 and y[0]<x[0]
            assert all(0<=v<=u and not (u-v)%2 for u,v in zip(x,y))
            l2=j==0 and len(x)==3 and x[2]==1
            if part:assert l2==(part==2)
            unique(out,(j,s),value)
    for j,z in totals.items():assert z==sum(v for (k,_),v in out.items() if k==j)
    return out,totals

def run():
    path=Path('ergebnisse/rahmen11.csv')
    assert sha256(path.read_bytes()).hexdigest()=='622f40fbe01745f4ac55cdd67ce84903444e2c2f808c79774564392599c2462f'
    a,t=cells(path,3)
    b,_=cells(Path('ergebnisse/marke11_h0.csv'),2)
    assert a.keys().isdisjoint(b) and set(t)=={1}
    h=Counter()
    for (j,key),z in b.items():h[key.split('|')[0]]+=z
    print('L2',len(b),sorted(h.items()),sum(h.values()))
    assert len(b)==36 and len(h)==6
    data=a|b
    sums=Counter();n=Counter()
    for (j,key),z in data.items():sums[j]+=z;n[j]+=1
    print('Weg B Zeilen',n,'Summen',sums,'nichtnormal',sum(sums.values()))
    with open('basis4096/basis2048/Bilanz.csv') as f:
        a0=sum(int(r['Anzahl']) for r in csv.DictReader(f))
    c1=Path('beweis/c1.tex').read_text()
    i,k,a1=map(int,re.search(r'a_1\(11\)=@(\d+)@\+@(\d+)@\s*=@(\d+)@',c1).groups())
    assert a1==i+k and a0+a1==214600156418109769
    print('Normal',a0,a1,a0+a1,'6144',a0+a1+sum(sums.values()))
    alt=Path('ergebnisse/wirkung11.csv')
    if alt.exists():
        w,t=cells(alt,0)
        exact(data,w);exact(dict(sums),t)
        print('Weg A stimmt einzeln und in beiden Summen überein')
    else:
        print('Weg A noch nicht als wirkung11.csv vorhanden, vorläufig')
if __name__=='__main__':run()

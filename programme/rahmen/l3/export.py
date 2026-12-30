"""L3. H0 enthält keine SUMME, da die Beiträge zu [d,e,1] mit d+e=10 bei L2 liegen."""
from summen import D,Counter,Path,check,journal,merge,read,exact,unique
from hashlib import sha256
import csv, io

def route(m,c):
    if c==1:return 'L3 einfache Moduln und Jordanblöcke'
    if c==2:return 'L3 invariante Kerne' if m==1 else 'L3 Rangformel und Möbiusinversion'
    if c==3 and m==2:return 'L3 Fixpunktformel mit Operatoren und gebündelten Endsystemen'
    return 'L3 Fixpunktformel mit Operatoren'

def export():
    check()
    small=read(D/'zwei11',D/'rang11')
    data=merge(small,journal(11,1,3,10),journal(11,2,3,10))
    totals=Counter();sums=Counter();rows=Counter()
    target=Path('ergebnisse/rahmen11.csv')
    cell={}
    for (n,p,m,s,v),z in data.items():
        x=tuple(map(int,s.split(',')))
        y=tuple(map(int,v.split(',')))
        assert (n,p)==(11,3) and m in (1,2) and sum(x)==n-(m-1)
        assert len(y)==len(x) and x[0]>y[0] and min(x)>0
        assert all(0<=j<=i and (i-j)%2==0 for i,j in zip(x,y))
        assert not (m==1 and len(x)==3 and x[2]==1)
        unique(cell,(m-1,s+'|'+v),z)
        totals[m-1]+=z
        sums[m-1,len(x)]+=z
        rows[m-1,len(x)]+=1
    assert {k[2] for k in data}=={1,2}
    assert len(read(D/'rang11'))==rows[1,2]
    buf=io.StringIO()
    writer=csv.writer(buf,delimiter=';',lineterminator='\n')
    writer.writerow(['n','Teil','Profil','Anzahl','Status','Weg'])
    for (j,key),z in sorted(cell.items()):
        c=key.split('|')[0].count(',')+1
        writer.writerow([11,f'H{j} p=3',key,z,'vorläufig',route(j+1,c)])
    writer.writerow([11,'H1 p=3','SUMME',totals[1],'vorläufig','L3 alle Klassen'])
    raw=buf.getvalue().encode()
    if target.exists():
        if target.read_bytes()!=raw:raise RuntimeError('Abweichender früherer Export, bitte vergleichen')
    else:
        tmp=D/'rahmen11.tmp'
        tmp.write_bytes(raw)
        tmp.replace(target)
    found={}
    with target.open() as f:
        for record in csv.DictReader(f,delimiter=';'):
            assert record['Status']=='vorläufig' and record['n']=='11'
            unique(found,(int(record['Teil'][1]),record['Profil']),int(record['Anzahl']))
    exact(found,cell|{(1,'SUMME'):totals[1]})
    for j in (0,1):
        for u,c in sorted(sums):
            if u==j:print('j',j,'Klasse',c,'Zeilen',rows[u,c],'Anzahl',sums[u,c])
        print('j',j,'Zeilen',sum(v for (u,c),v in rows.items() if u==j),
              'Teilsumme ohne L2' if j==0 else 'Gesamt',totals[j])
    print('SHA256',sha256(target.read_bytes()).hexdigest(),target)
if __name__=='__main__':export()

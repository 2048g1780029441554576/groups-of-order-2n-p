"""Erst nach Festlegung der eigenen CSV ausführen. Unabhängiger Abgleich."""
from collections import Counter
import csv
from pathlib import Path
import re
import sys
from auswertung import cases,data,vec

def read(path):
    out={}
    sums={}
    with path.open() as f:
        for r in csv.DictReader(f,delimiter=';'):
            if r['n']!='11':continue
            m=re.fullmatch(r'H([0-9]+) p=([0-9]+)',r['Teil'])
            if not m:raise ValueError(r['Teil'])
            j,p=map(int,m.groups())
            if p==3:continue
            if r['Profil']=='SUMME':
                assert (p,j) not in sums
                sums[p,j]=int(r['Anzahl'])
                continue
            profile,fix=map(vec,r['Profil'].split('|'))
            key=(p,j,profile,fix)
            assert key not in out and sum(profile)==11-j and len(profile)==len(fix)
            assert int(r['Anzahl'])>0
            out[key]=int(r['Anzahl'])
    if path.name=='wirkung.csv':
        totals=Counter()
        for (p,j,s,t),x in out.items():totals[p,j]+=x
        assert totals==sums
        print('Geprüfte Summenzeilen',len(sums))
    else:assert not sums
    return out

if __name__=='__main__':
    assert __debug__
    own=Path('ergebnisse/marke11_p.csv')
    prior=data/'vor_vergleich.csv'
    new=read(own)
    if prior.exists():assert read(prior)==new
    ref=read(Path('ergebnisse/wirkung.csv'))
    bad=[(k,new.get(k),ref.get(k)) for k in sorted(new.keys()|ref.keys()) if new.get(k)!=ref.get(k)]
    print('Eigene CSV',len(new),'Aufbau',len(ref),'Abweichungen',len(bad))
    for k,x,y in bad:print(k,'Rang/Rahmen',x,'Aufbau',y)
    if bad:sys.exit(1)
    assert {(p,j) for p,j,_,_ in new}=={(p,j) for p,f,j in cases(11)}
    for p,f,j in cases(11):
        vals=[x for (q,k,s,t),x in new.items() if p==q and k==j]
        print(p,j,len(vals),sum(vals))
    if '--status' in sys.argv:
        with own.open() as f:lines=list(csv.reader(f,delimiter=';'))
        for r in lines[1:]:
            assert r[4] in ('vorläufig','bestätigt')
            r[4]='bestätigt'
        tmp=data/'status.tmp'
        with tmp.open('w') as f:csv.writer(f,delimiter=';',lineterminator='\n').writerows(lines)
        assert read(tmp)==new
        tmp.replace(own)

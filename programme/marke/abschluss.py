"""Abgleich der beiden disjunkten Ergebnistabellen mit Profilen und Rechenprotokollen."""
from gesamt import total,profile
import csv
from pathlib import Path
n=10
low,all_rows=total(n)
used={}
for name,source in [('marke',low),('rahmen',all_rows)]:
    path=Path(f'ergebnisse/{name}.csv')
    these={}
    for row in csv.DictReader(path.open(),delimiter=';'):
        if int(row['n'])!=n or row['Teil']!='B1':continue
        p=tuple(map(int,row['Profil'].split(',')))
        assert (len(p)<=3)==(name=='marke') and p not in used
        assert row['Teil']=='B1' and row['Status']=='bestätigt' and row['Weg']
        assert source[p][1]==int(row['Anzahl'])
        these[p]=used[p]=int(row['Anzahl'])
    assert these.keys()=={p for p in profile(n) if (len(p)<=3)==(name=='marke')}
    print(path,len(these),'bestätigte Profile',sum(these.values()))
assert set(profile(n))==used.keys()
print('Disjunkte Summe B1',sum(used.values()),'ohne Marke',sum(a for a,b in all_rows.values()))

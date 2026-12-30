"""Prüft die vollständige Abdeckung der A- und B2-Blöcke für 768."""
from pathlib import Path
from collections import Counter
import csv
D=Path('daten/eichung')
z=Counter()
last=0
for l in (D/'gross.txt').read_text().splitlines():
    n,i,j=map(int,l.split())
    if n!=768:continue
    assert last+1==i
    last=j
    stem=D/f'e_768_{i}'
    assert int(stem.with_suffix('.ok').read_text())==j-i+1
    t=0
    for o,typ,p,f,x in csv.reader(stem.with_suffix('.txt').open(),delimiter=';'):
        assert o=='768' and typ in ['A','B2'] and not f
        z[typ,p]+=int(x)
        t+=int(x)
    assert t==j-i+1
assert last==1083472
assert sum(v for (typ,p),v in z.items() if typ=='A')==56092
assert sum(v for (typ,p),v in z.items() if typ=='B2')==1027380
with open('daten/rahmen/eich768.csv','w') as f:
    for (typ,p),v in sorted(z.items()):print(768,typ,p,'',v,sep=';',file=f)
print('A und B2 komplett',last)

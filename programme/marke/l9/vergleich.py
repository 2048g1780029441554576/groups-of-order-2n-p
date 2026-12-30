from pathlib import Path
from decimal import Decimal
import sys
assert __debug__
D=Path('daten/marke/l9')
def read(f):
    r={}
    for s in f.read_text().splitlines():
        a,l=s.split('|')
        if len(sys.argv)>1 and a!='w1':continue
        assert a not in r
        r[a]=sorted((int(n),g) for g,n,z in (t.split('*') for t in l.split(';')))
    return r
alt=read(D/'alt.txt')
neu=read(D/'stand/k2_p3_j1/daten/wirkung/k2/kl_p3_j1.txt')
assert alt.keys()==neu.keys()
for a in alt:assert [n for n,_ in alt[a]]==[n for n,_ in neu[a]]
print('Tafeln Größen gleich', len(alt),sum(map(len,alt.values())))
different=[a for a in alt if alt[a]!=neu[a]]
print('andere Vertreter',len(different),sorted(different))
for j in range(1 if len(sys.argv)>1 else 2):
    text=f'ergebnis_p3_j{j}.txt'
    assert (D/text).read_bytes()==(D/'stand'/text).read_bytes()
    lines=[x.split() for x in (D/f'stand/zeiten_p3_j{j}.txt').read_text().splitlines()]
    names={f.stem for f in (D/'stand').glob(f'w_p3_j{j}_d*.txt')}
    assert len(lines)==len(names) and names=={x[1] for x in lines}
    print('j',j,'Ergebnis bytegleich, summierte Zeit',sum(Decimal(x[2]) for x in lines))

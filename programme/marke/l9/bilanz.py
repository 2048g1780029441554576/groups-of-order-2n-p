"""Summen der Zeitprotokolle und der vollständigen Gegenprüfung."""
from decimal import Decimal
from pathlib import Path
import ast,sys,re
from collections import Counter
assert __debug__
D=Path('daten/marke/l9')
X=D/sys.argv[1]
def times(L):
    raw=[f.read_text().splitlines()[-1].split() for f in L if f.stat().st_size and not f.stem.startswith('bilanz')]
    print('Messungen',len(raw),'CPU',sum(Decimal(a)+Decimal(b) for a,b,_,_ in raw),'max RSS KiB',max(int(x[-1]) for x in raw))
if 'probe' in sys.argv:times([D/'tprobe3.zeit']);sys.exit()
times(D.glob('*.zeit'))
times(X.glob('*.zeit'))
times([*D.glob('*.zeit'),*X.glob('*.zeit')])
a=Counter()
for l in (X/'satz.log').read_text().splitlines():
    if l.startswith('p='):a.update(ast.literal_eval(l[l.index('{'):l.index('}')+1]))
print('Satz5',dict(a))
b=Counter()
for p in (3,5):
    l=(X/f'transport{p}.log').read_text().splitlines()[-1]
    b.update(ast.literal_eval(l[l.index('{'):]))
print('Transport',dict(b))
c=Counter()
for j in range(2):
    s=(X/f'teile{j}.log').read_text()
    m=re.search(r'Teile (\d+) Kandidaten (\d+) GEBAUT (\d+) alt (\d+) Ziel (\d+) Summe (\d+)',s)
    n=list(map(int,m.groups()))
    assert int((X/f'eltern{j}.log').read_text().splitlines()[-1].split()[-1])==n[1]
    c.update(dict(zip(('Teile','Kandidaten','GEBAUT','alt','Ziel','H'),n)))
    for f in (D/'stand'/f'k2_p3_j{j}/programme/wirkung').glob('*.py'):
        assert f.read_bytes()==(D/'test/programme/wirkung'/f.name).read_bytes()
print('Stand',dict(c))

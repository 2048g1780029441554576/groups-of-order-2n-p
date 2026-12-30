"""Zuordnung der Tabellen zum archivierten Lesestand und den Messungen von L9."""
from pathlib import Path
from decimal import Decimal
import ast,sys
assert __debug__
D=Path('daten/marke/l9')
X=D/'wiederholung_dTxFUg'
tables=[]
prev=False
for l in Path('berichte/gegenlesen_wegA11b.md').read_text().splitlines():
    if l.startswith('|'):
        assert l.endswith('|')
        if not prev:tables.append([])
        row=[s.strip().replace('\u202f','').replace('**','') for s in l[1:-1].split('|')]
        assert not prev or len(row)==len(tables[-1][0]),l
        tables[-1].append(row)
    prev=l.startswith('|')
print('Tabellen',[(len(t)-2,len(t[0])) for t in tables])
assert len(tables)==6
if 'probe' in sys.argv:sys.exit()
for j in range(2):
    tab=tables[3][2+j]
    run=(X/f'teile{j}.log').read_text().splitlines()
    main=next(s for s in run if s.startswith('Ordnung')).split()
    k2=[s.split() for s in (D/f'k2{j}.log').read_text().splitlines() if s.startswith('3 ')][-1]
    assert tab==main[3:14:2]+k2[3:]+[main[-1]],(tab,main,k2)
    counts={z[1]:' / '.join(z[2:]) for z in map(str.split,run) if z[0]=='Eichung'}
    c2={z[2]:' / '.join(z[3:]) for z in map(str.split,(D/f'k2{j}eich.log').read_text().splitlines()) if z[0]=='3'}
    for l in tables[4][2:]:
        assert l[1+2*j:3+2*j]==[counts.get(l[0],'–'),c2.get(l[0],'–')],l
for r,p in zip(tables[2][2:],(3,5),strict=True):
    s=(X/f'transport{p}.log').read_text().splitlines()[-1]
    stats=ast.literal_eval(s[s.index('{'):])
    assert [int(x) for x in r[2:-1]]==[stats[k] for k in ('Gruppenelemente','Basistests','davon nicht surjektiv','echte Änderungen der Koordinaten')]
for r,f in zip(tables[5][2:],[X/'teileprobe',X/'teile0',X/'teile1',X/'eltern0',X/'eltern1',D/'k20',D/'k21',X/'klassen',D/'alt9',D/'echt9'],strict=True):
    a,b,c,d=f.with_suffix('.zeit').read_text().split()
    assert [str(Decimal(a)+Decimal(b)),c,d]==[x.replace(',','.') for x in r[1:]],(r,f)
print('Zähler, Eichung, Transport und Zeitwerte stimmen.')

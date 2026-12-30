"""Ausschließlich Protokolle n<=10. Keine Erzeugung für n=11."""
from pathlib import Path
from collections import defaultdict
from decimal import Decimal
d=Path('daten/rahmen/op')
R=defaultdict(lambda:[0,0,0,Decimal(0)])
for f in ('klein9','h30','h31'):
    for line in (d/(f+'.log')).read_text().splitlines():
        w=line.split()
        if len(w)<9:continue
        n,p,m=map(int,w[:3]);assert n<=10
        if n<8 or p!=3:continue
        c=len(w[3])
        v=R[n,m,min(4,c)]
        v[0]+=int(w[5]);v[1]+=int(w[6])
        v[2]+=sum(int(z.split('/')[0]) for z in w[8:])
        v[3]+=Decimal(w[7])
for key,(frames,fix,calls,cpu) in sorted(R.items()):
    print(*key,frames,fix,calls,round(cpu,4))
for m,c in ((1,3),(1,4),(2,3),(2,4)):
    vals=[R[n,m,c][2] for n in (8,9,10)]
    print('Anstiege',m,c,*[round(Decimal(b)/a,3) for a,b in zip(vals,vals[1:])])
    print('Hochrechnung CPU-s',m,c,*[round(R[10,m,c][3]*b/a,1) for a,b in zip(vals,vals[1:])])
for name in ('r9','r10'):
    r=defaultdict(lambda:[0,0,0,Decimal(0)])
    for line in (d/(name+'.log')).read_text().splitlines():
        w=line.split()
        if len(w)!=8 or w[1]!='3':continue
        n=int(w[0]);assert n<=10
        for j in range(3):r[n][j]+=int(w[4+j])
        r[n][3]+=Decimal(w[7])
    for n,v in sorted(r.items()):print('Rang',n,*v)

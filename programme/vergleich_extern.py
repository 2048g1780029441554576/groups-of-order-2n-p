#!/usr/bin/env python3
"""vergleich_extern.py [NMAX] : bildet Anzahl(2^n p) aus ergebnisse/*.csv und vergleicht mit daten/extern/grps_quendi.json"""
import json,csv,collections,os,glob
W=os.path.expanduser('~/Gruppen2np/');d=json.load(open(W+'daten/extern/grps_quendi.json'))['data']
N={9:10494213,10:49487367289,11:1780029441554576}
B=collections.defaultdict(int);H=collections.defaultdict(int)
for f in('marke','rahmen'):
    g=collections.defaultdict(dict)
    for r in csv.DictReader(open(W+f'ergebnisse/{f}.csv'),delimiter=';'):
        if r['Profil']!='SUMME':B[int(r['n']),int(r['Teil'][1:]),r['Profil']]=int(r['Anzahl'])
S=collections.defaultdict(int)
for (n,j,p),v in B.items():S[n,j]+=v
S[9,1]=398032384
for r in csv.DictReader(open(W+'ergebnisse/wirkung.csv'),delimiter=';'):
    if '|' in r['Profil']:H[int(r['n']),int(r['Teil'].split('p=')[1])]+=int(r['Anzahl'])
gut=neu=0
for n in(9,10):
    for p in [q for q in range(3,50000//2**n+1,2) if all(q%t for t in range(3,int(q**.5)+1,2))]:
        v=((p-1)&-(p-1)).bit_length()-1;w=N[n]+sum(S[n,j] for j in range(1,v+1))+H[n,p];t=d[2**n*p-1]
        if min(t[:2])<0:neu+=1;print(f'{2**n*p} = 2^{n}*{p}: {w}  (bisher unbekannt)')
        else:assert w==t[0]+t[1],(n,p,w,t);gut+=1
print('gleich mit der Tabelle:',gut,'| bisher unbekannt:',neu,'| unbekannt bis 50000 insgesamt:',sum(min(x[:2])<0 for x in d))

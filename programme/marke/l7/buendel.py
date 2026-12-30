"""Reale Bündel und Einzelwert am selben Rahmen. Start nur über rechne."""
from pathlib import Path
import csv, subprocess, sys
assert __debug__
D=Path('daten/marke/l7')
ref={}
for f in ['wirkung','wirkung11']:
    for r in csv.DictReader(open('ergebnisse/'+f+'.csv'),delimiter=';'):
        if r['Teil']!='H1 p=3' or r['Profil']=='SUMME': continue
        p,q=r['Profil'].split('|')
        if len(p.split(','))!=3:continue
        k=int(r['n']),p,q
        assert k not in ref
        ref[k]=int(r['Anzahl'])
def check(n,paths):
    raw={}
    m=t=0
    for p in paths:
        for l in p.read_text().splitlines():
            a,b,c,x,y,v=l.split()
            assert (b,c)==('3','2') and (int(a),x,y) not in raw
            raw[int(a),x,y]=int(v)
        q,r=p.with_suffix('.err').read_text().splitlines()[-2:]
        assert q.split()[1]==q.split()[3] or n>9
        assert r.startswith('Buendel ')
        m+=int(r.split()[1]);t+=int(r.split()[3])
    expected={k:v for k,v in ref.items() if (k[0]<=n if n<=9 else k[0]==n and int(k[1].split(',')[0])<=4)}
    assert expected==raw,(expected.items()-raw.items(),raw.items()-expected.items())
    print(n,len(paths),len(raw),sum(raw.values()),m,t,flush=True)
for n in (7,9):check(n,[D/f'op{n}.log'])
if 'probe' in sys.argv:sys.exit(0)
for n in (10,11):
    paths=[]
    for d in (2,3,4):
        for e in range(1,min(n-3-d+1,d*(d+1)//2)+1):
            k=n-1-d-e
            if k<1 or k>(d+1)*e:continue
            profile=f'{d}{e}{k}'
            path=D/f'op{n}_{profile}.log'
            with open(path,'w') as f,open(path.with_suffix('.err'),'w') as g:
                subprocess.run([D/'vergleich',str(n),str(n),'3','2','3','3','1','0',profile],stdout=f,stderr=g,check=True)
            paths.append(path)
    check(n,paths)

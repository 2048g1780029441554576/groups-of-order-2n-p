"""Erstellt die Profile für 2^n und unabhängige unmarkierte Sollwerte."""
import csv,runpy,sys,re
from pathlib import Path
from collections import Counter
basis=Path("basis4096")
src=basis/'basis2048'
out=Path("daten/rahmen")
profile=runpy.run_path(str(basis/'profile.py'))['profile']
def name(p):return ''.join(map(str,p))
def liste(n):
    return [name(p) for p in profile(n) if len(p)>=4]
def eich(n,prime=3,typ='B2'):
    a=Path('daten/eichung')/f'soll_{prime<<n}.csv'
    if n==8 and prime==3 and ';B2;' not in a.read_text():a=out/'eich768.csv'
    return {p.replace(',',''):int(x) for _,t,p,_,x in csv.reader(a.open(),delimiter=';') if t==typ and ',' in p and len(p.split(','))>=4}
def ref():
    r={}
    def put(p,v):
        assert r.setdefault(p,v)==v,(p,v,r[p])
    for n in range(4,9):
        for p,v in eich(n,typ='A').items():put(p,v)
    for n in range(4,13):put('1'*n,1)
    for f in ['hoch_plan','plan','k5_plan']:
        for row in (basis/'daten/vier'/f).read_text().splitlines():
            *p,v=row.split()
            if v!='-':put(name(p),int(v))
    for n in (8,9,10):
        u=Counter()
        for row in (src/'klasse4'/f'ergebnis{n}.txt').read_text().splitlines():
            n0,d,e,h,i,v=map(int,row.split())
            assert n==n0
            u[name([d,e,h,1])]+=v
        for p,v in u.items():put(p,v)
    u=Counter()
    for row in (src/'klasse5/Kontrolle1024.tsv').read_text().splitlines():
        d,o,i,c,h,k,l,g3,g4,g5=map(int,row.split())
        assert c==2
        u[name([d,o.bit_length()-1-d,h,k,l])]+=g5
    for p,v in u.items():put(p,v)
    pf=out/"klasse5_512.txt"
    if pf.exists():
        rows=[l.split() for l in pf.read_text().splitlines()]
        assert [int(i) for i,p in rows]==list(range(56686,60616))
        for p,v in Counter(p for i,p in rows).items():put(p,v)
    # Je Rang und Klasse nach smallgrp.txt, nur bei genau einem fehlenden Profil.
    u=Counter()
    for s in (src/'hohe_klassen/smallgrp.txt').read_text().splitlines():
        m=re.match(r'\s*(\d+) - (\d+) have rank (\d+) and p-class (\d+)',s)
        if not m: continue
        a,b,d,c=map(int,m.groups())
        if c<4:continue
        u[d,c]+=b-a+1
    for d in range(2,8):
        for c in range(4,9):
            ps=[p for p in liste(9) if int(p[0])==d and len(p)==c]
            miss=[p for p in ps if p not in r]
            if len(miss)==1:put(miss[0],u[d,c]-sum(r.get(p,0) for p in ps))
            if ps and len(miss)<=1:assert sum(r[p] for p in ps)==u[d,c],(ps,u[d,c])
    # Bei n=10 und Rang 7 hat Klasse 4 nur das Profil 7111.
    for row in (src/'Verteilung1024.txt').read_text().splitlines():
        c,d,k,_,v=map(int,row.split())
        if c==4 and d==7:put('7111',v)
    return r
if __name__=='__main__':
    lo,hi=map(int,sys.argv[1:])
    assert 4<=lo<=hi<=10
    r=ref()
    profiles=[p for n in range(lo,hi+1) for p in liste(n)]
    for n in range(lo,hi+1):print(n,len(liste(n)),'fehlende Sollwerte',[p for p in liste(n) if p not in r])
    for c,f in [(0,'hoch_plan'),(4,'plan'),(5,'k5_plan')]:
        with (out/f).open('w') as w:
            for p in profiles:
                if c and len(p)!=c:continue
                print(' '.join(p) if c else p,r.get(p,'-'),file=w)

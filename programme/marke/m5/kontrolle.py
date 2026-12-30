"""Vergleiche Profil- und Elternbeiträge mit den bestätigten M3-Tabellen."""
from pathlib import Path
import csv,sys
from collections import Counter
D=Path('daten/marke/m5')
M=D.parent
def ref(n):
    return {(''.join(p.split(',')),int(t[1:])):int(x) for m,t,p,x,status,w in list(csv.reader(open(M/'m3.csv'),delimiter=';'))[1:] if int(m)==n}
def drei(n):
    raw=sorted((D/f'd{n}.txt').read_text().splitlines())
    if n<=10:assert raw==sorted(l for l in (M/f'm3_drei_{n}_0.txt').read_text().splitlines() if l[2]!='1')
    sums=Counter();seen=set()
    for line in raw:
        p,i,o,a,b=line.split()
        assert sum(map(int,p))==n and p[2]!='1' and (p,i) not in seen
        seen.add((p,i));sums[p,2]+=int(a);sums[p,3]+=int(b)
    if n<=10:
        assert sums=={(p,j):x for (p,j),x in ref(n).items() if len(p)==3 and p[2]!='1'}
    print('drei',n,len(seen),len(sums),flush=True)
    return sums
if __name__=='__main__':
    for n in sys.argv[1:]:drei(int(n))

def eins(n):
    rows={}
    for line in (D/f'e{n}.txt').read_text().splitlines():
        p,a=line.split()
        assert sum(map(int,p))==n and p[2]=='1' and (p,2) not in rows
        rows[p,2]=int(a)
    if n<=10:
        assert rows=={(p,j):x for (p,j),x in ref(n).items() if len(p)==3 and p[1]!='1' and p[2]=='1' and j==2},rows
    print('eins',n,len(rows),flush=True)
    return rows

def hoch(n,weg='norm',kl=5):
    rows={}
    for line in (D/f'plan{n}').read_text().splitlines():
        p=line.split()[0]
        if len(p)<kl:continue
        a=(D/f'{weg}_{p}.txt').read_text().split()
        assert a[0]==p and a[len(p)]==a[len(p)+1]
        logs=(D/f'{weg}_{p}.log').read_text().splitlines()
        assert len(logs)==int(a[len(p)])
        for j in range(2,len(p)+1):
            rows[p,j]=int(a[j-1])
            assert rows[p,j]==sum(int(z.split()[1+j]) for z in logs)
    if n<=10:
        expected={(p,j):x for (p,j),x in ref(n).items() if len(p)>=kl and p[1]!='1'}
        assert rows==expected,(set(rows.items())^set(expected.items()))
    print(weg,n,len(rows),flush=True)
    return rows

def vier(n):
    rows={}
    for j in (2,3,4):
        for line in (D/f'v{j}n{n}.txt').read_text().splitlines():
            p,val,a,b,*rest=line.split()
            assert a==b and sum(map(int,p))==n and (p,j) not in rows
            rows[p,j]=int(val)
            entries={}
            for line1 in (D/f'v{j}_{p}.eltern').read_text().splitlines():
                i,v,o=map(int,line1.split())
                assert i not in entries
                entries[i]=(v,o)
            assert sum(v for v,o in entries.values())==int(val)
            if n<=10:
                exp={}
                for x in (M/f'norm_{p}.log').read_text().splitlines():
                    t=list(map(int,x.split()))
                    exp[t[1]]=(t[1+j],t[2])
                assert entries==exp,(p,j,len(entries),len(exp),list(set(entries.items())^set(exp.items()))[:4])
    if n<=10:
        exp={(p,j):x for (p,j),x in ref(n).items() if len(p)==4 and p[1]!='1'}
        assert exp==rows,set(exp.items())^set(rows.items())
    print('vier',n,len(rows),flush=True)
    return rows

def gegen(n):
    rows={}
    profiles=list((D/f'planfrei{n}').read_text().split())
    profiles+= [l.split()[0] for l in (D/f'plan{n}').read_text().splitlines() if len(l.split()[0])==4]
    for p in profiles:
        path=D/f'frei_{p}.txt'
        if not path.exists():
            assert n==11
            continue
        a=path.read_text().split()
        assert a[0]==p and a[len(p)]==a[len(p)+1]
        logs=[list(map(int,l.split())) for l in (D/f'frei_{p}.log').read_text().splitlines()]
        ids={z[1]:tuple(z[2:-2]) for z in logs}
        assert len(logs)==int(a[len(p)])==len(ids)
        if len(p)==3:
            real={int(z[1]):tuple(map(int,z[2:])) for z in map(str.split,(D/f'd{n}.txt').read_text().splitlines()) if z[0]==p}
        else:
            pr={}
            for j in (2,3,4):
                pr[j]={int(i):(int(val),int(o)) for i,val,o in map(str.split,(D/f'v{j}_{p}.eltern').read_text().splitlines())}
            real={i:(o,*(pr[j][i][0] for j in (2,3,4))) for i,(v,o) in pr[2].items()}
        assert ids==real,(p,len(ids),len(real),list(set(ids.items())^set(real.items()))[:3])
        for j in range(2,len(p)+1):
            rows[p,j]=int(a[j-1])
            assert rows[p,j]==sum(t[j-1] for t in ids.values())
    if n<=10:
        exp={(p,j):x for (p,j),x in ref(n).items() if len(p) in (3,4) and p[1]!='1' and (len(p)==4 or p[-1]!='1')}
        assert rows==exp,set(rows.items())^set(exp.items())
    print('Gegenweg',n,len(rows),flush=True)
    return rows

def hebung(n):
    rows={}
    for s,i,o,v in map(str.split,(D/f'b{n}.txt').read_text().splitlines()):
        assert (s,i) not in rows
        rows[s,i]=(int(v),int(o))
    real={}
    for line in (D/f'plan{n}').read_text().splitlines():
        p=line.split()[0]
        if len(p)==4 and p[-2:]=='11':
            for i,v,o in map(str.split,(D/f'v3_{p}.eltern').read_text().splitlines()):
                real[p,i]=(int(v),int(o))
    assert rows==real,(n,len(rows),len(real),list(set(rows.items())^set(real.items()))[:3])
    print('Baer',n,len(rows),flush=True)

def falt(n):
    rows={}
    for line in (D/f'plan{n}').read_text().splitlines():
        p=line.split()[0]
        if len(p)!=4:continue
        f=D/f'falt_{p}.txt'
        if not f.exists():
            assert n==11
            continue
        a=f.read_text().split()
        assert a[0]==p and a[4]==a[5]
        raw=[list(map(int,l.split())) for l in (D/f'falt_{p}.log').read_text().splitlines()]
        assert len(raw)==int(a[4])
        for j in (2,3):
            x={t[1]:(t[j+1],t[2]) for t in raw}
            y={int(i):(int(v),int(o)) for i,v,o in map(str.split,(D/f'v{j}_{p}.eltern').read_text().splitlines())}
            assert len(x)==len(raw) and x==y,(p,j,len(x),len(y),list(set(x.items())^set(y.items()))[:3])
            rows[p,j]=sum(v for v,o in y.values())
            assert rows[p,j]==int(a[j-1])
    print('Faltung',n,len(rows),flush=True)
    return rows

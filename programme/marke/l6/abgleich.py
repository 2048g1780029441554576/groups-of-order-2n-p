"""Vergleiche vollständige Katalogzählung, Formel und geteilte Läufe."""
from collections import Counter
import os,subprocess,sys
from pathlib import Path
assert __debug__
P=Path(__file__).resolve().parent
D=P.parents[2]/'daten/marke/l6'
A=D/'test/programme/wirkung'
W=D/'test/daten/wirkung/n7'
out=Counter()
meta={}
ids=set()
for file in ('probe','klein6','klein7'):
    for line in (D/(file+'.txt')).read_text().splitlines():
        t=line.split()
        if t[0]=='E':
            o,size,count=map(int,t[1:])
            assert o not in meta and sum(v for k,v in out.items() if k[0]==o)==count
            meta[o]=size
        else:
            assert t[0]=='G'
            _,o,i,h,v,w=t
            assert (o,i) not in ids
            ids.add((o,i))
            out[int(o),h,v,w]+=1
assert set(meta)=={p<<n for p in (3,5) for n in range(1,8)}
print('Katalog',sum(meta.values()),'positive j',sum(out.values()),'Zeilen',len(out),flush=True)

def rows(text):
    r=Counter()
    for t in text.splitlines():
        if not t or t.startswith('#'):continue
        o,h,s,f,n=t.split(';')
        key=(int(o),h,s,f)
        assert key not in r and int(n)>0
        r[key]=int(n)
    return r
def run(*cmd,ok=True):
    a=subprocess.run(list(map(str,cmd)),cwd=A,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
    if ok: assert a.returncode==0,(cmd,a.stderr)
    return a.stdout if ok else a
def py(file,*cmd,ok=True):
    return run(sys.executable,'-B',file+'.py',*cmd,ok=ok)
def same(a,b):
    if a!=b: raise AssertionError((a-b,b-a))

def end(p,j,allparts,c2,tag):
    joined=py('teile11',*allparts)
    (W/f'zus_p{p}_j{j}.txt').write_text(joined)
    (W/f'klasse2_p{p}_j{j}.txt').write_text(c2)
    result=py('zusammen11',p,j,7)
    (D/(tag+'.log')).write_text(result)
    return rows(joined)+rows(c2)
def part(p,j,d,k,t,threshold=300000,skip=0):
    path=D/f'teil_{p}_{j}_{d}_{k}_{t}_{threshold}_{skip}.txt'
    path.write_text(run(P/'wirkung11',p,j,7,threshold,d,k,t,skip))
    return path

for p in (3,5):
    for j in (1,2):
        typ='H'+str(1<<j)
        sel=Counter({k:v for k,v in out.items() if k[0] in [p<<n for n in range(1,8)] and k[1]==typ})
        if (p-1)%(1<<j):
            assert not sel and 'nicht' in run(P/'wirkung11',p,j,7)
            print(p,j,'unzulässig, keine Gruppe')
            continue
        for n in range(1,8):
            cur=Counter({k:v for k,v in sel.items() if k[0]==p<<n})
            c2=Counter({k:v for k,v in cur.items() if k[2].count(',')==1})
            if n>j:
                txt=py('klasse2_hj',p,j,n-j)
                (D/f'k2_{p}_{j}_{n}.txt').write_text(txt)
                same(c2,rows(txt))
                c=rows(run(P/'wirkung11',p,j,n,300000))
                expect=Counter({k:v for k,v in sel.items() if k[0]<=p<<n})
                same(expect,c+rows(txt))
            print('Ordnung',p<<n,'j',j,'alle',sum(cur.values()),len(cur),'K2',sum(c2.values()),len(c2),flush=True)
        for threshold in (300000,0):
            parts=[part(p,j,d,k,3,threshold) for d in range(2,8-j) for k in range(3)]
            tag=f'n7_{p}_{j}_{threshold}'
            same(sel,end(p,j,parts,txt,tag))
            print('Teilung korrekt',tag,len(parts))
print('Eichung komplett',flush=True)

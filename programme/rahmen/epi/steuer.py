from pathlib import Path
import csv,sys,os
from collections import Counter
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from plan import profile,name,out
D=out/'epi'
def soll(n,j):
    paths=[]
    if 4<=n<=7 and j==2:paths.append(Path(f'daten/eichung/soll_{5<<n}.csv'))
    if 3<=n<=6 and j<=4:paths.append(out/f'm4/eich17.{n}.csv')
    vals={}
    for path in paths:
        x={p.replace(',',''):int(v) for o,t,p,_,v in csv.reader(path.open(),delimiter=';') if t==f'B{1<<j}'}
        if j<=n:assert x
        if vals:assert vals==x
        vals=x
    return vals
def small(n):
    return [name(p) for p in profile(n) if len(p)>=3 and p[0]<=7]
def plan(lo,hi):
    assert 3<=lo<=hi<=10
    with (D/'plan').open('w') as f:
        for n in range(lo,hi+1):
            for q in small(n):print(q,'-',file=f)
if __name__=='__main__':plan(*map(int,sys.argv[1:3]))

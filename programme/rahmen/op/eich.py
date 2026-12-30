from collections import Counter
from pathlib import Path
import sys
dir=Path("daten/rahmen/op")
def check(data,cond):
    for fn in sorted(Path('daten/eichung').glob('soll_*.csv'))+sorted(Path('daten/rahmen/m4').glob('eich17.*.csv')):
        cnt=Counter()
        for line in fn.read_text().splitlines():
            o,t,prof,fix,v=line.split(';')
            p=int(o);n=0
            while p%2==0:p//=2;n+=1
            if t.startswith('H') and cond(n,p,int(t[1:]),prof):cnt[n,p,int(t[1:]),prof,fix]+=int(v)
        val=Counter({k:v for k,v in data.items() if k[:2]==(n,p) and cond(*k[:4])})
        if val!=cnt:
            print('DIFF',fn, list((cnt-val).items())[:12],list((val-cnt).items())[:12])
            raise ValueError
        print(n,p,len(val),sum(val.values()))
def read(*files):
    c=Counter()
    for f in files:
        for line in (dir/f).read_text().splitlines():
            n,p,m,s,t,v=line.split();c[int(n),int(p),int(m),s,t]+=int(v)
    return c
if __name__=='__main__':
    check(read(*sys.argv[3 if sys.argv[2]=="alle" else 2:]),lambda n,p,m,s: n<=int(sys.argv[1]) and (sys.argv[2]=="alle" or s.count(',')==0 or s.count(',')==1 and m==1))

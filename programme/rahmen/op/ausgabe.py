from eich import *
import csv
from collections import defaultdict
def dataset():
    c=read('klein2','klein9','gross2','h30','h31','h5','h7','h17')
    for (n,p,m,s,a),k in c.items():
        d=list(map(int,s.split(',')));v=list(map(int,a.split(',')))
        assert m in (1,2,4,8,16) and sum(d)+(m.bit_length()-1)==n and len(d)==len(v)
        assert v[0]<d[0] and all(x>=y>=0 and (x-y)%{3:2,5:4,7:3,17:8}[p]==0 for x,y in zip(d,v))
        assert k>0 and (p-1)%m==0
    return c
def table(c):
    summary=Counter();cnt=Counter();ul=Counter()
    for (n,p,m,s,a),v in c.items():
        summary[n,p,m]+=v;cnt[n,p]+=1;ul[n,p,m,min(s.count(',')+1,4)]+=v
    for n,p in sorted(cnt):
        if n<10 and not Path(f'daten/eichung/soll_{p<<n}.csv').exists():continue
        row=[n,p,cnt[n,p]]+[summary[n,p,m] for m in (1,2,4,8,16)]
        print('| '+' | '.join(map(str,row+[sum(row[3:])]))+' |')
    print()
    for key in sorted(summary):
        n,p,m=key
        if n<10:continue
        row=[p,m.bit_length()-1]+[ul[n,p,m,k] for k in range(1,5)]
        print('| '+' | '.join(map(str,row+[sum(row[2:])]))+' |')
if __name__=='__main__':
    c=dataset()
    with (dir/'H10.csv').open('w') as f:
        print('Ordnung;Typ;Profil;Fix;Anzahl',file=f)
        for (n,p,m,s,a),v in sorted(c.items()):
            if n==10:print(p<<n,'H'+str(m),s,a,v,sep=';',file=f)
    table(c)

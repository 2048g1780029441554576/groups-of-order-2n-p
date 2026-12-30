"""Zusätzliche unabhängige Eichung aus M4 und vollständiger Vergleich B₁."""
import csv
from m3_check import D, profile, check, low
from collections import Counter
def table(path):
    return list(csv.reader(open(path),delimiter=';'))
def elf():
    full={}
    for name in ['marke','rahmen']:
        for n,t,p,x,status,way in table('ergebnisse/'+name+'.csv')[1:]:
            if (n,t)==('11','B1'):
                assert p not in full and status=='bestätigt'
                full[p]=int(x)
    assert set(full)=={','.join(map(str,p)) for p in profile(11)}
    for _,_,p,x,_,_ in table(D/'elf.csv')[1:]:assert full[p]==int(x)
    print('B1(11)',len(full),sum(full.values()),'K4',sum(v for p,v in full.items() if p.count(',')==3))
def extra():
    for n in range(3,7):
        a=check(n) if n>=4 else low(n)
        vals={}
        for size,t,p,k,v in table(D.parent/f'rahmen/m4/eich17.{n}.csv'):
            if t not in ('B4','B8','B16'):continue
            key=(int(t[1:]).bit_length()-1,tuple(map(int,p.split(','))))
            assert int(size)==17<<n and key not in vals
            vals[key]=int(v)
        assert vals=={k:v for k,v in a.items() if k[0]<=4 and v}
        print(17<<n,'OK',*[sum(v for (j,p),v in vals.items() if j==m) for m in range(2,min(n,4)+1)])
if __name__=='__main__':elf();extra()

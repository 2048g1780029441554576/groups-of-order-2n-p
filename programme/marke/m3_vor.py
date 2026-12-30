"""Eingang für beide PC-Verfahren. Nur Eltern mit nichttrivialer reiner Quadrik."""
import sys,gzip
from lauf import profile,D
from collections import Counter

def write(n):
    assert 4<=n<=10
    plan=[p for p in profile(n) if len(p)>=3 and p[0]<=7 and p[0]>=2]
    with (D/f'm3_plan{n}').open('w') as f:
        for p in plan:print(''.join(map(str,p)),'-',file=f)
    if n==10:
        counts=Counter()
        with gzip.open('basis4096/basis2048/klasse4/eingang512.txt.gz','rt') as g,(D/'m3_neun').open('w') as f:
            for line in g:
                a,i,d,*q=map(int,line.split())
                assert a==9 and d+len(q)==9
                piv={}
                for x in q:
                    x>>=d
                    while x:
                        b=x.bit_length()
                        if b not in piv:
                            piv[b]=x
                            break
                        x^=piv[b]
                    else:
                        f.write(line)
                        counts[d]+=1
                        break
        print(counts)
    print(n,len(plan))
if __name__=='__main__':
    for n in sys.argv[1:]:write(int(n))

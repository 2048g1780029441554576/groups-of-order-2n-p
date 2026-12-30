from eich import *
from collections import defaultdict
def rank(V):
    piv={}
    for v in V:
        while v:
            a=v.bit_length()
            if a not in piv:piv[a]=v;break
            v^=piv[a]
    return len(piv)
def two(s,Q):
    d=len(s)
    def val(x):
        k=d;y=x
        for i in range(d):
            for j in range(i+1,d):
                if x>>i&x>>j&1:y|=1<<k
                k+=1
        return y
    def pull(q):
        y=0;k=d
        for i,x in enumerate(s):
            if (val(x)&q).bit_count()%2:y|=1<<i
            for z in s[i+1:]:
                if ((val(x^z)^val(x)^val(z))&q).bit_count()%2:y|=1<<k
                k+=1
        return y
    a=d-rank([x^(1<<i) for i,x in enumerate(s)])
    b=len(Q)-rank([q^pull(q) for q in Q])
    return f'{a},{b}'
def main():
    data=read('klein2')
    ref=Counter({k:v for k,v in data.items() if k[2]==1 and ',' in k[3]})
    Q={}
    for line in (dir/'qs').open():
        v=list(map(int,line.split()))
        n,i,d=v[:3];Q[n,i]=v[4:4+n-d]
    found=Counter()
    for part in [1,2,3]:
        for line in (dir/f'paar.{part}').open():
            if line[0]!='P':continue
            n,i,d,p,m,_,_,*x=map(int,line.split()[1:])
            if m!=1:continue
            found[n,p,m,f'{d},{n-d}',two(x[:d],Q[n,i])]+=1
    assert found==ref,(found-ref,ref-found)
    print('Quadrikprüfung',len(found),sum(found.values()))
if __name__=='__main__':main()

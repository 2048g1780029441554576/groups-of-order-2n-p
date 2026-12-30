"""Prüfung mit und ohne Marke. Exakte Gleichheit je Profil und je Eltern-ID."""
from plan import liste,ref,eich,out
from anbau import read,eltern
from kette import kette
import sys
def numbers(path,p):
    q,a,b,*_=path.read_text().split()
    assert p==q and 0<=int(a)<=int(b)<(1<<int(p[0]))*int(a)
    return int(a),int(b)
def maincount(p):
    path=out/f'hoch_m_{p}'
    pair=numbers(path.with_suffix('.txt'),p)
    parents={}
    for l in path.with_suffix('.log').read_text().splitlines():
        j,i,o,a,b,*_=l.split()
        i,o,a,b=map(int,(i,o,a,b))
        assert not a%o and not b%o and i not in parents and i in eltern[p[:2]]
        parents[i]=(a//o,b//o)
    assert pair==tuple(map(sum,zip(*parents.values())))
    if len(p) in (4,5):
        suffix='v_' if len(p)==4 else 'k_'
        path=out/(suffix+p)
        assert numbers(path.with_suffix('.txt'),p)==pair
        known={}
        for l in path.with_suffix('.parents').read_text().splitlines():
            i,a,b,o,u=map(int,l.split())
            assert i not in known
            known[i]=a,b
        assert known==parents,p
    return pair,parents
def validate(n,strict=True):
    r=ref()
    ps=liste(n)
    pairs={}
    methods={}
    for p in ps:
        pair,parents=maincount(p)
        if p in r:assert pair[0]==r[p],(p,pair,r[p])
        elif strict:raise ValueError(('A fehlt',p))
        pairs[p]=pair
        others=[]
        if p[0]=='1':
            assert pair==(1,1)
            others.append('zyklisch')
        a=read(p)
        if a:
            assert set(a)==set(eltern[p[:2]]),('unvollständig',p,len(a),len(eltern[p[:2]]))
            for i,v in a.items():assert v==parents.get(i,(0,0)),('ANUPQ',p,i,v,parents.get(i))
            others.append('ANUPQ')
        k=kette(p)
        if k:
            assert pair==k,('Kette',p,k,pair)
            others.append('Ketten')
        methods[p]=others
    if n<=8:
        for prime in ([3,5,7] if n<8 else [3]):
            for j,typ in enumerate(['A','B2']):
                values=eich(n,prime,typ)
                if strict or values:
                    assert values=={p:v[j] for p,v in pairs.items()},(n,prime,typ,values)
    for c in sorted(set(map(len,ps))):
        group=[q for q in ps if len(q)==c]
        print(n,c,len(group),*map(sum,zip(*(pairs[p] for p in group))),sum(bool(methods[p]) for p in group))
    print('Summe',n,len(ps),*map(sum,zip(*pairs.values())),'offen',[p for p in ps if not methods[p]])
    return pairs,methods
if __name__=='__main__':
    lo,hi=map(int,sys.argv[1:3])
    for n in range(lo,hi+1):validate(n,'--teil' not in sys.argv)

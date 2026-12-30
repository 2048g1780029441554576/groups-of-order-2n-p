"""L3. Prüfe jede Blocknummer, jedes Profil und jede äußere Klasse vor der Division."""
import csv, sys
from pathlib import Path
from collections import Counter, defaultdict
from decimal import Decimal
from functools import lru_cache

assert __debug__
P = Path(__file__).resolve().parent
D = Path('daten/rahmen/l3')
R = D.with_name('op')

def unique(d, key, z):
    if key in d or z <= 0:
        raise ValueError((key, z))
    d[key] = z

def exact(got, expected):
    if got != expected:
        raise ValueError([(k, got.get(k), expected.get(k))
                          for k in sorted(got.keys()|expected.keys())
                          if got.get(k)!=expected.get(k)][:10])

def read(*files):
    data = {}
    for fn in files:
        for line in fn.read_text().splitlines():
            n,p,m,s,v,z=line.split()
            assert int(m) in (1,2,4,8,16)
            unique(data,(int(n),int(p),int(m),s,v),int(z))
    return data

def fixed(mat):
    piv = {}
    for i,b in enumerate(mat):
        x = b ^ (1<<i)
        while x and x.bit_length() in piv:
            x ^= piv[x.bit_length()]
        if x: piv[x.bit_length()] = x
    return len(mat)-len(piv)

@lru_cache(None)
def blocks(n,m):
    out=[]
    for i in (1,2,3):
        with (R/f'paar.{i}').open() as f:
            for r in f:
                if not r.startswith('P '):continue
                a,id,d,p,t,den,k,*cols=map(int,r.split()[1:])
                if p!=3 or t!=m or a+1>n:continue
                h=fixed(cols[:d])
                if m==2:den<<=h
                out.append((a,id,d,den,k,h))
    return out

@lru_cache(None)
def parts(left):
    if not left:return [()]
    return [(u,)+v for u in range(1,left+1) for v in parts(left-u)]

def vec(s):
    return ','.join(s)

def journal(n,m,lo,hi):
    inp=blocks(n,m)
    expected=set()
    for b,(a,i,d,den,k,h) in enumerate(inp):
        for v in parts(n-a-(m-1)):
            x=(d,a-d)+v
            if lo<=len(x)<=hi and all(y<=(1+d)*u for u,y in zip(x[1:],v)):
                expected.add((''.join(map(str,x)),b))
    counts=defaultdict(Counter)
    intervals=defaultdict(list)
    stats=defaultdict(Counter)
    total=Counter()
    path=D/f'journal.{n}.3.{m}.{lo}.{hi}'
    with path.open() as f:
        header=next(f).split()
        assert header[:6]==['L3',str(n),'3',str(m),str(lo),str(hi)]
        rows=0
        for line in f:
            v=line.split()
            assert line.endswith(' OK\n')
            x=v[0]
            b,L,H,a,i,k,den,frames,nodes,grouped,end=map(int,v[1:12])
            c=len(x)
            assert (x,b) in expected
            a0,i0,d,den0,k0,h=inp[b]
            assert (a,i,k,den)==(a0,i0,k0,den0) and 0<=L<H<=k
            intervals[x,b].append((L,H))
            calls=sum(int(j.split('/')[0]) for j in v[12:11+c])
            info=dict(rows=1,nodes=nodes,combined=end,batches=grouped,calls=calls,seconds=Decimal(v[11+c]))
            stats[x].update(info)
            total.update(info)
            seen=set()
            for item in v[12+c:-1]:
                key,z=item.split(':')
                assert key not in seen and len(key)==c and int(key[0])==h
                assert all(0<=int(j)<=int(a) and not (int(a)-int(j))%2 for a,j in zip(x,key))
                assert int(z)>0
                counts[x,b][key]+=int(z)
                seen.add(key)
            rows+=1
        assert rows==int(header[-1]) and intervals.keys()==expected,(rows,header,len(intervals),len(expected))
    out=Counter()
    for (x,b),pieces in intervals.items():
        a,i,d,den,k,h=inp[b]
        prev=0
        for l,r in sorted(pieces):
            assert l==prev
            prev=r
        assert prev==k
        for key,z in counts[x,b].items():
            value,rest=divmod(z,den)
            assert rest==0 and value>0,(x,b,key,z,den)
            out[n,3,m,vec(x),vec(key)]+=value
    print(path,len(expected),'Profil-Blöcke',len(out),'positive Zeilen',total)
    with path.with_suffix(path.suffix+'.stat').open('w') as f:
        print('Profil Zeilen Knoten Bündel Endsysteme Aufrufe Sekunden',file=f)
        for k,r in sorted(stats.items()):
            print(k,r['rows'],r['nodes'],r['batches'],r['combined'],r['calls'],r['seconds'],file=f)
    return dict(out)

def merge(*ds):
    result={}
    for d in ds:
        for k,v in d.items():unique(result,k,v)
    return result

def old():
    sys.path.insert(0,str(P.parent/'m7'))
    import rand
    data={}
    for n in range(2,11):
        for p in rand.PRIMES:
            for (nn,pp,j,s,v),z in rand.count(n,p).items():
                unique(data,(nn,pp,1<<j,rand.vec(s),rand.vec(v)),z)
    return data

def check():
    a=read(D/'zwei10',D/'klein9',D/'h5',D/'h7',D/'h17')
    b=read(D/'klasse2')
    c=merge(a,{k:z for k,z in b.items() if k[1]==3},journal(10,1,3,10),journal(10,2,3,10))
    ref=read(*(R/f for f in ('klein2','klein9','gross2','h30','h31','h5','h7','h17')))
    exact(c,ref)
    exact(read(D/'rang10'),{k:z for k,z in c.items() if k[2]>1 and k[3].count(',')==1})
    exact(b,{k:z for k,z in c.items() if k[0]==10 and k[2]>1 and k[3].count(',')==1})
    sys.path.insert(0,str(P.parent/'op'))
    from eich import check as catalog
    catalog(c,lambda n,p,m,x:n<=10)
    sys.path.insert(0,str(P.parent/'m7'))
    from abgleich import foreign
    allrows=merge(c,old());data={};sums=Counter()
    for (n,p,m,s,v),z in allrows.items():
        j=m.bit_length()-1
        unique(data,(n,p,j,s+'|'+v),z)
        sums[n,p,j]+=z
    vals,refsum=foreign(Path('ergebnisse/wirkung.csv'))
    exact(data,vals);exact(dict(sums),refsum)
    print('Bis n=10',len(c),'aus L3, mit Randfällen',len(data),'Einzelwerte und',len(sums),'Summen exakt. Rangformel',len(read(D/'rang10')))
    assert len(data)==819 and len(sums)==66

if __name__=='__main__':
    if len(sys.argv)>1:journal(*map(int,sys.argv[1:]))
    else:check()

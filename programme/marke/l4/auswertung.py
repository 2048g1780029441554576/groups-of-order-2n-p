"""Eichung und Export. Keine Eingabe aus der Aufbauzählung."""
from collections import Counter
import csv
from itertools import combinations_with_replacement
from math import lcm
from pathlib import Path
import sys
from modules0 import masses,records,op,data
from input import parts

def degrees(n):
    first={}
    for i in range(1,n+1):
        a=(1<<i)-1
        for p in range(3,a+1,2):
            if a%p: continue
            if p>=5:first.setdefault(p,i)
            while a%p==0:a//=p
            if a==1:break
        assert a==1
    return dict(sorted(first.items()))

def cases(n):
    for p,f in degrees(n).items():
        j=0
        while j+(1<<j)<=n and (p-1)%(1<<j)==0:
            if j+lcm(f,1<<j)<=n:yield p,f,j
            j+=1

def elementary(n):
    count=Counter()
    for p,f,j in cases(n):
        m=1<<j
        r=next(i for i in range(1,p) if pow(i,m,p)==1 and (m==1 or pow(i,m//2,p)==p-1))
        group={pow(2,b,p)*pow(r,t,p)%p for b in range(f) for t in range(m)}
        size=len(group)
        assert size==lcm(f,m)
        name={k:min(k*y%p for y in group) for k in range(1,p)}
        for L in range(1,(n-j)//size+1):
            t=n-j-size*L
            types=set()
            for u in combinations_with_replacement(sorted(set(name.values())),L):
                types.add(min(tuple(sorted(name[x*a%p] for x in u)) for a in range(1,p)))
            count[n,p,j,(n-j,),(t,)]=len(types)*sum(1+len(set(l)-{m}) for l in parts(t,m))
    return count

def vec(x):
    return tuple(map(int,x.split(',')))

def text(x):
    return ','.join(map(str,x))

def put(out,key,v):
    n,p,j,profile,fix=key
    assert key not in out and v>0 and n==sum(profile)+j
    assert len(fix)==len(profile) and 0<=fix[0]<profile[0] and all(0<=a<=b for a,b in zip(fix,profile))
    out[key]=v

def rows(path):
    out=Counter()
    for line in path.read_text().splitlines():
        n,p,m,s,t,v=line.split()
        if int(p)==3: continue
        j=int(m).bit_length()-1
        assert int(m)==1<<j
        put(out,(int(n),int(p),j,vec(s),vec(t)),int(v))
    return out

def reference():
    out=Counter()
    for name in ('klein2','gross2','klein9','h5','h7','h17'):
        for k,v in rows(op/name).items():put(out,k,v)
    with (op.parent/'m7/rand10.csv').open() as f:
        for r in csv.DictReader(f,delimiter=';'):
            put(out,(int(r['n']),int(r['p']),int(r['j']),vec(r['Profil']),vec(r['Fix'])),int(r['Anzahl']))
    assert max(n for n,*_ in out)==10
    return out

def null(hi):
    M=list(records())
    test=dict(masses(M,3,hi))
    pairs={(i,j) for i,j,k in test}
    for i,j,k in list(test):
        if M[j][0]==1 and len(M[j][2])==7:
            assert test.pop((i,j,k))==0
            pairs.remove((i,j))
    print('Identitätsmassen',len(test),'Modulpaare',len(pairs))
    out=Counter()
    for line in (data/f'null{hi}').read_text().splitlines():
        a=line.split()
        if a[0]=='I':
            i,j,k,v=map(int,a[1:])
            assert test.pop((i,j,k))==v
            continue
        assert a[0]=='R'
        i,j,p,d,e,f,h,x,y,den=map(int,a[1:11])
        pairs.remove((i,j))
        V,W=M[i],M[j]
        assert (p,d,e,f,h,den)==(V[0],len(V[2]),len(W[2]),V[1],W[1],V[4]*W[4])
        for tail,v in (((),x),((1,),y)):
            assert v%den==0
            if v:
                assert d+e+len(tail)<=hi
                out[d+e+len(tail),p,0,(d,e)+tail,(f,h)+tail]+=v//den
    assert not pairs and not test
    return out

def compare(a,b):
    if a!=b:
        print('Sollüberschuss',a-b,'Istüberschuss',b-a)
        raise ValueError('Abweichung')

def parents(result,cap):
    # Die GAP-Blöcke für m=1 zählen die Paare. Fixdimensionen
    # folgen durch Bildung des Kerns auf V und dem Quadrikenraum.
    from modules0 import rank
    q={}
    for line in (data/'qs').read_text().splitlines():
        n,i,d,o,*x=map(int,line.split())
        q[n,i]=x[:n-d]
    raw=Counter()
    seen=set()
    for t in range(1,4):
        for line in (data/f'paar.{t}').read_text().splitlines():
            a=line.split()
            if a[0]=='E':
                key=tuple(map(int,a[1:]))
                assert key not in seen;seen.add(key)
            if a[0]!='P':continue
            n,i,d,p,m,order,c,*y=map(int,a[1:])
            if m!=1 or n>cap:continue
            V=y[:d]
            f=d-rank([x^(1<<k) for k,x in enumerate(V)])
            def mon(x):
                return x+sum(1<<l for l,(k,b) in enumerate(((k,b) for k in range(d) for b in range(k+1,d)),d)
                             if (x>>k)&(x>>b)&1)
            sym=[mon(x) for x in V]+[mon(x^y)^mon(x)^mon(y) for k,x in enumerate(V) for y in V[k+1:]]
            B=q[n,i]
            pulled=[sum(((x&b).bit_count()%2)<<k for k,x in enumerate(sym)) for b in B]
            assert rank(B+pulled)==n-d
            h=n-d-rank([x^y for x,y in zip(B,pulled)])
            raw[n,p,0,(d,n-d),(f,h)]+=1
    assert seen==set(q)
    compare(Counter({k:v for k,v in result.items() if k[0]<=cap and k[2]==0 and len(k[3])==2}),raw)
    print('Eltern GAP',len(raw),sum(raw.values()))

def run(hi):
    out=null(hi)
    parents(out,min(hi,9))
    for n in range(3,hi+1):
        for k,v in elementary(n).items():put(out,k,v)
    for name in ('op','pos'):
        for k,v in rows(data/f'{name}{hi}').items():
            assert k[0]<=hi
            put(out,k,v)
    ref=Counter({k:v for k,v in reference().items() if k[0]<=hi})
    compare(ref,Counter({k:v for k,v in out.items() if k[0]<=10}))
    print('Eichung',len(ref),sum(ref.values()))
    for n in range(3,hi+1):
        for p,f,j in cases(n):
            sel=[v for (u,r,a,s,t),v in out.items() if (u,r,a)==(n,p,j)]
            assert sel
            print(n,p,j,len(sel),sum(sel))
    assert all((p,j) in {(u,t) for u,_,t in cases(n)} for n,p,j,s,t in out)
    return out

def export(out,write):
    path=Path('ergebnisse/marke11_p.csv')
    lines=[('n','Teil','Profil','Anzahl','Status','Weg')]
    for (n,p,j,s,t),v in sorted(out.items()):
        if n!=11:continue
        method='Moduln und Jordanblöcke' if len(s)==1 else (
            'Rangformel mit Möbiusinversion' if len(s)==2 or len(s)==3 and s[-1]==1 else 'Fixpunkte auf Rahmen')
        lines.append((n,f'H{j} p={p}',f'{text(s)}|{text(t)}',v,'vorläufig',method))
    temp=data/'ausgabe.tmp'
    with temp.open('w') as f:csv.writer(f,delimiter=';',lineterminator='\n').writerows(lines)
    with temp.open() as f:assert list(csv.reader(f,delimiter=';'))==[list(map(str,r)) for r in lines]
    if write:temp.replace(path)
    else:
        # Die vor dem Vergleich eingefrorene Datei muss bytegleich sein.
        assert temp.read_bytes()==(data/'vor_vergleich.csv').read_bytes()
        assert temp.read_bytes().replace('vorläufig'.encode(),'bestätigt'.encode())==path.read_bytes()
    print('CSV',len(lines)-1,'Zeilen')

if __name__=='__main__':
    assert __debug__
    hi=int(sys.argv[1])
    out=run(hi)
    if hi==11:export(out,'--export' in sys.argv)

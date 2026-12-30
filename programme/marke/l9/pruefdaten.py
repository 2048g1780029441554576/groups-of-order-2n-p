"""L9. Eigenständiges Nachrechnen aus den Einzelteilen, einschließlich der Gesamtfolge."""
import sys,json,hashlib,csv,re,itertools
from collections import Counter
from pathlib import Path
assert __debug__
D=Path('daten/marke/l9')
P=D/'test/programme/wirkung'
def sha(raw):return hashlib.sha256(raw).hexdigest()
def single(d,k,v):
    assert k not in d and v>0,k
    d[k]=v
def pr(a):
    t=tuple(map(int,a.split(',')))
    assert name(t)==a
    return t
def name(t):return ','.join(map(str,t))
def read(p):
    t=p.read_bytes()
    assert t.endswith(b'\n') and b'\r' not in t
    return t.decode()[:-1].split('\n')
def rows(items,j):
    L={}
    for x in items:
        o,t,a,b,c=x.split(';')
        aa,bb=pr(a),pr(b)
        m=sum(aa)+j
        assert t==f'H{1<<j}' and o==str(3<<m) and c==str(int(c))
        assert aa[0]>=2 and bb[0]<aa[0]
        assert all(x>0 and 0<=y<=x and (x-y)%2==0 for x,y in zip(aa,bb,strict=True))
        single(L,(m,aa,bb),int(c))
    return L
def close(L):return f'# ENDE zeilen={len(L)} summe={sum(L.values())}'
def ref(j,n):
    L={};t={}
    for f in ['wirkung']+(['wirkung11'] if n==11 else []):
        for r in csv.DictReader((D/'test/ergebnisse'/f'{f}.csv').open(),delimiter=';'):
            m=int(r['n'])
            if m>n or r['Teil']!=f'H{j} p=3':continue
            if r['Profil']=='SUMME':single(t,m,int(r['Anzahl']));continue
            a,b=r['Profil'].split('|')
            single(L,(m,pr(a),pr(b)),int(r['Anzahl']))
    assert all(sum(x for k,x in L.items() if k[0]==m)==v for m,v in t.items())
    return L
def plan(pairs):
    assert len(dict(pairs))==len(pairs)
    return dict(pairs)
def pruefe(O,j,n,schwelle):
    tag=f'p3_j{j}'
    pf=O/f'plan_{tag}.json'
    ds=({6:6,7:8,8:4},{5:8,6:28,7:6,8:2})[j] if n==11 else {i:3 for i in range(2,n-j+1)}
    ds={d:ds.get(d,1) for d in range(2,n-j+1)}
    key=sha((P/'wirkung11b.cpp').read_bytes())
    spec=dict(programm='wirkung11b',kennung=key,schalter='normal',binaer=sha((P/'wirkung11b').read_bytes()),p=3,j=j,n=n,schwelle=schwelle,probe=0,d={str(x):y for x,y in ds.items()})
    assert json.loads(pf.read_text(),object_pairs_hook=plan)==spec
    assert {f.name for f in O.glob(f'w_{tag}_*')}=={f'w_{tag}_d{d}_{k}_{T}.{e}' for d,T in ds.items() for k in range(T) for e in ('ids','txt','log')}
    result=Counter();seen=set();built=0
    for d,T in ds.items():
        def base(k):return O/f'w_{tag}_d{d}_{k}_{T}.txt'
        B=[base(k).with_suffix('.ids').read_bytes() for k in range(T)]
        N=sum(map(len,B))//16
        seq=hashlib.sha256()
        for i in range(N):
            pos=(i//T)*16
            u=B[i%T][pos:pos+16]
            assert len(u)==16 and u not in seen
            seen.add(u);seq.update(u)
        sol=[]
        for k,r in enumerate(B):
            cnt=len(range(k,N,T))
            assert len(r)==cnt*16
            sol.append(f'# SOLL {k} {cnt} {sha(r)}')
        grouped=Counter()
        for k,r in enumerate(B):
            lines=read(base(k))
            assert lines[0]==f'# KOPF programm=wirkung11b kennung={key} schalter=normal p=3 j={j} n={n} schwelle={schwelle} d={d} k={k} T={T} probe=0'
            data=list(itertools.takewhile(lambda l:not l.startswith('#'),lines[1:]))
            Z=rows(data,j)
            assert all(a[0]==d and m<=n and not (m==n and len(a)==2) for m,a,b in Z)
            low={x:v for x,v in Z.items() if len(x[1])<=2}
            if not k:
                prev=low;result.update(low)
                # Für p=3 ein bewegter einfacher Typ, j=1 je Jordanzerlegung 1 oder 2 Möglichkeiten.
                assert {(b[0],v) for (m,a,b),v in low.items() if len(a)==1}=={(f,f+1 if j else 1) for f in range(d-2,-1,-2)}
            assert low==prev
            result.update({x:v for x,v in Z.items() if len(x[1])>=3})
            sums=Counter()
            for (m,a,b),v in Z.items():sums[m]+=v
            total=[f'# n={m} Ordnung {3<<m}: Summe H{1<<j} = {v}' for m,v in sorted(sums.items())]
            extra=lines[1+len(Z):]
            assert extra[:len(total)]==total
            extra=extra[len(total):]
            kind={}
            for s in itertools.takewhile(lambda l:l.startswith('# KIND '),extra):
                _,_,a,v=s.split()
                aa=pr(a)
                assert len(aa)==2 and aa[0]==d and sum(aa)+j<n
                single(kind,aa,int(v))
            assert sum(kind.values())==len(r)//16
            grouped.update(kind)
            b=len(r)//16+sum(v for (m,a,f),v in Z.items() if len(a)>=3 and m<n)
            built+=b
            assert extra[len(kind):]==[f'# ACHTUNG Klasse 2 mit |N|=2^{n-j} ist hier nicht gezählt',f'# FOLGE {N} {seq.hexdigest()}',*sol,f'# IST {k} {len(r)//16} {sha(r)}',f'# GEBAUT {b}',close(Z)],base(k)
        counted=Counter()
        for (_,a,b),v in prev.items():
            if len(a)==2:counted[a]+=v
        assert grouped==counted
        print('d T N',d,T,N,flush=True)
    mid=read(O/f'zus_{tag}.txt')
    assert mid[0]==f'# KOPF programm=teile11b plan={sha(pf.read_bytes())} p=3 j={j} n={n}' and mid[-1]==close(result)
    assert rows(mid[1:-1],j)==dict(result)
    c=read(O/f'klasse2b_{tag}.txt')
    prog='klasse2_hj.py' if j else 'klasse2_h0.py'
    assert c[0]==f'# KOPF programm={prog} kennung={sha((P/prog).read_bytes())} p=3 j={j} n={n}'
    K=rows(c[1:-1],j)
    assert all(m==n and len(a)==2 for m,a,f in K) and c[-1]==close(K)
    result.update(K)
    assert dict(result)==ref(j,n)
    current={x:v for x,v in result.items() if x[0]==n}
    assert read(O/f'ergebnis_{tag}.txt')==[f'{name(a)}|{name(f)}|{v}' for (_,a,f),v in sorted(current.items())]
    print('Ordnung',n,'j',j,'Teile',sum(ds.values()),'Kandidaten',len(seen),'GEBAUT',built,'alt',len(result)-len(current),'Ziel',len(current),'Summe',sum(current.values()))
    for m in range(2+j,n+1):
        a=[v for (k,_,_),v in result.items() if k==m]
        print('Eichung' if m<n else 'Ziel',m,len(a),sum(a))
if sys.argv[1]=='probe':
    for sub,t in [('regulaer',300000),('leiter',0)]:pruefe(D/sub,1,7,t)
else:pruefe(D/'stand',int(sys.argv[1]),11,300000)

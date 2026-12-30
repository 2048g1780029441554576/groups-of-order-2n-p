"""Vergleich höherer Ziele pro Profil, j und Eltern-ID."""
from m3_klein import D, profile, low, compare, sys, fmt

def core(n,way):
    rows={}
    for line in (D/f'm3_{way}_{n}_0.txt').read_text().splitlines():
        s,*u=line.split()
        p=tuple(map(int,s))
        c=len(p)
        assert sum(p)==n and len(u)==c+4 and u[c-1]==u[c]
        assert line==(D/f'{way}_{s}.txt').read_text().strip() or line.split()[:-1]==(D/f'{way}_{s}.txt').read_text().split()[:-1]
        for j in range(2,c+1):
            assert (j,p) not in rows
            rows[j,p]=int(u[j-2])
    return rows

def details(n,way,p):
    s=''.join(map(str,p))
    data={}
    with (D/f'{way}_{s}.log').open() as f:
        for line in f:
            i,idx,order,*tail=map(int,line.split())
            assert idx not in data and order>0 and len(tail)==len(p)+1
            data[idx]=(order,*tail[:-2])
    assert len(data)==int((D/f'{way}_{s}.txt').read_text().split()[len(p)])
    return data

def check(n,do3=True):
    independent={}
    if do3:
        for line in (D/f'm3_drei_{n}_0.txt').read_text().splitlines():
            s,idx,o,x,y=line.split()
            p=tuple(map(int,s))
            assert sum(p)==n and len(p)==3 and p[1]>=2
            group=independent.setdefault(p,{})
            assert int(idx) not in group
            group[int(idx)]=(int(o),int(x),int(y))
    a=low(n)
    b=core(n,'norm')
    c=core(n,'frei')
    assert b==c,[(k,v,c.get(k)) for k,v in b.items() if c.get(k)!=v]
    for j,p in b:
        if j==2:
            x,y=details(n,'norm',p),details(n,'frei',p)
            assert x==y,p
            if do3 and len(p)==3 and p[1]>=2:
                z=independent.pop(p,{})
                assert x==z,(n,p,len(x),len(z),[(k,v,z.get(k)) for k,v in x.items() if z.get(k)!=v][:5])
            for k in range(2,len(p)+1):assert sum(z[k-1] for z in x.values())==b[k,p]
        if (j,p) in a:assert a[j,p]==b[j,p],(p,j,a[j,p],b[j,p])
    assert not independent
    a.update(b)
    expected={(j,p) for p in profile(n) for j in range(2,len(p)+1)}
    assert a.keys()==expected,(expected-a.keys(),a.keys()-expected)
    print(n,len(a),'Profil-Ziel-Paare',*[sum(v for (k,p),v in a.items() if k==j) for j in range(2,n+1)],flush=True)
    return a
if __name__=='__main__':
    assert __debug__
    compare({n:check(n) for n in map(int,sys.argv[1:])})

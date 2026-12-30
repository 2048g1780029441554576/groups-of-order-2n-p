"""Vergleich der vor Einsicht in M3 gesicherten Profil- und Elternbeiträge."""
from eigen import *
from collections import defaultdict
M=Path('daten/marke')
def rows(path):return [l.split() for l in path.read_text().splitlines()]
def direct(n):
    v=Counter()
    tables=rows(D/f'direkt.{n}.txt')
    assert tables[-1]==['Ende',str(n),str({3:5,4:14,5:51,6:267,7:2328}[n])]
    seen=set()
    for x,i,p,j,z in tables[:-1]:
        assert int(x)==n and (i,j) not in seen
        seen.add((i,j))
        v[n,int(j),p]+=int(z)
    return dict(v)
def key(q):return ','.join(q)
def pc(q):
    vals={}
    for j in range(2,len(q)+1):
        ids=set()
        for row in rows(D/f'hoch_j_{j}_{q}.log'):
            _,i,o,z,*_=row
            v=vals.setdefault(int(i),[int(o)])
            assert v[0]==int(o) and len(v)==j-1 and i not in ids
            ids.add(i)
            v.append(exact(int(z),int(o)))
        assert len(ids)==len(vals)
    return vals
def parentlist():
    counts=defaultdict(set)
    for n,i,d,*q in rows(Path('basis4096/basis2048/eltern/klein.txt')):
        t=int(d)
        if any(act(tuple(map(int,q)),u)<1<<t for u in range(1,1<<len(q))):
            counts[d+str(len(q))].add(int(i))
    return counts
def compare():
    data=eigen()
    for n in range(3,8):
        v=direct(n)
        assert v=={k:x for k,(x,m) in data.items() if k[0]==n and x},(n,len(v))
    print('Direkte Bahnen n=3 bis 7 OK')
    cand=parentlist()
    for n in range(4,11):
        methods={}; la=lb=lc=cnt=0
        alt=defaultdict(dict)
        for q,i,o,x,y in rows(M/f'm3_drei_{n}_0.txt'):
            assert int(i) not in alt[q]
            alt[q][int(i)]=list(map(int,[o,x,y]))
        summ={q:list(map(int,v[:len(q)-1])) for q,*v in rows(M/f'm3_norm_{n}_0.txt')}
        for q in small(n):
            if q[0]=='1':continue
            ours=pc(q);cnt+=len(ours)
            assert [data[n,j,key(q)][0] for j in range(2,len(q)+1)]==summ[q],q
            for way in ['norm','frei']:
                others={}
                for row in rows(M/f'{way}_{q}.log'):
                    r,i,o,*v=map(int,row)
                    assert i not in others
                    others[i]=[o]+v[:-2]
                assert others==ours,(n,q,way,len(others),len(ours))
            if q[1]=='1':continue
            if len(q)==3:
                assert alt.pop(q,{})==ours
                la+=len(ours)
            else:
                f=M/'an'/f'{q}.txt'
                seen=set()
                for row in rows(f) if f.exists() else []:
                    i,x,*vals=map(int,row)
                    assert i in cand[q[:2]] and i not in seen and len(vals)==len(q)-1
                    seen.add(i)
                    assert vals==ours.get(i,[0]*len(q))[1:],(q,i)
                assert set(ours)<=cand[q[:2]]
                lb+=len(seen);lc+=len(cand[q[:2]])
                if seen!=cand[q[:2]]:methods[q]=len(cand[q[:2]]-seen)
        assert not alt
        print(n,'PC',cnt,'Klasse 3',la,'ANUPQ',lb,'von',lc,'offen',methods,flush=True)
        assert lb==lc and not methods
    for o,first,last in [(1280,1083473,1116308),(1552,1,54)]:
        check=Counter(); n=(o&-o).bit_length()-1
        for lo in range(first,last+1,4000):
            hi=min(lo+3999,last)
            entries=list(csv.reader((M/f'gap_{o}_{lo}_{hi}.txt').open(),delimiter=';'))
            assert sum(int(x[-1]) for x in entries)==hi-lo+1
            for k,t,p,_,x in entries:
                assert int(k)==o
                if t.startswith('B') and t!='B2':check[n,int(t[1:]).bit_length()-1,p]+=int(x)
        assert check=={k:x for k,(x,m) in data.items() if k[0]==n and (o!=1280 or k[1]==2) and x}
        print(o,'Profilabgleich OK')
    for path,start in [(M/'m3.csv',2),(Path('ergebnisse/marke.csv'),9)]:
        other={}
        for n,t,p,x,status,way in list(csv.reader(path.open(),delimiter=';'))[1:]:
            # Die eigene Vergleichstabelle endet bei n=10, der Gesamtexport geht weiter.
            if t=='B1' or int(n)>10:continue
            k=int(n),int(t[1:]),p
            assert k not in other and status=='bestätigt'
            other[k]=int(x)
        assert other=={k:v for k,(v,w) in data.items() if k[0]>=start}
        print(path,len(other),'Zeilen bestätigt')
    return data
if __name__=='__main__':compare()

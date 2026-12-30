from an11 import *
from gesamt import marke
from pruefen import numbers
def tbl(path):
    return list(csv.reader(open(path),delimiter=';'))
def replace(n,teil,rows):
    file=Path('ergebnisse/rahmen.csv')
    data=tbl(file)
    keep=[r for r in data if r[:2]!=[str(n),teil]]
    dest=D/'ausgabe.tmp'
    with dest.open('w') as f:csv.writer(f,delimiter=';',lineterminator='\n').writerows(keep+rows)
    assert tbl(dest)==keep+[list(map(str,r)) for r in rows]
    dest.replace(file)
def parents(q):
    if len(q)==5:
        return {int(i):(int(x),int(y)) for i,x,y,o,w in (l.split() for l in (D/f'k_{q}.parents').read_text().splitlines())}
    vals={}
    for l in (D/f'hoch_n_{q}.log').read_text().splitlines():
        j,i,o,x,y,*_=l.split()
        assert int(x)%int(o)==int(y)%int(o)==0
        vals[int(i)]=int(x)//int(o),int(y)//int(o)
    return vals
def export(strict):
    r=reference()
    keys=elig()
    m=marke(11,['klein','e_eins','dual','eltern','tafel','zwei','omega','vier','ketten'])
    low={p:v for p,v in m.items() if len(p)<4}
    assert set(low)=={p for p in profile(11) if len(p)<4}
    csvm={tuple(map(int,p.split(','))):int(x) for n,t,p,x,s,w in tbl('ergebnisse/marke.csv')[1:] if n=='11' and t=='B1'}
    assert csvm=={p:v[1] for p,v in low.items()}
    ket={q:(int(x),int(y)) for n,q,x,y in (s.split() for s in (D/'ketten.log').read_text().splitlines()) if n=='11'}
    rows=[]; data=dict(low)
    for q in liste(11):
        p=tuple(map(int,q)); ms=[]
        v=result(q) if q!='8111' else ket[q]
        assert v[0]==r[q]
        if q!='8111':ms.append('Rahmen')
        if q in ket:
            assert v==ket[q],(q,v,ket[q])
            ms.append('Ketten')
        if p in m:
            assert m[p]==v
            if len(q)==4 and q[2]!='1':ms.append('M1 Klasse 4')
            if q[1]=='1':ms.append('M1 zyklische Frattinigruppe')
        if needed(q):
            z=a.read(q)
            if set(z)==ids(q,keys):
                ref=parents(q)
                assert set(ref)<=set(z) and all(ref.get(i,(0,0))==v0 for i,v0 in z.items()),q
                assert v==tuple(map(sum,zip(*z.values())))
                ms.append('ANUPQ')
        if strict:assert len(ms)>1,(q,ms)
        rows.append([11,'B1',','.join(q),v[1],'bestätigt' if len(ms)>1 else 'vorläufig',' + '.join(ms)])
        data[p]=v
    assert set(data)==set(profile(11))
    for c,_,v in list(csv.reader((src/'Bilanz.csv').open()))[1:]:
        items=[v0 for q,v0 in data.items() if len(q)==int(c)]
        x,y=map(sum,zip(*items))
        assert x==int(v)
        print(c,len(items),x,y)
    assert sum(v[0] for v in data.values())==1780029441554576
    print('Hoch',len(rows),sum(x[0] for q,x in data.items() if len(q)>=4),sum(v[3] for v in rows))
    print('Gesamt',len(data),*map(sum,zip(*data.values())))
    print('Zweitweg offen',[v[2] for v in rows if v[4]!='bestätigt'])
    if strict:replace(11,'B1',rows)
if __name__=='__main__':export('--fertig' in sys.argv)

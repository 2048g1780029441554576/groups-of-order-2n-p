"""Profilgetreue Eichung, unabhängige Vergleiche und atomarer Export M5."""
import sys,csv
from collections import Counter
from pathlib import Path
import kontrolle as k
from kerne import final as kern
sys.path.insert(0,'programme/marke')
from export import write_csv
from m3_klein import low,profile,fmt,compare
D=k.D
def code(p):
    return ''.join(map(str,p))
def check(n):
    data=low(n)
    def merge(d):
        for (s,j),v in d.items():
            p=tuple(map(int,s))
            assert (j,p) not in data and v>=0
            data[j,p]=v
    if n>=5:
        merge(k.drei(n));merge(k.eins(n))
        for suffix in ('txt','log'):
            assert (D/f'g{n}.{suffix}').read_bytes()==(D/f'e{n}.{suffix}').read_bytes()
        previous=low(n-1)
        for p in profile(n):
            if len(p)==3 and p[-1]==1 and p[1]>=2:
                data[3,p]=previous[2,p[:-1]]
    if n>=6:
        merge(k.vier(n));merge(k.hoch(n))
        k.hebung(n)
        if n<=10:
            k.gegen(n);k.falt(n)
    keys={(j,p) for p in profile(n) for j in range(2,len(p)+1)}
    assert data.keys()==keys,(keys-data.keys(),data.keys()-keys)
    if n<=10:
        assert {(code(p),j):v for (j,p),v in data.items()}==k.ref(n)
    top=k.ref(n-1)
    count=0
    for (j,p),v in data.items():
        if j==len(p) and j>=3 and p[-1]==1:
            assert v==top[code(p[:-1]),j-1],(n,p,v)
            count+=1
    print('Alle',n,len(data),'Faserprodukt',count,*[sum(v for (i,p),v in data.items() if i==j) for j in range(2,n+1)],flush=True)
    return data
def ausgabe(data):
    import pqtest
    pq=pqtest.completed()
    print('ANUPQ vollständig',len(pq))
    g=k.gegen(11)
    f=k.falt(11)
    dual={}
    for line in (D/'dual11.txt').read_text().splitlines():
        s,i,o,x,y=line.split()
        assert (s,i) not in dual
        dual[s,i]=(o,x,y)
    assert dual=={(s,i):(o,x,y) for s,i,o,x,y in map(str.split,(D/'d11.txt').read_text().splitlines()) if s in ('353','362')}
    for (s,j),v in list(g.items())+list(f.items()):assert data[j,tuple(map(int,s))]==v
    for r in range(8):
        other=kern(r)
        main={(code(p),j):v for (j,p),v in data.items() if j==11-r}
        assert Counter(other)==Counter(main),(other,main)
        print('Kerne',r,len(main),len(other),sum(other.values()))
    def status(j,p):
        c=len(p);s=code(p)
        if c==2:return ['bestätigt','Birkhoff und Rangdifferenz im Quotienten nach λ²']
        if p[1]==1:return ['bestätigt','Zyklische Frattinigruppe, Burnside und Rangklassifikation']
        if c==3 and p[-1]==1:
            if j==3:return ['bestätigt','Faserprodukt, Birkhoff und Rangdifferenz auf der Vorstufe']
            return ['bestätigt','Kubische Gleichungen mit normierter Marke und Quadrattafel mit freien Ziffern']
        m={3:'Affine Gleichungen auf Q/E',4:'Vier-Schicht-Kollektor mit normierter Marke'}.get(c,'PC-Rahmen mit normierter Marke')
        methods=[]
        if s in ('353','362'):methods.append('duale Fixpunktformel und Birkhoff')
        if (s,j) in g:methods.append('PC-Rahmen mit freien Ziffern')
        if (s,j) in f:methods.append('PC-Rahmen mit freien Ziffern und quadratischer Auswertung')
        if c==4 and p[-2:]==(1,1) and j==3:methods.append('Baer-Differenz')
        if s in pq:methods.append('ANUPQ')
        if j>=4:methods.append('zyklische Kernerweiterungen')
        if c==j and p[-1]==1:methods.append('Faserprodukt')
        return ['bestätigt' if methods else 'vorläufig',', '.join([m]+methods)]
    dest=Path('ergebnisse/marke.csv')
    old=list(csv.reader(dest.open(),delimiter=';'))
    cols=old[0]
    assert cols==['n','Teil','Profil','Anzahl','Status','Weg']
    rest=[r for r in old[1:] if r[0]!='11' or r[1]=='B1']
    assert len(rest)==430
    rows=[['11',f'B{j}',fmt(p),str(v),*status(j,p)] for (j,p),v in sorted(data.items(),key=lambda z:(z[0][0],len(z[0][1]),z[0][1]))]
    assert len({tuple(r[:3]) for r in rest+rows})==len(rows)+len(rest)
    for j in range(2,12):
        subset=[r for r in rows if r[1]==f'B{j}']
        print('Ziel',j,len(subset),sum(r[4]=='bestätigt' for r in subset),sum(int(r[3]) for r in subset),sum(int(r[3]) for r in subset if r[4]=='vorläufig'))
        bad=[r[2].replace(',','') for r in subset if r[4]=='vorläufig']
        if bad:print('Offen',j,*bad)
    for c in range(2,12):
        print('Klasse',c,*[sum(v for (i,p),v in data.items() if len(p)==c and i==j) for j in range(2,c+1)])
    print('Insgesamt',len(rows),sum(r[4]=='bestätigt' for r in rows),sum(data.values()))
    write_csv(D/'m5.csv',cols,rows)
    if '--export' in sys.argv:
        write_csv(dest,cols,rest+rows)
        t=list(csv.reader(dest.open(),delimiter=';'))
        assert t==[cols]+rest+rows
        print('Export',len(t)-1)
if __name__=='__main__':
    assert __debug__
    small={n:check(n) for n in range(2,11)}
    compare(small)
    if '--eich' not in sys.argv:
        a=check(11)
        if '--haupt' not in sys.argv:ausgabe(a)

"""Profil- und Elternvergleich. Aus der Projektwurzel über rechne aufrufen."""
from collections import Counter
import csv,gzip,json,re,runpy,sys,math
from lauf import B,D,fmt,profile,records
KLASSEN=runpy.run_path(str(B/'hohe_klassen/zerlegung.py'))['KLASSEN']
B2={4:28,5:144,6:1120,7:16996,8:1027380,9:398032384}

def read(name,n):
    return records((D/f'{name}.{n}').read_text().splitlines())

def check_traeger(d,e,marked):
    # Vergleich bis zur Multimenge der Träger-Beiträge, unabhängig von deren IDs.
    def block(n,b):
        return (1<<(b*(n-b)))*math.prod(2**(n-b)-2**j for j in range(n-b))
    def dist(name):
        cnt=Counter()
        for line in open(D/f'{name}_{d}_{e}_{marked}_s1.txt'):
            r,i,b,t,q,o,calls,v=map(int,line.split())
            if name=='zwei':
                o,rem=divmod(o,block(d,b)*block(e,r))
                assert rem==0
            cnt[r,b,t,q,o,v]+=1
        return cnt
    a,b=dist('zwei'),dist('omega')
    assert a==b,(d,e,a-b,b-a)
    return sum(a.values())

def merge(n):
    rows={}
    known={p for p in profile(n) if len(p)<=4 or p[1]==1}
    def add(name,condition):
        data=read(name,n)
        req={p for p in known if condition(p)}
        assert set(data)==req,(n,name,req-data.keys(),data.keys()-req)
        for p,val in data.items():
            assert rows.setdefault(p,val)==val,(p,name,rows[p],val)
    add('klein',lambda p:len(p)<=2 or p[1]==1)
    add('e_eins',lambda p:len(p)==3 and p[2]==1)
    add('dual',lambda p:len(p)==3 and p[2]==1 and p[0]<=9)
    for name in ['eltern','tafel']:
        add(name,lambda p:len(p)==3 and p[2]>=2 and sum(p[:2])<=9)
    if n>=6:
        def parents(key):
            return sorted((D/f'{key}_{n}_s1.txt').read_text().splitlines())
        assert parents('eltern')==parents('tafel')
    for name in ['zwei','omega']:
        add(name,lambda p:len(p)==3 and p[2]==2)
    for d,e,h in read('zwei',n):
        assert check_traeger(d,e,0)==check_traeger(d,e,1)
    add('vier',lambda p:len(p)==4 and p[1]>=2 and (n<=10 or p[2]>=2))
    add('ketten',lambda p:len(p)==4 and p[1]>=2 and p[2]==1)
    assert rows.keys()==known
    for p,val in rows.items():
        if len(p)>=4 and p[1]==1:
            assert read('e_eins',p[0]+2)[p[:3]]==val
    return rows

def gap(n,rows):
    for prime in [3,5,7]:
        path=D.parent/'eichung'/f'soll_{prime<<n}.csv'
        if not path.exists():
            assert prime!=3
            continue
        vals={}
        for size,t,s,_,x in csv.reader(path.open(),delimiter=';'):
            if t not in ('A','B2'):continue
            p=tuple(map(int,s.split(',')))
            assert sum(p)==n and int(size)==prime<<n and (t,p) not in vals
            vals[t,p]=int(x)
        if (n,prime)==(8,3) and (D/'eich768.csv').exists():
            own={(t,tuple(map(int,s.split(',')))):int(x)
                 for size,t,s,_,x in csv.reader((D/'eich768.csv').open(),delimiter=';')}
            if vals:
                assert own==vals
                print('768 zentrale Tabelle = GAP-Einzelblöcke')
            else:
                print('768 aus den vollständigen GAP-Einzelblöcken')
                vals=own
        if not vals and prime!=3:continue
        for t,tot in [('A',sum(KLASSEN[n])),('B2',B2[n])]:
            assert sum(v for (k,p),v in vals.items() if k==t)==tot,(path,t,'unvollständig')
        expected={p for t,p in vals if t=='B2' and (len(p)<=4 or p[1]==1)}
        assert expected=={p for p,v in rows.items() if v[1]}
        for p,pair in rows.items():
            assert pair==(vals.get(('A',p),0),vals.get(('B2',p),0)),(path,p,pair)
        print(f'GAP {prime<<n} A und B2 je {len(rows)} Profile OK')

def base_checks(n,rows):
    plain={p:a for p,(a,b) in rows.items()}
    for c in range(1,min(4,n)+1):
        if n<=10:
            assert sum(v for p,v in plain.items() if len(p)==c)==KLASSEN[n][c-1],(n,c)
    if n<=11:
        k3={(int(d),int(e),int(h)):int(v) for size,d,e,h,v in
            list(csv.reader(open(B/'Klasse3.csv')))[1:] if int(size)==1<<n}
        assert k3=={p:v for p,v in plain.items() if len(p)==3}
    if n==9:
        # ID intervals from SmallGroupsInformation(512).
        for d,(l,h) in enumerate([(2045,2045),(60904,67612),(420515,6249623),
                               (7532393,10481221),(10493062,10494173),(10494201,10494212)],3):
            assert plain[d,9-d]==h-l+1
    if 8<=n<=11:
        ref={}
        fn=B/f'klasse4/ergebnis{n}.txt'
        with (gzip.open(str(fn)+'.gz','rt') if n==11 else open(fn)) as f:
            for line in f:
                m,d,e,h,i,v=map(int,line.split())
                assert m==n
                if n<=10 or h>=2:ref[d,e,h,i]=v
        ours={}
        for p in rows:
            if len(p)==4 and p[1]>=2 and p[3]==1 and (n<=10 or p[2]>=2):
                for line in open(D/('k4_0_'+''.join(map(str,p))+'.eltern')):
                    i,v,o=map(int,line.split())
                    ours[(*p[:3],i)]=v
        assert ours==ref,(len(ours),len(ref),list(ours.keys()^ref.keys())[:3])
        print('Klasse 4, k=1, Elternwerte',len(ours),'OK')
        for p,v,_ in json.load(open(B/'hohe_klassen/rang2profile.json')):
            if sum(p)==n and len(p)==4:assert plain[tuple(p)]==v
        if n==9:
            text=open('basis4096/daten/drei/k4_klein.log').read().strip()
            assert plain[3,2,2,2]==int(re.fullmatch(r'Profil 3 \[ 2, 2, 2 \] (\d+)',text)[1])
        if n==10:
            vals=Counter()
            for line in open(B/'klasse4mehr/ergebnis.txt'):
                m,i,d,e,h,*_,v,x=map(int,line.split())
                if m==8:vals[d,e,h,2]+=v
            assert vals==Counter({p:v for p,v in plain.items() if len(p)==4 and p[0]>=3 and p[3]>=2})
    if n==11:
        for c,d,e,h,k,l,v in list(csv.reader(open(B/'Profile45.csv')))[1:]:
            if c=='4':assert plain[tuple(map(int,(d,e,h,k)))]==int(v)
    if n==12:
        for key in ['neon','drei','drei_eins','drei_k4','ketten']:
            for row in csv.DictReader(open(f'basis4096/ergebnisse/{key}.csv'),delimiter=';'):
                p=tuple(map(int,row['Profil'].split(',')))
                if p in plain:assert plain[p]==int(row['Anzahl'])

def sums(rows,c):
    return tuple(sum(v[i] for p,v in rows.items() if len(p)==c) for i in [0,1])

def check(n):
    rows=merge(n)
    base_checks(n,rows)
    if 4<=n<=8:gap(n,rows)
    print(n,'Klassen 1–4',*[sums(rows,c) for c in range(1,5)])
    return rows

if __name__=='__main__':
    assert __debug__
    for n in sys.argv[1:]:
        check(int(n))

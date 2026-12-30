"""L7. Nachzählen aus den Eltern- und Blockprotokollen, ohne Aufruf der Produzenten."""
from collections import Counter, defaultdict
from pathlib import Path
import runpy,sys,csv
assert __debug__
probe='probe' in sys.argv
def read(p):
    with open(p) as f:
        for l in f:
            if l.strip(): yield l.split()
def insert(a,k,v):
    assert k not in a,k
    a[k]=v
def grouped(lines):
    out={}
    for r in lines:
        assert int(r[-1])>=0
        insert(out,tuple(r[:-1]),int(r[-1]))
    return out
M=Path('daten/marke')
R=Path('daten/rahmen')
D=R/'op'
profile=runpy.run_path('basis4096/profile.py')['profile']
for n in ([9] if probe else [9,10]):
    dat=defaultdict(dict)
    for s,i,o,x,y in read(M/f'm3_drei_{n}_0.txt'):
        insert(dat[s],int(i),(int(o),int(x),int(y)))
    a=b=0
    for p in profile(n):
        if len(p)<3 or p[1]==1:continue
        s=''.join(map(str,p))
        def det(k):
            d={}
            for row in read(M/f'{k}_{s}.log'):
                i,idx,*tail=map(int,row)
                insert(d,idx,tuple(tail[:-2]))
            return d
        one=det('norm')
        assert one==det('frei')
        if len(p)==3:
            assert one==dat.pop(s,{}),s
            a+=len(one)
            if p[-1]==1:print(n,s,len(one),sum(t[-1] for t in one.values()))
        else:
            two={}
            for i,_,*v in read(M/'an'/f'{s}.txt'):
                insert(two,int(i),tuple(map(int,v)))
            assert one.keys()<=two.keys()
            for i,v in two.items():assert v==one.get(i,(0,)*len(p))[1:]
            b+=len(two)
    assert not dat
    print(n,'Klasse 3 und ANUPQ',a,b)
    assert (a,b)=={9:(1653,249),10:(100933,2015)}[n]
def stats(name,n):
    r=[a for a in read(name) if len(a)>=8 and a[0]==str(n)]
    print(name,[sum(int(a[j]) for a in r) for j in (4,5,6)])
    if n==11:
        top=max(int(a[8]) for a in r)
        print('Maximum',top,{a[3] for a in r if int(a[8])==top})
def readkeys(n):
    return grouped(row for row in read(D/n) if len(row)==6)
def val(k):
    return k[3].count(',')+1
small={k:v for k,v in readkeys('klein2').items() if k[2]=='1' and val(k)==2 and int(k[0])<=9}
print('Klasse 2',len(small),sum(small.values()))
for n in ([9] if probe else [9,10]):
    print('positive Zeilen',n,len(readkeys('r'+str(n))))
    stats(D/f'r{n}.log',n)
if probe:sys.exit(0)
old=readkeys('w10.ende')
other=grouped(r for f in ('h30','h31','h5','h7','h17') for r in read(D/f) if r[0]=='10')
assert old==other
assert {k:v for k,v in readkeys('w10').items() if old[k]!=v}=={('10','3','2','3,2,3,1','1,0,1,1'):44}
assert readkeys('regression.normal')==readkeys('regression.wechsel')=={('10','3','2','3,2,3,1','1,0,1,1'):40}
print('Basiswechsel',len(old),sum(val(k)>=4 for k in old),old['10','3','2','3,2,3,1','1,0,1,1'])
parents=Counter(tuple(r[:2]) for r in read(D/'qs'))
E=Counter(tuple(r[1:]) for i in [1,2,3] for r in read(D/f'paar.{i}') if r[0]=='E')
print('Eltern',len(parents),len(E))
assert E==parents and max(E.values())==1
stats(R/'l3/rang11.log',11)
it=read(R/'l3/journal.11.3.2.3.10')
head=next(it)
intervals=defaultdict(list)
count=Counter()
for row in it:
    assert row[-1]=='OK'
    x,b,l,h,_,_,k,den,_,_,m,t=map(int,row[:12])
    intervals[x,b].append((l,h,k,den))
    count.update(teile=1,buendel=m,einzeln=t)
assert count['teile']==int(head[-1])
for key,L in intervals.items():
    i=0
    for l,h,k,den in sorted(L):
        assert l==i and l<h<=k and (k,den)==L[0][2:],key
        i=h
    assert i==k
print('Intervalle',len(intervals),count)
c=Counter();obj=[Counter(),Counter()]
for row in read(M/'l2/neu10.txt'):
    if row[0]!='R':continue
    i,j,p,d,e,f,g,x,y,den,_,_,z,t=map(int,row[1:15])
    assert (p,d+e)==(3,10) and x%den==y%den==0
    for a,v in zip(obj,[x,y]):
        if v:a[d,e,f,g]+=v//den
    c.update(kopplungen=z,bahnen=t)
print('d+e=10',c,[(len(a),sum(a.values())) for a in obj])
A=grouped(read(M/'l4/masses'))
B=grouped(row[1:] for row in read(M/'l4/null11') if row[0]=='I')
assert B.items()<=A.items()
print('Massen',len(A),len(B),'Differenz',A.items()-B.items())
K=M/'m5'
main={(int(j[1:]),s):int(v) for n,j,s,v,*_ in list(csv.reader(open(K/'m5.csv'),delimiter=';'))[1:] if int(j[1:])>=4}
target=Counter();total=0
for r,n in enumerate([1,1,2,5,14,51,267,2328]):
    ok=Counter()
    for path in K.glob(f'kern{r}_*_*.txt'):
        for row in read(path):
            assert int(row[1])==r
            if row[0]=='OK':ok[int(row[2])]+=1
            else:
                op,_,_,j,s,v=row
                assert op=='B'
                if int(j)+r==11:target[int(j),s]+=int(v)
    assert ok==Counter(range(1,n+1)),(r,len(ok))
    total+=len(ok)
assert target==Counter(main)
print('Kerne',total,'Zielpaare',len(main),'positiv',sum(v>0 for v in main.values()))
for row in read(K/'plan11'):
    s=row[0]
    f=K/f'falt_{s}.txt'
    if len(s)==4 and f.exists():
        p,x,y,z,*_=next(read(f))
        assert s==p
        print('Faltung',s,'j=2,3',x,y,'j=4 Platzhalter',z,'Wert',main[4,','.join(s)])
free=set();fold=set()
for row in read(K/'plan11'):
    s=row[0]
    if len(s)!=4:continue
    for name,S,J in [('frei',free,(2,3,4)),('falt',fold,(2,3))]:
        f=K/f'{name}_{s}.txt'
        if not f.exists():continue
        S.add(s)
        a=next(read(f))
        raw=list(read(f.with_suffix('.log')))
        assert len(raw)==int(a[4])==int(a[5])
        for j in J:
            want={i:(v,o) for i,v,o in read(K/f'v{j}_{s}.eltern')}
            assert {r[1]:(r[j+1],r[2]) for r in raw}==want and len(raw)==len(want)
            assert int(a[j-1])==sum(int(v) for v,o in want.values())
assert len(free)==17 and len(fold)==7 and free.isdisjoint(fold)
print('frei',len(free),'falt',len(fold))

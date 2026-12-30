"""L7. Tabellen und Summen aus Profilen, eigene Auswahl der Katalogordnungen."""
from collections import Counter,defaultdict
import csv, json, math, sys, runpy, re
from pathlib import Path
assert __debug__
probe='probe' in sys.argv
cap=8 if probe else 11
def rows(name):
    with open(name) as f:yield from csv.DictReader(f,delimiter=';')
def put(store,key,v):
    assert key not in store and v>=0,key
    store[key]=v
def pr(s):return tuple(map(int,s.split(',')))
def prime(p):return p>2 and all(p%q for q in range(2,math.isqrt(p)+1))
def nu(x):return (x&-x).bit_length()-1
def table(f,en=False):
    for line in Path('beweis/'+('en/' if en else '')+f+'.tex').read_text().splitlines():
        if '&' in line and line.endswith(r'\\') and 'midrule' not in line:
            yield [x.strip().strip('$@') for x in line[:-2].split('&')]
def expect(f,vals):
    for en in (0,1):
        a=list(table(f,en))[1:]
        actual=[list(map(str,v)) for v in vals]
        assert a==actual,(f,en,len(a),len(actual),[(x,y) for x,y in zip(a,actual) if x!=y][:3])
# Die B1-B10 aus der Eingabe erzeugen die Sollmenge, keine Filterung nach Positivität.
profile=runpy.run_path('basis4096/profile.py')['profile']
a={(0,0,()):1}
for name in ['marke/profile','rahmen/kontrolle']:
    for r in rows('daten/'+name+'.csv'):
        n=int(r['n'])
        if n>min(cap,10):continue
        for j,c in enumerate(('A','B1')):
            k=n,j,pr(r['Profil'])
            assert a.setdefault(k,int(r[c]))==int(r[c])
for r in rows('daten/marke/m3.csv'):
    n=int(r['n'])
    if n<=cap:put(a,(n,int(r['Teil'][1:]),pr(r['Profil'])),int(r['Anzahl']))
assert {(int(r['n']),int(r['j']),pr(r['Profil'])):int(r['Anzahl']) for r in rows('daten/rahmen/epi/eigen.csv') if int(r['n'])<=cap}=={k:v for k,v in a.items() if k[1]>=2}
if cap==11:
    for r in rows('daten/rahmen/l5/a11.csv'):
        put(a,(int(r['n']),int(r['j']),pr(r['Profil'])),int(r['Anzahl']))
    for r in rows('daten/marke/m5/m5.csv'):
        assert a[11,int(r['Teil'][1:]),pr(r['Profil'])]==int(r['Anzahl'])
    exp={}
    for name in ('marke','rahmen'):
        for r in rows('ergebnisse/'+name+'.csv'):
            if r['Teil'].startswith('B') and r['Profil']!='SUMME':
                put(exp,(int(r['n']),int(r['Teil'][1:]),pr(r['Profil'])),int(r['Anzahl']))
    assert exp=={k:v for k,v in a.items() if k[:2]>=(9,2) and k[1]>0}
A=Counter()
for (n,j,h),v in a.items():A[n,j]+=v
for n in range(1,cap+1):
    P=set(profile(n))
    assert {k for k in a if k[0]==n}=={(n,j,h) for h in P for j in range(len(h)+1)}
    one=[h for h in P if len(h)>=3 and h[-1]==1]
    for h in one:assert a[n,len(h),h]==a[n-1,len(h)-1,h[:-1]]
    print(n,'Profile/Kl.>=4/Ziele/letzte 1',len(P),sum(len(h)>=4 for h in P),sum(len(h)-1 for h in P),len(one))
H={};H2={};totals={}
for name in ('wirkung','wirkung11','marke11_p','marke11_h0','rahmen11'):
    if probe and name!='wirkung':continue
    for r in rows('ergebnisse/'+name+'.csv'):
        n=int(r['n'])
        if n>cap:continue
        t,p=r['Teil'].split(' p=');j=int(t[1:]);p=int(p);v=int(r['Anzahl'])
        if r['Profil']=='SUMME':
            if name.startswith('wirkung'):put(totals,(n,p,j),v)
            continue
        x,y=map(pr,r['Profil'].split('|'))
        assert sum(x)==n-j and x[0]>y[0] and v>0 and all(0<=b<=c for c,b in zip(x,y,strict=True))
        put(H if name.startswith('wirkung') else H2,(n,p,j,x,y),v)
if not probe:assert H2=={k:v for k,v in H.items() if k[0]==11}
B=Counter();classes=Counter()
for (n,p,j,x,y),v in H.items():
    B[n,p,j]+=v;classes[n,p,j,len(x)]+=v
assert all(B[k]==v for k,v in totals.items())
P={}
for i in range(1,cap+1):
    z=(1<<i)-1
    for p in range(3,z+1,2):
        if z%p==0:
            assert prime(p)
            P.setdefault(p,i)
            while z%p==0:z//=p
    assert z==1
def start(p,j):
    # Explizite Bahn von 1 unter 2 und allen 2^j-ten Einheitswurzeln.
    if (p-1)%(1<<j):return 100
    D={i for i in range(1,p) if pow(i,1<<j,p)==1}
    while not {2*x%p for x in D}<=D:D|={2*x%p for x in D}
    return j+len(D)
assert set(B)=={(n,p,j) for n in range(cap+1) for p in P for j in range(n+1) if n>=start(p,j)}
print("p=3 alt",Counter(j for n,p,j,*_ in H if n<11 and p==3))
print('H alt',len([k for k in H if k[0]<11]),len([k for k in B if k[0]<11]),'p>=5',sum(n<11 and p>=5 for n,p,*_ in H),'neu',Counter((p==3,j if p==3 else '-') for n,p,j,*_ in H if n==11))
def g(n,p):
    return sum(A[n,j]+B[n,p,j] for j in range(min(n,nu(p-1))+1))
D=json.loads(Path('daten/extern/grps_quendi.json').read_text())['data']
known=Counter();unknown=[]
for n in range(cap+1):
    for p in range(3,(50000>>n)+1,2):
        if not prime(p):continue
        o=p<<n;v=D[o-1][:2]
        if min(v)<0:unknown.append([o,'2^{'+str(n)+r'}\cdot'+str(p),g(n,p)]);continue
        assert g(n,p)==sum(v),(n,p,g(n,p),v)
        known[n]+=1
print('Horn',sorted(known.items()),sum(known.values()),'ohne Wert',len(unknown))
if probe:quit()
assert sum(known.values())==11163 and known[9]==24 and len(unknown)==22
assert {nu(p-1) for p in range(3,98,2) if prime(p)}==set(range(1,6))
assert [g(9,p) for p in (3,5,7,17)]==[408641062,409978059,408526993,410014148]
assert [sum(A[10,j] for j in range(v+1)) for v in (1,2,3,10)]==[3183684625725,3184112931456,3184114412113,3184114449625]
assert [g(n,3) for n in (10,11)]==[3183693114638,214600161159712839]
assert [A[11,0]+A[11,1],B[11,3,0]+B[11,3,1]]==[214600156418109769,4741603070]
cls=[sum(v for (n,j,h),v in a.items() if (n,j,len(h))==(11,1,c)) for c in range(1,12)]
assert cls==[1,212449098792887664,370991684812647,36402434778,93652428,2713419,50530,3604,110,11,1]
assert (sum(cls[:3]),sum(cls[3:]))==(212820090477700312,36498854881)
print('a1',cls,sum(cls),'6144',g(11,3))
expect('prim_tab',[[p,P[p],*[start(p,j) if start(p,j)<=11 else '--' for j in range(4)]] for p in sorted(P)])
expect('ziele_tab',[[j,len(vals),vals.count(0),sum(vals)] for j in range(2,12) for vals in [[v for (n,i,h),v in a.items() if n==11 and i==j]]])
expect('schluss_taba',[[j,*[A[n,j] for n in range(9,12)]] for j in range(12)])
expect('schluss_tabb',[[n,p,*[B[n,p,j] if j<=nu(p-1) else '--' for j in range(4)],sum(B[n,p,j] for j in range(4))] for n in range(9,12) for p in sorted(P) if B[n,p,0]])
expect('schluss_tabc',unknown)
expect('klassen_tab',[[p,j,*[classes[n,p,j,c] or '--' for c in range(1,10)]] for n,p,j in sorted(B) if n==11])
for en in (0,1):
    r=list(table('titel_tab',en))[1:]
    assert [[int(x) for x in z[1:]] for z in r]==[list(z) for z in zip(*[[A[n,0],A[n,1],B[n,3,0],B[n,3,1],g(n,3)] for n in (10,11)])]
    lines=Path('beweis/'+('en/' if en else '')+'c3.tex').read_text().splitlines()
    for line in lines:
        if line.strip().startswith('3 & 0 & 5 & @310860@'):break
    for t in lines[lines.index(line):lines.index(line)+14]:
        p,j,*r=map(int,t.replace('@','').strip(' \\').split('&'))
        assert r==[classes[10,p,j,c] for c in range(1,9)]+[B[10,p,j]]
print('DE und EN, alle 7 Tabellen und Klassen 10 gleich')
bilanz={int(c):int(v) for c,_,v in list(csv.reader(open('basis4096/basis2048/Bilanz.csv')))[1:]}
assert {c:sum(v for (n,j,h),v in a.items() if (n,j,len(h))==(11,0,c)) for c in range(1,12)}==bilanz
print('a0 Klassen 1 bis 11 gleich Bilanz',sum(bilanz.values()))
assert sum(1 for n,j,h in a if 2<=n<=10 and j>=2)==561
assert [sum(v for (n,j,h),v in a.items() if n==k and j==1 and len(h)>=4) for k in (9,10)]==[585733,63260226]
assert [sum(v for (n,j,h),v in a.items() if n==k and j==2 and len(h)==2 and h[0]==d) for k in (9,) for d in range(3,8)]==[1,3491,95127,2497,20]
for n in range(4,11):
    for p in profile(n):
        if len(p)<4:continue
        s=''.join(map(str,p))
        prefix={4:'v_',5:'k_'}.get(len(p),'hoch_n_')
        tag,x,y,*_=Path(f'daten/rahmen/m4/{prefix}{s}.txt').read_text().split()
        assert (tag,int(x),int(y))==(s,a[n,0,p],a[n,1,p])
print('Eichung M4 alle Profile')

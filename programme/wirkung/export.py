"""Gesamtabgleich mit ALLEN H-Zeilen aller Solldateien und Export nach ergebnisse/wirkung.csv"""
import glob,os,re
B='./';W=B+'daten/wirkung/'
ist={}
for f in sorted(glob.glob(W+'a0_p*_n10.txt'))+sorted(glob.glob(W+'n11_p*.txt')):
    p,j=map(int,re.search(r'_p(\d+)_j(\d+)',f).groups())
    for z in open(f):
        if z[0]=='#':continue
        o,t,a,b,n=z.strip().split(';');o=int(o);k=(p,j,(o//p).bit_length()-1,a,b)
        assert t==f'H{2**j}' and o%p==0 and ist.get(k,int(n))==int(n);ist[k]=int(n)
soll={}
for f in glob.glob(B+'daten/eichung/soll_*.csv')+glob.glob(W+'soll/soll_*.csv'):
    for z in open(f):
        o,t,a,b,n=z.strip().split(';')
        if t[0]!='H':continue
        o=int(o);p=o
        while p%2==0:p//=2
        k=(p,int(t[1:]).bit_length()-1,(o//p).bit_length()-1,a,b);soll[k]=soll.get(k,0)+int(n)
fe=[k for k in soll if ist.get(k)!=soll[k]];ords={(k[0],k[2]) for k in soll}
fe+=[k for k in ist if (k[0],k[2]) in ords and k not in soll]
print(f'Sollzeilen {len(soll)} aus {len(ords)} Ordnungen, Fehltreffer {len(fe)}',fe[:5]);assert not fe
k2={}
for z in open(W+'k2_h0.txt'):
    o,t,a,b,n=z.strip().split(';');k2[(3,0,(int(o)//3).bit_length()-1,a,b)]=int(n)
assert all(ist[k]==v for k,v in k2.items() if k[2]<=10)
i2={} # zweiter Weg H1: index2_zaehl
for f in glob.glob(W+'index2_[0-9]*.txt'):
    for z in open(f):
        i,o,a,b,m,g=z.strip().split(';');o=int(o);p=o
        while p%2==0:p//=2
        if int(m):k=(p,1,(o//p).bit_length()-1,a,b);i2[k]=i2.get(k,0)+int(m)
oi={(k[0],k[2]) for k in i2}
assert all(ist.get(k)==v for k,v in i2.items()) and all(k in i2 for k in ist if k[1]==1 and (k[0],k[2]) in oi)
op={} # unabhängiger Weg: Fixpunktformel mit Operatoren (programme/rahmen/op und m7)
for f in ('klein2','klein9','gross2','h30','h31','h5','h7','h17'):
    for z in open(B+'daten/rahmen/op/'+f):
        n,p,m,a,b,v=z.split();op[(int(p),int(m).bit_length()-1,int(n),a,b)]=int(v)
for z in list(open(B+'daten/rahmen/m7/rand10.csv'))[1:]:
    n,p,j,a,b,v=z.strip().split(';');op[(int(p),int(j),int(n),a,b)]=int(v)
assert {k:v for k,v in ist.items() if k[2]<=10}==op # alle Zeilen bis n=10, in beiden Richtungen
sm={}
with open(B+'ergebnisse/wirkung.csv','w') as g:
    g.write('n;Teil;Profil;Anzahl;Status;Weg\n')
    for k in sorted(ist):
        p,j,n,a,b=k;st,w='vorläufig','schichtweise Erweiterung mit Operatoren (wirkung.cpp, geeicht)'
        if k in soll:st,w='bestätigt','wie oben, gleich SmallGroups'
        elif k in i2:st,w='bestätigt','wie oben, gleich Erweiterung vom Index 2 (index2_zaehl.cpp)'
        elif k in k2:st,w='bestätigt','wie oben, gleich Burnside Klasse 2 (klasse2_h0.py)'
        elif k in op:st,w='bestätigt','wie oben, gleich Fixpunktformel mit Operatoren (programme/rahmen/op)'
        g.write(f'{n};H{j} p={p};{a}|{b};{ist[k]};{st};{w}\n');x=sm.setdefault((p,j,n),[0,0]);x[0]+=ist[k];x[1]+=ist[k]*(st=='bestätigt')
    for (p,j,n),(x,y) in sorted(sm.items()):g.write(f'{n};H{j} p={p};SUMME;{x};{"bestätigt" if x==y else "vorläufig"};davon bestätigt {y}\n')
for p in sorted({k[0] for k in sm}):
    for n in range(2,12):
        r=[(j,sm[p,j,n][0]) for j in range(5) if (p,j,n) in sm]
        if r:print(p,n,p<<n,' '.join(f'H{j}={x}' for j,x in r))

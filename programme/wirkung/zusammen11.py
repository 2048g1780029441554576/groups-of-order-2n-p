"""zusammen11.py P J N : fügt daten/wirkung/n<N>/zus_p<P>_j<J>.txt (Klasse 1 und >=3) und klasse2_p<P>_j<J>.txt zusammen, prüft alle kleineren Ordnungen gegen
ergebnisse/wirkung.csv (n<=10) und schreibt daten/wirkung/n<N>/ergebnis_p<P>_j<J>.txt."""
import sys
P,J,N=map(int,sys.argv[1:4]);W=f'../../daten/wirkung/n{N}/'
g=lambda f:[(int(x[0]),x[2],x[3],int(x[4])) for x in (l.strip().split(';') for l in open(f) if l.strip() and l[0]!='#')]
A={};alt={}
for o,a,b,n in g(W+f'zus_p{P}_j{J}.txt'):
    m=(o//P).bit_length()-1
    if m==N:
        assert a.count(',')!=1;A[a,b]=n
    else:alt[m,a,b]=n
for o,a,b,n in g(W+f'klasse2_p{P}_j{J}.txt'):
    assert o==P<<N and a.count(',')==1 and (a,b) not in A;A[a,b]=n
S={}
for l in open('../../ergebnisse/wirkung.csv'):
    x=l.split(';')
    if x[1]==f'H{J} p={P}' and x[2]!='SUMME' and int(x[0])<N:a,b=x[2].split('|');S[int(x[0]),a,b]=int(x[3])
f=[(k,alt.get(k),S.get(k)) for k in set(alt)|set(S) if alt.get(k)!=S.get(k)]
print('kleinere Ordnungen:',len(S),'Zeilen, Abweichungen',len(f),f[:5]);assert not f
kl={}
with open(W+f'ergebnis_p{P}_j{J}.txt','w') as h:
    for (a,b),n in sorted(A.items(),key=lambda x:[[int(z) for z in y.split(',')] for y in x[0]]):print(a,b,n,sep='|',file=h);kl[a.count(',')+1]=kl.get(a.count(',')+1,0)+n
print(f'p={P} j={J} n={N}:',len(A),'Zeilen, Summe',sum(A.values()),'nach Klasse',dict(sorted(kl.items())))

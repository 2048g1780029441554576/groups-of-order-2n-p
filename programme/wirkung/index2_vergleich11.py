"""index2_vergleich11.py N : Summen des zweiten Wegs (daten/wirkung/n<N>/i2_*.txt) gegen ergebnis_p3_j1.txt, Zahl der L gegen H0(N-1,3) aus ergebnisse/wirkung.csv, je Profil und feste Punkte."""
import sys,glob,re,collections,os
N=int(sys.argv[1]);un=set();W=f'../../daten/wirkung/n{N}/';L=collections.Counter();S=collections.Counter();T=collections.defaultdict(set)
for f in glob.glob(W+'i2_d*.txt'):
    d,k,t=map(int,re.search(r'i2_d(\d+)_(\d+)_(\d+)\.txt',f).groups());
    if any(not os.path.exists(W+f'i2_d{d}_{q}_{t}.txt') for q in range(t)):un.add(d);continue
    T[d,t].add(k);z=open(f).read().split('\n');assert z[-2].startswith('# ENDE');n=0
    for x in z[:-2]:a,b,l,s=x.split(';');L[a,b]+=int(l);S[a,b]+=int(s);n+=int(l)
    assert n==int(z[-2].split()[2])
ds={d for d,_ in T};assert len(ds)==len(T);print('vollständige d =',sorted(ds),'unvollständig und nicht ausgewertet: d =',sorted(un))
E={tuple(l.split('|')[:2]):int(l.split('|')[2]) for l in open(W+'ergebnis_p3_j1.txt')}
H={}
for l in open('../../ergebnisse/wirkung.csv'):
    x=l.split(';')
    if x[0]==str(N-1) and x[1]=='H0 p=3' and x[2]!='SUMME':H[tuple(x[2].split('|'))]=int(x[3])
drin=lambda k:',' in k[0] and int(k[0].split(',')[0]) in ds
for name,A,B in (('Zahl der L gegen H0',L,H),('Zahl der G gegen Weg 1',S,E)):
    A={k:v for k,v in A.items() if v};C={k:v for k,v in B.items() if drin(k)};f=[(k,A.get(k),C.get(k)) for k in sorted(set(A)|set(C)) if A.get(k)!=C.get(k)]
    print(name+':',len(C),'Zeilen, Summe',sum(A.values()),'Abweichungen',len(f),f[:8]);r={k:v for k,v in B.items() if not drin(k)};print('   nicht enthalten:',len(r),'Zeilen, Summe',sum(r.values()))

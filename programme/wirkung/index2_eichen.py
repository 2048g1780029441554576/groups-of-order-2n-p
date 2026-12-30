"""Vergleicht index2_zaehl-Ausgaben nach Profil und festen Punkten mit den Solldateien (Typ H2) und mit ergebnisse/wirkung.csv."""
import sys,os
B='./'
for f in sys.argv[1:]:
    S={};nl=0
    for z in open(f):
        i,o,a,b,n,g=z.strip().split(';');o=int(o);S[a,b]=S.get((a,b),0)+int(n);nl+=1
    p=o
    while p%2==0:p//=2
    n=(o//p).bit_length()-1;S={k:v for k,v in S.items() if v};T={};W={}
    for q in (B+f'daten/eichung/soll_{o}.csv',B+f'daten/wirkung/soll/soll_{o}.csv'):
        if os.path.exists(q) and not T:
            for z in open(q):
                x=z.strip().split(';')
                if x[1]=='H2':T[x[2],x[3]]=T.get((x[2],x[3]),0)+int(x[4])
            T[None]=1
    for z in open(B+'ergebnisse/wirkung.csv'):
        x=z.split(';')
        if x[0]==str(n) and x[1]==f'H1 p={p}' and x[2]!='SUMME':a,b=x[2].split('|');W[a,b]=int(x[3])
    for name,V in (('Soll',T),('wirkung.csv',W)):
        if name=='Soll':
            if not V:print(f'Ordnung {o}: keine Solldatei');continue
            V.pop(None)
        ab=[(k,V.get(k,0),S.get(k,0)) for k in sorted(set(V)|set(S)) if V.get(k,0)!=S.get(k,0)]
        print(f'Ordnung {o}: {nl} Gruppen L, Summe {sum(S.values())}, {name} {sum(V.values())}, Profile {len(S)}, Abweichungen {len(ab)}',*ab[:8])

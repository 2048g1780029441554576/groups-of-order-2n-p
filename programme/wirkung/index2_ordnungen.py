"""Vergleicht je Profil die Listen der Ordnungen |Gamma(L)|: GAP (index2_zaehl-Ausgabe, letzte Spalte) gegen wirkung.cpp (-DORDNUNG=m)."""
import sys
from collections import Counter
g=Counter();w=Counter()
for z in open(sys.argv[1]):
    i,o,a,b,n,k=z.strip().split(';')
    if ',' in a:g[a,b,int(k)]+=1
for z in open(sys.argv[2]):
    x=z.strip().split(';')
    if len(x)==3:w[x[0].rstrip(','),x[1].rstrip(','),int(x[2])]+=1
print('Gruppen GAP',sum(g.values()),'wirkung',sum(w.values()),'verschiedene (Profil,Ordnung)',len(g),'Abweichungen',sum(((g-w)+(w-g)).values()))

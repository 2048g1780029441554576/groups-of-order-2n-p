"""Direktkontrolle der beiden Erweiterungen bei m=4 mit Rahmen der Klasse 2."""
import sys
from collections import Counter
from auswertung import data,rows,compare

hi=int(sys.argv[1])
r=rows(data/('probe4' if hi==10 else 'direkt4'))
main=rows(data/f'pos{hi}')
main.update(rows(data/f'op{hi}'))
want=Counter({k:v for k,v in main.items() if k[2]==2 and len(k[3])<=3})
compare(want,r)
print('Direktvergleich m=4',len(r),'Zeilen, davon bei n=',hi)
for k,v in sorted(r.items()):
    if k[0]==hi:print(k,v)

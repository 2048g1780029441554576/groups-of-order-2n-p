"""Strenge Schranken für die Zahl der G mit a>=1 aus paare_zaehl-Ausgaben: je Invariante I mindestens 1, höchstens floor(Summe u/(2^a-1)). Vergleich mit ergebnisse/wirkung.csv."""
import sys
from fractions import Fraction
from collections import defaultdict
B='./';K=int(sys.argv[2]) if len(sys.argv)>2 else 1
D=defaultdict(lambda:[0,0]);M=defaultdict(int);o=None
for z in open(sys.argv[1]):
    o,p,f,st,I,u,a,i=z.strip().split(';')
    if len(p.split(','))<K:continue
    M[p,f]+=1;x=D[p,f,I];x[0]+=int(u);x[1]=2**int(a)-1
o=int(o);p=o
while p%2==0:p//=2
n=(o//p).bit_length()-1;lo=defaultdict(int);hi=defaultdict(int);off=0
for (a,b,I),(u,q) in D.items():
    h=u//q;assert h>=1;lo[a,b]+=1;hi[a,b]+=h;off+=h>1
W={}
for z in open(B+'ergebnisse/wirkung.csv'):
    x=z.split(';')
    if x[0]==str(n) and x[1]==f'H0 p={p}' and x[2]!='SUMME':
        a,b=x[2].split('|')
        if b.split(',')[0]!='0' and len(a.split(','))>=K:W[a,b]=int(x[3])
aus=[k for k in set(W)|set(lo) if not lo[k]<=W.get(k,0)<=hi[k]]
fest=[k for k in lo if lo[k]==hi[k]]
print(f'Ordnung {o}: Paare {sum(M.values())}, Schranken {sum(lo.values())}..{sum(hi.values())}, wirkung.csv {sum(W.values())}, Zeilen {len(W)}, davon festgelegt {len(fest)}, außerhalb {len(aus)}, offene Invarianten {off}',aus[:5])

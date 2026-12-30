"""Liest nur Messprotokolle, führt keine Zählung für n>10 aus."""
from decimal import Decimal as Z
from pathlib import Path
import sys
old=Path('basis4096/daten/drei')
new=Path('daten/marke')

def seconds(p):
    u,s,_,_=p.read_text().splitlines()[-1].split()[-4:]
    return Z(u)+Z(s)

if __name__=='__main__':
    scale={}
    for n in map(int,sys.argv[1:]):
        prefix='neu' if n==12 else 'eich'
        parts=[]
        for code,method in [('', 'zwei'),('om','omega')]:
            t=sum(seconds(old/f'{code}{prefix}_{d}{n-2-d}.log') for d in range(2,n-3)
                  if n-2-d<=d*(d+1)//2)
            if n==10:
                value=seconds(new/f'zeit_{method}_10_10_0')
                scale[method]=value/t
            print(n,method,'alt einfach',t,'projiziert beide',round(t*scale[method],1))
            parts.append(t*scale[method])
        print(n,'h=2 Summe in CPU-s',round(sum(parts),1))
    for f in ('k4_eich.time','k4_leicht.time','k4_gross.time','eich.log','tafeleich.log','neu.log','tafelneu.log','e_neu.log'):
        print(f,seconds(old/f))

"""Ergebnistabelle mit verifizierten Elternvergleichen und separater M4-Kontrolle."""
from export import write_csv
from m3_check import check, fmt, D, compare, low, sys
from m3_abgleich import elf,extra,table
from m3_an import profiles, verify
from pathlib import Path
from collections import Counter

def weg(p):
    if len(p)==2:return 'Birkhoff und Rangdifferenz im Quotienten nach λ²'
    if p[1]==1:return 'Zyklische Frattinigruppe, Burnside und Rangklassifikation'
    if len(p)==3:return 'PC-Rahmen und affine Gleichungen auf Q/E'
    return 'PC-Rahmen und ANUPQ auf Untergruppen und Epimorphismen'

def main(partial=False):
    elf()
    extra()
    data={n:low(n) if n<4 else check(n) for n in range(2,11)}
    compare(data)
    other=table(D.parent/'rahmen/epi/eigen.csv')
    allrows={(n,j,fmt(p)):x for n,r in data.items() for (j,p),x in r.items()}
    alt={(int(n),int(j),s):int(x) for n,j,s,x,w in other[1:]}
    assert len(alt)==len(other)-1 and alt==allrows
    print(len(alt),'Übereinstimmungen M4')
    unfinished=set()
    for n in range(4,11):
        u=v=0
        for s in profiles(n):
            i,j=verify(s,partial)
            if i!=j:unfinished.add(s)
            u+=i;v+=j
        print(n,'ANUPQ',u,v)
    print('Offen',sorted(unfinished))
    cols=['n','Teil','Profil','Anzahl','Status','Weg']
    rows=[]
    for n,r in data.items():
        for (j,p),x in sorted(r.items(),key=lambda z:(z[0][0],len(z[0][1]),z[0][1])):
            openp=''.join(map(str,p)) in unfinished
            rows.append([n,f'B{j}',fmt(p),x,'vorläufig' if openp else 'bestätigt', 'PC-Rahmen' if openp else weg(p)])
    write_csv(D/'m3.csv',cols,rows)
    if partial:return
    assert not unfinished
    dest=Path('ergebnisse/marke.csv')
    old=table(dest)
    assert old[0]==cols
    own=[r for r in old[1:] if r[1]=='B1']
    assert Counter(r[0] for r in own)=={'10':22,'11':26}
    ans=own+[r for r in rows if r[0]>=9]+[r for r in old[1:] if r[0]=='11' and r[1]!='B1']
    assert len(set((int(n),t,p) for n,t,p,x,status,w in ans))==len(ans)
    write_csv(dest,cols,ans)
    print('Ergebniszeilen',len(ans))
    for n in (9,10):
        for j in range(2,n+1):
            values=[int(r[3]) for r in ans if r[0]==n and r[1]==f'B{j}']
            print(n,j,len(values),sum(values))
if __name__=='__main__':
    assert __debug__
    main('--zwischenstand' in sys.argv)

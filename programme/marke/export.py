"""Ergebnistabelle ohne Überschneidung mit M2, Prüfdaten aller M1-Wege und Berichtstabellen."""
import csv,sys
from decimal import Decimal
from pathlib import Path
from gesamt import total, sums, D, check
from pruefen import fmt,check_traeger

def weg(p):
    if len(p)==1:return 'GL-Transitivität und Burnside für Zielraum 0'
    if len(p)==2:return 'Birkhoff und Rangdifferenz auf Quadriken'
    if p[1]==1:return 'Zyklische Frattinigruppe und Klasse 3 mit h=1'
    if len(p)==3:
        if p[2]==1:return 'Affine Oberraumsumme und duale Trägerzerlegung'
        if p[2]==2:return 'Lösungspaare, Spaltenträger und beide Elternrechnungen'
        return 'Wortkollektion über Eltern und Quadrattafeln'
    return 'Vier-Schicht-Kollektor und M2'+(' und Fall I/II' if p[2]==1 else '')

def write_csv(path,columns,lines):
    tmp=path.with_suffix('.tmp')
    with tmp.open('w') as f:
        out=csv.writer(f,delimiter=';',lineterminator='\n')
        out.writerow(columns)
        out.writerows(lines)
    with tmp.open() as f:
        assert list(csv.reader(f,delimiter=';'))==[columns]+[list(map(str,row)) for row in lines]
    tmp.replace(path)

def report(results,allrows,goal):
    with (D/'tabellen.md').open('w') as f:
        def say(*args):print(*args,file=f)
        say('## Eichtabelle und Summen')
        say()
        say('Die Spalten für B₁ sind disjunkt. Die erste umfasst M1, die zweite M2 einschließlich der zyklischen Gruppe. Die letzte Spalte zählt die Gruppen ohne Marke.')
        say()
        say('| n | Profile M1 inkl. Kontrollen | B₁ Klassen 1–3 | B₁ ab Klasse 4 | B₁ insgesamt | ohne Marke |')
        say('|---:|---:|---:|---:|---:|---:|')
        for n,both in allrows.items():
            low=sum(v[1] for p,v in both.items() if len(p)<=3)
            high=sum(v[1] for p,v in both.items() if len(p)>=4)
            say(f'| {n} | {len(results[n])} | {low} | {high} | {low+high} | {sum(v[0] for v in both.values())} |')
        say()
        say('## Zielprofile der Klassen 1 bis 4')
        say()
        say('| Profil | Ohne Marke | Mit Marke | Status |')
        say('|---|---:|---:|---|')
        for c in range(1,5):
            for p,(a,b) in sorted(results[goal].items()):
                if len(p)==c:say(f'| [{fmt(p)}] | {a} | {b} | bestätigt |')
            a,b=sums(results[goal],c)
            say(f'| **Klasse {c}** | **{a}** | **{b}** | **bestätigt** |')
        say()
        say('## Messungen')
        say()
        say('Je Programm ein Thread, beide Gewichtungen zusammen. RSS in KiB. Zeitangaben enthalten die Prozessstarts. Die ersten beiden Spalten sind die Eichläufe.')
        say()
        say('| Programm | CPU-s n≤8 | CPU-s n=9 | CPU-s n=10 | Wand-s n=10 | RSS n=10 |')
        say('|---|---:|---:|---:|---:|---:|')
        def time(name,a,b):
            u,s,w,m=(D/f'zeit_{name}_{a}_{b}_0').read_text().split()
            return Decimal(u)+Decimal(s),w,m
        for name in ['klein','e_eins','dual','eltern','tafel','zwei','omega','vier','ketten']:
            sec,wall,rss=time(name,goal,goal)
            say(f'| {name} | {time(name,1,8)[0]} | {time(name,9,9)[0]} | {sec} | {wall} | {rss} |')
        say()
        say('## Zusätzliche Einzelprüfungen')
        say()
        for n in range(6,goal+1):
            t=sum(1 for _ in open(D/f'eltern_{n}_s1.txt'))
            cnt=sum(
                check_traeger(p[0],p[1],1) for p in results[n] if len(p)==3 and p[2]==2)
            say(f'* n={n} ergibt {t} übereinstimmende Elternbeiträge bei h≥2 und {cnt} übereinstimmende Trägerbeiträge bei h=2.')

def main(goal):
    assert 4<=goal<=10
    results={n:check(n) for n in range(1,4)}
    allrows={}
    for n in range(4,goal+1):
        results[n],allrows[n]=total(n)
    rows=[[n,fmt(p),a,b,'bestätigt',weg(p)] for n,r in results.items()
          for p,(a,b) in sorted(r.items(),key=lambda x:(len(x[0]),x[0]))]
    write_csv(D/'profile.csv',['n','Profil','A','B1','Status','Weg'],rows)
    if goal==10:
        own=[[n,'B1',p,b,status,w] for n,p,a,b,status,w in rows if n==goal and p.count(',')<3]
        assert sum(r[3] for r in own)==sum(v[1] for p,v in allrows[goal].items() if len(p)<=3)
        dest=Path('ergebnisse/marke.csv')
        rest=[]
        if dest.exists():
            rest=[r for r in list(csv.reader(dest.open(),delimiter=';'))[1:] if r[:2]!=['10','B1']]
        write_csv(dest,['n','Teil','Profil','Anzahl','Status','Weg'],own+rest)
        report(results,allrows,goal)
        print('M1',len(own),'Zeilen',sum(r[3] for r in own),'M1 einschließlich Kontrollen',len(rows))
if __name__=='__main__':main(int(sys.argv[1]))

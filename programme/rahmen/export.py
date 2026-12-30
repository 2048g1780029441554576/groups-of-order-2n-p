"""Ergebnisausgabe erst nach vollständiger Prüfung."""
from pathlib import Path
import csv,sys
from pruefen import validate
from gesamt import gesamt,marke
from plan import out,liste,profile
from anbau import read
def check_csv(n,rows,expected):
    seen={}
    lower=Path('ergebnisse/marke.csv')
    if n!=10:return
    raw=marke(n,['klein','e_eins','dual','eltern','tafel','zwei','omega','vier','ketten'])
    tbl=list(csv.reader(lower.open(),delimiter=';'))
    assert tbl[0]==['n','Teil','Profil','Anzahl','Status','Weg']
    for row in [v for v in tbl[1:] if v[:2]==[str(n),'B1']]+rows:
        k,t,code,b,status,weg=row
        p=tuple(map(int,code.split(',')))
        assert int(k)==n and t=='B1' and status=='bestätigt' and weg
        assert p not in seen and sum(p)==n
        if p in raw:assert int(b)==raw[p][1],(p,b,raw[p])
        seen[p]=int(b)
    assert set(seen)==set(profile(n)) and sum(seen.values())==expected
    print('CSV disjunkt und vollständig',len(seen),sum(seen.values()))
if __name__=='__main__':
    assert __debug__
    n=int(sys.argv[1])
    assert 4<=n<=10
    allrows=[]; stages=[]
    for i in range(4,n+1):
        high,methods=validate(i)
        if i>=8:_,total=gesamt(i,high)
        for q,(x,y) in high.items():
            assert methods[q],('kein Gegenweg',q)
            other=' + '.join(methods[q])
            note='Rahmen + '+other
            if len(q)==4 and q[0]!='1':note+=' + M1'
            if q[0]=='1':note+=' (Kontrolle Klasse '+str(len(q))+')'
            allrows.append([i,'B1',','.join(q),y,'bestätigt',note])
            stages.append([i,len(q),','.join(q),x,y,other,len(read(q))])
    with (out/'kontrolle.csv').open('w') as f:
        w=csv.writer(f,delimiter=';',lineterminator='\n')
        w.writerow(['n','Klasse','Profil','A','B1','Gegenweg','ANUPQ-Eltern'])
        w.writerows(stages)
    audit=(out/'audit.all.log').read_text().splitlines()
    assert [l.split()[0] for l in audit]==[p for i in range(4,11) for p in liste(i)]
    masses=[list(map(int,l.split())) for l in (out/'hoch_masse.txt').read_text().splitlines()]
    assert all(v[2]==v[3] and v[-2]==v[-1] for v in masses)
    assert {(a,b) for a,b,*_ in masses}=={(int(s[0]),int(s[1])) for i in range(4,11) for s in liste(i)}
    cl=[list(map(int,l.split()[:6])) for l in (out/'hoch_klassen.txt').read_text().splitlines()]
    print('Masse',len(masses),sum(z[2] for z in masses),'Klassen',len(cl),sum(z[4] for z in cl),'Audit',len(audit))
    rows=[row for row in allrows if row[0]==n]
    print('M2 ohne zyklisch',len(rows)-1,sum(v[3] for v in stages if v[0]==n and v[1]<n),sum(v[3] for v in rows if v[2][0]!='1'))
    print('ANUPQ',sum(1 for v in stages if v[0]==n and v[-1]),sum(v[-1] for v in stages if v[0]==n))
    print('Ketten',sum('Ketten' in v[5] for v in rows))
    dst=Path('ergebnisse/rahmen.csv') if n==10 else out/f'rahmen_{n}.csv'
    header=['n','Teil','Profil','Anzahl','Status','Weg']
    if n==10:
        check_csv(n,rows,total)
        if dst.exists():
            rows.extend(r for r in list(csv.reader(dst.open(),delimiter=';'))[1:] if r[:2]!=[str(n),'B1'])
    tmp=out/f'rahmen_{n}.tmp'
    with tmp.open('w') as f:
        w=csv.writer(f,delimiter=';',lineterminator='\n')
        w.writerow(header)
        w.writerows(rows)
    assert list(csv.reader(tmp.open(),delimiter=';'))==[header]+[list(map(str,row)) for row in rows]
    tmp.replace(dst)

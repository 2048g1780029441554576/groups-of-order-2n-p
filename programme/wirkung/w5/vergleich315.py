# Satz 3.15 gegen GAP (soll_*.csv) bzw. wirkung.csv; Aufruf: vergleich315.py teil(1|2|3)
import subprocess,sys,csv,os,time
W='./';P=W+'programme/wirkung/w5/satz315'
def lauf(p,j,d,e,var=0,pr=0):
    r=subprocess.run([P]+[str(x) for x in (p,j,d,e,var,pr)],capture_output=True,text=True)
    if r.returncode: return {'FEHLER':r.stderr.strip()},r.stderr.strip()
    return {tuple(z.split(';')[2:4]):z.split(';')[4] for z in r.stdout.split()},r.stderr.strip()
def soll(p,j,n):
    s={};q='wirkung.csv'
    for o in ('daten/eichung/','daten/wirkung/soll/'):
        f=W+o+f'soll_{p*2**n}.csv'
        if os.path.exists(f):
            for z in open(f):
                t=z.strip().split(';')
                if len(t)==5 and t[1]==f'H{2**j}': s[(t[2],t[3])]=t[4]
            q='GAP';break
    else:
        for t in csv.reader(open(W+'ergebnisse/wirkung.csv'),delimiter=';'):
            if t[0]==str(n) and t[1]==f'H{j} p={p}' and '|' in t[2]: a,b=t[2].split('|');s[(a,b)]=t[3]
    return {k:v for k,v in s.items() if k[0].count(',')==2 and k[0].endswith(',1')},q
plan={'1':[(3,1,n) for n in range(4,9)]+[(5,1,n) for n in (7,8,9)]+[(5,2,n) for n in (8,9)]+[(7,1,9)],
      '2':[(3,1,9)],'3':[(5,1,10),(5,2,10),(7,1,10)]}
if sys.argv[1] in plan:
    for p,j,n in plan[sys.argv[1]]:
        s,q=soll(p,j,n);h={};t0=time.time()
        for d in range(2,n-j-1):
            e=n-j-1-d
            if e>d*(d+1)//2 or e>5: continue
            a,b=lauf(p,j,d,e,0,300);h.update(a);print('  ',b,flush=True)
        print(p,j,n,q,'Zeilen',len(s),'Summe',sum(map(int,s.values())),'gleich' if h==s else f'ABWEICHUNG {h} {s}',f'{time.time()-t0:.1f}s',flush=True)
else:
    print('Falschproben (richtig / Uebertrag in M weggelassen / ohne Faktor 2 bei b / nur eine Hebung von h)')
    for a in ((3,1,3,1),(3,1,2,3),(3,1,3,2),(3,1,4,1),(5,1,5,1),(5,2,5,1),(3,1,3,3)):
        L=[lauf(*a,v)[0] for v in range(4)]
        for k in sorted(set().union(*L)): print(a[0],a[1],*k,':',' / '.join(str(x.get(k,x.get('FEHLER','0'))) for x in L))

# Aufruf: vergleich314.py nmax ; vergleicht Satz 3.14 je (p,n,Profil,Fixprofil) mit GAP (soll_*.csv) bzw. wirkung.csv, danach Falschproben
import subprocess,sys,csv,os
W='./';P=W+'programme/wirkung/w5/satz314'
def lauf(p,d,e,var=0):
    r=subprocess.run([P,str(p),str(d),str(e),str(var)],capture_output=True,text=True)
    if r.returncode: return {'FEHLER':r.stderr.strip()}
    return {tuple(z.split(';')[2:4]):z.split(';')[4] for z in r.stdout.split()}
def soll(p,n):
    f=W+f'daten/eichung/soll_{p*2**n}.csv'
    if os.path.exists(f):
        s={}
        for z in open(f):
            t=z.strip().split(';')
            if len(t)==5 and t[1]=='H1': s[(t[2],t[3])]=t[4]
        q='GAP'
    else:
        s={};q='wirkung.csv'
        for t in csv.reader(open(W+'ergebnisse/wirkung.csv'),delimiter=';'):
            if t[0]==str(n) and t[1]==f'H0 p={p}' and '|' in t[2]: a,b=t[2].split('|');s[(a,b)]=t[3]
    return {k:v for k,v in s.items() if k[0].count(',')==2 and k[0].endswith(',1')},q
nmax=int(sys.argv[1]);ges=0;summe=0;ab=0
for p in (3,5,7,31):
    for n in range(4,nmax+1):
        s,q=soll(p,n);h={}
        for d in range(2,n-1):
            e=n-1-d
            if e>d*(d+1)//2 or e>4 or d>6: continue
            h.update(lauf(p,d,e))
        s2={k:v for k,v in s.items() if int(k[0].split(",")[1])<=4 and int(k[0].split(",")[0])<=6}
        ok=h==s2;ges+=len(s2);summe+=sum(map(int,s2.values()));ab+=not ok
        print(p,n,q,'Zeilen',len(s2),'Summe',sum(map(int,s2.values())),'gleich' if ok else f'ABWEICHUNG {h} {s2}',flush=True)
print('Zeilen',ges,'Summe',summe,'abweichende Ordnungen',ab)
print('Falschproben (Profil: richtig / ohne E / ohne J)')
for p,d,e in ((3,3,2),(3,3,3),(3,4,1),(3,4,2),(3,5,1),(5,5,1),(7,3,3),(7,5,1)):
    a,b,c=(lauf(p,d,e,v) for v in (0,1,2))
    for k in sorted(set(a)|set(b)|set(c)): print(p,*k,':',a.get(k,'0'),'/',b.get(k,'0'),'/',c.get(k,'0'))

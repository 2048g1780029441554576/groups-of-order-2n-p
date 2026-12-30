"""eich11b.py NMAX PROZESSE ORDNER : Eichung der Programme *11b für alle n<=NMAX, in einem neuen ORDNER, gegen ergebnisse/wirkung.csv.
Je (p,j) einmal anfang11b.py für n=NMAX (die Anfangsgruppen hängen nur von d ab); je n lauf11b.py (je d drei Teile), teile11b.py; für j>=1 und für p=3 dazu klasse2b.py und zusammen11b.py mit Zielvergleich.
Für p>=5, j=0 fehlt ein eigenes Programm für Klasse 2 der Zielordnung; dort werden alle Zeilen von zus verglichen (Klasse 2 also nur für kleinere Ordnungen)."""
import sys,os,subprocess
from gemein11b import *
from zusammen11b import csv,tabelle,gleich
def ruf(*c):
    r=subprocess.run([sys.executable,'-B',os.path.join(HIER,c[0]),*map(str,c[1:])],stdin=subprocess.DEVNULL,capture_output=True,text=True);pruefe(r.returncode==0,*c,(r.stdout+r.stderr)[-600:]);return r.stdout.strip()
def main():
    pruefe(len(sys.argv)==4,__doc__);nm,pr,O=int(sys.argv[1]),int(sys.argv[2]),os.path.abspath(sys.argv[3]);os.makedirs(O);W=os.path.join(HIER,'../../ergebnisse/wirkung.csv');faelle=zeilen=0
    for p,j in ((3,0),(3,1),(5,0),(5,1),(5,2),(7,0),(7,1),(17,0),(17,1),(31,0),(127,0)):
        if nm>=max(j+2,j+einheit(p,j)):print(ruf('anfang11b.py',p,j,nm).split('. Quelle')[0],flush=True)
        for n in range(max(j+2,j+einheit(p,j)),nm+1):
            A=os.path.join(O,f'p{p}_j{j}_n{n}');ruf('lauf11b.py',p,j,n,' '.join(f'{d}:3' for d in range(2,n-j+1)),pr,A);t=ruf('teile11b.py',A,p,j)
            if j or p==3:ruf('klasse2b.py',p,j,n,A);t=ruf('zusammen11b.py',A,p,j,W);pruefe('Zielordnung n=' in t,'kein Zielvergleich');print(t.split('\n')[-1],flush=True)
            else:
                Z=tabelle(os.path.join(A,f'zus_p{p}_j{j}.txt'),p,j,n,'teile11b')[1];C=csv(W,p,j,lambda m:m<=n);gleich(Z,{s:c for s,c in C.items() if s[0]<n or len(s[1])!=2},f'p={p} j={j} n={n}, ohne Klasse 2 der Zielordnung:')
            faelle+=1
    print(f'EICHUNG bis n={nm}: {faelle} Fälle (p,j,n), alle ohne Abweichung')
if __name__=='__main__':
    try:main()
    except Fehler as e:print('ABBRUCH',e,file=sys.stderr);sys.exit(1)

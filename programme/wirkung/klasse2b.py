"""klasse2b.py P J N ORDNER : Klasse 2 der Zielordnung 2^N*P mit klasse2_h0.py (J=0, nur P=3) oder klasse2_hj.py (J>=1) in ORDNER/klasse2b_p<P>_j<J>.txt, mit Kopf und Schlusszeile.
Die Programme laufen unverändert als Kopie in ORDNER/k2_p<P>_j<J>/, die Klassentafeln von GAP werden dort neu erzeugt."""
import sys,os,shutil,subprocess
from gemein11b import *
def main():
    pruefe(len(sys.argv)==5,__doc__);p,j,n=map(int,sys.argv[1:4]);O=os.path.abspath(sys.argv[4]);z=os.path.join(O,f'klasse2b_p{p}_j{j}.txt');pruefe(not os.path.exists(z),'gibt es schon:',z)
    pruefe(j or p==3,'Klasse 2 für J=0 gibt es hier nur für P=3');prog='klasse2_hj.py' if j else 'klasse2_h0.py';a=[p,j,n-j] if j else [n]
    K=os.path.join(O,f'k2_p{p}_j{j}');A=os.path.join(K,'programme/wirkung');T=os.path.join(K,'daten/wirkung/k2');pruefe(not os.path.exists(K),'gibt es schon:',K);os.makedirs(A);os.makedirs(T);shutil.copy(os.path.join(HIER,prog),A)
    r=subprocess.run([sys.executable,'-B',os.path.join(A,prog)]+[str(x) for x in a],stdin=subprocess.DEVNULL,capture_output=True,text=True,env={k:v for k,v in os.environ.items() if k!='PYTHONOPTIMIZE'});pruefe(r.returncode==0,prog,'endet mit',r.returncode,r.stderr[-400:])
    L=[x for x in r.stdout.split('\n') if x];B=[x for x in L if x[0]!='#'];C=[zeile(x,p,j) for x in B];s=sum(c for _,c in C)
    if j:pruefe(L[-1]==f'# p={p} j={j} |N|=2^{n-j}, Klasse 2: {s}','Schlusszeile von',prog,'falsch')
    pruefe(len({k for k,_ in C})==len(C) and all(k[0]==n and len(k[1])==2 for k,_ in C),'Zeilen gehören nicht zur Klasse 2 der Zielordnung')
    if not j:pruefe({k for k,_ in C}==schluessel_p3(n),'Ausgabe unvollständig, es fehlen oder überzählig:',sorted({k for k,_ in C}^schluessel_p3(n))[:4]) # klasse2_h0.py hat keine eigene Schlusszeile
    pruefe(bool(C)!=klasse2_leer(p,j,n),'Klasse 2 ist leer' if not C else 'Klasse 2 müsste leer sein')
    with open(z+'.tmp','w') as h:h.write(f'# KOPF programm={prog} kennung={sha(os.path.join(HIER,prog))} p={p} j={j} n={n}\n'+''.join(x+'\n' for x in B)+f'# ENDE zeilen={len(B)} summe={s}\n')
    os.replace(z+'.tmp',z);print(z,len(B),'Zeilen, Summe',s)
if __name__=='__main__':
    try:main()
    except Fehler as e:print('ABBRUCH',e,file=sys.stderr);sys.exit(1)

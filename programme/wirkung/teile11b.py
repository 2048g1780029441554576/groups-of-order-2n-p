"""teile11b.py ORDNER P J : fügt alle Teile des Laufplans ORDNER/plan_p<P>_j<J>.json zusammen -> ORDNER/zus_p<P>_j<J>.txt.
Verlangt: genau die Dateien des Plans, jede besteht lies_teil (Kopf, Schlusszeilen, Summen, Bilanz, erwartete = fertige Kennungen), je d gleiche Folge und gleiche SOLL-Listen
in allen Teilen, gleiche Klasse 1 und 2, keine Kennung zweimal im ganzen Lauf, Zahl der Kennungen je Profil = Klasse-2-Zahl.
Aus den Kennungsdateien wird je d die ganze Folge wieder zusammengesetzt und gegen FOLGE geprüft. Die Zahl der Anfangstypen je d prüft lies_teil gegen eine Formel (Kontrolle vor der Teilung).
Nicht nachgewiesen wird, dass die Folge der Kandidaten ab Klasse 2 vollständig ist und jeden Isomorphietyp einmal enthält; dazu dienen erst die Vergleiche in zusammen11b.py."""
import sys,os,glob,hashlib
import numpy as np
from gemein11b import *
def main():
    pruefe(len(sys.argv)==4,__doc__);O=sys.argv[1];p,j=int(sys.argv[2]),int(sys.argv[3]);pf=os.path.join(O,f'plan_p{p}_j{j}.json');q=lies_plan(pf);n=q['n'];pruefe((q['p'],q['j'])==(p,j),'Plan gehört zu anderem p,j')
    da={os.path.basename(f) for f in glob.glob(os.path.join(O,f'w_p{p}_j{j}_*')) if not f.endswith('.log')};soll={name(q,d,k)+e for d in q['d'] for k in range(q['d'][d]) for e in ('.txt','.ids')}
    pruefe(da==soll,'Dateien passen nicht zum Laufplan; fehlen:',sorted(soll-da)[:5],'zu viel:',sorted(da-soll)[:5])
    erg={};kind={};alle=[];anz=0
    for d in map(int,q['d']):
        erst=None;je=[]
        for k in range(q['d'][str(d)]):
            Z,K,folge,S,B=lies_teil(q,d,k,O);fest={s:c for s,c in Z.items() if len(s[1])<=2};v=(folge,S,fest)
            if erst is None:erst=v
            pruefe(folge==erst[0] and S==erst[1],'Teile sehen verschiedene Kandidatenfolgen: d =',d,'k =',k,'gegen k = 0');pruefe(fest==erst[2],'Klasse 1/2 ungleich: d =',d,'k =',k)
            for a,c in K.items():pruefe(a[0]==d,'KIND mit falschem d');kind[a]=kind.get(a,0)+c
            for s,c in Z.items():
                if len(s[1])>2:erg[s]=erg.get(s,0)+c
            je.append(B);anz+=folge[0] if k==0 else 0
        erg.update(erst[2]);F=np.empty(erst[0][0],'V16')
        for k,B in enumerate(je):F[k::len(je)]=np.frombuffer(B,'V16')
        pruefe(hashlib.sha256(F.tobytes()).hexdigest()==erst[0][1],'Kennungen ergeben zusammengesetzt nicht die FOLGE: d =',d);alle+=je
    c2={}
    for (m,a,_),c in erg.items():
        if len(a)==2:c2[a]=c2.get(a,0)+c
    pruefe(c2=={a:c for a,c in kind.items() if c},'Kandidatenzahl ungleich Klasse-2-Zahl',[(a,c2.get(a),kind.get(a)) for a in set(c2)|set(kind) if c2.get(a)!=kind.get(a)][:5])
    X=b''.join(alle);N=len(X)//16;pruefe(N==anz==sum(c2.values()),'Zahl der Kennungen falsch',N,anz);v=np.sort(np.frombuffer(X,dtype='S16')) if N else [] # S16 verliert Nullbytes am Ende, das kann nur falschen Alarm geben
    pruefe(N<2 or not bool((v[1:]==v[:-1]).any()),'eine Kennung kommt zweimal vor')
    z=os.path.join(O,f'zus_p{p}_j{j}.txt');R=sorted(erg.items())
    with open(z+'.tmp','w') as h:
        h.write(f'# KOPF programm=teile11b plan={sha(pf)} p={p} j={j} n={n}\n')
        for (m,a,f),c in R:h.write(f"{p<<m};H{1<<j};{','.join(map(str,a))};{','.join(map(str,f))};{c}\n")
        h.write(f'# ENDE zeilen={len(R)} summe={sum(erg.values())}\n')
    os.replace(z+'.tmp',z);print(f'p={p} j={j} n={n}: {len(soll)//2} Teile vollständig, {N} Kandidaten je genau einmal verfolgt, {len(R)} Zeilen')
if __name__=='__main__':
    try:main()
    except Fehler as e:print('ABBRUCH',e,file=sys.stderr);sys.exit(1)

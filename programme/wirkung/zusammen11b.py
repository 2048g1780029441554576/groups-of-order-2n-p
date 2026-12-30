"""zusammen11b.py ORDNER P J [VERGLEICH.csv] : zus_p<P>_j<J>.txt (teile11b) + klasse2b_p<P>_j<J>.txt (klasse2b) -> ORDNER/ergebnis_p<P>_j<J>.txt (Profil|feste Punkte|Anzahl).
Prüft Köpfe, Schlusszeilen und Schlüssel, alle kleineren Ordnungen gegen ergebnisse/wirkung.csv und, falls angegeben, die Zielordnung je Zeile gegen VERGLEICH.csv (Spalten n;Teil;Profil;Anzahl)."""
import sys,os
from gemein11b import *
def tabelle(f,p,j,n,programm):
    pruefe(os.path.isfile(f),'Tabelle fehlt:',f)
    with open(f) as g:t=g.read()
    pruefe(t.endswith('\n'),'Tabelle bricht ab:',f);L=t[:-1].split('\n');K=kopf(L[0]);pruefe(set(K)=={'programm','p','j','n','plan' if programm=='teile11b' else 'kennung'} and K['programm']==programm and (K.get('p'),K.get('j'),K.get('n'))==(str(p),str(j),str(n)),'KOPF passt nicht:',f,K);r={}
    for z in L[1:-1]:
        s,c=zeile(z,p,j);pruefe(s not in r,'Schlüssel doppelt:',f,z);r[s]=c
    pruefe(L[-1]==f'# ENDE zeilen={len(r)} summe={sum(r.values())}','ENDE stimmt nicht:',f,L[-1][:80]);return K,r
def csv(f,p,j,wahl):
    r={};S={}
    with open(f) as g:
        pruefe(g.readline().startswith('n;Teil;Profil;Anzahl;'),'Vergleichsdatei unbekannt:',f)
        for l in g:
            x=l.rstrip('\n').split(';')
            pruefe(len(x)>=4,'Zeile falsch:',f,l)
            if x[1]!=f'H{j} p={p}' or not wahl(zahl(x[0])):continue
            if x[2]=='SUMME':m=zahl(x[0]);pruefe(m not in S,'SUMME doppelt:',f,l);S[m]=zahl(x[3])
            else:a,b=x[2].split('|');s=(int(x[0]),liste(a),liste(b));pruefe(s not in r,'Schlüssel doppelt:',f,l);r[s]=zahl(x[3])
    e={}
    for s,c in r.items():e[s[0]]=e.get(s[0],0)+c
    pruefe(all(e.get(m,0)==c for m,c in S.items()),'SUMME-Zeile passt nicht zu den Zeilen:',f,S,e);return r
def gleich(A,B,text):
    f=[(s,A.get(s),B.get(s)) for s in sorted(set(A)|set(B)) if A.get(s)!=B.get(s)];pruefe(not f,text,'Abweichungen',len(f),f[:4]);print(text,len(B),'Zeilen gleich, Summe',sum(B.values()))
def main():
    pruefe(len(sys.argv) in (4,5),__doc__);O=sys.argv[1];p,j=int(sys.argv[2]),int(sys.argv[3]);pf=os.path.join(O,f'plan_p{p}_j{j}.json');q=lies_plan(pf);n=q['n']
    K,A=tabelle(os.path.join(O,f'zus_p{p}_j{j}.txt'),p,j,n,'teile11b');pruefe(K['plan']==sha(pf),'zus gehört zu einem anderen Laufplan');prog='klasse2_hj.py' if j else 'klasse2_h0.py'
    K,B=tabelle(os.path.join(O,f'klasse2b_p{p}_j{j}.txt'),p,j,n,prog);pruefe(K['kennung']==sha(os.path.join(HIER,prog)),'Klasse-2-Tabelle stammt von einem anderen Programmstand')
    pruefe(all(s[0]==n and len(s[1])==2 for s in B),'Klasse-2-Tabelle enthält fremde Zeilen');pruefe(not any(s[0]==n and len(s[1])==2 for s in A),'Klasse 2 der Zielordnung schon in zus');pruefe(bool(B)!=klasse2_leer(p,j,n),'Klasse-2-Tabelle ist leer' if not B else 'Klasse-2-Tabelle müsste leer sein')
    if (p,j)==(3,0):pruefe(set(B)==schluessel_p3(n),'Klasse-2-Tabelle hat nicht genau die möglichen Profile',sorted(set(B)^schluessel_p3(n))[:4])
    C=csv(os.path.join(HIER,'../../ergebnisse/wirkung.csv'),p,j,lambda m:m<n);pruefe(not(set(A)&set(B)),'Schlüssel doppelt');Z={**{s:c for s,c in A.items() if s[0]==n},**B}
    gleich({s:c for s,c in A.items() if s[0]<n},{s:c for s,c in C.items() if s[0]<n},f'kleinere Ordnungen (p={p} j={j}):')
    if len(sys.argv)==5:gleich(Z,csv(sys.argv[4],p,j,lambda m:m==n),f'Zielordnung n={n} gegen {os.path.basename(sys.argv[4])}:')
    else:print('Zielordnung NICHT gegen eine andere Rechnung verglichen')
    kl={}
    with open(os.path.join(O,f'ergebnis_p{p}_j{j}.txt'),'w') as h:
        for (_,a,f),c in sorted(Z.items()):h.write(f"{','.join(map(str,a))}|{','.join(map(str,f))}|{c}\n");kl[len(a)]=kl.get(len(a),0)+c
    print(f'p={p} j={j} n={n}: {len(Z)} Zeilen, Summe {sum(Z.values())}, nach Klasse {dict(sorted(kl.items()))}')
if __name__=='__main__':
    try:main()
    except Fehler as e:print('ABBRUCH',e,file=sys.stderr);sys.exit(1)

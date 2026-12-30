"""fehlversuche11b.py : die drei Fehlversuche aus berichte/gegenlesen_wegA11.md (Abschnitt 6), der verdeckte Exitstatus und einige schärfere Varianten gegen die gehärteten Programme;
dazu die Fälle aus berichte/gegenlesen_wegA11b.md (Abschnitte 1 und 2), auch mit veränderten Programmkopien, die einen Anfangstyp auslassen oder doppelt anlegen (Fehler vor der Teilung).
Lauf: p=3, j=1, n=7, T=3. Vorher in daten/wirkung/fehlversuche/: regulaer (Schwelle 300000) und leiter (Schwelle 0), jeweils mit lauf11b.sh, klasse2b.py, teile11b.py, zusammen11b.py.
Arbeitet in einem neuen Ordner im Scratchpad (Argument 1), der noch nicht vorhanden sein darf."""
import sys,os,shutil,subprocess,re,hashlib
from gemein11b import HIER,PROG
X=os.path.join(HIER,'../../daten/wirkung/fehlversuche');REG,LEI=X+'/regulaer',X+'/leiter';ALT=os.path.join(HIER,'../../daten/marke/l6');W=sys.argv[1];os.makedirs(W);nr=0;schlecht=0
def ruf(*c,opt=()):r=subprocess.run([sys.executable,'-B',*opt,*map(str,c)],cwd=HIER,capture_output=True,text=True);return r.returncode,(r.stdout+r.stderr).strip().replace(W,'').replace(os.path.abspath(X),'')
def kopie(q=REG):
    global nr;nr+=1;z=f'{W}/v{nr}';shutil.copytree(q,z,ignore=shutil.ignore_patterns('k2_*'));return z
def lies(f):return open(f).read()
def schreib(f,t):open(f,'w').write(t)
def beide(O,opt=()):
    s,t=ruf('teile11b.py',O,3,1,opt=opt)
    return (s,'teile11b: '+t) if s else (lambda a:(a[0],'zusammen11b: '+a[1]))(ruf('zusammen11b.py',O,3,1,opt=opt))
def fall(text,O,ablehnen=True,opt=()):
    global schlecht;s,t=beide(O,opt);ok=(s!=0)==ablehnen and ('ABBRUCH' in t)==ablehnen;schlecht+=not ok
    print(('ok     ' if ok else 'FALSCH ')+text+' -> '+('abgelehnt' if s else 'angenommen')+': '+t.split('\n')[-1][:230])
B='w_p3_j1_d4_0_3'
fall('Kontrolle: regulärer Lauf, Schwelle 300000',kopie(),False);fall('Kontrolle: regulärer Lauf, Schwelle 0',kopie(LEI),False)
print('--- Fehlversuch 1: Teil aus anderem Lauf (früher 504 statt 536 angenommen)')
O=kopie()
for e in ('.txt','.ids'):shutil.copy(f'{LEI}/{B}{e}',O)
fall('1a Teil d=4 k=0 aus dem Lauf mit Schwelle 0',O);fall('1a dasselbe mit python3 -O',O,opt=('-O',))
t=lies(f'{O}/{B}.txt');schreib(f'{O}/{B}.txt',t.replace('schwelle=0 ','schwelle=300000 '));fall('1b dasselbe, Kopf auf 300000 gefälscht',O)
O=kopie();shutil.copy(f'{ALT}/teil_3_1_4_0_3_0_0.txt',f'{O}/{B}.txt');fall('1c Originaldatei des Prüfers im alten Format',O)
print('--- Fehlversuch 2: Stichprobenlauf PROBE=200 (früher 494 angenommen)')
O=kopie();r=subprocess.run([PROG,'3','1','7','300000','4','0','3','200',f'{O}/{B}.ids'],capture_output=True,text=True);assert r.returncode==0;schreib(f'{O}/{B}.txt',r.stdout);fall('2a Teil d=4 k=0 mit PROBE=200',O)
t=r.stdout.replace('probe=200','probe=0');schreib(f'{O}/{B}.txt',t);fall('2b dasselbe, Kopf auf probe=0 gefälscht',O)
s=re.search(r'^# SOLL 0 (.*)$',t,re.M)[1];t=re.sub(r'^# IST 0 .*$','# IST 0 '+s,t,flags=re.M);schreib(f'{O}/{B}.txt',t);fall('2c dazu IST-Zeile gefälscht',O)
shutil.copy(f'{REG}/{B}.ids',O);t=re.sub(r'^# KIND 4,1 .*$','# KIND 4,1 17',t,flags=re.M);schreib(f'{O}/{B}.txt',t);fall('2d dazu Kennungsdatei und KIND gefälscht (nur die Bilanz bleibt)',O)
print('--- Fehlversuch 3: leere Klasse-2-Tabelle (früher 131 angenommen)')
O=kopie();K=f'{O}/klasse2b_p3_j1.txt';k=lies(K);schreib(K,'# keine Zeilen\n');fall('3a nur ein Kommentar',O)
L=k.strip().split('\n');schreib(K,L[0]+'\n# ENDE zeilen=0 summe=0\n');fall('3b richtiger Kopf und Schluss, aber keine Zeile',O)
schreib(K,'\n'.join(L[:2]+L[3:])+'\n');fall('3c eine Zeile entfernt',O);os.remove(K);fall('3d Tabelle fehlt',O)
print('--- Dateibestand')
O=kopie();os.remove(f'{O}/{B}.txt');fall('4a Teil fehlt',O);O=kopie();shutil.copy(f'{O}/{B}.txt',f'{O}/w_p3_j1_d4_0_4.txt');fall('4b fremder Teil zusätzlich',O)
O=kopie();t=lies(f'{O}/{B}.txt');schreib(f'{O}/{B}.txt',t[:len(t)//2]);fall('4c Teil abgeschnitten',O);O=kopie();shutil.copy(f'{O}/w_p3_j1_d4_1_3.txt',f'{O}/{B}.txt');fall('4d Teil k=1 unter dem Namen von k=0',O)
O=kopie();t=lies(f'{O}/{B}.txt');schreib(f'{O}/{B}.txt',t.replace('384;H2;4,1,1;2,1,1;54','384;H2;4,1,1;2,1,1;22'));fall('4e eine Anzahl geändert',O)
print('--- lauf11b.py: Exitstatus (früher 0 trotz Fehler)')
def lauf(text,cwd,O,plan='2:3 3:3 4:3 5:3 6:3',erwartet=False):
    global schlecht;r=subprocess.run([sys.executable,'-B','lauf11b.py','3','1','7',plan,'2',O],cwd=cwd,capture_output=True,text=True);ok=(r.returncode==0)==erwartet;schlecht+=not ok
    print(('ok     ' if ok else 'FALSCH ')+text+f' -> Exitstatus {r.returncode}: '+(r.stdout+r.stderr).strip().split('\n')[-1][:200].replace(W,''))
P=W+'/ohne_programm';os.makedirs(P)
for f in ('lauf11b.py','gemein11b.py','wirkung11b.cpp'):shutil.copy(f'{HIER}/{f}',P)
lauf('5a ohne Programmdatei',P,W+'/neu1')
k=hashlib.sha256(open(P+'/wirkung11b.cpp','rb').read()).hexdigest();schreib(P+'/wirkung11b',f'#!/bin/bash\n[ "$1" = --kennung ] && echo "{k} normal" && exit 0\necho kaputt >&2; exit 7\n');os.chmod(P+'/wirkung11b',0o755);lauf('5b Programm bricht in jedem Teil ab',P,W+'/neu2')
schreib(P+'/wirkung11b',f'#!/bin/bash\n[ "$1" = --kennung ] && echo "{k} normal" && exit 0\nexit 0\n');lauf('5c Programm endet ohne Ausgabe mit Status 0',P,W+'/neu3')
lauf('5d Wiedereinstieg, alles vorhanden',HIER,kopie(),erwartet=True);O=kopie();shutil.copy(f'{LEI}/{B}.txt',O);lauf('5e Wiedereinstieg mit Teil aus anderem Lauf',HIER,O);lauf('5f anderer Laufplan im selben Ordner',HIER,kopie(),'2:3 3:3 4:2 5:3 6:3');lauf('5g Laufplan ohne d=6',HIER,W+'/neu4','2:3 3:3 4:3 5:3')
print('--- Kommentar- und Summenzeilen (gegenlesen_wegA11b.md 1.2)')
def aendern(text,a,b,ablehnen=True,g=(B,)):
    O=kopie()
    for x in g:t=lies(f'{O}/{x}.txt');assert t.count(a)==1,(text,a);schreib(f'{O}/{x}.txt',t.replace(a,b))
    fall(text,O,ablehnen)
ACH='# ACHTUNG Klasse 2 mit |N|=2^6 ist hier nicht gezählt\n'
aendern('6a zweite Summenzeile für n=7, falsche Ordnung und Zahl','# n=7 ','# n=7 Ordnung 999: Summe H4 = 123\n# n=7 ');aendern('6b ACHTUNG fehlt',ACH,'');aendern('6c ACHTUNG doppelt',ACH,ACH+ACH);aendern('6d freier Kommentar',ACH,'# Bemerkung\n'+ACH)
aendern('6e Ordnung in der Summenzeile falsch','# n=7 Ordnung 384:','# n=7 Ordnung 192:');aendern('6f Leerzeichen am Zeilenende',ACH,ACH[:-1]+' \n');aendern('6g Schlüssel ACHTUNG mit anderem |N|','|N|=2^6','|N|=2^5')
f1,f2=(re.search(r'^# FOLGE .*$',lies(f'{q}/{B}.txt'),re.M)[0] for q in (REG,LEI));assert f1!=f2
aendern('6h FOLGE aller Teile d=4 aus dem Lauf mit Schwelle 0',f1,f2,g=[f'w_p3_j1_d4_{k}_3' for k in range(3)])
O=kopie();a,b=(f'{O}/w_p3_j1_d3_{k}_3.txt' for k in (0,1))
for x,v in ((a,3),(b,5)):t=lies(x);assert t.count('# KIND 3,1 4\n# KIND 3,2 6\n')==1;schreib(x,t.replace('# KIND 3,1 4\n# KIND 3,2 6\n',f'# KIND 3,1 {v}\n# KIND 3,2 {10-v}\n'))
fall('6i KIND zwischen (3,1) und (3,2) verschoben: BEKANNTE GRENZE, reine Protokollzahl, geht in kein Ergebnis ein',O,False)
print('--- leere Klasse 2 (1.1)')
def bau(d): # Programmkopie mit eigenem ergebnisse/wirkung.csv
    P=f'{W}/{d}/programme/wirkung';os.makedirs(P);os.makedirs(f'{W}/{d}/ergebnisse');shutil.copy(os.path.join(HIER,'../../ergebnisse/wirkung.csv'),f'{W}/{d}/ergebnisse')
    for f in ('lauf11b.py','gemein11b.py','bau11b.sh','teile11b.py','zusammen11b.py','klasse2_hj.py','klasse2_h0.py','klasse2b.py','anfang11b.py','wirkung11b.cpp'):shutil.copy(f'{HIER}/{f}',P)
    return P
def kette(P,n,O,j=1,env={}): # ganzer Ablauf mit den Programmen aus P; Name und Meldung der ersten Stufe, die ablehnt, sonst die Schlusszeile. Kein Vergleich der Zielordnung.
    for c in (['lauf11b.py',3,j,n,' '.join(f'{d}:1' for d in range(2,n-j+1)),2,O],['klasse2b.py',3,j,n,O],['teile11b.py',O,3,j],['zusammen11b.py',O,3,j]):
        r=subprocess.run([sys.executable,'-B',*map(str,c)],cwd=P,capture_output=True,text=True,env={**os.environ,**env})
        if r.returncode:return c[0],next((x for x in (r.stdout+r.stderr).split('\n') if 'FEHLER' in x or 'ABBRUCH' in x),'').replace(W,'')
    return '',r.stdout.strip().split('\n')[-1]
def ablauf(text,erwartet,*a,**k):
    global schlecht;s,t=kette(*a,**k);ok=s==erwartet;schlecht+=not ok;print(('ok     ' if ok else 'FALSCH ')+text+' -> '+('abgelehnt von '+s if s else 'angenommen')+': '+t[:330])
ablauf('7a n=3 (|N|=4, Klasse 2 nachweislich leer), ohne Zielvergleich','',HIER,3,W+'/n3')
K=W+'/n3/klasse2b_p3_j1.txt';t=lies(K).split('\n');schreib(K,t[0]+'\n24;H2;1,1;0,1;1\n# ENDE zeilen=1 summe=1\n');s,t=ruf('zusammen11b.py',W+'/n3',3,1);schlecht+=not s;print('ok     ' if s else 'FALSCH ','7b n=3 mit erfundener Zeile ->',t[-200:])
print('--- Fehler vor der Teilung: veränderte Programme, ohne Zielvergleich (2.2)')
P=bau('mut');q=P+'/wirkung11b.cpp';t=lies(q);a='          zaehle(G.lay,G.fix,0,0,1);';assert t.count(a)==1
schreib(q,t.replace(a,'          if(auto z=getenv("FALL")){string y=z;if(y=="vor"&&d==4&&a==0)continue;if(y=="ende"&&d==MT&&a==0)continue;if(y=="doppelt"&&d==MT-1&&a==1)G.c=0;if(y=="tausch"&&d==4&&a==2)G.c=0;}\n'+a));r=subprocess.run(['./bau11b.sh'],cwd=P,capture_output=True,text=True);assert r.returncode==0,r.stderr
ablauf('8a Kontrolle: veränderte Kopie ohne Fehler','',P,7,W+'/m0')
def anfang(text,ablehnen,P,env={}):
    global schlecht;r=subprocess.run([sys.executable,'-B','anfang11b.py','3','1','7'],cwd=P,capture_output=True,text=True,env={**os.environ,**env});ok=(r.returncode!=0)==ablehnen;schlecht+=not ok
    print(('ok     ' if ok else 'FALSCH ')+text+' -> '+('abgelehnt' if r.returncode else 'angenommen')+': '+(r.stdout+r.stderr).strip()[:330])
anfang('8a anfang11b.py: veränderte Kopie ohne Fehler',False,P)
for x,t,e in (('vor','8b Anfangstyp a=0 bei d=4 ausgelassen (früher erst an kleineren Ordnungen bemerkt)','lauf11b.py'),('ende','8c Anfangstyp a=0 bei d=6 ausgelassen (früher 535 statt 536 angenommen)','lauf11b.py'),
    ('doppelt','8d zwei Anfangstypen bei d=5, a=1 mit c=0: gleiche Zahlen, das sieht nur anfang11b.py',''),('tausch','8e bei d=4, a=2 immer c=0','lauf11b.py')):
    ablauf(t,e,P,7,W+'/m_'+x,env={'FALL':x});anfang(f'   dazu anfang11b.py',True,P,{'FALL':x})
q=P+'/klasse2_h0.py';t=lies(q);ablauf('8f Kontrolle: j=0, n=7','',P,7,W+'/h',j=0)
a='if v:print(';assert t.count(a)==1;schreib(q,t.replace(a,'if v and d==n-1:return\n                        if v:print('));ablauf('8g klasse2_h0.py endet vor d=n-1 mit Status 0 (früher 282 statt 309 angenommen)','klasse2b.py',P,7,W+'/h_frueh',j=0)
print('ERGEBNIS:','alle Fälle wie erwartet' if not schlecht else f'{schlecht} Fälle FALSCH');sys.exit(schlecht>0)

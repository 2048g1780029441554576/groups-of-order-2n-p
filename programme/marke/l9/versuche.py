"""L9. Positiv- und Negativproben auf Wegwerfkopien, mit echten Aufrufen der Programme."""
import sys, os, shutil, tempfile, subprocess, json, hashlib
from pathlib import Path
assert __debug__
D=Path('daten/marke/l9').resolve()
W=D/'test/programme/wirkung'
B=D/'fehler/programme/wirkung'
X=Path(tempfile.mkdtemp(dir=D,prefix='versuch_'))
print(X,flush=True)
csv=D/'test/ergebnisse/wirkung.csv'
k2='klasse2b_p3_j1.txt'
def exe(O,programm,args,ok=True,P=W,test='',output=None):
    cmd=([sys.executable,'-B'] if programm.endswith('.py') else []) + [P/programm,*map(str,args)]
    r=subprocess.run(cmd,stdout=output or subprocess.PIPE,stderr=subprocess.PIPE,env={**os.environ,'L9_TEST':test},text=True)
    s=(r.stderr if r.returncode else r.stdout) or ''
    print(O.name,programm,('CSV' if csv in args else ''),r.returncode,s.strip().split('\n')[-1].replace(str(X)+'/','')[:240],flush=True)
    assert r.returncode==int(not ok),(cmd,r.returncode,r.stdout,r.stderr)
    return s
def lauf(O,n=7,T=3,schwelle=300000,P=W,test='',ok=True):
    return exe(O,'lauf11b.py',[3,1,n,' '.join(f'{d}:{T}' for d in range(2,n)),1,O,schwelle],ok,P,test)
def teile(O,ok=True,P=W):
    return exe(O,'teile11b.py',[O,3,1],ok,P)
def zus(O,ok=True,P=W,ref=True):
    return exe(O,'zusammen11b.py',[O,3,1]+([csv] if ref else []),ok,P)
def neu(name,n=7,P=W,test='',T=3,schwelle=300000):
    O=X/name
    lauf(O,n,T,schwelle,P,test)
    shutil.copy(D/f'n{n}'/k2,O)
    teile(O,P=P)
    return O
def cp(name):
    return shutil.copytree(R,X/name,ignore=shutil.ignore_patterns('zus_*','ergebnis_*'))
def part(O,d=4,k=0):
    return O/f'w_p3_j1_d{d}_{k}_3.txt'
def change(f,a,b):
    s=f.read_text()
    assert a!=b and s.count(a)==1,(f,a,b)
    f.write_text(s.replace(a,b))
def folge(f):
    a,=[s for s in f.read_text().splitlines() if s.startswith('# FOLGE ')]
    return a
if sys.argv[1:] == ['probe']:
    zus(neu('eich5',5,T=1))
    sys.exit(0)
R=neu('r')
L=neu('l',schwelle=0)
for U,sub in [(R,'regulaer'),(L,'leiter')]:
    assert 'Summe 536,' in zus(U)
    for f in U.glob('w_*'):
        if f.suffix in ('.txt','.ids'):assert f.read_bytes()==(D/sub/f.name).read_bytes()
O=cp('misch')
for e in ('.txt','.ids'):shutil.copy(part(L).with_suffix(e),O)
assert 'KOPF' in teile(O,False)
change(part(O),'schwelle=0 ','schwelle=300000 ')
assert 'Kandidatenfolgen' in teile(O,False)
O=cp('probe')
with part(O).open('w') as f:exe(O,'wirkung11b',[3,1,7,300000,4,0,3,200,part(O).with_suffix('.ids')],output=f)
assert 'KOPF' in teile(O,False)
change(part(O),'probe=200','probe=0')
assert 'verfolgte Kandidaten' in teile(O,False)
O=cp('leer')
teile(O)
kopf=(O/k2).read_text().splitlines()[0]
(O/k2).write_text('# Kommentar\n')
assert 'KOPF' in zus(O,False,ref=False)
(O/k2).write_text(kopf+'\n# ENDE zeilen=0 summe=0\n')
assert 'leer' in zus(O,False,ref=False)
# Richtige leere Klasse 2 für n-j=2.
O=neu('echteleere',3,T=1)
assert 'leer' in zus(O,False)
# Gleiche fremde Folge in allen Teilen. Alle Kennungen, SOLL und IST bleiben gleich.
O=cp('fremdfolge')
for k in range(3):change(part(O,4,k),folge(part(R)),folge(part(L)))
lauf(O)
teile(O)
zus(O)
O=cp('kind')
for k,v in enumerate([3,5]):
    change(part(O,3,k),'# KIND 3,1 4\n# KIND 3,2 6',f'# KIND 3,1 {v}\n# KIND 3,2 {10-v}')
teile(O)
zus(O)
O=cp('summe')
change(part(O,3),'# n=7 ','# n=7 Ordnung 999: Summe H4 = 123\n# n=7 ')
teile(O)
zus(O)
O=cp('binaer')
q=O/'plan_p3_j1.json'
change(q,json.loads(q.read_text())['binaer'],hashlib.sha256((B/'wirkung11b').read_bytes()).hexdigest())
assert 'anderer Laufplan' in lauf(O,ok=False)
teile(O)
zus(O)
O=cp('profiltausch')
change(O/k2,'384;H2;4,2;0,0;3\n384;H2;4,2;0,2;11\n','384;H2;4,2;0,0;11\n384;H2;4,2;0,2;3\n')
teile(O)
assert 'Summe 536,' in zus(O,ref=False)
assert 'Abweichungen 2' in zus(O,False)
# Teil mit echter Zielzeile samt passenden Summen, nur das Zielprofil ist falsch.
O=cp('ziel')
change(part(O),'384;H2;4,1,1;2,1,1;54','384;H2;4,1,1;0,1,1;54')
teile(O)
assert 'Summe 536,' in zus(O,ref=False)
assert 'Abweichungen 2' in zus(O,False)
# Keine Änderung der Ausgaben von Hand. Nur die Erzeugung des Ausgangsdatums wird beeinflusst.
O=neu('basis',P=B)
assert 'Summe 536,' in zus(O,P=B)
O=neu('vor',P=B,test='vor')
assert 'kleinere Ordnungen' in zus(O,False,B,False)
assert 'kleinere Ordnungen' in zus(O,False,B)
print('d4',folge(part(O)),flush=True)
O=neu('end',P=B,test='end')
assert 'Summe 535,' in zus(O,True,B,False)
assert 'Abweichungen 1' in zus(O,False,B)
for f in O.glob('*.ids'):assert f.read_bytes()==(R/f.name).read_bytes()
print('Alle erwarteten Antworten und Status erhalten.')

"""Zwei Fehler in Erzeugern. Die Prüfungen und Dateien verändern wir nicht."""
from pathlib import Path
import tempfile,subprocess,sys,os
assert __debug__
D=Path('daten/marke/l9').resolve()
B=D/'doppelt/programme/wirkung'
V=D/'test/ergebnisse/wirkung.csv'
X=Path(tempfile.mkdtemp(dir=D,prefix='typen_'))
print(X,flush=True)
def run(prog,*args,ok=True,flag=None):
    e=os.environ.copy()
    if flag:e[flag]='1'
    r=subprocess.run([sys.executable,'-B',B/(prog+'.py'),*map(str,args)],text=True,capture_output=True,env=e)
    print(prog,r.returncode,(r.stdout or r.stderr).strip().split('\n')[-1],flush=True)
    assert r.returncode==int(not ok),(r.stdout,r.stderr)
    return r.stdout or r.stderr
def rechnung(n,j,flag=''):
    O=X/f'j{j}_{flag}'
    run('lauf11b',3,j,n,' '.join(f'{d}:1' for d in range(2,n-j+1)),1,O,flag=flag)
    run('teile11b',O,3,j)
    run('klasse2b',3,j,n,O,flag=flag)
    fail=flag=='L9_ERFOLG'
    run('zusammen11b',O,3,j)
    run('zusammen11b',O,3,j,V,ok=not fail)
    return O
if 'probe' in sys.argv:
    rechnung(5,0)
    rechnung(5,1)
else:
    for j in (0,1):
        a=rechnung(7,j)
        b=rechnung(7,j,'L9_DOPPELT' if j else 'L9_ERFOLG')
        if j:
            for fn in ('*.txt','*.ids','*.json'):
                for f in a.glob(fn):
                    if not f.name.startswith('zeiten_'):assert f.read_bytes()==(b/f.name).read_bytes(),f
            log=(b/'w_p3_j1_d5_0_1.log').read_text().splitlines()
            assert log==['d=5 a=1 kc=0 vorher=0 nachher=0','d=5 a=1 kc=1 vorher=1 nachher=0']
            print(log)

"""Fall I ist längenunabhängig. Fall II für zwei/drei Einsen, sonst über ANUPQ."""
import re,os,sys,subprocess
from pathlib import Path
from plan import liste,out
p=Path('programme/rahmen/ketten')
d=out/'ketten'
d.mkdir(exist_ok=True)
def werte(f,de,run):
    values=[]
    for marked in (0,1):
        path=d/f'{f}_{de}_{marked}.log'
        if not path.exists():
            if not run:return None
            env=dict(os.environ)
            env.pop('MARKE',None)
            if marked:env['MARKE']='1'
            t=subprocess.run(['/usr/bin/time','-f','ZEIT %U %S %e %M',p/f,*de],text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,env=env)
            if t.returncode:raise ValueError((f,de,marked,t.stdout[-500:]))
            path.write_text(t.stdout)
        s=path.read_text()
        assert 'UNVOLL' not in s and not re.search('Rest=[1-9-]',s)
        v,=re.findall(r'FallII?=(\d+)',s)
        values.append(int(v))
    if f=='kern3':values[1]-=values[0]
    assert values[0]<=values[1]
    return values
def kette(q,run=False):
    if q[2]!='1':return
    if len(q)>5 and q[1]!='1':return
    a=werte('fall1',q[:2],run)
    b=[0,0] if q[1]=='1' else werte('fall2' if len(q)==4 else 'kern3',q[:2],run)
    if a is not None and b is not None:return tuple(x+y for x,y in zip(a,b))
if __name__=='__main__':
    lo,hi=map(int,sys.argv[1:])
    assert __debug__ and 4<=lo<=hi<=10
    for n in range(lo,hi+1):
        for q in liste(n):
            pair=kette(q,True)
            if not pair:continue
            ref=tuple(map(int,(out/f'hoch_m_{q}.txt').read_text().split()[1:3]))
            assert pair==ref,(q,pair,ref)
            print(q,*pair,flush=True)

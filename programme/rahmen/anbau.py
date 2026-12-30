"""Schichtweiser Anbau mit ANUPQ. Protokoll und Wiederaufnahme pro Eltern-ID."""
from pathlib import Path
import tempfile,os,subprocess,sys,concurrent.futures,random
from plan import liste,out,src
H=Path(__file__).resolve().parent/'pq'
D=(out/'anbau').resolve()
D.mkdir(exist_ok=True)
gap=Path.home()/'.local/share/gruppen-lean/ketten/gap/gaprun'
def parentlists():
    parents={}
    for l in (src/'eltern/klein.txt').read_text().splitlines():
        n,i,d,*q=map(int,l.split())
        assert len(q)+d==n
        parents.setdefault(str(d)+str(len(q)),[]).append(i)
    return parents
eltern=parentlists()
def read(p):
    path=D/(p+'.txt')
    result={}
    if path.exists():
        for l in path.read_text().splitlines():
            i,*a=map(int,l.split())
            assert i in eltern[p[:2]] and i not in result and len(a)==2*(len(p)-2)
            assert all(v==0 for v in a[1:-1:2]) and a[-2]<=a[-1]<=a[-2]*((1<<int(p[0]))-1)
            result[i]=tuple(a[-2:])
    return result
def run(args):
    j,items=args
    with tempfile.TemporaryDirectory(dir=D) as tmp:
        f=Path(tmp)/'lauf.g'
        f.write_text(f'PQAdresse:="{H}/pq";;\nRead("{H}/pqzahl.g");;\n'+''.join(
            f'Print("Start {p}\\n");Lauf({sum(map(int,p[:2]))},{ids},{list(map(int,p[2:]))});\n' for p,ids in items)+'QUIT;\n')
        proc=subprocess.Popen([gap,'-q','-A','-T',f],cwd=tmp,stdin=subprocess.DEVNULL,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,env=dict(os.environ,TMPDIR=tmp))
        with (D/f'lauf{j}.log').open('a') as log:
            def lines():
                for l in proc.stdout:
                    log.write(l);log.flush()
                    if l.startswith(('Start ','OK ','Ende')):yield l.strip()
                    if 'Error,' in l:raise RuntimeError(l)
            it=lines()
            try:
                for p,ids in items:
                    assert next(it)=='Start '+p
                    for i in ids:
                        l=next(it)
                        assert l.startswith(f'OK {i} ') and len(l.split())==2*len(p)-2,(l,p,i)
                        with (D/(p+'.txt')).open('a') as dest:print(l[3:],file=dest)
                    assert next(it)=='Ende'
                    print('Fertig',p,len(ids),flush=True)
                assert not list(it)
                assert proc.wait()==0
            finally:
                if proc.poll() is None:proc.terminate();proc.wait()
if __name__=='__main__':
    lo,hi=map(int,sys.argv[1:3])
    assert __debug__ and 4<=lo<=hi<=10
    jobs=int(os.environ['JOBS'])
    work=[[] for j in range(jobs)]
    todo=[]
    for n in range(lo,hi+1):
        for p in liste(n):
            if p[0]=='1' or (p[1]=='1' and int(p[0])>4):continue
            if len(p)<5 and p[2]=='1' and p[0]!='2':continue
            if len(sys.argv)>3 and p not in sys.argv[3:]:continue
            have=read(p)
            ids=[i for i in eltern[p[:2]] if i not in have]
            random.Random(520).shuffle(ids)
            for i in range(0,len(ids),30):todo.append((p,ids[i:i+30]))
    for j,item in enumerate(todo):work[j%jobs].append(item)
    with concurrent.futures.ThreadPoolExecutor(jobs) as ex:list(ex.map(run,[(j,w) for j,w in enumerate(work) if w]))

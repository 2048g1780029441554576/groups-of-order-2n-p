"""ANUPQ-Kontrolle. Alle Klasse-2-Eltern mit reiner Quadrik, ohne Syzygienfilter."""
from pathlib import Path
import tempfile,os,subprocess,sys,concurrent.futures,random,resource,time
from lauf import profile, D, B, P
from klasse2_birkhoff import rank
from m3_check import details
from collections import defaultdict
A=(D/'an').resolve()
A.mkdir(exist_ok=True)
H=(P/'pq').resolve()
gap=Path.home()/'.local/share/gruppen-lean/ketten/gap/gaprun'
def parentlists():
    parents=defaultdict(list)
    for line in (B/'eltern/klein.txt').read_text().splitlines():
        n,i,d,*q=map(int,line.split())
        assert len(q)+d==n
        if d<2 or d>7 or rank(x>>d for x in q)==len(q):continue
        parents[str(d)+str(len(q))].append(i)
    return parents
eltern=parentlists()
def read(p):
    path=A/(p+'.txt')
    result={}
    if path.exists():
        for l in path.read_text().splitlines():
            i,*a=map(int,l.split())
            c=len(p)
            assert i in eltern[p[:2]] and i not in result and len(a)==c
            result[i]=tuple(a[1:])
    return result
def run(args):
    j,items=args
    with tempfile.TemporaryDirectory(dir=A) as tmp:
        f=Path(tmp)/'lauf.g'
        f.write_text(f'PQAdresse:="{H}/pq";;\nRead("{H}/pqzahl.g");;\n'+''.join(
            f'Print("Start {p}\\n");Lauf({sum(map(int,p[:2]))},{ids},{list(map(int,p[2:]))});\n' for p,ids in items)+'QUIT;\n')
        proc=subprocess.Popen([gap,'-q','-A','-T',f],cwd=tmp,stdin=subprocess.DEVNULL,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,env=dict(os.environ,TMPDIR=tmp))
        with (A/f'lauf{j}.log').open('a') as log:
            def lines():
                for l in proc.stdout:
                    log.write(l);log.flush()
                    if l.startswith(('Start ','OK ','Ende')):yield l.strip()
                    if 'Error,' in l:raise RuntimeError(l)
            it=lines()
            try:
                for p,ids in items:
                    assert next(it)=='Start '+p
                    c=len(p)
                    for i in ids:
                        l=next(it)
                        assert l.startswith(f'OK {i} ') and len(l.split())==2+c*(c-2),(l,p,i)
                        a=list(map(int,l.split()[2:]))
                        assert all(v==0 for k,v in enumerate(a[:-c]) if k%c)
                        with (A/(p+'.txt')).open('a') as dest:print(i,*a[-c:],file=dest)
                    assert next(it)=='Ende'
                assert not list(it)
                assert proc.wait()==0
            finally:
                if proc.poll() is None:proc.terminate();proc.wait()
def profiles(n):
    for p in profile(n):
        if len(p)>=4 and p[0]>=2 and p[1]>=2:yield ''.join(map(str,p))
def verify(s,partial):
    p=tuple(map(int,s))
    a=read(s)
    b={i:x[1:] for i,x in details(sum(p),'norm',p).items()}
    assert set(b)<=set(eltern[s[:2]])
    for i,x in a.items():
        assert x==b.get(i,(0,)*(len(p)-1)),(s,i,x,b.get(i))
    if not partial:assert set(a)==set(eltern[s[:2]]),(s,len(a),len(eltern[s[:2]]))
    return len(a),len(eltern[s[:2]])
if __name__=='__main__':
    lo,hi,take=map(int,sys.argv[1:4])
    assert __debug__ and 4<=lo<=hi<=10
    resource.setrlimit(resource.RLIMIT_CORE,(0,0))
    jobs=int(os.environ['JOBS'])
    work=[[] for j in range(jobs)]
    todo=[]
    selected=[s for n in range(lo,hi+1) for s in profiles(n) if len(sys.argv)==4 or s in sys.argv[4:]]
    for s in selected:
        have=read(s)
        ids=[i for i in eltern[s[:2]] if i not in have]
        random.Random(520).shuffle(ids)
        if take:ids=ids[:take]
        for i in range(0,len(ids),min(8,max(1,len(ids)//jobs))):
            todo.append((s,ids[i:i+min(8,max(1,len(ids)//jobs))]))
    random.Random(510).shuffle(todo)
    for j,item in enumerate(todo):work[j%jobs].append(item)
    print('Aufgaben',len(selected),sum(len(ids) for p,ids in todo),flush=True)
    with concurrent.futures.ThreadPoolExecutor(jobs) as ex:list(ex.map(run,[(j,w) for j,w in enumerate(work) if w]))
    for s in selected:print(s,*verify(s,take>0))

"""Gezielte ANUPQ-Gegenrechnung mit größerem Platz für die Klasse-10-Eltern."""
import sys,os,resource,random,concurrent.futures
from pathlib import Path
sys.path.insert(0,'programme/marke')
import m3_an as a
D=Path('daten/marke/m5')
a.A=(D/'an').resolve()
a.H=Path('programme/marke/m5/pq').resolve()
def expected(s):
    if sum(map(int,s))<=10:
        return {i:x[1:] for i,x in a.details(sum(map(int,s)),'norm',tuple(map(int,s))).items()}
    assert len(s)>=5
    return {int(t[1]):tuple(map(int,t[3:-2])) for t in map(str.split,(D/f'norm_{s}.log').read_text().splitlines())}
def check(s):
    want=expected(s)
    have=a.read(s)
    assert set(want)<=set(a.eltern[s[:2]])
    for i,x in have.items():
        assert x==want.get(i,(0,)*(len(s)-1)),(s,i,x,want.get(i))
    return len(have)==len(a.eltern[s[:2]])
def selected(lo,hi,pre,c):
    return [s for n in range(lo,hi+1) for s in a.profiles(n) if len(s)>=c and s[:2] in pre]
def completed():
    return {p.stem for p in a.A.glob('*.txt') if sum(map(int,p.stem))==11 and check(p.stem)}
if __name__=='__main__':
    a.A.mkdir(exist_ok=True)
    lo,hi,c,take=map(int,sys.argv[1:5]);pre=sys.argv[5:]
    jobs=int(os.environ['JOBS'])
    assert __debug__ and 6<=lo<=hi<=11
    resource.setrlimit(resource.RLIMIT_CORE,(0,0))
    todo=[]
    for p in selected(lo,hi,pre,c):
        assert len(p)>=5 or hi<=10
        ids=[i for i in a.eltern[p[:2]] if i not in a.read(p)]
        random.Random(77).shuffle(ids)
        if take:ids=ids[:take]
        if ids:
            for i in range(0,len(ids),4):todo.append((p,ids[i:i+4]))
    print('ANUPQ',len(todo),sum(len(ids) for p,ids in todo),flush=True)
    random.Random(517).shuffle(todo)
    with concurrent.futures.ThreadPoolExecutor(jobs) as ex:
        list(ex.map(a.run,[(pre[0]+'_'+str(j),todo[j::jobs]) for j in range(jobs) if todo[j::jobs]]))
    for p in selected(lo,hi,pre,c):
        ok=check(p)
        print(p,len(a.read(p)),ok,flush=True)
        if not take:assert ok

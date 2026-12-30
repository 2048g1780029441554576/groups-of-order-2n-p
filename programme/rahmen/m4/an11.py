from abgleich import *
import anbau as a
import concurrent.futures,os,random
def needed(q):
    return len(q)>=5 and q[1]!='1' and (len(q)>5 or q[2]!='1')
def elig():
    d={}
    for l in (src/'eltern/k3.txt').read_text().splitlines():
        n,b,h,i,value=map(int,l.split())
        if n>11 or n-h>8:continue
        assert h>=2 and value>0
        d.setdefault(f'{b}{n-h-b}{h}',set()).add(i)
    for p,s in d.items():assert s<=set(a.eltern[p[:2]])
    return d
def ids(q,k):
    return set(a.eltern[q[:2]]) if q[2]=='1' else k[q[:3]]
if __name__=='__main__':
    limit=int(sys.argv[1]); jobs=int(os.environ['JOBS'])
    work=[[] for _ in range(jobs)]
    todo=[]
    k=elig()
    for q in liste(11):
        if not needed(q):continue
        known=a.read(q)
        rest=sorted(ids(q,k)-known.keys())
        random.Random(12).shuffle(rest)
        if limit:rest=rest[:limit]
        for j in range(0,len(rest),10):todo.append((q,rest[j:j+10]))
        print('Plan',q,len(rest),len(ids(q,k)),flush=True)
    for j,item in enumerate(todo):work[j%jobs].append(item)
    with concurrent.futures.ThreadPoolExecutor(jobs) as ex:list(ex.map(a.run,[(j,w) for j,w in enumerate(work) if w]))

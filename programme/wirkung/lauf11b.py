"""lauf11b.py P J N "d:T d:T ..." PROZESSE ORDNER [SCHWELLE=300000] : rechnet wirkung11b nach Laufplan in ORDNER. Aufruf über lauf11b.sh (Lastgrenze).
Vorhandene Teile werden nur übernommen, wenn sie zum selben Laufplan gehören und alle Prüfungen bestehen; sonst Abbruch. Jeder Fehler führt zu einem Exitstatus ungleich 0."""
import sys,os,json,time,subprocess
from concurrent.futures import ThreadPoolExecutor
from gemein11b import *
def teil(q,O,d,k):
    f=os.path.join(O,name(q,d,k))
    if os.path.exists(f+'.txt') or os.path.exists(f+'.ids'):lies_teil(q,d,k,O);return 'vorhanden'
    t=time.time();c=[PROG]+[str(x) for x in (q['p'],q['j'],q['n'],q['schwelle'],d,k,q['d'][str(d)],0,f+'.ids.tmp')]
    with open(f+'.txt.tmp','w') as a,open(f+'.log','w') as e:r=subprocess.run(c,stdin=subprocess.DEVNULL,stdout=a,stderr=e,env=dict(os.environ,OMP_NUM_THREADS='1'))
    pruefe(r.returncode==0,'Programm endet mit',r.returncode,':',f,open(f+'.log').read()[-300:])
    lies_teil(q,d,k,O,f+'.txt.tmp',f+'.ids.tmp');os.replace(f+'.ids.tmp',f+'.ids');os.replace(f+'.txt.tmp',f+'.txt') # .txt zuletzt
    with open(os.path.join(O,f"zeiten_p{q['p']}_j{q['j']}.txt"),'a') as h:h.write(f"{time.strftime('%H:%M:%S')} {name(q,d,k)} {time.time()-t:.1f}\n")
    return 'gerechnet'
def main():
    pruefe(len(sys.argv) in (7,8),__doc__);p,j,n=map(int,sys.argv[1:4]);O=sys.argv[6];ds={}
    for x in sys.argv[4].split():a,b=map(int,x.split(':'));pruefe(a not in ds,'d doppelt im Laufplan:',a);ds[a]=b
    q=mache_plan(p,j,n,int(sys.argv[7]) if len(sys.argv)==8 else 300000,ds);os.makedirs(O,exist_ok=True);pf=os.path.join(O,f'plan_p{p}_j{j}.json')
    if os.path.exists(pf):pruefe(lies_plan(pf)==q,'im Ordner liegt ein anderer Laufplan:',pf)
    else:
        with open(pf,'x') as h:json.dump(q,h,indent=1)
    A=[(d,k) for d in sorted(ds,reverse=True) for k in range(ds[d])];fehler=[];z={'vorhanden':0,'gerechnet':0}
    def eins(x):
        try:return teil(q,O,*x)
        except Exception as e:return f'{type(e).__name__}: {e}'
    with ThreadPoolExecutor(int(sys.argv[5])) as pool:
        for x,r in zip(A,pool.map(eins,A)):
            if r in z:z[r]+=1
            else:fehler.append((x,r));print('FEHLER',x,r,file=sys.stderr,flush=True)
    print(f'p={p} j={j} n={n}: {len(A)} Teile, {z}, Fehler {len(fehler)}');return 1 if fehler else 0
if __name__=='__main__':
    try:sys.exit(main())
    except Fehler as e:print('ABBRUCH',e,file=sys.stderr);sys.exit(1)

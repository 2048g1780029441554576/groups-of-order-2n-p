"""Plan und Prüfungen ab Klasse 4 für n=11."""
import csv,sys
from pathlib import Path
from collections import Counter
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from plan import liste,ref,src,out,profile
D=out/'m4'
def reference():
    r=ref()
    for c,*p,x in list(csv.reader((src/'Profile45.csv').open()))[1:]:
        assert r.setdefault(''.join(p),int(x))==int(x)
    for c,_,v in list(csv.reader((src/'Bilanz.csv').open()))[1:]:
        if int(c)>=4:assert sum(r[q] for q in liste(11) if len(q)==int(c))==int(v)
    return r
def way(q):
    if q=='8111':return 'fall1'
    if len(q)==4:return 'vier'
    if len(q)==5:return 'k5_main'
    return 'hoch'
def plan(lo,hi):
    r=reference()
    files={'vier':'plan','k5_main':'k5_plan','hoch':'hoch_plan'}
    for prog,path in files.items():
        with (D/path).open('w') as f:
            for n in range(lo,hi+1):
                for q in liste(n):
                    if way(q)==prog:print(q if prog=='hoch' else ' '.join(q),r[q],file=f)
if __name__=='__main__':plan(*map(int,sys.argv[1:]))

"""M4-Rechnung mit dem unveränderten GAP-Programm für Kernordnungen bis 128."""
from kontrolle import D,ref
from pathlib import Path
import subprocess,sys,resource,os
from collections import Counter
K=Path('daten/rahmen/kern')
G=Path.home()/'.local/share/gruppen-lean/ketten/gap/gaprun'
sizes=[1,1,2,5,14,51,267,2328]
def read(path,r,lo,hi,n):
    found=Counter()
    i=lo
    for line in path.read_text().splitlines():
        t,x,y,*data=line.split()
        assert int(x)==r and int(y)==i
        if t=='OK':
            assert len(data)==1
            i+=1
        else:
            assert t=='B'
            j,p,v=data
            assert 2<=int(j)<=n-r and sum(map(int,p.split(',')))==r+int(j) and int(v)>0
            found[p.replace(',',''),int(j)]+=int(v)
    assert i==hi+1
    return found
def old():
    for r,size in enumerate(sizes):
        s=Counter();done=set()
        for path in K.glob(f'k{r}.*-*.txt'):
            lo,hi=map(int,path.name.split('.')[1].split('-'))
            ids=set(range(lo,hi+1))
            assert not ids&done
            done.update(ids)
            s.update(read(path,r,lo,hi,10))
        assert done==set(range(1,size+1))
        want=Counter({(p,j):x for n in range(r+2,11) for (p,j),x in ref(n).items() if n-j==r})
        assert want==s,(s-want,want-s)
        print('M4',r,size,len(s),flush=True)
def blocks(r):
    for lo in range(1,sizes[r]+1,96):yield lo,min(lo+95,sizes[r])
def block(r,lo,hi,probe=False):
    a=('probe' if probe else 'kern')+f'{r}_{lo}_{hi}'
    dest=D/(a+'.txt')
    if not dest.exists():
        f=D/(a+'.g')
        f.write_text(f'Read("programme/rahmen/epi/kern.g");; for i in [{lo}..{hi}] do KernelCount({r},i,{11-r}); od;QUIT;\n')
        temp=D/(a+'.part')
        with temp.open('w') as out,(D/(a+'.log')).open('w') as err:
            subprocess.run([G,'-q','-A','-T',f],stdout=out,stderr=err,stdin=subprocess.DEVNULL,check=True)
        s=read(temp,r,lo,hi,11)
        temp.replace(dest)
    else:s=read(dest,r,lo,hi,11)
    assert Counter({k:v for k,v in s.items() if k[1]+r<=10})==read_earlier(r,lo,hi)
    return s
def read_earlier(r,lo,hi):
    s=Counter()
    for path in K.glob(f'k{r}.*-*.txt'):
        x,y=map(int,path.name.split('.')[1].split('-'))
        if x>hi or y<lo:continue
        for line in path.read_text().splitlines():
            t,rr,i,*a=line.split()
            if lo<=int(i)<=hi and t=='B':
                j,p,v=a
                s[p.replace(',',''),int(j)]+=int(v)
    return s
def final(r):
    s=Counter()
    for lo,hi in blocks(r):
        s.update(read(D/f'kern{r}_{lo}_{hi}.txt',r,lo,hi,11))
    return {k:v for k,v in s.items() if k[1]+r==11}
if __name__=='__main__':
    assert __debug__ and os.environ['JOBS']=='1'
    if sys.argv[1]=='eich':
        old()
        for r in (6,7):block(r,1,16,True)
    else:
        for r in map(int,sys.argv[1:]):
            for lo,hi in blocks(r):
                u=resource.getrusage(resource.RUSAGE_CHILDREN)
                assert u.ru_utime+u.ru_stime<555
                block(r,lo,hi)
                print('Kerne',r,lo,hi,flush=True)
            print('Summe',11-r,sum(final(r).values()),flush=True)

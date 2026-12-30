from steuer import *
import subprocess
R=out/'kern'
sizes=[1,1,2,5,14,51,267,2328,56092]
def check(r):
    found=Counter()
    finished=set()
    for path in sorted(R.glob(f'k{r}.*-*.txt')):
        lo,hi=map(int,path.name.split('.')[1].split('-'))
        at=lo
        for line in path.read_text().splitlines():
            t,x,i,*rest=line.split()
            assert int(x)==r and int(i)==at
            if t=='B':
                j,p,v=rest
                assert sum(map(int,p.split(',')))==r+int(j)
                found[int(j),p]+=int(v)
            else:
                assert t=='OK' and at not in finished
                finished.add(at);at+=1
        assert at==hi+1
    assert finished==set(range(1,sizes[r]+1))
    want=Counter({(int(j),q):int(v) for n,j,q,v,_ in list(csv.reader((D/'eigen.csv').open(),delimiter=';'))[1:] if int(n)-int(j)==r})
    assert found==want,(found-want,want-found)
    print(r,len(finished),len(found),*[sum(x for (k,p),x in found.items() if k==j) for j in range(2,11-r)],flush=True)
if __name__=='__main__':
    for s in sys.argv[1:]:check(int(s))

from klein import *
import subprocess
def daten(n,j,prefix='hoch_j_'):
    vals={}
    for p in profile(n):
        q=name(p)
        if len(p)<j:continue
        if len(p)==2:x=class2(*p)
        elif p[0]>7:
            assert p[1]==1
            x=cyclic(p[0],len(p),j)
        else:
            h=D/f'{prefix}{j}_{q}'
            l,v,*_=h.with_suffix('.txt').read_text().split(); x=int(v)
            assert l==q
            total=0;seen=set()
            for row in h.with_suffix('.log').read_text().splitlines():
                _,i,o,z,*_=row.split()
                assert i not in seen;seen.add(i)
                total+=exact(int(z),int(o))
            assert total==x
            if p[1]==1:assert x==cyclic(p[0],len(p),j),(n,j,q,x,cyclic(p[0],len(p),j))
        if x:vals[q]=x
    ref=soll(n,j)
    if ref:assert vals==ref,(n,j,{q:(vals.get(q),ref.get(q)) for q in set(ref)|set(vals) if ref.get(q)!=vals.get(q)})
    return vals
def run(n,j,sample=False):
    qs=[q for q in small(n) if len(q)>=j]
    if qs:
        mode='pilot' if sample else 'hoch_j_'
        f=D/f'{mode}.{n}.{j}'
        env=dict(os.environ,ZIEL=str(j))
        if n==10:env['GROSS']='1'
        cmd=['/usr/bin/time','-f','%U %S %e %M','-o',str(f)+'.zeit',str(Path(__file__).parent/'epi'),mode,' '.join(qs),'1','2']
        with open(str(f)+'.txt','w') as stream:subprocess.run(cmd,stdout=stream,env=env,check=True)
    if not sample:
        vals=daten(n,j)
        print(n,j,len(vals),sum(vals.values()),flush=True)
if __name__=='__main__':
    lo,hi=map(int,sys.argv[1:3])
    assert __debug__ and 2<=lo<=hi<=10
    for n in range(lo,hi+1):
        for j in range(2,n+1):
            if len(sys.argv)>3 and j not in map(int,sys.argv[3:]):continue
            if j>2 and n>=8:run(n,j,True)
            run(n,j)

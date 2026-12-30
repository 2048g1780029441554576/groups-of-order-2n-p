"""Läufe pro Verfahren und n. Aufruf aus der Projektwurzel über rechne."""
import os, re, subprocess, sys
from pathlib import Path
from collections import Counter
import resource
sys.path.insert(0,'basis4096')
from profile import profile

P = Path('programme/marke')
D = Path('daten/marke')
B = Path('basis4096/basis2048')

def fmt(p):
    return ','.join(map(str,p))

def records(lines):
    out = {}
    for line in lines:
        prof,a,b = line.split()
        p = tuple(map(int,prof.split(',')))
        assert p not in out
        out[p] = int(a),int(b)
    return out

def call(prog, args, suffix, marked=False):
    env = os.environ.copy()
    env.pop('MIT_MARKE',None)
    if marked:
        env['MIT_MARKE']='1'
    path=D/(prog+'_'+suffix)
    cmd = ['/usr/bin/time','-f','ZEIT %U %S %e %M', str(P/prog),*map(str,args)]
    with open(str(path)+'.txt','w') as f, open(str(path)+'.log','w') as log:
        proc=subprocess.run(cmd,stdout=f,stderr=log,env=env)
    msg=Path(str(path)+'.log').read_text()
    if proc.returncode:
        raise RuntimeError((cmd, msg[-1200:]))
    return Path(str(path)+'.txt').read_text().splitlines(), msg

def traeger(prog,n,step):
    h = 1 if prog=='e_eins' else 2
    for p in profile(n):
        if len(p)!=3 or p[2]!=h:
            continue
        d,e,_=p
        pair=[]
        for m in (False,True):
            lines,log=call(prog,[d,e,step,1],f'{d}_{e}_{int(m)}_s{step}',m)
            if step>1:
                continue
            if h==1:
                v=sum(int(s.split()[10]) for s in lines)
                assert f'Summe {d} {e} {v} ' in log
            else:
                v=sum(int(s.split()[7]) for s in lines)
                assert f'{fmt(p)};{v};' in log
            pair.append(v)
        if step==1:
            yield p,tuple(pair)

def parents(prog,n,step):
    if n<6:
        return
    lines,_=call(prog,[n,step],f'{n}_s{step}')
    a,b=Counter(),Counter()
    for line in lines:
        d,e,h,i,x,y=map(int,line.split())
        assert d+e+h==n
        a[d,e,h]+=x
        b[d,e,h]+=y
    for p in sorted(a):
        yield p,(a[p],b[p])

def ketten(n):
    for p in profile(n):
        if len(p)!=4 or p[1]<2 or p[2]!=1:continue
        d,e=p[:2]
        result=[]
        for m in (False,True):
            total=0
            for j in (1,2):
                _,log=call('fall'+str(j),[d,e],f'{d}_{e}_{int(m)}',m)
                assert 'Rest=0' in log
                total+=int(re.search(r'FallI+=(\d+)',log)[1])
            result.append(total)
        yield p,tuple(result)

def vier(n,sample):
    profiles=[''.join(map(str,p)) for p in profile(n)
              if len(p)==4 and p[1]>=2 and (p[2]>=2 or n<=10)]
    if not profiles:
        return
    vals=[]
    for m in (False,True):
        prefix=D/f'k4_{int(m)}_'
        lines,_=call('k4_zaehl',[sample,prefix,*profiles],f'{n}_{int(m)}_s{sample}',m)
        assert [line.split()[0] for line in lines]==profiles
        v={}
        if not sample:
            for line in lines:
                p,x,taken,total,parts,*_=line.split()
                assert int(taken)==int(total)
                check_chunks(str(prefix)+p,int(total),int(parts),int(x))
                v[tuple(map(int,p))]=int(x)
        vals.append(v)
    for p,a in vals[0].items():
        yield p,(a,vals[1][p])

def check_chunks(path,total,parts,x):
    seen=set()
    by_id={}
    for line in open(path):
        j,i,lo,hi,o,a,b,*_=map(int,line.split())
        assert 0<=j<parts and j not in seen and lo<hi
        seen.add(j)
        by_id.setdefault(i,[]).append((lo,hi,o,(a<<64)+b))
    assert len(seen)==parts
    refs={i:(v,o) for i,v,o in (map(int,l.split()) for l in open(path+'.eltern'))}
    assert by_id.keys()==refs.keys()
    done=0
    for i,intervals in by_id.items():
        end=mass=0
        value,order=refs[i]
        for lo,hi,o,c in sorted(intervals):
            assert end==lo and order==o
            end=hi
            mass+=c
        assert mass==order*value
        done+=end
    assert done==total and sum(v for v,o in refs.values())==x

def run(prog,n,probe):
    assert 1<=n<=12
    if prog=='klein':
        import klein
        yield from klein.run(n)
    elif prog=='dual':
        import k3_schicht,contextlib,io
        with contextlib.redirect_stdout(io.StringIO()) as f:
            k3_schicht.run(n)
        yield from records(f.getvalue().splitlines()).items()
    elif prog in ('zwei','omega','e_eins'):
        yield from traeger(prog,n,probe or 1)
    elif prog in ('eltern','tafel'):
        yield from parents(prog,n,probe or 1)
    elif prog=='vier':
        yield from vier(n,probe)
    elif prog=='ketten':
        yield from ketten(n)
    else:
        raise ValueError(prog)

if __name__=='__main__':
    assert os.getenv('OMP_NUM_THREADS') and __debug__
    resource.setrlimit(resource.RLIMIT_CORE,(0,0))
    prog=sys.argv[1]
    probe=int(os.getenv('PROBE',0))
    for n in map(int,sys.argv[2:]):
        if probe:
            list(run(prog,n,probe))
            continue
        path=D/f'{prog}.{n}'
        with open(path.with_suffix(f'.{n}.tmp'),'w') as f:
            for p,(a,b) in run(prog,n,0):
                assert sum(p)==n and 0<=a<=b<=(2**p[0]-1)*a
                print(fmt(p),a,b,file=f,flush=True)
        path.with_suffix(f'.{n}.tmp').replace(path)
        print(prog,n,'fertig',flush=True)

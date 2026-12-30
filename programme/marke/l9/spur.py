"""Neue Kandidatenaufzählung. Vor Abstieg und C++-Kennungen abgegriffene Daten."""
from pathlib import Path
import struct,hashlib,subprocess,sys,json
from collections import Counter
assert __debug__
D=Path('daten/marke/l9')
def run(O,j,only=None):
    task=json.loads((O/f'plan_p3_j{j}.json').read_text())
    n=task['n'];mx=n-j
    count=0
    for ds,T in task['d'].items():
        d=int(ds)
        if only is not None and d not in only:continue
        def name(k):return O/f'w_p3_j{j}_d{d}_{k}_{T}.txt'
        ids=[name(k).with_suffix('.ids').read_bytes() for k in range(T)]
        goal=[]
        for k in range(T):
            goal.append(Counter({int(s.split(',')[1].split()[0]):int(s.split()[-1]) for s in name(k).read_text().splitlines() if s.startswith('# KIND ')}))
        actual=[Counter() for _ in range(T)]
        seq=hashlib.sha256()
        args=list(map(str,[D/'spur',3,j,n,task['schwelle'],d,0,1,0,'/dev/null']))
        pref=struct.Struct('<HHHHQ'+'HH'*d)
        lookup={s:(struct.Struct('<'+'Q'*(5+d+s)),struct.Struct('<'+'Q'*s)) for s in range(1,9)}
        with subprocess.Popen(args,stdout=subprocess.PIPE,bufsize=2**19) as p:
            line=p.stdout.readline()
            assert line.startswith(b'# KOPF')
            i=0
            while head:=p.stdout.read(pref.size):
                dim,s,fix,c,e,*M=pref.unpack(head)
                assert dim==d and d+s<mx and 0<=fix<=s and c<1<<d and e<1<<((d+1)*s)
                raw,rows=lookup[s]
                Y=rows.unpack(p.stdout.read(rows.size))
                cols=[x<<16|y for x,y in zip(M[::2],M[1::2])]
                # Eigene Umwandlung der Spalten und Bildung des geordneten Vektors aus Abschnitt 29.
                encoded=raw.pack(d,s,fix,c,e,*cols,*Y)
                u=hashlib.sha256(encoded).digest()[:16]
                k=i%T;pos=16*(i//T)
                assert u==ids[k][pos:pos+16],(n,j,d,i,k,c,e,M,Y)
                if i%1000==0:
                    pivots=[x&-x for x in Y];piv=sum(pivots)
                    assert all(pivots) and pivots==sorted(set(pivots))
                    assert all(y&piv==v for y,v in zip(Y,pivots))
                actual[k][s]+=1;seq.update(u);i+=1
            assert p.wait()==0
        assert actual==goal and sum(map(len,ids))==16*i
        token=f'# FOLGE {i} {seq.hexdigest()}'
        assert all(token in name(k).read_text().splitlines() for k in range(T))
        count+=i
        print(n,j,d,T,i,'KIND und alle Kennungen gleich',flush=True)
    print(O,j,count,flush=True)
if sys.argv[1]=='probe':run(D/'regulaer',1,{2,3,4})
elif sys.argv[1]=='klein':
    for name in ('regulaer','leiter'):run(D/name,1)
    run(D/'stand',0,{2,3})
else:run(D/'stand',int(sys.argv[1]),set(map(int,sys.argv[2:])) or None)

"""Eingaben für die GAP-Klassen der Rahmen und der Einzelmodule."""
from module import module, multiplicities, canonical, gl
from pathlib import Path
import sys
root=Path('daten/marke/l4')
base=Path('daten/rahmen/op')
def parts(a,b):
    if not a: yield ()
    for i in range(1,min(a,b)+1):
        for v in parts(a-i,i): yield (i,)+v

def modules(cap):
    with (root/'dir.in').open('w') as f:
        for m in (2,4):
            j=m.bit_length()-1
            for a in range(1,cap-j-4+1):
                u=tuple(1<<i for i in range(a))
                for l in parts(a,m):
                    T=[]
                    for i in l:
                        k=len(T)
                        T.extend([u[k]]+[u[k+t]^u[k+t-1] for t in range(1,i)])
                    gens=[tuple(1<<((i+1)%a) for i in range(a))]
                    if a>1: gens.append((3,)+u[1:])
                    print(1,m,a,gl(a),*u,*T,*sum(gens,()),file=f)
            for p in (5,7,17):
                if (p-1)%m:continue
                r=next(i for i in range(1,p) if pow(i,m//2,p)==p-1)
                for t in multiplicities(p,cap-j-1):
                    if not any(t) or not canonical(p,t): continue
                    s,o,G,A=module(p,t)
                    if r not in A: continue
                    print(p,m,len(s),o*len(A),*s,*A[r],*sum(G+list(A.values()),()),file=f)

def parents(cap):
    lines=[]
    for line in (base/'alle').read_text().splitlines():
        n,i,d,o,*_=map(int,line.split())
        if n<=cap and any(o%p==0 for p in (5,7,17,31,127)):
            lines.append(line+'\n')
    print('Eltern mit passender Ordnung',len(lines))
    (root/'qs').write_text(''.join(lines))
    for k in range(3):
        (root/f'ein.{k+1}').write_text(''.join(lines[k::3]))
if __name__=='__main__':
    cap=int(sys.argv[1])
    parents(cap-2)
    modules(cap)

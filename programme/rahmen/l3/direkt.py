from zwei import *
def prepare(cap,prime):
    # Gemeinsame Eingabe für die Eichung bis 10 und anschließend L3.
    # Für 11 ist ausdrücklich nur p=3 abgedeckt. Bei 17 fehlt m=4.
    if cap!=11 or prime!=3:
        raise ValueError("L3 n=11 nur p=3. Keine Freigabe für p=5,17.")
    with (dir/'dir.in').open('w') as f:
        for a in range(1,cap-3):
            for m in (2,4):
                if a>cap-(3 if m==2 else 6):continue
                for l in parts(a,m):
                    T=[];u=ident(a)
                    for i in l:
                        T.extend([u[len(T)]]+[u[len(T)+k]^u[len(T)+k-1] for k in range(1,i)])
                    gens=[tuple(1<<((i+1)%a) for i in range(a))]
                    if a>1:gens.append((3,)+u[1:])
                    print(1,m,a,gl(a),*u,*T,*sum(gens,()),file=f)
        for p in (3,5,7,17):
            for m in (2,4):
                if m==4 and p!=5:continue
                r=p-1 if m==2 else 2
                for t in multiplicities(p,cap-m.bit_length()):
                    if not any(t) or not canonical(p,t):continue
                    s,o,G,A=module(p,t)
                    if r not in A:continue
                    print(p,m,len(s),o*len(A),*s,*A[r],*sum(G+list(A.values()),()),file=f)
if __name__=='__main__':prepare(int(sys.argv[1]),int(sys.argv[2]) if len(sys.argv)==3 else 0)

from abgleich import *
import kette,os
kette.d=D/'ketten'
kette.d.mkdir(exist_ok=True)
kette.p=Path(__file__).parent
os.environ['GRUPPEN_VERTRETER']=str(D/'vertreter.txt')
def chain(q):
    kette.p=Path(__file__).parent
    a=kette.werte('fall1',q[:2],True)
    if q[1]=='1':return tuple(a)
    if len(q)==4:kette.p=kette.p.parent/'ketten'
    b=kette.werte('fall2' if len(q)==4 else 'kern3',q[:2],True)
    return tuple(x+y for x,y in zip(a,b))
if __name__=='__main__':
    r=reference()
    for n in range(4,12):
        for q in liste(n):
            if q[2]!='1' or (len(q)>5 and q[1]!='1'):continue
            v=chain(q)
            if n<11:assert result(q)==v
            assert v[0]==r[q]
            print(n,q,*v,flush=True)

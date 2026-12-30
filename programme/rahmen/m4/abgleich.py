from elf import *
def result(q):
    prefix={'vier':'v_', 'k5_main':'k_', 'hoch':'hoch_n_'}[way(q)]
    p,x,y,*_=(D/f'{prefix}{q}.txt').read_text().split()
    assert p==q and int(x)<=int(y)<=int(x)*((1<<int(q[0]))-1)
    return int(x),int(y)
if __name__=='__main__':
    r=reference()
    old={q.replace(',',''):(int(a),int(b)) for _,_,q,a,b,*_ in list(csv.reader((out/'kontrolle.csv').open(),delimiter=';'))[1:]}
    for n in range(4,11):
        for q in liste(n):
            pair=result(q)
            assert pair==old[q] and pair[0]==r[q]
        print('Eichung',n,len(liste(n)),flush=True)

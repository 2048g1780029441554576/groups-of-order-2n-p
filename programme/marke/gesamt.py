"""Liest die fertigen M2-Rohzeilen, prüft Schnittmengen und addiert disjunkt."""
from pruefen import B2,D,KLASSEN,check,profile,sums
from pathlib import Path
import sys

def rahmen(n):
    from_dir=D.parent/'rahmen'
    summary={}
    for path in sorted(from_dir.glob('hoch.*-*.txt')):
        for line in path.read_text().splitlines():
            p,a,b,*_=line.split()
            p=tuple(map(int,p))
            if sum(p)!=n:continue
            val=(int(a),int(b))
            assert summary.setdefault(p,val)==val
    return summary

def total(n):
    rows=check(n)
    high=rahmen(n)
    req={p for p in profile(n) if len(p)>=4}
    assert req==high.keys(),(n,'M2 fehlt',req-high.keys(),high.keys()-req)
    overlap=rows.keys() & high.keys()
    for p in overlap:
        assert rows[p]==high[p], (p,rows[p],high[p])
    tested=0
    for p in rows:
        if len(p)!=4 or p[1]<2:continue
        code=''.join(map(str,p))
        def by_id(path):
            entries=[tuple(map(int,l.split())) for l in path.read_text().splitlines()]
            values={i:tail for i,*tail in entries}
            assert len(values)==len(entries)
            return values
        unmarked=by_id(D/f'k4_0_{code}.eltern')
        marked=by_id(D/f'k4_1_{code}.eltern')
        other=by_id(D.parent/'rahmen'/f'v_{code}.parents')
        for i in unmarked.keys()|marked.keys()|other.keys():
            a,b,o,u=other.get(i,[0,0,None,0])
            assert unmarked.get(i,[0,o])==[a,o] and marked.get(i,[0,o])==[b,o],(p,i)
            tested+=1
    print('Klasse 4, verglichene Eltern mit M2',tested)
    assert {p for p in req if len(p)==4}<=overlap
    union={p:v for p,v in rows.items() if len(p)<=3}
    union.update(high)
    assert union.keys()==set(profile(n))
    classes=[sums(union,c) for c in range(1,n+1)]
    assert tuple(a for a,b in classes)==KLASSEN[n]
    m=sum(b for a,b in classes[:3])
    lo=sum(b for a,b in classes[3:])
    plain=sum(a for a,b in classes)
    if n in B2:assert m+lo==B2[n]
    if n==10:assert plain==49487367289
    print('n',n,'Schnittmenge M1/M2',len(overlap),'Klasse 4',sum(len(p)==4 for p in overlap),
          'A',plain,'B1',m,'+',lo,'=',m+lo)
    return rows,union

if __name__=='__main__':
    assert __debug__
    for n in sys.argv[1:]:total(int(n))

"""Nur Extrapolation aus vorhandenen unmarkierten Zahlen und kleineren Markierungen."""
import csv
from collections import Counter
from fractions import Fraction
from plan import ref,liste,src,basis,out
def bestand():
    counts=ref()
    for c,*p,x in list(csv.reader((src/'Profile45.csv').open()))[1:]:
        q=''.join(p)
        assert len(q)==int(c)
        assert counts.setdefault(q,int(x))==int(x)
    for name in ['vier','vier_k5','vier_hoch','ketten','neon','drei_k4']:
        for row in list(csv.reader((basis/'ergebnisse'/f'{name}.csv').open(),delimiter=';'))[1:]:
            p,x=row[:2]
            if len(p.split(','))<4:continue
            q=p.replace(',','')
            assert counts.setdefault(q,int(x))==int(x),(name,p,x,counts[q])
    for n in (11,12):
        missing=[q for q in liste(n) if q not in counts]
        print('Referenz',n,'fehlend',missing)
        if n==11:
            for c,_,v in list(csv.reader((src/'Bilanz.csv').open()))[1:]:
                if int(c)>=4:assert sum(counts.get(q,0) for q in liste(n) if len(q)==int(c))==int(v)
        if n==12:assert not missing
    return counts

def estimate(n,limit,counts,base):
    sample={p:Fraction(b,a*((1<<int(p[0]))-1)) for i,p,a,b in base if i<=limit and a}
    def dist(p,q):
        # Gleicher d,e-Typ und gleiche Anzahl Schichten haben Vorrang bei der Schätzung.
        def typ(v):return (v[1]=='1',v[2]=='1')
        return (int(typ(p)!=typ(q)),abs(len(p)-len(q)),
                sum(abs(int(x)-int(y)) for x,y in zip(p[2:],q[2:])),
                abs(int(p[0])-int(q[0]))+abs(int(p[1])-int(q[1])))
    subtotal=Counter()
    for q in liste(n):
        if q[0]=='1':continue
        a=counts.get(q,0)
        if not a:continue
        mx=a*((1<<int(q[0]))-1)
        best=min(dist(p,q) for p in sample)
        neighbors=[s for p,s in sample.items() if dist(p,q)==best]
        subtotal['unten']+=a
        subtotal['oben']+=mx
        subtotal['Prognose']+=max(a,mx*sum(neighbors)/len(neighbors))
    print(n,limit,*(round(subtotal[k]) for k in ['unten','Prognose','oben']),
          'Ist',sum(b for i,p,a,b in base if n==i and p[0]!='1') or '-')
if __name__=='__main__':
    data=bestand()
    base=[(int(i),p.replace(',',''),int(a),int(b)) for i,c,p,a,b,*rest in list(csv.reader((out/'kontrolle.csv').open(),delimiter=';'))[1:]]
    print('n bis A Prognose Obergrenze')
    for n in (9,10,11,12):
        estimate(n,min(n-1,10),data,base)

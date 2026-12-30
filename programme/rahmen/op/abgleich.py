import csv,sys
from ausgabe import dataset,dir,Counter,Path
from collections import defaultdict
def main():
    c=dataset()
    me={}
    for (n,p,m,s,v),k in c.items():
        if n==10:
            key=(n,'H'+str(m.bit_length()-1)+' p='+str(p),s+'|'+v)
            assert key not in me
            me[key]=k
    assert len(me)==348
    got={};sums={}
    with open('ergebnisse/wirkung.csv') as f:
        rd=csv.reader(f,delimiter=';');next(rd)
        for n,t,s,k,*_ in rd:
            if int(n)!=10 or t.split(' ')[-1] not in {'p=3','p=5','p=7','p=17'}:continue
            if s=='SUMME':
                assert t not in sums
                sums[t]=int(k)
            else:
                key=int(n),t,s
                assert key not in got
                got[key]=int(k)
    mytotal=Counter()
    for (n,t,s),v in me.items():mytotal[t]+=v
    for k in sorted(me.keys()|got.keys()):
        if got.get(k)!=me.get(k):print('Einzeldifferenz',k,me.get(k),got.get(k))
    print('Summen',sorted(mytotal.items()))
    print('Fremdsummen',sorted(sums.items()))
    assert me==got and mytotal==sums
    print(len(me),'Einzelwerte und',len(sums),'Summen gleich')
    fn=Path('ergebnisse/rahmen.csv')
    old=fn.read_text().splitlines(keepends=True)
    # M7 und spätere Beiträge gehören nicht zum M6-Export.
    def m6(line):
        return line.startswith('10;H') and line.split(';')[1] in mytotal
    keep=[line for line in old if not m6(line)]
    assert all(line.split(';')[5].startswith('Operatorrahmen') for line in old if m6(line))
    if '--schreiben' in sys.argv and len(keep)==len(old):
        with fn.open('a') as f:
            for n,t,s in sorted(me):
                print(n,t,s,me[n,t,s],'bestätigt','Operatorrahmen Burnside M6 + wirkung',sep=';',file=f)
            for t,k in sorted(mytotal.items()):
                print(10,t,'SUMME',k,'bestätigt','Operatorrahmen Burnside M6 + wirkung',sep=';',file=f)
    if '--schreiben' in sys.argv or len(keep)!=len(old):
        r=fn.read_text().splitlines(keepends=True)
        assert keep==[line for line in r if not m6(line)]
        test={(int(n),t,s):int(k) for n,t,s,k,st,w in csv.reader(filter(m6,r),delimiter=';') if st=='bestätigt'}
        assert test==me|{(10,t,'SUMME'):k for t,k in mytotal.items()}
        assert len(r)==len(test)+len(keep)
        print('CSV geprüft, erhalten',len(keep)-1,'Zeilen, M6',len(test))
if __name__=='__main__':main()

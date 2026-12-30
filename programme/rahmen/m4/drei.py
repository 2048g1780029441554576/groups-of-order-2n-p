from pathlib import Path
import csv,sys
D=Path('daten/rahmen/m4')
M=Path('daten/marke')
B=Path('basis4096/basis2048')
rows={}
for o,d,e,h,v in list(csv.reader((B/'Klasse3.csv').open()))[1:]:
    n=int(o).bit_length()-1
    if n<=10 and int(d)+int(e)<=8:rows[d+e+h]=int(v)
if len(sys.argv)==1:
    with (D/'hoch_plan').open('w') as f:
        for q,a in rows.items():print(q,a,file=f)
else:
    for n in map(int,sys.argv[1:]):
        pths=['dual','e_eins','eltern','tafel','zwei','omega']
        cmp={}
        for path in pths:
            file=M/f'{path}.{n}'
            for l in file.read_text().splitlines():
                p,a,b=l.split()
                cmp.setdefault(p.replace(',',''),[]).append((int(a),int(b)))
        tests=0
        for p,a in rows.items():
            if sum(map(int,p))!=n:continue
            q,x,y,*_=(D/f'hoch_d_{p}.txt').read_text().split()
            assert p==q and a==int(x) and len(cmp[p])>=2 and set(cmp[p])=={(a,int(y))},(p,a,x,y,cmp[p])
            if p[2]!='1':
                parents={}
                for l in (D/f'hoch_d_{p}.log').read_text().splitlines():
                    j,i,o,x,y,*_=l.split()
                    assert int(x)%int(o)==int(y)%int(o)==0
                    parents[i]=int(x)//int(o),int(y)//int(o)
                for path in ['eltern','tafel']:
                    other={i:(int(x),int(y)) for d,e,h,i,x,y in (s.split() for s in (M/f'{path}_{n}_s1.txt').read_text().splitlines()) if d+e+h==p}
                    assert other==parents
                tests+=len(parents)
        print(n,sum(sum(map(int,p))==n for p in rows),tests,flush=True)

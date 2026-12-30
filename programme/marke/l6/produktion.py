"""Audit der vorhandenen p=3-Teile. Keine Schreibzugriffe auf Weg A."""
from pathlib import Path
from collections import Counter
import csv,re,subprocess,sys
assert __debug__
P=Path(__file__).resolve().parent
R=P.parents[2]
D=R/'daten/marke/l6'
A=D/'test/programme/wirkung'
W=D/'test/daten/wirkung/n11'
W.mkdir(exist_ok=True)
O=R/'daten/wirkung/n11'
spec=[{2:1,3:1,4:1,5:1,6:8,7:12,8:8,9:1,10:1,11:1},
      {2:1,3:1,4:1,5:8,6:60,7:8,8:4,9:1,10:1}]
def parse(s,j,d):
    values=Counter()
    for line in s.splitlines():
        if line.startswith('#'):continue
        o,h,u,v,x=line.split(';')
        l=tuple(map(int,u.split(',')))
        f=tuple(map(int,v.split(',')))
        n=sum(l)+j
        assert int(o)==3<<n and n<=11 and h==f'H{1<<j}'
        assert len(l)==len(f) and all(0<=a<=b for a,b in zip(f,l)) and f[0]<l[0]
        if d:assert l[0]==d
        assert (n,u,v) not in values and int(x)>0
        values[n,u,v]=int(x)
    return values
def py(name,*args):
    return subprocess.check_output([sys.executable,'-B',name+'.py',*args],cwd=A,text=True)
for j in (0,1):
    label=f'p3_j{j}'
    files={O/f'w_{label}_d{d}_{k}_{t}.txt' for d,t in spec[j].items() for k in range(t)}
    assert files==set(O.glob(f'w_{label}_*.txt'))
    real=Counter()
    built=selected=0
    for d,t in spec[j].items():
        plan=subprocess.check_output([P/'nummern','3',str(j),'11','300000',str(d),'0',str(t)],text=True)
        (D/f'plan_{j}_{d}.txt').write_text(plan)
        lower=parse(plan,j,d)
        count=Counter()
        for k,e,b in re.findall(r'^# PLAN (\d+) (\d+) (\d+)$',plan,re.M):
            count[int(k),int(e)]=int(b)
        targets=Counter()
        for (n,u,v),x in lower.items():
            if ',' in u:targets[int(u.split(',')[1])]+=x
        assert targets==Counter({e:sum(count[k,e] for k in range(t)) for e in range(1,11)})
        real+=lower
        for k in range(t):
            fn=O/f'w_{label}_d{d}_{k}_{t}.txt'
            s=fn.read_text()
            a=re.findall(r'^# GEBAUT (\d+) TEIL (\d+)/(\d+) D (\d+)$',s,re.M)
            assert len(a)==1 and tuple(map(int,a[0][1:]))==(k,t,d)
            assert re.findall(r'\|N\|=2\^(\d+)',s)==[str(11-j)] and 'OFFEN' not in s
            val=parse(s,j,d)
            assert Counter({key:n for key,n in val.items() if key[1].count(',')<2})==lower
            records=re.findall(r'^# KIND (\d+),(\d+) (\d+)$',s,re.M)
            b={int(e):int(x) for u,e,x in records if int(u)==d}
            assert len(b)==len(records)
            assert b=={e:count[k,e] for e in range(1,11) if count[k,e]},(j,d,k,b,count)
            high=Counter({key:n for key,n in val.items() if key[1].count(',')>=2})
            real+=high
            g=int(a[0][0])
            assert g==sum(b.values())+sum(n for (i,u,v),n in high.items() if i<11),(g,j,d,k)
            built+=g
            selected+=sum(b.values())
            totals=Counter()
            for (i,u,v),x in val.items():totals[i]+=x
            assert totals==Counter({int(i):int(x) for i,o,h,x in re.findall(r'^# n=(\d+) Ordnung (\d+): Summe H(\d+) = (\d+)$',s,re.M)})
        print(j,d,t,sum(targets.values()),'KIND und GEBAUT in jedem Teil richtig',flush=True)
    s=py('teile11',*sorted(files))
    assert parse(s,j,0)==real
    assert s==(O/f'zus_{label}.txt').read_text()
    (W/f'zus_{label}.txt').write_text(s)
    c=(O/f'klasse2_{label}.txt').read_text()
    (W/f'klasse2_{label}.txt').write_text(c)
    ck=parse(c,j,0)
    assert all(n==11 and u.count(',')==1 for n,u,v in ck)
    real+=ck
    print(py('zusammen11','3',str(j),'11').strip())
    assert (O/f'ergebnis_{label}.txt').read_bytes()==(W/f'ergebnis_{label}.txt').read_bytes()
    target=Counter({key:n for key,n in real.items() if key[0]==11})
    ref=Counter()
    with (R/'ergebnisse/wirkung11.csv').open() as f:
        for r in csv.DictReader(f,delimiter=';'):
            if r['Teil']!=f'H{j} p=3' or r['Profil']=='SUMME':continue
            u,v=r['Profil'].split('|')
            assert (11,u,v) not in ref
            ref[11,u,v]=int(r['Anzahl'])
    assert ref==target,(ref-target,target-ref)
    print('J',j,'Dateien',len(files),'ausgewählt',selected,'gebaut',built,'Klasse zwei',len(ck),sum(ck.values()),'Vorstufe',sum(x for (n,u,v),x in real.items() if n==10))

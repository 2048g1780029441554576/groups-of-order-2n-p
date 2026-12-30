"""Einzelne reale Teildateien aus anderen Parametern verwenden, ohne eine Zeile zu bearbeiten."""
from pathlib import Path
import subprocess,sys
P=Path(__file__).resolve().parent
D=P.parents[2]/'daten/marke/l6'
A=D/'test/programme/wirkung'
W=D/'test/daten/wirkung/n7'
def call(*args,ok=True):
    r=subprocess.run(list(map(str,args)),cwd=A,text=True,capture_output=True)
    assert (r.returncode==0)==ok,(r.args,r.stderr)
    return r.stdout
def join(paths,ok=True):
    return call(sys.executable,'-B','teile11.py',*paths,ok=ok)
def result(tag,paths):
    s=join(paths)
    (W/'zus_p3_j1.txt').write_text(s)
    r=call(sys.executable,'-B','zusammen11.py',3,1,7)
    print(tag)
    print([line for line in s.splitlines() if ';4,1,1;' in line or line.startswith('#')])
    print(r.strip())
    (D/(tag+'.txt')).write_text(s+r)
    return int(r.split('Summe ')[1].split(' ')[0])
def part(th=300000):
    return [D/f'teil_3_1_{d}_{k}_3_{th}_0.txt' for d in range(2,7) for k in range(3)]
(W/'klasse2_p3_j1.txt').write_text((D/'k2_3_1_7.txt').read_text())
a=part();b=part(0)
assert result('normal',a)==result('leiter',b)==536
join(a[1:],ok=False)
join(a+[a[0]],ok=False)
join(a[:-3],ok=False)
print('Negativkontrolle: fehlendes k, doppeltes k und fehlendes d erkannt')
assert result('gemischt',a[:6]+b[6:7]+a[7:])==504
probe=D/'stichprobe.txt'
probe.write_text(call(P/'wirkung11',3,1,7,300000,4,0,3,200))
assert result('probe_im_lauf',a[:6]+[probe]+a[7:])==494
(W/'klasse2_p3_j1.txt').write_text('# keine Zeilen\n')
assert result('klasse2_leer',a)==131
(W/'klasse2_p3_j1.txt').write_text((D/'k2_3_1_7.txt').read_text())
only=D/'ohne_d.txt'
only.write_text(call(P/'wirkung11',3,1,7))
print('D=0 mit D=4 durch teile11 akzeptiert',join([only]+a[6:9]).splitlines()[-1])
join([],ok=False)
assert result('normal',a)==536

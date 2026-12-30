"""Vergleiche jeden ausgewählten Block mit der ungebündelten Fassung."""
import subprocess
from collections import Counter
from summen import D,P,exact,vec
import sys

def compare(profile,number):
    logfile=D/'journal.11.3.2.3.10'
    target=Counter(); hits=0
    with logfile.open() as f:
        for line in f:
            if not line.startswith(f'{profile} {number} ') or not line.endswith(' OK\n'):continue
            w=line.split();den=int(w[7]);hits+=1
            assert w[2]=='0' and w[3]==w[6]
            for item in w[12+len(profile):-1]:
                key,value=item.split(':')
                assert int(value)%den==0
                target[vec(key)]+=int(value)//den
    assert hits==1
    run=subprocess.run([P/'vergleich','11','11','3','2','3','3','20851',number,profile],check=True,text=True,capture_output=True)
    got={}
    for line in run.stdout.splitlines():
        n,p,m,s,v,z=line.split()
        assert (n,p,m,s)==('11','3','2',vec(profile)) and v not in got
        got[v]=int(z)
    exact(got,dict(target))
    print(profile,number,run.stderr.splitlines()[-1],'identisch',flush=True)

for task in sys.argv[1:]:
    compare(*task.split('/'))

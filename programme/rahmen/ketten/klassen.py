"""Eingabeformat der Fallprogramme, erzeugt aus rationalen Normalformen."""
import sys, subprocess
from math import prod
from collections import defaultdict
upper=int(sys.argv[1])
m=defaultdict(list); w=defaultdict(list)
for row in subprocess.check_output([sys.executable,'-B','programme/drei/gl.py',str(upper)],cwd='basis4096',text=True).splitlines():
    d,a,b,*_=map(int,row.split())
    m[d].append([(b>>(j*d))%(1<<d) for j in range(d)])
    w[d].append(a)
for d in range(upper+1):
    assert sum(w[d])==prod(2**d-2**j for j in range(d))
    print(f'def matrices{d} := {m[d]}\ndef weights{d} := {w[d]}')

from pathlib import Path
import sys
sys.path.insert(0,'basis4096')
from profile import profile
for n in range(6,12):
    plan=[p for p in profile(n) if len(p)>=4 and p[1]>=2]
    with open(f'daten/marke/m5/plan{n}','w') as f:
        for p in plan:print(''.join(map(str,p)),'-',file=f)
    with open(f'daten/marke/m5/planfrei{n}','w') as f:
        for p in profile(n):
            if len(p)==3 and min(p[1:])>=2:print(''.join(map(str,p)),file=f)

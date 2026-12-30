"""Aufteilung des speicherintensiven ANUPQ-Profils, einzeln fortsetzbar."""
import sys
from m3_an import *
s='6211'
resource.setrlimit(resource.RLIMIT_CORE,(0,0))
if sys.argv[1]=='rest':
    ids=[i for i in eltern[s[:2]] if i not in read(s) and i!=55626]
    m=int(os.environ['JOBS'])
    print('Rest',ids,flush=True)
    with concurrent.futures.ThreadPoolExecutor(m) as ex:
        list(ex.map(run,[(j,[(s,ids[j::m])]) for j in range(m) if ids[j::m]]))
    print(verify(s,True))
elif sys.argv[1]=='probe':
    lines=(A/'gross.log').read_text().splitlines()
    assert len(lines)==2 and lines[0].startswith('OK 55626 ') and lines[1]=='Ende'
    _,idx,*a=lines[0].split()
    assert len(a)==8 and a[1:4]==['0']*3
    if int(idx) not in read(s):
        with (A/(s+'.txt')).open('a') as f:print(idx,*a[-4:],file=f)
    print(verify(s,False))
else:raise ValueError()

"""Erneute Rechnung mit K4_CHECK, je Profil und Eltern-ID."""
from lauf import D,call,check_chunks
from pruefen import read
import sys
for arg in sys.argv[1:]:
    n=int(arg)
    data=read('vier',n)
    codes=[''.join(map(str,p)) for p in data]
    if not codes:continue
    prefix=D/'test_'
    lines,_=call('k4_check',[0,prefix,*codes],str(n),True)
    assert [l.split()[0] for l in lines]==codes
    for line in lines:
        c,num,taken,total,parts,*_=line.split()
        assert taken==total and int(num)==data[tuple(map(int,c))][1]
        check_chunks(str(prefix)+c,int(total),int(parts),int(num))
        assert (D/f'test_{c}.eltern').read_bytes()==(D/f'k4_1_{c}.eltern').read_bytes()
    print(n,len(lines),'Profile, alle markierten Elternwerte stimmen',flush=True)

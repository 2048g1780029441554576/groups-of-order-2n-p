"""Prüfe die Journale am jeweiligen Laufort und gib die positiven Fixpunktzahlen aus."""
from pathlib import Path
from contextlib import redirect_stdout
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'l3'))
from summen import journal, read, merge, D
n=int(sys.argv[1])
with redirect_stdout(sys.stderr):
    a=merge(read(D/f'zwei{n}',D/f'rang{n}'),journal(n,1,3,10),journal(n,2,3,10))
for (i,p,m,s,v),z in sorted(a.items()):
    print(i,p,m,s,v,z)

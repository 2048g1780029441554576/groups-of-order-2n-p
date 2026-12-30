#!/bin/bash
# Zusatztest nur für den von op bearbeiteten Teil b0, p=3.
set -euo pipefail
p=programme/rahmen/l3
d=daten/rahmen/l3
bash "$p/bau.sh" wechsel -DWECHSEL
for n in 8 10 11; do
    lo=2
    if [[ $n = 11 ]]; then lo=11;fi
    /usr/bin/time -f "%U_%S_%e_%M" "$p/wechsel" "$lo" "$n" 3 1 3 10 >"$d/wechsel$n" 2>"$d/wechsel$n.log"
    python3 -B - "$n" <<'PY'
import sys
sys.path.insert(0,'programme/rahmen/l3')
from summen import read,journal,D,R,exact
n=int(sys.argv[1])
ref=journal(11,1,3,10) if n==11 else {k:z for k,z in read(R/'klein9',R/'h30').items() if k[0]<=n and k[1:3]==(3,1)}
exact(read(D/f'wechsel{n}'),ref)
print('Basiswechsel',n,len(ref),'Zeilen OK')
PY
    tail -1 "$d/wechsel$n.log"
done

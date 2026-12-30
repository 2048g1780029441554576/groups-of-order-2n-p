#!/bin/bash
# Vollständiger zweiter Durchgang des Hauptwegs mit anderen Basen und Pivots.
# Der unabhängige Gegenweg bleibt ANUPQ bzw. Ketten.
set -euo pipefail
p=programme/rahmen
d=daten/rahmen
zeit(){
    local name=$1
    shift
    /usr/bin/time -f "%U %S %e %M" -o "$d/wechsel.$name.zeit" "$@"
}
python3 -B "$p/plan.py" 4 10
zeit bau g++ -O3 -march=native -std=c++20 -fopenmp -DCOMPLETE -DWECHSEL "$p/vier/hoch.cpp" -o "$p/wechsel.bin"
zeit probe "$p/wechsel.bin" pilot all 2 3 >"$d/wechsel.probe"
for n in 4 5 6 7 8 9 10; do
    profiles=$(PYTHONPATH="$p" python3 -B -c "from plan import liste; print(*liste($n))")
    zeit "$n" "$p/wechsel.bin" hoch_w_ "$profiles" >"$d/wechsel.$n.txt"
    python3 -B - "$n" <<'PY'
import sys
sys.path.insert(0,'programme/rahmen')
from plan import liste,out
n=int(sys.argv[1])
def werte(file):
    a={}
    for line in file.read_text().splitlines():
        j,i,o,x,y,*_=line.split()
        assert i not in a and int(x)%int(o)==int(y)%int(o)==0
        a[i]=(j,o,x,y)
    return a
count=0
for p in liste(n):
    ref=werte(out/f'hoch_m_{p}.log')
    assert ref==werte(out/f'hoch_w_{p}.log'),p
    def summen(t):
        q,x,y,soll,gesamt,benutzt,*_=(out/f'hoch_{t}_{p}.txt').read_text().split()
        # Beim ersten Lauf waren noch nicht alle externen Sollwerte eingetroffen.
        assert q==p and soll in ('-',x)
        return x,y,gesamt,benutzt
    assert summen('m')==summen('w'),p
    count+=len(ref)
print(n,len(liste(n)),count,'Elternbeiträge stimmen überein')
PY
done

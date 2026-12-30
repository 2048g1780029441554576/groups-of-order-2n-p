#!/bin/bash
# Nach Bau von op und rang. Vollständiger Lauf bis einschließlich n=10.
# Empfohlen über ./rechne 4 4 bash programme/rahmen/op/pruefen.sh
set -euo pipefail
p=programme/rahmen/op
d=daten/rahmen/op
calc(){
    local datei=$1
    shift
    /usr/bin/time -f "%U_%S_%e_%M" "$@" >"$d/$datei.neu" 2>"$d/$datei.neu.log"
    cmp "$d/$datei" "$d/$datei.neu"
}
python3 -B "$p/zwei.py" 2 9 klein2.neu
cmp "$d/klein2" "$d/klein2.neu"
calc klein9 "$p/op" 2 9 0 0 2 9
python3 -B "$p/eich.py" 9 alle klein2.neu klein9.neu
python3 -B "$p/kontrolle.py"
calc r9 "$p/rang" 2 9
python3 -B "$p/rangtest.py" 9 r9.neu
python3 -B "$p/zwei.py" 10 10 gross2.neu
cmp "$d/gross2" "$d/gross2.neu"
calc h30 "$p/op" 10 10 3 1 3 9
calc h31 "$p/op" 10 10 3 2 2 9
for prime in 5 7 17; do calc "h$prime" "$p/op" 10 10 "$prime" 0 2 9;done
calc r10 "$p/rang" 10 10
python3 -B "$p/rangtest.py" 10 r9.neu r10.neu
python3 -B "$p/abgleich.py"

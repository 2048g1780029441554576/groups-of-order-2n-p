#!/bin/bash
# Aus der Projektwurzel über ./rechne 4 4 bash programme/rahmen/l3/eichen.sh
set -euo pipefail
unset PROBE
p=programme/rahmen/l3
d=daten/rahmen/l3
mkdir -p "$d"
for part in norm dir; do bash "$p/eingang.sh" "$part"; done
for part in op rang lauf; do bash "$p/bau.sh" "$part"; done
bash "$p/bau.sh" vergleich -DVERGLEICH
g++ -O3 -march=native -Wall -std=c++20 -fopenmp "$p/quadtest.cpp" -o "$p/quadtest"
"$p/quadtest" 10000
python3 -B "$p/zwei.py" 2 10 zwei10
calc(){
    local datei=$1
    shift
    /usr/bin/time -f "%U_%S_%e_%M" "$@" >"$d/$datei" 2>"$d/$datei.log"
}
calc rang10 "$p/rang" 2 10
calc klein9 "$p/op" 2 9 0 0 2 9
calc einzel "$p/vergleich" 2 9 0 0 2 9
cmp "$d/einzel" "$d/klein9"
calc klasse2 "$p/op" 10 10 0 0 2 2
for q in 5 7 17; do calc "h$q" "$p/op" 10 10 "$q" 0 2 10; done
for m in 1 2; do bash "$p/start.sh" 10 3 "$m" 3 10; done
python3 -B "$p/grenzen.py"
python3 -B "$p/summen.py" | tee "$d/eichung"

#!/bin/bash
set -euo pipefail
p=programme/rahmen
d=daten/rahmen
python3 -B "$p/plan.py" 4 10
bash "$p/build.sh" hoch_klassen hoch_masse
check(){
    /usr/bin/time -f "%U %S %e %M" -o "$d/$1.probe.zeit" "$p/$1.bin" "$2" >"$d/$1.probe"
    /usr/bin/time -f "%U %S %e %M" -o "$d/$1.zeit" "$p/$1.bin" >"$d/$1.txt"
}
check hoch_klassen 1 & a=$!
check hoch_masse 30 & b=$!
wait "$a";wait "$b"

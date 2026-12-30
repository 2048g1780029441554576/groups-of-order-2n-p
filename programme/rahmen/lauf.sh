#!/bin/bash
set -euo pipefail
p=programme/rahmen
d=daten/rahmen
lo=$1; hi=$2
python3 -B "$p/plan.py" "$lo" "$hi"
test "$JOBS" -ge 3
export OMP_NUM_THREADS=1
run(){
  /usr/bin/time -f "$1 %U %S %e %M" -o "$d/$1.$lo-$hi.zeit" "$p/$1.bin" "$2" all >"$d/$1.$lo-$hi.txt"
}
run vier v_ & a=$!
if [[ -s "$d/k5_plan" ]]; then run k5_main k_ & b=$!; fi
export OMP_NUM_THREADS=$((JOBS-2))
run hoch hoch_m_ & c=$!
rc=0
for id in "$a" ${b:-} "$c"; do wait "$id" || rc=1; done
exit "$rc"

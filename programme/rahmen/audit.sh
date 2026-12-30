#!/bin/bash
set -euo pipefail
p=programme/rahmen
d=daten/rahmen
/usr/bin/time -f "%U %S %e %M" -o "$d/audit.bau.zeit" g++ -O2 -march=native -std=c++20 -fopenmp -DTEST -DWECHSEL -fsanitize=undefined,bounds -fno-sanitize-recover=all "$p/vier/hoch.cpp" -o "$p/audit"
for a in 2111 all; do
  /usr/bin/time -f "%U %S %e %M" -o "$d/audit.$a.zeit" "$p/audit" pilot "$a" 1 1 >"$d/audit.$a.log"
done

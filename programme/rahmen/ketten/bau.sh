#!/bin/bash
set -euo pipefail
p=programme/rahmen/ketten
python3 -B "$p/klassen.py" 7 >daten/rahmen/vertreter.txt
for f in fall1 fall2 kern3; do
  /usr/bin/time -f "$f %U %S %e %M" g++ -O3 -march=native -std=c++20 -fopenmp -ftrapv -fsanitize=shift -fno-sanitize-recover=all "$p/$f.cpp" -o "$p/$f" &
done
for pid in $(jobs -p); do wait "$pid"; done

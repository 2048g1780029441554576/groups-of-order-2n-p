#!/bin/bash
set -euo pipefail
p=programme/rahmen
for f in "$@"; do
  /usr/bin/time -f "$f %U %S %e %M" g++ -O3 -march=native -Wall -std=c++20 -fopenmp -DCOMPLETE "$p/vier/$f.cpp" -o "$p/$f.bin" &
done
for pid in $(jobs -p); do wait "$pid"; done

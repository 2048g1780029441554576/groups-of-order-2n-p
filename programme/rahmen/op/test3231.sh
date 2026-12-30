#!/bin/bash
# Regression der Fixraumberechnung auf einer Zwischenschicht, n=10.
set -euo pipefail
p=programme/rahmen/op
d=daten/rahmen/op
for art in normal wechsel; do
    opts=()
    if [[ $art == wechsel ]]; then opts+=(-DWECHSEL);fi
    g++ -DDEBUG_OP -DKONTROLLE -O1 -march=native -std=c++20 -fopenmp "${opts[@]}" "$p/op.cpp" -o "$p/audit3231"
    "$p/audit3231" 10 10 3 2 4 4 1 0 3231 >"$d/regression.$art" 2>"$d/regression.$art.log"
    grep -Fx '10 3 2 3,2,3,1 1,0,1,1 40' "$d/regression.$art"
done
cmp "$d/regression.normal" "$d/regression.wechsel"

#!/bin/bash
set -euo pipefail
p=programme/rahmen/l3
d=daten/rahmen/l3
gmp=$HOME/.local/share/gruppen-lean/ketten/gap/gmp/usr
lib=$gmp/lib/x86_64-linux-gnu
opts=(-std=c++20 -march=native -fopenmp -O2 -fsanitize=undefined -fno-sanitize-recover=all)
g++ "${opts[@]}" -I"$gmp/include" -I"$gmp/include/x86_64-linux-gnu" "$p/rang.cpp" -o "$p/rangtest" "$lib/libgmpxx.a" "$lib/libgmp.a"
for x in 7 10 11; do
    case $x in
        7) args=(2 7); ref=r7;;
        10) args=(2 10); ref=rang10;;
        11) args=(11 11 3); ref=rang11;;
    esac
    /usr/bin/time -f "%U_%S_%e_%M" "$p/rangtest" "${args[@]}" >"$d/test.$ref" 2>"$d/test.$ref.log"
    cmp "$d/test.$ref" "$d/$ref"
    tail -1 "$d/test.$ref.log"
done

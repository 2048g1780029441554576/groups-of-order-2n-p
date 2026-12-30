#!/bin/bash
set -eu
cd programme/rahmen/l3
flags=(-O3 -march=native -Wall -std=c++20 -fopenmp)
case $1 in
 lauf) g++ "${flags[@]}" lauf.cpp -o lauf ;;
 rang)
  gmp=$HOME/.local/share/gruppen-lean/ketten/gap/gmp/usr
  lib=$gmp/lib/x86_64-linux-gnu
  g++ "${flags[@]}" -I"$gmp/include" -I"$gmp/include/x86_64-linux-gnu" -o rang rang.cpp "$lib/libgmpxx.a" "$lib/libgmp.a" ;;
 *) out=$1; shift; g++ "${flags[@]}" "$@" op.cpp -o "$out";;
esac

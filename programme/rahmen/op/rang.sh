#!/bin/bash
set -eu
cd programme/rahmen/op
gmp=$HOME/.local/share/gruppen-lean/ketten/gap/gmp/usr
lib=$gmp/lib/x86_64-linux-gnu
g++ -O3 -march=native -Wall -std=c++20 -fopenmp -I"$gmp/include" -I"$gmp/include/x86_64-linux-gnu" -o rang rang.cpp "$lib/libgmpxx.a" "$lib/libgmp.a"

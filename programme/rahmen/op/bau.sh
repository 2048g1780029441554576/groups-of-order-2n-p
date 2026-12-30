#!/bin/bash
set -eu
cd programme/rahmen/op
opts=()
out=op
if [[ ${1:-} == wechsel ]]; then opts+=(-DWECHSEL);out=wechsel;fi
g++ -std=c++20 -O3 -march=native -Wall -fopenmp -g "${opts[@]}" op.cpp -o "$out"

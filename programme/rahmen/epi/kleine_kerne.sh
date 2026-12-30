#!/bin/bash
set -eu
p=programme/rahmen/epi
d=daten/rahmen/kern
block(){
    if ! grep -qs "^OK $1 $3 " "$d/k$1.$2-$3.txt";then
        bash "$p/kern.sh" "$1" "$2" "$3"
    fi
}
block 0 1 1
block 1 1 1
block 2 1 1
block 2 2 2
block 3 1 5
block 4 1 1
block 4 2 14
block 5 1 4
block 5 5 51
block 6 1 4
block 6 5 100
block 6 101 190
block 6 191 267
python3 -B "$p/kerntest.py" 0 1 2 3 4 5 6

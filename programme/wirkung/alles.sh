#!/bin/bash
# Alle Eichungen: alles.sh [NMAX] ; beide inneren Verfahren (Leiter-Schwelle 0 und 300000) müssen gleich sein.
cd "$(dirname "$0")"; W=../../daten/wirkung; N=${1:-9}
for pj in "3 0" "3 1" "5 0" "5 1" "5 2" "7 0" "7 1" "11 0" "13 0" "17 0" "17 1" "17 2" "31 0" "31 1" "73 0" "127 0" "127 1"; do set -- $pj
 for L in 300000 0; do ../../rechne 4 6 ./wirkung $1 $2 $N $L > $W/a${L}_p$1_j$2_n$N.txt || echo "FEHLER $pj $L"; done
 cmp $W/a0_p$1_j$2_n$N.txt $W/a300000_p$1_j$2_n$N.txt && echo "-- p=$1 j=$2: beide Verfahren gleich"; python3 eichen.py $1 $2 $W/a0_p$1_j$2_n$N.txt; grep '^# n' $W/a0_p$1_j$2_n$N.txt | tail -3; done

#!/bin/bash
# lauf11.sh P J N "d:T d:T ..." PROZESSE : rechnet wirkung11 in Teilen nach daten/wirkung/n<N>/ ; vorhandene vollständige Teile werden übersprungen (Wiedereinstieg = noch einmal aufrufen).
cd "$(dirname "$0")"; P=$1;J=$2;N=$3;W=../../daten/wirkung/n$N; mkdir -p $W
teil(){ f=$W/w_p$1_j$2_d$4_$5_$6; [ -s $f.txt ] && grep -q '^# GEBAUT' $f.txt && exit 0; a=$(date +%s.%N)
 ./wirkung11 $1 $2 $3 300000 $4 $5 $6 > $f.tmp 2> $f.log || { echo "FEHLER $f: $(tail -1 $f.log)"; exit 1; }; mv $f.tmp $f.txt; echo "$(date +%H:%M:%S) $f $(echo "$(date +%s.%N)-$a"|bc) s" >> $W/zeiten_p$1_j$2.txt; }
export -f teil; export W
for x in $4; do d=${x%:*};T=${x#*:}; for((k=0;k<T;k++));do echo "$P $J $N $d $k $T"; done; done | ../../rechne $5 8 xargs -P$5 -L1 bash -c 'teil "$@"' _
echo "p=$P j=$J n=$N fertig, Fehler: $(ls $W/*.tmp 2>/dev/null | wc -l)"

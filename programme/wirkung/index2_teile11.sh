#!/bin/bash
# index2_teile11.sh M "d:T ..." PROZESSE : zweiter Weg für b_1(M+1,3): alle Gruppen L=(N,sigma), |N|=2^M (wirkung11_export) -> Gruppen vom Index 2 (index2_zaehl11), summiert nach Profil;feste Punkte.
# Ausgabe daten/wirkung/n<M+1>/i2_d<d>_<K>_<T>.txt mit Zeilen Profil;feste Punkte;Zahl der L;Zahl der G. Fertige Teile werden übersprungen.
cd "$(dirname "$0")"; export W=../../daten/wirkung/n$(($1+1)) M=$1; mkdir -p $W
teil(){ set -o pipefail; export OMP_NUM_THREADS=1; f=$W/i2_d$1_$2_$3; [ -s $f.txt ] && exit 0; a=$(date +%s.%N)
 ./wirkung11_export 3 0 $M 300000 $1 $2 $3 2>$f.log | ./index2_zaehl11 2>>$f.log | awk -F';' '{n[$3";"$4]++;s[$3";"$4]+=$5}END{for(k in n)printf "%s;%.0f;%.0f\n",k,n[k],s[k];print "# ENDE",NR}' > $f.tmp || { echo "FEHLER $f: $(grep -v ' von ' $f.log | tail -n 1)"; exit 1; }
 grep -q "^# GEBAUT" $f.log && mv $f.tmp $f.txt && rm $f.log; echo "$(date +%H:%M:%S) $f $(echo "$(date +%s.%N)-$a"|bc) s" >> $W/zeiten_i2.txt; }
export -f teil
for x in $2; do d=${x%:*};T=${x#*:}; for((k=0;k<T;k++));do echo "$d $k $T"; done; done | ../../rechne $3 8 xargs -P$3 -L1 bash -c 'teil "$@"' _

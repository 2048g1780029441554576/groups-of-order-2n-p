#!/bin/bash
# k2_eich.sh P J M DATEI : klasse2_hj.py gegen die Klasse-2-Zeilen einer Ausgabe von wirkung
W=../../daten/wirkung;cd "$(dirname "$0")";f=$W/k2/p$1_j$2_M$3.txt;[ -s $f ] || ../../rechne 1 3 python3 klasse2_hj.py $1 $2 $3 > $f || { rm -f $f; echo "p=$1 j=$2 M=$3 ABBRUCH"; exit 1; }
o=$(($1<<($3+$2)));a=$(grep "^$o;H[0-9]*;[0-9]*,[0-9]*;" $4 | sort | md5sum);b=$(grep -v "#" $f | sort | md5sum);[ "$a" = "$b" ] && echo "p=$1 j=$2 |N|=2^$3 Ordnung $o: gleich, $(grep -vc '#' $f) Zeilen, $(tail -1 $f | sed 's/.*: //')" || echo "p=$1 j=$2 M=$3 UNGLEICH"

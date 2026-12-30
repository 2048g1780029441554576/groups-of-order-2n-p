#!/bin/bash
# index2_export.sh ORD TEILE [VON BIS] : Export in TEILE parallelen GAP-Prozessen; ohne VON BIS werden alle Gruppen der Ordnung ORD auf Teil H0 geprüft
cd "$(dirname "$0")/../../daten/wirkung/index2_L"; O=$1;T=$2;V=$3;B=$4; G=~/.local/share/gruppen-lean/ketten/gap/gaprun
if [ -n "$V" ]; then seq $V $B > ids_$O; else
cat > ids_$O.g <<E
p:=Maximum(PrimeDivisors($O));; for i in [1..NrSmallGroups($O)] do G:=SmallGroup($O,i); if IsNormal(G,SylowSubgroup(G,2)) and not IsNormal(G,SylowSubgroup(G,p)) then Print(i,"\n"); fi; od; QUIT;
E
~/Gruppen2np/rechne 1 3 $G -q ids_$O.g </dev/null 2>/dev/null > ids_$O; rm ids_$O.g; fi
for((k=0;k<T;k++));do f=L_${O}_$k; rm -f $f.txt; echo "AUS:=\"$PWD/$f.txt\";;ORD:=$O;;IDS:=[$(awk -v k=$k -v t=$T 'NR%t==k' ids_$O | paste -sd,)];;SizeScreen([4096,24]);;Read(\"./programme/wirkung/index2_export.g\");" > $f.g
 ~/Gruppen2np/rechne 1 2 $G -q $f.g </dev/null > $f.log 2>&1 & done; wait
for((k=0;k<T;k++));do tail -1 L_${O}_$k.txt | grep -q ENDE || echo "Teil $k unvollständig"; done; cat L_${O}_?.txt | grep -v ENDE | sort -n > L_$O.txt; echo "$O: $(wc -l < ids_$O) Gruppen, $(wc -l < L_$O.txt) exportiert"

#!/bin/bash
# Aufruf aus der Projektwurzel über ./rechne 1 3 bash programme/rahmen/op/eingang.sh
# Die drei vorbereiteten Dateien paar.1 bis paar.3 sind bereits vorhanden.
set -euo pipefail
p=programme/rahmen/op
d=daten/rahmen/op
gap="$HOME/.local/share/gruppen-lean/ketten/gap/gaprun"
mkdir -p "$d"
gapfile(){
    "$gap" -q -A -T "$p/$1.g" </dev/null >"$d/$1.neu.log" 2>&1
    if grep -q '^Error' "$d/$1.neu.log"; then cat "$d/$1.neu.log";exit 1;fi
}
gapfile daten
for a in filter gen; do
    g++ -std=c++20 -O3 -march=native -Wall "$p/$a.cpp" -o "$p/$a"
done
"$p/filter" <basis4096/basis2048/eltern/klein.txt >"$d/q8"
for i in 0 1 2; do "$p/filter" 3 "$i" <"$d/daten.txt" >"$d/q9.$i";done
cat "$d/q8" "$d"/q9.[012] >"$d/qs"
"$p/gen" <"$d/qs" >"$d/alle"
for i in 1 2 3; do
    sed -n "${i}~3p" "$d/alle" >"$d/ein.$i"
    TEIL=$i gapfile paare
    [[ $(grep -c '^E ' "$d/paar.$i") == $(wc -l <"$d/ein.$i") ]]
done
python3 -B "$p/module.py" 9
gapfile norm
python3 -B "$p/direkt.py" 10
gapfile dir

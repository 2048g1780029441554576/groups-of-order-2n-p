#!/bin/bash
# ./rechne 4 4 bash programme/rahmen/l3/weiter.sh nach der Eichung.
# Verwendet die Journale weiter. Keine Ergebnisse aus anderen Wegen für n=11.
set -euo pipefail
p=programme/rahmen/l3
d=daten/rahmen/l3
unset PROBE
python3 -B "$p/summen.py"
python3 -B "$p/zwei.py" 11 11 zwei11 3
"$p/rang" 11 11 3 >"$d/rang11" 2>"$d/rang11.weiter.log"
for m in 1 2; do bash "$p/start.sh" 11 3 "$m" 3 10; done
python3 -B "$p/export.py" | tee "$d/export.weiter.log"

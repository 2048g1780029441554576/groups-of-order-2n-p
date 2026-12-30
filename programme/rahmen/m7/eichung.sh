#!/bin/bash
set -euo pipefail
d=daten/rahmen/m7
gap="$HOME/.local/share/gruppen-lean/ketten/gap/gaprun"
# Erster und letzter Index laut SmallGroupsInformation (info.g).
eich() {
    local q="$d/gap$1"
    printf 'LoadPackage("smallgrp");; ORD:=%s;; VON:=%s;; BIS:=%s;; Read("programme/eichung.g");;\n' "$1" "$2" "$3" >"$q.g"
    /usr/bin/time -f "%U %S %e %M" -o "$q.zeit" "$gap" -q -A -T "$q.g" </dev/null >"$q.csv" 2>"$q.log"
    test -s "$q.csv"
    awk -F';' -v count="$(($3-$2+1))" '{sum+=$5} END{exit sum!=count}' "$q.csv"
}
eich 56 1 13
eich 992 1 196
eich 1984 1388 1388
eich 3968 19325 19326
eich 7936 1083473 1083477
eich 16256 19325 19325
eich 32512 1083473 1083473

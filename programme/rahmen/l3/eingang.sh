#!/bin/bash
set -euo pipefail
p=programme/rahmen/l3
d=daten/rahmen/l3
gap="$HOME/.local/share/gruppen-lean/ketten/gap/gaprun"
case $1 in
 norm) python3 -B "$p/module.py" 10;;
 dir) python3 -B "$p/direkt.py" 11 3;;
 *) exit 2;;
esac
"$gap" -q -A -T "$p/$1.g" </dev/null >"$d/$1.log" 2>&1
if grep -q '^Error' "$d/$1.log"; then cat "$d/$1.log";exit 1;fi
test -s "$d/paar.$1"

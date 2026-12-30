set -eu
d=daten/rahmen/m4
gap="$HOME/.local/share/gruppen-lean/ketten/gap/gaprun"
for n in 3 4 5 6; do
  f=$d/eich17.$n
  echo "LoadPackage(\"smallgrp\");; ORD:=17*2^$n;; VON:=1;; BIS:=NrSmallGroups(ORD);; Read(\"programme/eichung.g\");;" >"$f.g"
  /usr/bin/time -f "%U %S %e %M" -o "$f.zeit" "$gap" -q -A -T "$f.g" </dev/null >"$f.csv" 2>"$f.log"
  grep -q ';B8;' "$f.csv"
  cat "$f.zeit"
done

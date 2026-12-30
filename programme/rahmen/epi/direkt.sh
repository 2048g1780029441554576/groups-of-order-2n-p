set -eu
d=daten/rahmen/epi
gap="$HOME/.local/share/gruppen-lean/ketten/gap/gaprun"
for n in "$@"; do
  f=$d/direkt.$n
  echo "N:=$n;;Read(\"programme/rahmen/epi/direkt.g\");" >"$f.g"
  /usr/bin/time -f "%U %S %e %M" -o "$f.zeit" "$gap" -q -A -T "$f.g" </dev/null >"$f.txt" 2>"$f.log"
  grep '^Ende ' "$f.txt"
  cat "$f.zeit"
done

set -eu
d=daten/rahmen/kern
gap="$HOME/.local/share/gruppen-lean/ketten/gap/gaprun"
r=$1
lo=$2
hi=$3
f=$d/k$r.$lo-$hi
echo "Read(\"programme/rahmen/epi/kern.g\");; for i in [$lo..$hi] do KernelCount($r,i,10-$r); od;QUIT;" > "$f.g"
/usr/bin/time -f "%U %S %e %M" -o "$f.zeit" "$gap" -q -A -T "$f.g" </dev/null >"$f.txt" 2>"$f.log"
grep "^OK $r $hi " "$f.txt"
cat "$f.zeit"

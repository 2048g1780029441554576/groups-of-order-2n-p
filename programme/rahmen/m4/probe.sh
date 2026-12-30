set -eu
p=programme/rahmen/m4
d=daten/rahmen/m4
export GROSS=1 GRUPPEN_VERTRETER="$d/vertreter.txt" OMP_NUM_THREADS=1
zeit(){ /usr/bin/time -f "%U %S %e %M" -o "$d/$1.probe.zeit" "$p/$1" "${@:2}" >"$d/$1.probe"; }
zeit vier pilot all 8 & a=$!
zeit k5_main pilot all 4 & b=$!
zeit drei pilot all 2 2 & c=$!
MARKE=1 zeit fall1 7 1 2>"$d/fall1.probe.txt" & f=$!
MARKE=1 zeit kern3 4 3 2>"$d/kern3.probe.txt" & g=$!
rc=0
for id in "$a" "$b" "$c" "$f" "$g"; do wait "$id" || rc=1; done
exit "$rc"

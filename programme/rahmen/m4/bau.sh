set -eu
p=programme/rahmen/m4
d=daten/rahmen/m4
ids=()
for f in "$@"; do
  flags='-DCOMPLETE'
  case "$f" in fall*|kern*) flags="-ftrapv -fsanitize=shift -fno-sanitize-recover=all";; esac
  dest=$f
  if [[ $f == hoch ]]; then dest=drei; fi
  /usr/bin/time -f "%U %S %e %M" -o "$d/$f.bau.zeit" g++ -O3 -march=native -std=c++20 -fopenmp $flags "$p/$f.cpp" -o "$p/$dest" &
  ids+=($!)
done
rc=0
for id in "${ids[@]}"; do wait "$id" || rc=1; done
exit "$rc"

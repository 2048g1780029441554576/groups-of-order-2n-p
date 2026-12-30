set -eu
p=programme/rahmen/epi
d=daten/rahmen/epi
tag=${1:-epi}
flags=''
if [[ $tag == test ]]; then flags='-DTEST -DWECHSEL -fsanitize=undefined,bounds -fno-sanitize-recover=all'; fi
/usr/bin/time -f "%U %S %e %M" -o "$d/$tag.bau.zeit" g++ -O3 -march=native -std=c++20 -fopenmp $flags "$p/hoch.cpp" -o "$p/$tag"

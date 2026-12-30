#!/bin/bash
set -euo pipefail
p=programme/marke/m5/pq
d=daten/marke/m5/pqbau
mkdir -p "$d"
if [[ ! -f "$d/Makefile" ]]; then
 cp -a basis4096/programme/ketten/gap/pqzahl/. "$d/"
 sed -i "s|basis4096/programme/ketten/gap/pqzahl|$PWD/$d|g" "$d/Makefile"
 find "$d/src" -name '*.o' -delete
fi
cp "$p"/{iteration.c,reduced_covers.c,marke.h} "$d/src/"
make -C "$d" -j"$JOBS" -o Makefile -o include/config.h -o config.status pq >daten/marke/m5/pqbau.log
cp "$d/pq" "$p/pq.neu"
mv "$p/pq.neu" "$p/pq"

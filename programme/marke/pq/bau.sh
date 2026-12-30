#!/bin/bash
set -euo pipefail
p=programme/marke/pq
d=daten/marke/pqbau
mkdir -p "$d"
if [[ ! -f "$d/Makefile" ]]; then
 cp -a basis4096/programme/ketten/gap/pqzahl/. "$d/"
 sed -i "s|basis4096/programme/ketten/gap/pqzahl|$PWD/$d|g" "$d/Makefile"
 find "$d/src" -name '*.o' -delete
fi
cp "$p"/{iteration.c,reduced_covers.c,marke.h} "$d/src/"
make -C "$d" -j"$JOBS" -o Makefile -o include/config.h -o config.status pq >daten/marke/pqbau.log
cp "$d/pq" "$p/pq.neu"
mv "$p/pq.neu" "$p/pq"

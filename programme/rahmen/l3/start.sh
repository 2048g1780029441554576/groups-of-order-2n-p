#!/bin/bash
set -euo pipefail
p=programme/rahmen/l3
d=daten/rahmen/l3
[[ $# = 5 ]]
stamp=$(sha256sum "$p/lauf" daten/rahmen/op/{qs,paar.[123]} | sha256sum | cut -d' ' -f1)
exec "$p/lauf" "$@" "$d/journal.$1.$2.$3.$4.$5" "$stamp"

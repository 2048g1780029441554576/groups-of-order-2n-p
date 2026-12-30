#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")/.."
if (( $# > 1 )) || { (( $# == 1 )) && [[ $1 != --neu ]]; }; then
    echo "Aufruf: bash programme/nachpruefen.sh [--neu]" >&2
    exit 2
fi
unset PROBE GROSS MIT_MARKE MARKE ZIEL PYTHONOPTIMIZE PYTHONPATH PYTHONHOME
export OMP_NUM_THREADS=5 OMP_THREAD_LIMIT=5 OMP_DYNAMIC=FALSE JOBS=5
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONUTF8=1 PYTHONDONTWRITEBYTECODE=1
ulimit -c 0
ulimit -Sv 8388608
cmd=(python3 -B programme/nachpruefen.py "$@")
if [[ -f rechne ]]; then
    exec bash ./rechne 5 8 "${cmd[@]}"
fi
exec "${cmd[@]}"

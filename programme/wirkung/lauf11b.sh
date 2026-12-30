#!/bin/bash
# lauf11b.sh P J N "d:T d:T ..." PROZESSE ORDNER [SCHWELLE] : lauf11b.py unter der Lastgrenze; der Exitstatus wird durchgereicht.
set -euo pipefail; O=$(realpath -m "$6"); cd "$(dirname "$0")"; exec ../../rechne "$5" 8 python3 -B lauf11b.py "$1" "$2" "$3" "$4" "$5" "$O" ${7:+"$7"}

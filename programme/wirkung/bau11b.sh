#!/bin/bash
# bau11b.sh : übersetzt wirkung11b.cpp und trägt den SHA-256 der Quelle als Kennung ein (lauf11b.py vergleicht sie vor jedem Lauf mit der Quelle)
set -euo pipefail; cd "$(dirname "$0")"; k=$(sha256sum wirkung11b.cpp | cut -d' ' -f1)
g++ -O2 -march=native -std=c++20 -fopenmp -DKENNUNG="\"$k\"" "$@" -o wirkung11b.neu wirkung11b.cpp; mv wirkung11b.neu wirkung11b; ./wirkung11b --kennung

#!/bin/bash
# Zweiter Weg H1: alle exportierten L neu zählen und vergleichen (Export vorher mit index2_export.sh)
cd "$(dirname "$0")"; W=../../daten/wirkung
for o in 12 24 48 96 192 384 768 1536 80 160 320 640 1280 448 896 1792; do ../../rechne 5 6 ./index2_zaehl $W/index2_L/L_$o.txt 2>/dev/null > $W/index2_$o.txt || echo "FEHLER $o"; python3 index2_eichen.py $W/index2_$o.txt; done

set -eu
p=programme/rahmen/m4
d=daten/rahmen/m4
for stufe in '4 10' '11 11'; do
    read -r lo hi <<< "$stufe"
    python3 -B "$p/elf.py" "$lo" "$hi"
    run(){ OMP_NUM_THREADS=$4 /usr/bin/time -f "%U %S %e %M" -o "$d/$2.$hi.zeit" "$p/$1" "$3" all >"$d/$2.$hi.txt"; }
    GROSS=1 run vier vier v_ 2 & a=$!
    run k5_main k5 k_ 1 & b=$!
    run drei hoch hoch_n_ 1 & c=$!
    rc=0
    for id in "$a" "$b" "$c"; do wait "$id" || rc=1; done
    if [[ $rc != 0 ]]; then exit 1; fi
    if [[ $hi == 10 ]]; then python3 -B "$p/abgleich.py"; fi
done

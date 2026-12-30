set -eu
p=programme/rahmen/epi
d=daten/rahmen/kern
aufgabe(){
    for ((lo=25+$1*64;lo<=2328;lo+=64*JOBS)); do
        hi=$((lo+63))
        if ((hi>2328)); then hi=2328; fi
        if ! grep -qs "^OK 7 $hi " "$d/k7.$lo-$hi.txt"; then
            bash "$p/kern.sh" 7 "$lo" "$hi" || return 1
        fi
    done
}
ids=()
for ((x=0;x<JOBS;x++));do aufgabe "$x" & ids+=($!);done
rc=0
for id in "${ids[@]}";do wait "$id" || rc=1;done
test "$rc" = 0
python3 -B "$p/kerntest.py" 0 1 2 3 4 5 6 7

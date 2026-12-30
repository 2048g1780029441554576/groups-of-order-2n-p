set -eu
p=programme/rahmen/m4
d=daten/rahmen/m4
python3 -B "$p/drei.py"
for n in 3 4 5 6 7 8 9 10; do
    qs=$(awk -v n=$n 'substr($1,1,1)+substr($1,2,1)+substr($1,3,1)==n{print $1}' "$d/hoch_plan")
    /usr/bin/time -f "%U %S %e %M" -o "$d/klasse3.$n.zeit" "$p/drei" hoch_d_ "$qs" >"$d/klasse3.$n.txt"
    python3 -B "$p/drei.py" "$n"
done

"""Alle höheren Ziele der Klasse 2 und der zyklischen Frattinigruppe."""
import sys
import m3_klein as m

lo, hi = map(int, sys.argv[1:])
data = {n: m.low(n) for n in range(lo, hi+1)}
m.compare(data, True)
with (m.D/f'klein_j.{hi}').open('w') as f:
    for n, part in data.items():
        for (j, p), value in part.items():
            print(n, j, m.fmt(p), value, file=f)

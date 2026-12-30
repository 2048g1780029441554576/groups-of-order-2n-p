"""Klassen 1, 2 und zyklische Frattinigruppe. Erstes Argument ist n."""
from functools import cache
from fractions import Fraction
import sys
import klasse2_markiert as k
from klasse2_rang import count_A
from zyklisch_burnside import central_burnside, noncentral_burnside

@cache
def zyklisch(d):
    vals = [central_burnside(d, flag) + noncentral_burnside(d, flag)
            for flag in (False, True)]
    assert vals[0] == (1 if d == 1 else (9*d-8)//2)
    return tuple(vals)

def klasse2(d, e):
    sums = [Fraction(), Fraction()]
    mass = Fraction()
    for c in k.klassen(d):
        z, mark, (cnt,) = k.beitrag((c, d, [e]))
        mass += Fraction(1, z)
        sums[0] += Fraction(cnt, z)
        sums[1] += Fraction(cnt*mark, z)
    assert mass == 1 and all(x.denominator == 1 for x in sums)
    first = tuple(map(int, sums))
    second = tuple(a-b for a,b in zip(count_A(d,e), count_A(d,e-1)))
    assert first == second, (d,e,first,second)
    return first

def run(n):
    assert count_A(n, 0) == (1, 1)
    yield (n,), (1, 1)
    for d in range(1, n):
        if n-d <= d*(d+1)//2:
            yield (d,n-d), klasse2(d,n-d)
    for d in range(1,n-1):
        yield (d,)+(1,)*(n-d), zyklisch(d)

if __name__ == '__main__':
    for n in map(int,sys.argv[1:]):
        for p,(a,b) in run(n):
            print(','.join(map(str,p)),a,b,flush=True)

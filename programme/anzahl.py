#!/usr/bin/env python3
"""Anzahl der Isomorphietypen von Gruppen der Ordnung 2^n · p.

Aufruf mit zwei ganzen Zahlen, z. B. programme/anzahl.py 10 3.
Die Tabellen sind die bestätigten Summen bis n=11. Reproduzierbarer
Profil- und Katalogvergleich in programme/rahmen/m7/test.py.
"""
import argparse
import sys
from math import isqrt

# Zeile n enthält A, B_1, ..., B_n. B_j zählt ein festes Ziel der
# Ordnung 2^j. Das Ziel kommt genau für 2^j | p-1 vor.
AB = (
    (1,),
    (1, 1),
    (2, 2, 1),
    (5, 7, 2, 1),
    (14, 28, 9, 2, 1),
    (51, 144, 40, 9, 2, 1),
    (267, 1120, 243, 42, 9, 2, 1),
    (2328, 16996, 2183, 259, 42, 9, 2, 1),
    (56092, 1027380, 32836, 2339, 263, 42, 9, 2, 1),
    (10494213, 398032384, 1450561, 34624, 2363, 263, 42, 9, 2, 1),
    (49487367289, 3134197258436, 428305731, 1480657, 34824, 2371, 263, 42, 9, 2, 1),
    (1780029441554576, 212820126976555193, 3146004693178, 429086351, 1482717, 34872, 2371, 263, 42, 9, 2, 1),
)

# Für (p, j) ist der Index n. Nur p | |GL_n(2)| kann auftreten.
# Fehlende Paare haben für alle n bis 11 den Wert null.
H = {
    (3, 0): (0, 0, 1, 2, 6, 19, 70, 309, 1851, 18028, 490497, 132610345),
    (3, 1): (0, 0, 0, 1, 4, 17, 86, 536, 4912, 96437, 7998416, 4608992725),
    (5, 0): (0, 0, 0, 0, 1, 2, 5, 13, 49, 237, 1620, 20098),
    (5, 1): (0, 0, 0, 0, 0, 1, 4, 17, 83, 552, 5800, 146949),
    (5, 2): (0, 0, 0, 0, 0, 0, 1, 4, 21, 112, 806, 8766),
    (7, 0): (0, 0, 0, 1, 1, 2, 9, 24, 77, 379, 2853, 59728),
    (7, 1): (0, 0, 0, 0, 0, 0, 0, 1, 4, 17, 88, 616),
    (11, 0): (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 2),
    (11, 1): (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1),
    (17, 0): (0, 0, 0, 0, 0, 0, 0, 0, 1, 2, 6, 17),
    (17, 1): (0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 4, 20),
    (17, 2): (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 4),
    (17, 3): (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1),
    (23, 0): (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1),
    (31, 0): (0, 0, 0, 0, 0, 1, 1, 2, 5, 14, 58, 283),
    (31, 1): (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1),
    (73, 0): (0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 2),
    (89, 0): (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1),
    (127, 0): (0, 0, 0, 0, 0, 0, 0, 1, 1, 2, 5, 14),
}

# Deterministische Grenze für die ersten 13 Primzahlbasen,
# wie in SymPy 1.14, sympy/ntheory/primetest.py.
GRENZE = 3317044064679887385961981


def v2(k):
    """Exponent von 2 in einer positiven ganzen Zahl."""
    return (k & -k).bit_length() - 1


def primtest(p):
    """Für größere p als die feste Testgrenze bleibt Primzahl eine Voraussetzung."""
    if p < 3 or p % 2 == 0:
        return False
    if p <= 10**8:
        return all(p % i for i in range(3, isqrt(p)+1, 2))
    s = v2(p-1)
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53):
        x = pow(a, (p-1) >> s, p)
        if x in (1, p-1):
            continue
        for _ in range(s-1):
            x = x*x % p
            if x == p-1:
                break
        else:
            return False
    return True


def summanden(n, p):
    """Liefert A, die zulässigen B_j und H_j bis j=n. Für j>n gilt null."""
    if not isinstance(n, int) or not 0 <= n <= 11:
        raise ValueError('N muss eine ganze Zahl zwischen 0 und 11 sein.')
    if not isinstance(p, int) or not primtest(p):
        raise ValueError('P muss eine ungerade Primzahl sein.')
    obergrenze = min(n, v2(p-1))
    teile = {'A': AB[n][0]}
    for j in range(1, obergrenze+1):
        teile[f'B{j}'] = AB[n][j]
    for j in range(obergrenze+1):
        teile[f'H{j}'] = H[p, j][n] if (p, j) in H else 0
    return teile


def anzahl(n, p):
    """Gesamtsumme als exakte ganze Zahl für p prim und 0 ≤ n ≤ 11."""
    return sum(summanden(n, p).values())


def main(argv=None):
    parser = argparse.ArgumentParser(
        description='Zählt Gruppen der Ordnung 2^N · P bis auf Isomorphie.',
        epilog='A hat eine zentrale P-Sylowgruppe, B eine normale, nichtzentrale, '
               'H eine nichtnormale. Die Ziffer j steht für den Index 2^j von '
               'O₂(G)·Syl_P(G) in G.')
    parser.add_argument('N', type=int, help='Exponent zwischen 0 und 11')
    parser.add_argument('P', type=int, help='ungerade Primzahl')
    args = parser.parse_args(argv)
    n, p = args.N, args.P
    try:
        teile = summanden(n, p)
    except ValueError as exc:
        parser.error(str(exc))
    v = v2(p-1)
    if p >= GRENZE:
        print('Voraussetzung für alle Angaben ist, dass P prim ist. '
              'Der Primzahltest ist in dieser Größe nur ein Indiz.', file=sys.stderr)
    print(f'Ordnung {p << n} = 2^{n} · {p}    v₂(p−1) = {v}')
    print(f'{"Teil":<8} {"Anzahl":>18}   Status')
    for name, zahl in teile.items():
        print(f'{name:<8} {zahl:>18}   bestätigt')
    if n < v:
        intervall = f'j = {v}' if n+1 == v else f'{n+1} ≤ j ≤ {v}'
        print(f'B_j und H_j für {intervall} sind jeweils 0 (bestätigt).')
    print(f'{"Gesamt":<8} {sum(teile.values()):>18}   bestätigt')


if __name__ == '__main__':
    main()

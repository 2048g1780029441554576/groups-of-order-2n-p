#!/usr/bin/env python3
"""Klasse 2 ([d,e], d+e=n): Weg 2 (k2.tex Rangformel auf GL(d,2) x GL(e,2)).

Unabhängiger zweiter Rechenweg ohne Birkhoff-Formel und ohne Primärzerlegung:
  A(d,e) = (1 / (|GL(d,2)| |GL(e,2)|)) * sum_{b,a} 2^{n(b,a)}
  N([d,e]) = A(d,e) - A(d,e-1)
wobei n(b,a) = e*D - rank(Lambda_{b,a}) direkt über Gauß-Elimination auf
der (e*D) x (e*D)-Binärmatrix q -> a o q - q o b bestimmt wird.
"""
from functools import cache
from math import prod

from klasse2_birkhoff import types, centralizer, companion_matrix, symmetric, bits, rank


def nullity_kronecker(sym_b, a):
    """Bestimmt dim ker(q -> a o q - q o b) direkt per Gauß-Elimination.

    sym_b ist eine D x D-Matrix (Spalten = Bilder der Basisvektoren von Sym^2),
    a ist eine e x e-Matrix (Spalten = Bilder der Basisvektoren von F_2^e).
    Wir kodieren q in Hom(Sym^2*, F_2^e) ~ (F_2^e)^D durch Spaltenvektoren
    der Länge e*D (Block r hat die e Bits zu Koordinate r von Sym^2).
    In der Basis der Monome: (Lambda q)_p = a(q_p) + sum_r tau_b(p, r) q_r.
    Beachte: sym_b[r] hat Bit p genau dann gesetzt, wenn tau_b(p, r) = 1.
    """
    D = len(sym_b)
    e = len(a)
    if e == 0:
        return 0
    # Spalte für Basisvektor (r, u) mit 0 <= r < D, 0 <= u < e:
    # q hat an Position r den Einheitsvektor e_u, sonst 0.
    # Bild: an Position r der Vektor a[u], plus an jedem p mit Bit p in sym_b[r]
    # der Einheitsvektor e_u.
    # Vorberechne für jedes r die Maske sum_{p in sym_b[r]} 1 << (p*e)
    # Dann ist Beitrag von tau_b für (r, u) einfach (mask_r << u).
    cols = []
    for r, col_r in enumerate(sym_b):
        # mask_r hat Bit p*e für jedes gesetzte Bit p in col_r
        mask_r = 0
        x = col_r
        while x:
            lsb = x & -x
            p = lsb.bit_length() - 1
            mask_r |= 1 << (p * e)
            x ^= lsb
        shift_r = r * e
        for u in range(e):
            v = (a[u] << shift_r) ^ (mask_r << u)
            cols.append(v)
    return e * D - rank(cols)


@cache
def gl_classes(k):
    """Liste von (Klassengröße, Matrix) für alle rationalen Normalformen von GL(k,2)."""
    if k == 0:
        return 1, [(1, ())]
    gl = prod((1 << k) - (1 << i) for i in range(k))
    out = []
    mass = 0
    for t in types(k):
        c = centralizer(t)
        assert gl % c == 0
        sz = gl // c
        mass += sz
        out.append((sz, companion_matrix(t)))
    assert mass == gl
    return gl, out


@cache
def count_A(d, e):
    """Paare (ohne, mit Marke) bei beliebigem Bildrang."""
    gld, cls_d = gl_classes(d)
    gle, cls_e = gl_classes(e)
    a = b = 0
    for sz, g in cls_d:
        sym = symmetric(g)
        fix = d - rank(x ^ (1 << i) for i, x in enumerate(g))
        cnt = sz * sum(w << nullity_kronecker(sym, h) for w, h in cls_e)
        a += cnt
        b += cnt * ((1 << fix) - 1)
    den = gld * gle
    assert a % den == b % den == 0
    return a // den, b // den

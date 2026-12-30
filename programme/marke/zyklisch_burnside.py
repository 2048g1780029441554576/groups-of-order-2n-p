#!/usr/bin/env python3
"""Unabhängige Burnside-Verifikation für sämtliche Profile [d, 1^m] (m >= 2, d=1..10).

Prüft die analytische Formel aus zyklisch.md unabhängig mittels Burnside-Mittelung über:
1. Zentraler Fall: GL(d, 2) auf (lambda != 0, b in Lambda^2(K*)).
2. Nichtzentraler Fall: AGL(m, 2) = GL(m, 2) x| F_2^m (m = d-1) auf
   (lambda != 0, affines quadratisches Polynom q + eps in Sym^2(K*) + F_2),
   wobei wir die Fixpunkte durch Rückzug unter allen affinen Punktabbildungen zählen.
"""
from itertools import combinations
from math import prod
import sys

from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "basis4096/basis2048"))
from zentral.zentral import types, centralizer, matrix, symmetric, act, bits, rank, unit


def alternating(g):
    """Wirkung von g auf Lambda^2(V*) (Dimension d*(d-1)/2)."""
    d = len(g)
    pairs = tuple(combinations(range(d), 2))
    loc = {(i, j): idx for idx, (i, j) in enumerate(pairs)}
    cols = []
    for i, j in pairs:
        y = 0
        for r in bits(g[i]):
            for h in bits(g[j]):
                if r < h:
                    y ^= 1 << loc[r, h]
                elif h < r:
                    y ^= 1 << loc[h, r]
        cols.append(y)
    return tuple(cols)


def central_burnside(d, mark):
    gl = prod((1 << d) - (1 << i) for i in range(d))
    tot = 0
    mass = 0
    D_alt = d * (d - 1) // 2
    for t in types(d):
        assert gl % centralizer(t) == 0
        sz = gl // centralizer(t)
        mass += sz
        g, _ = matrix(t)
        # dim ker(g - I)
        k_lin = d - rank([g[i] ^ (1 << i) for i in range(d)])
        if k_lin == 0:
            continue
        alt = alternating(g)
        k_alt = D_alt - rank([alt[i] ^ (1 << i) for i in range(D_alt)])
        tot += sz * ((1 << k_lin) - 1) * (1 << k_alt) * ((1 << k_lin) - 1 if mark else 1)
    assert mass == gl and tot % gl == 0
    return tot // gl


def noncentral_burnside(d, mark):
    """Burnside über AGL(m, 2) auf (lambda != 0, q + eps) mit m = d - 1.

    Basis des Raums der affinen quadratischen Polynome Q_aff = F_2 + Sym^2(K*)
    (Dimension N = 1 + m + m*(m-1)/2):
      - Index 0: Konstante 1
      - Indizes 1..m: x_i (= x_i^2 auf F_2^m)
      - Indizes 1+m..N-1: x_i x_j (0 <= i < j < m)

    Rückzug unter (g, v): Die Spalten von g sind die Bilder der Linearformen. Für
    A = g^T auf Punkten und y = Ax + v wird f(x) auf f(y) geschickt. Die Basisbilder
    sind 1, y_i und y_i y_j. Auf dem linearen Funktional lambda wirkt g ohne
    Translation. Die Paare (g, v) durchlaufen genau die Elemente von
    AGL(m, 2) (Ordnung |GL(m, 2)| * 2^m).
    """
    m = d - 1
    if m == 0:
        return 0
    gl = prod((1 << m) - (1 << i) for i in range(m))
    agl = gl * (1 << m)
    pairs = tuple(combinations(range(m), 2))
    D = m + len(pairs)  # dim Sym^2
    N = 1 + D           # dim Q_aff (Bit 0 = Konstante, Bits 1..D = Sym^2)

    tot = 0
    mass = 0
    for t in types(m):
        assert gl % centralizer(t) == 0
        sz = gl // centralizer(t)
        mass += sz
        g, _ = matrix(t)
        k_lin = m - rank([g[i] ^ (1 << i) for i in range(m)])
        if k_lin == 0:
            continue
        fix_lam = (1 << k_lin) - 1
        sym = symmetric(g)  # D x D auf Bits 0..D-1

        # Basis-Aktion von (g, 0) auf Q_aff (Bits 0..N-1):
        # Spalte 0 -> 1
        # Spalte 1+r (0 <= r < D) -> (sym[r] << 1)
        base_diff = [0] + [((sym[r] << 1) ^ (1 << (1 + r))) for r in range(D)]

        # Konjugation durch Translationen (I, w) auf Punkten x -> g^T x + v ändert v um
        # im(g^T - I). Für die hier verwendeten Begleitblöcke spannt die Menge der
        # Nichtpivotkoordinaten von g - I (bei Elimination mit höchstem Bit als Pivot)
        # jedoch ein gemeinsames Komplement von im(g - I) UND im(g^T - I) auf:
        # - Auf Blöcken zu f != t+1 sind g - I und g^T - I beide invertierbar.
        # - Auf einem Block zu (t+1)^a lassen die ersten a-1 Spalten von g - I genau
        #   die erste Koordinate e_0 als Nichtpivot frei; der Kern von g - I wird vom
        #   Koeffizientenvektor von (t+1)^{a-1} (mit konstantem Bit 1) erzeugt, also
        #   liegt e_0 nicht in (ker(g - I))^\perp = im(g^T - I).
        # Somit trifft der von comp_bits aufgespannte Raum jede Restklasse von im(g^T - I)
        # genau einmal, und jede dieser 2^{k_lin} Restklassen hat Größe 2^{m - k_lin}.
        im_cols = [g[i] ^ (1 << i) for i in range(m)]
        # Basis des gemeinsamen Komplements über Nichtpivotkoordinaten von g - I:
        piv = {}
        for vec in im_cols:
            while vec:
                b = vec.bit_length()
                if b not in piv:
                    piv[b] = vec
                    break
                vec ^= piv[b]
        comp_bits = [i for i in range(m) if (i + 1) not in piv]
        assert len(comp_bits) == k_lin
        coset_size = 1 << (m - k_lin)

        sub = 0
        for mask_c in range(1 << k_lin):
            v = 0
            for idx_b, bit_pos in enumerate(comp_bits):
                if (mask_c >> idx_b) & 1:
                    v |= 1 << bit_pos
            cols = list(base_diff)
            for i in range(m):
                if (v >> i) & 1:
                    cols[1 + i] ^= 1
            for idx_p, (i, j) in enumerate(pairs):
                vi = (v >> i) & 1
                vj = (v >> j) & 1
                extra = 0
                if vj:
                    extra ^= g[i] << 1
                if vi:
                    extra ^= g[j] << 1
                if vi and vj:
                    extra ^= 1
                cols[1 + m + idx_p] ^= extra
            k_aff = N - rank(cols)
            # Die letzte Spalte des Blocks auf V ist (v,1).
            k_full = k_lin + int(v == 0)
            sub += (coset_size << k_aff) * ((1 << k_full) - 1 if mark else 1)

        tot += sz * fix_lam * sub

    assert mass == gl
    assert tot % agl == 0, f"Division geht nicht auf für d={d}: {tot} % {agl}"
    return tot // agl



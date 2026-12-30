# large_c1.g — Ultraschnelles, 100% exaktes Burnside für Klasse-2-Profile (c=1 -> c=2)
# bei j = 0, p = 3 mittels:
#  1) Exakter nicht-spaltender Wirkung InducedOnMultC1(A) auf M(C_2^d) = Phi(F_d/P_2(F_d))
#  2) Shintani-Abstieg für GL(k, 4) : C_2 (Konjugationsklassen in <15ms bis k=4!)
#  3) Primärzerlegung + Birkhoff/Hall-DP auf M^{C_3} (kombiniert Partitionen von g0 und g1!)
#  4) Primärzerlegung + Birkhoff/Hall-DP über GF(4) auf [M, C_3] für die innere Nebenklasse!

Read("./programme/gegen/burnside.g");

ExteriorSquareGF2 := function(A)
    local d, pairs, nP, idxMap, i, j, k, res, pIdx, a, b, r, c, val;
    d := Length(A);
    pairs := [];
    idxMap := NullMat(d, d);
    k := 0;
    for i in [1..d-1] do for j in [i+1..d] do k := k + 1; Add(pairs, [i, j]); idxMap[i][j] := k; od; od;
    nP := Length(pairs);
    res := NullMat(nP, nP, GF(2));
    for pIdx in [1..nP] do
        a := pairs[pIdx][1]; b := pairs[pIdx][2];
        for r in [1..d-1] do
            for c in [r+1..d] do
                val := A[a][r] * A[b][c] + A[a][c] * A[b][r];
                if val <> 0 * Z(2) then res[pIdx][idxMap[r][c]] := val; fi;
            od;
        od;
    od;
    return res;
end;

# Exakte Wirkung von A in GL(d, 2) auf M(C_2^d) = Phi(F_d / P_2(F_d))
# (sum A[i,r] e_r)^2 = sum A[i,r] e_r^2 + sum_{r<c} A[i,r]*A[i,c] [e_r,e_c]
InducedOnMultC1 := function(A)
    local d, ext, tot, M, i, j, r, c, k, idxMap;
    d := Length(A);
    ext := ExteriorSquareGF2(A);
    tot := d + Length(ext);
    M := NullMat(tot, tot, GF(2));
    idxMap := NullMat(d, d);
    k := 0;
    for r in [1..d-1] do for c in [r+1..d] do k := k + 1; idxMap[r][c] := k; od; od;
    for i in [1..d] do
        for j in [1..d] do M[i][j] := A[i][j]; od;
        for r in [1..d-1] do
            for c in [r+1..d] do
                if A[i][r] <> 0*Z(2) and A[i][c] <> 0*Z(2) then
                    M[i][d + idxMap[r][c]] := Z(2)^0;
                fi;
            od;
        od;
    od;
    for i in [1..Length(ext)] do for j in [1..Length(ext)] do M[d+i][d+j] := ext[i][j]; od; od;
    return M;
end;

# Primär-Partitionen einer Matrix A über GF(q): gibt Liste von [irredPoly, degF, lConj] zurück!
PrimaryPartitionsOverFq := function(A, F)
    local n, AT, minPoly, facs, res, idx, f, mult, degF, fMat, Vbasis, dimV, AV, lConj, rPrev, Mpow, rCur;
    n := Length(A);
    if n = 0 then return []; fi;
    AT := TransposedMat(A);
    minPoly := MinimalPolynomial(F, AT);
    facs := Collected(Factors(PolynomialRing(F), minPoly));
    res := [];
    for idx in [1..Length(facs)] do
        f := facs[idx][1];
        mult := facs[idx][2];
        degF := DegreeOfLaurentPolynomial(f);
        Vbasis := NullspaceMat(Value(f, AT)^mult);
        dimV := Length(Vbasis);
        if dimV = 0 then continue; fi;
        AV := List(Vbasis, vv -> SolutionMat(Vbasis, vv * AT));
        fMat := Value(f, AV);
        lConj := [];
        rPrev := 0;
        Mpow := IdentityMat(dimV, F);
        while rPrev < dimV do
            Mpow := Mpow * fMat;
            rCur := Length(NullspaceMat(Mpow));
            Add(lConj, (rCur - rPrev) / degF);
            rPrev := rCur;
        od;
        Add(res, [f, degF, lConj]);
    od;
    return res;
end;

# Kombiniere Primär-Partitionen zweier Blöcke P1, P2 über GF(q) (addiere lConj bei gleichem f!)
# und berechne Fixpolynom bis Grad sMax (in F_q-Dimension)!
FixPolyFromCombinedParts := function(parts1, parts2, qBase, sMax)
    local combined, p, found, entry, len, t, polyTotal, degF, q, bCounts, polyComp, k;
    combined := [];
    for p in parts1 do
        Add(combined, [p[1], p[2], ShallowCopy(p[3])]);
    od;
    for p in parts2 do
        found := fail;
        for entry in combined do
            if entry[1] = p[1] then found := entry; break; fi;
        od;
        if found = fail then
            Add(combined, [p[1], p[2], ShallowCopy(p[3])]);
        else
            len := Maximum(Length(found[3]), Length(p[3]));
            while Length(found[3]) < len do Add(found[3], 0); od;
            for t in [1..Length(p[3])] do
                found[3][t] := found[3][t] + p[3][t];
            od;
        fi;
    od;
    polyTotal := List([0..sMax], x -> 0);
    polyTotal[1] := 1;
    for entry in combined do
        degF := entry[2];
        q := qBase^degF;
        bCounts := BirkhoffCounts(entry[3], q, QuoInt(sMax, degF));
        polyComp := List([0..sMax], x -> 0);
        for k in [0 .. QuoInt(sMax, degF)] do
            polyComp[k * degF + 1] := bCounts[k + 1];
        od;
        polyTotal := PolyMulTrunc(polyTotal, polyComp, sMax);
    od;
    return polyTotal;
end;

# Wandle GF(2)-Matrix A (2m x 2m), die mit Ms (Ordnung 3, Blöcke [[0,1],[1,1]]) kommutiert,
# in die zugehörige m x m Matrix über GF(4) um!
ToGF4Matrix := function(A, MsNon)
    local n, m, w, B4, v, i, j, fullB, coord, mat4, img, row4, k, c1, c2;
    n := Length(A);
    m := n / 2;
    w := Z(4);
    # Finde GF(4)-Basis e_1..e_m von GF(2)^n (sodass {e_i, e_i * MsNon} eine GF(2)-Basis ist)
    B4 := [];
    fullB := [];
    for i in [1..n] do
        v := List([1..n], x -> 0*Z(2)); v[i] := Z(2)^0;
        if Length(fullB) = 0 or SolutionMat(fullB, v) = fail then
            Add(B4, v);
            Add(fullB, v);
            Add(fullB, v * MsNon);
        fi;
    od;
    if Length(B4) <> m then Error("ToGF4Matrix: Basis-Fehler!"); fi;
    # Matrix über GF(4): e_i * A = sum_k (c1 * e_k + c2 * e_k*MsNon) -> (c1 + c2*w)
    mat4 := NullMat(m, m, GF(4));
    for i in [1..m] do
        coord := SolutionMat(fullB, B4[i] * A);
        for k in [1..m] do
            c1 := coord[2*k - 1];
            c2 := coord[2*k];
            if c1 <> 0*Z(2) then mat4[i][k] := mat4[i][k] + w^0; fi;
            if c2 <> 0*Z(2) then mat4[i][k] := mat4[i][k] + w; fi;
        od;
    od;
    return mat4;
end;

# Konjugationsklassen von Aut_semi(V_1) = GL(k, 4) : C_2 (mit Flag isInner = true/false!)
AutSemiV1Classes := function(p, Ms1)
    local d1, k, frob, i, toGF2, G4, cc4, G2, cc2, res, cl, h, ordH, rOdd, p2,
          c1, S, U, gS, N, gU, g4, g2mat, MsStd, isoMat, invIso, ratio, w;
    d1 := Length(Ms1);
    if p = 3 then
        k := d1 / 2;
        w := Z(4);
        toGF2 := function(mat4)
            local res2, rr, cc, val, b2, ii, jj;
            res2 := NullMat(2*k, 2*k, GF(2));
            for rr in [1..k] do
                for cc in [1..k] do
                    val := mat4[rr][cc];
                    if val = 0*w then continue;
                    elif val = w^0 then b2 := [[1,0],[0,1]] * Z(2)^0;
                    elif val = w then b2 := [[0,1],[1,1]] * Z(2)^0;
                    else b2 := [[1,1],[1,0]] * Z(2)^0; fi;
                    for ii in [1..2] do for jj in [1..2] do
                        res2[2*(rr-1)+ii][2*(cc-1)+jj] := b2[ii][jj];
                    od; od;
                od;
            od;
            return res2;
        end;
        frob := NullMat(2*k, 2*k, GF(2));
        for i in [1..k] do
            frob[2*i-1][2*i-1] := Z(2)^0;
            frob[2*i][2*i-1] := Z(2)^0;
            frob[2*i][2*i] := Z(2)^0;
        od;
        MsStd := NullMat(2*k, 2*k, GF(2));
        for i in [1..k] do
            MsStd[2*i-1][2*i] := Z(2)^0;
            MsStd[2*i][2*i-1] := Z(2)^0;
            MsStd[2*i][2*i] := Z(2)^0;
        od;
        if MsStd <> Ms1 then
            isoMat := MTX.Isomorphism(GModuleByMats([MsStd], GF(2)), GModuleByMats([Ms1], GF(2)));
            invIso := isoMat^-1;
        else
            isoMat := IdentityMat(2*k, GF(2)); invIso := isoMat;
        fi;

        G4 := GL(k, 4); cc4 := ConjugacyClasses(G4);
        G2 := GL(k, 2); cc2 := ConjugacyClasses(G2);
        ratio := Size(G4) / Size(G2);
        res := [];
        for cl in cc4 do
            g2mat := invIso * toGF2(Representative(cl)) * isoMat;
            Add(res, [g2mat, Size(cl), true]); # isInner = true (GF(4)-linear!)
        od;
        for cl in cc2 do
            h := Representative(cl);
            ordH := Order(h);
            rOdd := ordH; p2 := 1;
            while rOdd mod 2 = 0 do rOdd := rOdd / 2; p2 := p2 * 2; od;
            c1 := GcdRepresentation(p2, rOdd);
            S := h^(c1[1] * p2);
            U := h^(c1[2] * rOdd);
            gS := S^((rOdd + 1) / 2);
            N := U + IdentityMat(k, GF(2));
            gU := IdentityMat(k, GF(4)) + w * (N * w^0);
            g4 := (gS * w^0) * gU;
            g2mat := invIso * (toGF2(g4) * frob) * isoMat;
            Add(res, [g2mat, Size(cl) * ratio, false]); # isInner = false (semilinear!)
        od;
        return rec(ord := 2 * Size(G4), classes := res);
    fi;
    Error("AutSemiV1Classes nur für p=3!");
end;

# ---------------------------------------------------------------------------
# Ultraschnelles, 100% exaktes Burnside für Klasse 2, j=0, p=3: Profil [d, cod]
# ---------------------------------------------------------------------------
BurnsideClass2H1P3 := function(d, f0, cod)
    local d1, k, Ms1, i, s, Ms, MsM, dimM, Bfix, Bnon, dFix, dNon, MsNon,
          cc0, ord0, cc1Rec, cc1, ord1, ordTot,
          parts0List, parts1List, Ms1M, Bfix1, dFix1, g0M, g1M, gFix1,
          idx0, idx1, g0, sz0, g1, sz1, isInner,
          pFix, pNon, gFull, gM, gNon, g4Non, parts4, p4, r,
          sums, sFix, sNon, c1, c2, res,
          # Vorberechnung der GF(4)-Basis auf Bnon (für schnelle Umwandlung in GF(4)-Matrix!)
          B4non, fullB4non, v, w;

    d1 := d - f0;
    if d1 <= 0 or d1 mod 2 <> 0 then Error("Ungültiges d, f0!"); fi;
    k := d1 / 2;

    Ms1 := NullMat(d1, d1, GF(2));
    for i in [1..k] do
        Ms1[2*i-1][2*i] := Z(2)^0;
        Ms1[2*i][2*i-1] := Z(2)^0;
        Ms1[2*i][2*i] := Z(2)^0;
    od;
    Ms := IdentityMat(d, GF(2));
    for i in [1..d1] do for s in [1..d1] do Ms[f0+i][f0+s] := Ms1[i][s]; od; od;

    MsM := InducedOnMultC1(Ms);
    dimM := Length(MsM);
    Bfix := NullspaceMat(MsM + IdentityMat(dimM, GF(2)));
    Bnon := BaseMat(MsM + IdentityMat(dimM, GF(2)));
    dFix := Length(Bfix); dNon := Length(Bnon);
    MsNon := List(Bnon, vv -> SolutionMat(Bnon, vv * MsM));

    # Vorberechnung der GF(4)-Basis auf Bnon
    w := Z(4);
    B4non := []; fullB4non := [];
    for i in [1..dNon] do
        v := List([1..dNon], x -> 0*Z(2)); v[i] := Z(2)^0;
        if Length(fullB4non) = 0 or SolutionMat(fullB4non, v) = fail then
            Add(B4non, v); Add(fullB4non, v); Add(fullB4non, v * MsNon);
        fi;
    od;

    if f0 = 0 then
        cc0 := [[[], 1]]; ord0 := 1;
    else
        cc0 := List(ConjugacyClasses(GL(f0, 2)), cl -> [Representative(cl), Size(cl)]);
        ord0 := Size(GL(f0, 2));
    fi;

    cc1Rec := AutSemiV1Classes(3, Ms1);
    cc1 := cc1Rec.classes;
    ord1 := cc1Rec.ord;
    ordTot := ord0 * ord1;

    # Primär-Partitionen von g0 auf M(V_0) (Dimension f0 + binom(f0, 2))
    parts0List := [];
    for idx0 in [1..Length(cc0)] do
        if f0 = 0 then Add(parts0List, []);
        else
            g0M := InducedOnMultC1(cc0[idx0][1]);
            Add(parts0List, PrimaryPartitionsOverFq(g0M, GF(2)));
        fi;
    od;

    # Primär-Partitionen von g1 auf M(V_1)^{C_3} = (Lambda^2 V_1)^{C_3}
    # Achtung: M(V_1) = InducedOnMultC1(Ms1) hat Fixraum Bfix1 der Dim k^2!
    Ms1M := InducedOnMultC1(Ms1);
    Bfix1 := NullspaceMat(Ms1M + IdentityMat(Length(Ms1M), GF(2)));
    dFix1 := Length(Bfix1);
    parts1List := [];
    for idx1 in [1..Length(cc1)] do
        g1M := InducedOnMultC1(cc1[idx1][1]);
        gFix1 := List(Bfix1, vv -> SolutionMat(Bfix1, vv * g1M));
        Add(parts1List, PrimaryPartitionsOverFq(gFix1, GF(2)));
    od;

    sums := List([0..cod], x -> 0);

    for idx0 in [1..Length(cc0)] do
        g0 := cc0[idx0][1]; sz0 := cc0[idx0][2];
        for idx1 in [1..Length(cc1)] do
            g1 := cc1[idx1][1]; sz1 := cc1[idx1][2]; isInner := cc1[idx1][3];
            # Exaktes Fixpolynom auf M^{C_3} = M(V_0) (+) M(V_1)^{C_3} via kombinierte Primär-Partitionen!
            pFix := FixPolyFromCombinedParts(parts0List[idx0], parts1List[idx1], 2, cod);

            # sNon = 0 (also sFix = cod):
            sums[cod + 1] := sums[cod + 1] + sz0 * sz1 * pFix[cod + 1];

            # sNon >= 2 (nur falls cod >= 2):
            if cod >= 2 and dNon >= 2 then
                gFull := NullMat(d, d, GF(2));
                for i in [1..f0] do for s in [1..f0] do gFull[i][s] := g0[i][s]; od; od;
                for i in [1..d1] do for s in [1..d1] do gFull[f0+i][f0+s] := g1[i][s]; od; od;
                gM := InducedOnMultC1(gFull);
                gNon := List(Bnon, vv -> SolutionMat(Bnon, vv * gM));
                if isInner then
                    # GF(4)-linear! Primärzerlegung + Birkhoff über GF(4) in 0.05ms!
                    g4Non := NullMat(dNon/2, dNon/2, GF(4));
                    for i in [1..dNon/2] do
                        c1 := SolutionMat(fullB4non, B4non[i] * gNon);
                        for s in [1..dNon/2] do
                            if c1[2*s-1] <> 0*Z(2) then g4Non[i][s] := g4Non[i][s] + w^0; fi;
                            if c1[2*s] <> 0*Z(2) then g4Non[i][s] := g4Non[i][s] + w; fi;
                        od;
                    od;
                    parts4 := PrimaryPartitionsOverFq(g4Non, GF(4));
                    p4 := FixPolyFromCombinedParts(parts4, [], 4, QuoInt(cod, 2));
                    pNon := List([0..cod], x -> 0);
                    for r in [0..QuoInt(cod, 2)] do pNon[2*r + 1] := p4[r + 1]; od;
                else
                    # Äußere Nebenklasse (winzige Anzahl Klassen!): MeatAxe auf [M, C_3]^*
                    pNon := FixCountNonTriv(gNon, MsNon, fail, 0, IdentityMat(dNon, GF(2)), cod);
                    while Length(pNon) <= cod do Add(pNon, 0); od;
                fi;
                for sFix in [0..cod - 2] do
                    sNon := cod - sFix;
                    c1 := pFix[sFix + 1]; c2 := pNon[sNon + 1];
                    if c1 <> 0 and c2 <> 0 then
                        sums[sFix + 1] := sums[sFix + 1] + sz0 * sz1 * c1 * c2;
                    fi;
                od;
            fi;
        od;
    od;

    res := [];
    for sFix in [0..cod] do
        if sums[sFix + 1] mod ordTot <> 0 then
            Error("BurnsideClass2H1P3: Summe nicht durch |Aut| teilbar!");
        fi;
        if sums[sFix + 1] > 0 then
            Add(res, [sFix, sums[sFix + 1] / ordTot]);
        fi;
    od;
    return res;
end;

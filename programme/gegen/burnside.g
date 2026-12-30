# burnside.g — Exakte Burnside-Zählung der Bahnen von matGrp auf zulässigen
# F_2[H_j]-Untermoduln U = U_0 + U_1 <= M^{C_p} + [M, C_p] mit U + M0 = M.
# Verwendet Primärzerlegung + Birkhoff/Hall-Formel (für K_f = 0) bzw.
# aufsteigende minimale Untermoduln (für K_f <> 0). Exakte Ganzzahlarithmetik!

# q-Binomialkoeffizient [n choose k]_q (exakte ganze Zahl)
QBinom := function(n, k, q)
    local num, den, i;
    if k < 0 or k > n then return 0; fi;
    if k = 0 or k = n then return 1; fi;
    if k > n - k then k := n - k; fi;
    num := 1; den := 1;
    for i in [0..k-1] do
        num := num * (q^(n - i) - 1);
        den := den * (q^(i + 1) - 1);
    od;
    if num mod den <> 0 then Error("QBinom nicht ganzzahlig!"); fi;
    return num / den;
end;

# Hall/Birkhoff-Polynom: Anzahl der Untermoduln der Länge k (k = 0..kMax)
# eines Moduls vom Typ lambda' (konjugierte Partition: lConj[t] = dim ker(f^t) - dim ker(f^{t-1}) / deg(f))
# über lokalem Ring mit Restklassenkörper F_q.
BirkhoffCounts := function(lConj, q, kMax)
    local res, maxT, recPart;
    res := List([0..kMax], i -> 0);
    maxT := Length(lConj);
    # Wähle muConj[t] absteigend: lConj[t] >= muConj[t] >= muConj[t+1] >= 0
    # Rekursion von t = 1..maxT mit vorherigem Wert prevMu (Obergrenze für muConj[t])
    # Achtung: Formel braucht muConj[t] UND muConj[t+1], daher Produkt schrittweise akkumulieren!
    recPart := function(t, prevMu, sumSoFar, ways)
        local upper, m, newWays, nextSum;
        if t > maxT then
            # letzter Faktor für t-1 mit muConj[maxT+1] = 0 ist bereits drin, wenn wir rückwärts gehen!
            res[sumSoFar + 1] := res[sumSoFar + 1] + ways;
            return;
        fi;
        upper := Minimum(lConj[t], prevMu, kMax - sumSoFar);
        for m in [0..upper] do
            # Wenn wir rückwärts von t = maxT nach 1 gehen, kennen wir muConj[t+1] = nextMu!
            # Hier vorwärts: nicht ideal -> besser rückwärts!
            recPart(t + 1, m, sumSoFar + m, ways);
        od;
    end;
    # Rückwärts von t = maxT nach 1: muConj[t+1] = nextMu ist bereits bekannt!
    # Für t = maxT: nextMu = 0.
    # Bedingungen: nextMu <= m <= lConj[t] und sumSoFar + m <= kMax.
    # Faktor bei Schritt t: q^(nextMu * (lConj[t] - m)) * QBinom(lConj[t] - nextMu, m - nextMu, q)
    recPart := function(t, nextMu, sumSoFar, ways)
        local upper, m, fac;
        if t = 0 then
            res[sumSoFar + 1] := res[sumSoFar + 1] + ways;
            return;
        fi;
        # Falls nextMu > kMax - sumSoFar, kann kein gültiges m existieren
        # (da m >= nextMu für alle verbleibenden t, also mind. t * nextMu nötig!)
        if sumSoFar + t * nextMu > kMax then return; fi;
        upper := Minimum(lConj[t], kMax - sumSoFar);
        for m in [nextMu .. upper] do
            fac := q^(nextMu * (lConj[t] - m)) * QBinom(lConj[t] - nextMu, m - nextMu, q);
            if fac <> 0 then
                recPart(t - 1, m, sumSoFar + m, ways * fac);
            fi;
        od;
    end;
    recPart(maxT, 0, 0, 1);
    return res;
end;

# Zähle Untermoduln W <= V (gegeben durch Matrizen mats auf GF(2)^n)
# mit dim(W) = s (für s = 0..sMax) und W \cap K = 0 (K = Basis von Unterraum in GF(2)^n)
# über aufsteigende minimale Untermoduln (für kleine Komponenten oder K <> 0).
CountDisjointSubmodulesUp := function(n, mats, Kbasis, sMax)
    local res, visited, recUp, kDim;
    res := List([0..sMax], i -> 0);
    res[1] := 1; # W = 0
    if n = 0 or sMax = 0 then return res; fi;
    kDim := Length(Kbasis);
    visited := List([1..sMax], i -> NewDictionary(false, true));

    recUp := function(W, dimW)
        local comp, fullB, i, v, qMats, qMod, minSubs, sub, fullW, newDim;
        if dimW >= sMax or dimW >= n then return; fi;
        # Komplementbasis zu W in GF(2)^n
        comp := [];
        fullB := ShallowCopy(W);
        for i in [1..n] do
            v := List([1..n], x -> 0*Z(2)); v[i] := Z(2)^0;
            if Length(fullB) = 0 or SolutionMat(fullB, v) = fail then
                Add(comp, v); Add(fullB, v);
            fi;
        od;
        # Induzierte Matrizen auf V/W (Basis comp)
        qMats := List(mats, A -> List(comp, vv -> SolutionMat(fullB, vv * A){[dimW + 1 .. n]}));
        qMod := GModuleByMats(qMats, GF(2));
        minSubs := MTX.BasesMinimalSubmodules(qMod);
        for sub in minSubs do
            if dimW + Length(sub) > sMax then continue; fi;
            if dimW = 0 then
                fullW := TriangulizedMat(sub * comp);
            else
                fullW := TriangulizedMat(Concatenation(W, sub * comp));
            fi;
            newDim := Length(fullW);
            # Prüfe W \cap K = 0
            if kDim > 0 and RankMat(Concatenation(fullW, Kbasis)) < newDim + kDim then
                continue;
            fi;
            if LookupDictionary(visited[newDim], fullW) = fail then
                AddDictionary(visited[newDim], fullW, true);
                res[newDim + 1] := res[newDim + 1] + 1;
                if newDim < sMax then
                    recUp(fullW, newDim);
                fi;
            fi;
        od;
    end;

    recUp([], 0);
    return res;
end;

# Polynom-Multiplikation bis Grad sMax (Listen Länge sMax+1, Index s+1 = Koeff von z^s)
PolyMulTrunc := function(P, Q, sMax)
    local R, i, j;
    R := List([0..sMax], x -> 0);
    for i in [0..sMax] do
        if P[i+1] = 0 then continue; fi;
        for j in [0..sMax - i] do
            if Q[j+1] = 0 then continue; fi;
            R[i + j + 1] := R[i + j + 1] + P[i+1] * Q[j+1];
        od;
    od;
    return R;
end;

# Zähle A-invariante Unterräume U <= GF(2)^n der Kodimension s (s = 0..sMax)
# mit U + B0 = GF(2)^n, für EINE Matrix A in GL(n, 2) und A-invariantes B0.
# Dual: A^T-invariante W <= GF(2)^n der Dim s mit W \cap B0^perp = 0.
FixCountSingleMat := function(A, B0, sMax)
    local n, AT, Kbasis, minPoly, facs, f, degF, q,
          fMat, fPow, Vbasis, dimV, AV, KV,
          polyTotal, polyComp, rPrev, rCur, lConj, Mpow, bCounts, k,
          idx, mult, fixKer, fixInK;
    n := Length(A);
    if n = 0 then
        polyTotal := List([0..sMax], x -> 0); polyTotal[1] := 1; return polyTotal;
    fi;
    AT := TransposedMat(A);
    if Length(B0) = 0 then
        Kbasis := IdentityMat(n, GF(2));
    elif Length(B0) = n then
        Kbasis := [];
    else
        Kbasis := NullspaceMat(TransposedMat(B0));
    fi;

    # Ultraschneller Spezialfall sMax = 1: nur Fixvektoren in ker(AT - I) \ Kbasis!
    if sMax = 1 then
        fixKer := NullspaceMat(AT + IdentityMat(n, GF(2)));
        if Length(Kbasis) = 0 then
            return [1, 2^Length(fixKer) - 1];
        elif Length(fixKer) = 0 then
            return [1, 0];
        else
            fixInK := SumIntersectionMat(fixKer, Kbasis)[2];
            return [1, 2^Length(fixKer) - 2^Length(fixInK)];
        fi;
    fi;

    minPoly := MinimalPolynomial(GF(2), AT);
    facs := Collected(Factors(PolynomialRing(GF(2)), minPoly));

    polyTotal := List([0..sMax], x -> 0);
    polyTotal[1] := 1;

    for idx in [1..Length(facs)] do
        f := facs[idx][1];
        mult := facs[idx][2];
        degF := DegreeOfLaurentPolynomial(f);
        q := 2^degF;
        fMat := Value(f, AT);
        fPow := fMat^mult;
        Vbasis := NullspaceMat(fPow);
        dimV := Length(Vbasis);
        if dimV = 0 then continue; fi;

        # Einschränkung von AT auf Vbasis
        AV := List(Vbasis, vv -> SolutionMat(Vbasis, vv * AT));
        # Schnitt K \cap Vbasis in Koordinaten von Vbasis
        if Length(Kbasis) = 0 then
            KV := [];
        else
            KV := SumIntersectionMat(Vbasis, Kbasis)[2];
            if Length(KV) > 0 then
                KV := BaseMat(List(KV, vv -> SolutionMat(Vbasis, vv)));
            fi;
        fi;

        if Length(KV) = 0 then
            # Schnelle Birkhoff/Hall-Formel!
            # Berechne lConj aus dim ker(f(AV)^t)
            fMat := Value(f, AV);
            lConj := [];
            rPrev := 0;
            Mpow := IdentityMat(dimV, GF(2));
            while rPrev < dimV do
                Mpow := Mpow * fMat;
                rCur := Length(NullspaceMat(Mpow));
                Add(lConj, (rCur - rPrev) / degF);
                rPrev := rCur;
            od;
            bCounts := BirkhoffCounts(lConj, q, QuoInt(sMax, degF));
            polyComp := List([0..sMax], x -> 0);
            for k in [0 .. QuoInt(sMax, degF)] do
                polyComp[k * degF + 1] := bCounts[k + 1];
            od;
        else
            polyComp := CountDisjointSubmodulesUp(dimV, [AV], KV, Minimum(sMax, dimV - Length(KV)));
            while Length(polyComp) <= sMax do Add(polyComp, 0); od;
        fi;

        polyTotal := PolyMulTrunc(polyTotal, polyComp, sMax);
    od;
    return polyTotal;
end;

# Zähle g-invariante F_2[H_j]-Untermoduln U <= [M, C_p] der Kodim s (s=0..sMax)
# mit U + B0non = [M, C_p], dual via Transponierte.
FixCountNonTriv := function(gNon, MsNon, MtNon, j, B0non, sMax)
    local n, Kbasis, matsT;
    n := Length(gNon);
    if n = 0 or sMax < 2 then
        return Concatenation([1], List([1..sMax], x -> 0));
    fi;
    if Length(B0non) = 0 then
        return Concatenation([1], List([1..sMax], x -> 0));
    elif Length(B0non) = n then
        Kbasis := [];
    else
        Kbasis := NullspaceMat(TransposedMat(B0non));
    fi;
    if j = 0 then
        matsT := [TransposedMat(gNon), TransposedMat(MsNon)];
    else
        matsT := [TransposedMat(gNon), TransposedMat(MsNon), TransposedMat(MtNon)];
    fi;
    return CountDisjointSubmodulesUp(n, matsT, Kbasis, Minimum(sMax, n - Length(Kbasis)));
end;

# ---------------------------------------------------------------------------
# Hauptfunktion für j = 0: Exakte Burnside-Bahnenzahl auf zulässigen U <= M
# der Gesamtkodimension codExact, aufgeschlüsselt nach fLayer = sFix in [0..codExact].
# Gibt Liste von [fLayer, count] zurück (nur Einträge mit count > 0).
# ---------------------------------------------------------------------------
# Hilfsfunktion: Schnelle Konjugationsklassen einer Matrixgruppe G über GF(2)
# (nutzt IsomorphismPcGroup falls auflösbar — 100x schneller als Matrix-ConjugacyClasses!)
FastMatrixConjugacyClasses := function(G)
    local iso, P, ccs;
    if Size(G) = 1 then return [[One(G), 1]]; fi;
    if IsSolvableGroup(G) then
        iso := IsomorphismPcGroup(G);
        P := Image(iso);
        ccs := ConjugacyClasses(P);
        return List(ccs, cl -> [PreImagesRepresentative(iso, Representative(cl)), Size(cl)]);
    fi;
    ccs := ConjugacyClasses(G);
    return List(ccs, cl -> [Representative(cl), Size(cl)]);
end;

BurnsideCountJ0 := function(matGrp, MsM, dimM, basisM0, codExact)
    local Bfix, Bnon, dFix, dNon, fullSplit, B0fix, B0non, v, coord, cFix, cNon,
          MsNon, classes, sums, cl, g, sz, gFix, gNon, pFix, pNon,
          sFix, sNon, ordG, res, c1, c2, onlyFix, Gfix, gensFix;

    Bfix := NullspaceMat(MsM + IdentityMat(dimM, GF(2)));
    Bnon := BaseMat(MsM + IdentityMat(dimM, GF(2)));
    dFix := Length(Bfix);
    dNon := Length(Bnon);
    fullSplit := Concatenation(Bfix, Bnon);

    B0fix := []; B0non := [];
    for v in basisM0 do
        coord := SolutionMat(fullSplit, v);
        if dFix > 0 then
            cFix := coord{[1..dFix]};
            if cFix <> Zero(cFix) then Add(B0fix, cFix); fi;
        fi;
        if dNon > 0 then
            cNon := coord{[dFix+1..dimM]};
            if cNon <> Zero(cNon) then Add(B0non, cNon); fi;
        fi;
    od;
    if Length(B0fix) > 0 then B0fix := BaseMat(B0fix); fi;
    if Length(B0non) > 0 then B0non := BaseMat(B0non); fi;

    # Schneller Ausgang wenn Nukleus zu klein für codExact!
    if Length(B0fix) + Length(B0non) < codExact then return []; fi;

    onlyFix := (codExact = 1 or dNon = 0 or Length(B0non) = 0);
    if onlyFix then
        if Length(B0fix) < codExact then return []; fi;
        gensFix := List(GeneratorsOfGroup(matGrp), A -> List(Bfix, vv -> SolutionMat(Bfix, vv * A)));
        if Length(gensFix) = 0 then Gfix := Group(IdentityMat(dFix, GF(2)));
        else Gfix := Group(gensFix); fi;
        ordG := Size(Gfix);
        classes := FastMatrixConjugacyClasses(Gfix);
        sums := 0;
        for cl in classes do
            pFix := FixCountSingleMat(cl[1], B0fix, codExact);
            sums := sums + cl[2] * pFix[codExact + 1];
        od;
        if sums mod ordG <> 0 then Error("Burnside-Summe (onlyFix) nicht teilbar!"); fi;
        if sums > 0 then return [[codExact, sums / ordG]]; fi;
        return [];
    fi;

    MsNon := List(Bnon, vv -> SolutionMat(Bnon, vv * MsM));
    ordG := Size(matGrp);
    classes := FastMatrixConjugacyClasses(matGrp);
    sums := List([0..codExact], x -> 0);

    for cl in classes do
        g := cl[1];
        sz := cl[2];
        if dFix > 0 then
            gFix := List(Bfix, vv -> SolutionMat(Bfix, vv * g));
            pFix := FixCountSingleMat(gFix, B0fix, codExact);
        else
            pFix := Concatenation([1], List([1..codExact], x -> 0));
        fi;
        if dNon > 0 and codExact >= 2 and Length(B0non) > 0 then
            gNon := List(Bnon, vv -> SolutionMat(Bnon, vv * g));
            pNon := FixCountNonTriv(gNon, MsNon, fail, 0, B0non, codExact);
            while Length(pNon) <= codExact do Add(pNon, 0); od;
        else
            pNon := Concatenation([1], List([1..codExact], x -> 0));
        fi;
        for sFix in [0..codExact] do
            sNon := codExact - sFix;
            c1 := pFix[sFix + 1];
            c2 := pNon[sNon + 1];
            if c1 <> 0 and c2 <> 0 then
                sums[sFix + 1] := sums[sFix + 1] + sz * c1 * c2;
            fi;
        od;
    od;

    res := [];
    for sFix in [0..codExact] do
        if sums[sFix + 1] mod ordG <> 0 then
            Error("Burnside-Summe nicht durch |matGrp| teilbar!");
        fi;
        if sums[sFix + 1] > 0 then
            Add(res, [sFix, sums[sFix + 1] / ordG]);
        fi;
    od;
    return res;
end;

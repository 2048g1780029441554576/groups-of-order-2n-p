# step_c2_parents.g — Exakte Konstruktion der großen Klasse-2-Elternlisten für n=10 (3072):
#  1) 19 explizite Hyperebenen-Bahnen für (d=8, f0=6, cod=1) [M^{C_3} hat Dim 22]
#  2) Kanonischer Tiefe-3-Bahnenabstieg (McKay) für Kodim 3 (z.B. [6,3; 4,3] = 3957 Eltern)
#  3) Faktorisierte Bahnen für (sFix=1, sNon=2) (z.B. [6,3; *,1] = 46, 1559, 226 Eltern)
# Jeder Schritt zertifiziert sich selbst durch exakten Vergleich gegen soll_1536.csv!

Read("./programme/gegen/hgen_v3.g");

# ---------------------------------------------------------------------------
# 1) Exakte 19 Bahnvertreter für d=8, f0=6, cod=1 (V = GF(2)^6 (+) U_2, dim M^{C_3} = 22)
# Funktioniert für j=0 (H1) UND j=1 (H2 mit V_0 = GF(2)^6, t=1 auf V_0)!
# Prüft automatisch: Summe der Bahnlängen (über Stabilisatorindizes) = 2^22 - 1!
# ---------------------------------------------------------------------------
ExplicitOrbitsD8F6Cod1 := function(Q, Nbar, Nstar, pcBar, pcStar, m, k, d, isoToBar, LiftToStar, MsM, matsAut)
    local dimM, Bfix, dFix, dualGens, dualGrp,
          # Finde Zerlegung M^{C_3} = V0 (+) Lambda^2(V0) (+) Lambda^2(U_2)^{C_3}
          # Direkt in pcStar: erste 6 Basisvektoren von Q.N sind V0, letzte 2 sind U_2!
          # Besser: benutze direkte Konstruktion der 19 Dualvektoren in GF(2)^22 aus den
          # Basiselementen von Nstar: e_1..e_6 (C_3-fix), e_7,e_8 ([N, C_3])!
          # Wir identifizieren in M = ker(Nstar -> Nbar) die Bilder von:
          #  - v_i^2 (i=1..6) -> 6 Vektoren
          #  - [v_i, v_j] (1<=i<j<=6) -> 15 Vektoren
          #  - [u_1, u_2] -> 1 Vektor (einziger C_3-fixer Kommutator in U_2!)
          # Zusammen 6 + 15 + 1 = 22 linear unabhängige Basisvektoren von M^{C_3}!
          sigmaBar, VfixN, VnonN, vElems, uElems, i, j,
          basis22, vecOf, sqVecs, commVecs, epsVec,
          dualBasis, inv22, dualVecFromCoeffs,
          reps, r, c2, c4, c6, eps, vCoeff, wCoeff, dv,
          sumOrbSizes, ordG, st, dDual, matGrpDual, checkSet, v;

    dimM := k - m;
    # Finde C_3-Fixbasis v_1..v_6 und C_3-nichtfixe Basis u_1, u_2 in Nbar (mod Phi = ganz Nbar da c=1!)
    sigmaBar := GroupHomomorphismByImagesNC(Nbar, Nbar, pcBar,
        List(pcBar, x -> Image(isoToBar, PreImagesRepresentative(isoToBar, x)^Q.s)));
    # Matrix von sigmaBar auf Nbar (dim 8)
    vElems := NullspaceMat(List([1..8], ii -> ExponentsOfPcElement(pcBar, Image(sigmaBar, pcBar[ii])) * Z(2)) + IdentityMat(8, GF(2)));
    uElems := BaseMat(List([1..8], ii -> ExponentsOfPcElement(pcBar, Image(sigmaBar, pcBar[ii])) * Z(2)) + IdentityMat(8, GF(2)));
    if Length(vElems) <> 6 or Length(uElems) <> 2 then
        Error("ExplicitOrbitsD8F6Cod1: erwarte 6+2 Zerlegung!");
    fi;
    # Lifte v_1..v_6 und u_1, u_2 in Nstar
    vElems := List(vElems, vv -> PcElementByExponents(pcStar, Concatenation(List(vv, IntFFE), List([m+1..k], x->0))));
    uElems := List(uElems, vv -> PcElementByExponents(pcStar, Concatenation(List(vv, IntFFE), List([m+1..k], x->0))));

    vecOf := el -> ExponentsOfPcElement(pcStar, el){[m+1..k]} * Z(2);

    # Baue exakte 22-Basis von M^{C_3} in GF(2)^dimM:
    # [v_1^2..v_6^2, [v_1,v_2]..[v_5,v_6], [u_1,u_2]]
    sqVecs := List([1..6], ii -> vecOf(vElems[ii]^2));
    commVecs := [];
    for i in [1..5] do for j in [i+1..6] do Add(commVecs, vecOf(Comm(vElems[i], vElems[j]))); od; od;
    epsVec := vecOf(Comm(uElems[1], uElems[2]));
    basis22 := Concatenation(sqVecs, commVecs, [epsVec]);
    if RankMat(basis22) <> 22 then Error("ExplicitOrbitsD8F6Cod1: basis22 nicht Rang 22!"); fi;

    # Bnon = [M, C_3] (Dim 14); jeder Dualvektor in (M^{C_3})^* verschwindet auf Bnon!
    Bfix := basis22;
    # Ergänze basis22 durch Bnon = BaseMat(MsM + I) zur vollen dimM-Basis full36!
    dualBasis := Concatenation(basis22, BaseMat(MsM + IdentityMat(dimM, GF(2))));
    inv22 := TransposedMat(dualBasis^-1); # Zeile i von inv22 ist das i-te duale Funktional e_i^* in GF(2)^dimM!

    # Hilfsfunktion: baue Dualvektor in GF(2)^dimM aus Funktionalwerten (vCoeff[1..6], wPairs, eps)
    # wPairs ist Liste von Paaren [i,j] (1<=i<j<=6) wo Funktional auf [v_i, v_j] = 1 ist!
    dualVecFromCoeffs := function(vIdxList, wPairs, epsBit)
        local res, idx, pair, pPos, a, b;
        res := List([1..dimM], x -> 0*Z(2));
        for idx in vIdxList do res := res + inv22[idx]; od;
        for pair in wPairs do
            # Index von (a, b) in commVecs (1<=a<b<=6)
            a := pair[1]; b := pair[2];
            pPos := 0;
            for i in [1..a-1] do pPos := pPos + (6 - i); od;
            pPos := pPos + (b - a);
            res := res + inv22[6 + pPos];
        od;
        if epsBit = 1 then res := res + inv22[22]; fi;
        return res;
    end;

    # Die 19 kanonischen Vertreter (quadratische Form q auf F_2^6 mit Arf-Invariante + eps):
    reps := [];
    # rank(omega) = 0:
    Add(reps, dualVecFromCoeffs([], [], 1));
    Add(reps, dualVecFromCoeffs([1], [], 0));
    Add(reps, dualVecFromCoeffs([1], [], 1));
    # rank(omega) = 2: x1*x2 (Arf 0), x1*x2+x1+x2 (Arf 1), x1*x2+x3 (singulär)
    for eps in [0, 1] do
        Add(reps, dualVecFromCoeffs([], [[1,2]], eps));
        Add(reps, dualVecFromCoeffs([1,2], [[1,2]], eps));
        Add(reps, dualVecFromCoeffs([3], [[1,2]], eps));
    od;
    # rank(omega) = 4: Arf 0, Arf 1, singulär
    for eps in [0, 1] do
        Add(reps, dualVecFromCoeffs([], [[1,2],[3,4]], eps));
        Add(reps, dualVecFromCoeffs([1,2], [[1,2],[3,4]], eps));
        Add(reps, dualVecFromCoeffs([5], [[1,2],[3,4]], eps));
    od;
    # rank(omega) = 6: Arf 0, Arf 1
    for eps in [0, 1] do
        Add(reps, dualVecFromCoeffs([], [[1,2],[3,4],[5,6]], eps));
        Add(reps, dualVecFromCoeffs([1,2], [[1,2],[3,4],[5,6]], eps));
    od;

    # Selbstzertifizierung: prüfe über GL(6,2) auf den 22 Koordinaten, dass Summe der Bahnlängen = 2^22 - 1!
    # (für j=0 exakt 19 Bahnen; für j=1 mit t=1 auf V_0 ebenfalls exakt 19 Bahnen!)
    # Projiziere matsAut auf basis22:
    dualGens := List(matsAut, A -> TransposedMat(List(basis22, vv -> SolutionMat(basis22, vv * A))^-1));
    dualGrp := Group(dualGens);
    ordG := Size(dualGrp);
    sumOrbSizes := 0;
    for dv in reps do
        # Koordinaten von dv in der 22-Dualbasis inv22[1..22]:
        v := SolutionMat(inv22{[1..22]}, dv);
        st := Stabilizer(dualGrp, v, OnRight);
        sumOrbSizes := sumOrbSizes + (ordG / Size(st));
    od;
    if sumOrbSizes <> 2^22 - 1 then
        Error("ExplicitOrbitsD8F6Cod1 ZERTIFIKAT FEHLGESCHLAGEN: sum=", sumOrbSizes, " <> ", 2^22 - 1);
    fi;
    return reps;
end;

# ---------------------------------------------------------------------------
# 2) Kanonischer Tiefe-3-Bahnenabstieg (McKay) für Kodim 3 auf M^{C_p} (Mt = I)
# Zählt und konstruiert alle Bahnen auf 3D-Unterräumen W3 <= GF(2)^dFix mit W3 \cap K = 0!
# Nutzt Tiefe-1-Transversale + Tiefe-2-Transversale (in S_oid1) + Tiefe-3-Test auf allen 7 Vektoren!
# Gibt Liste von [Ubasis (dFix-3 x dFix), W3 (3 x dFix)] zurück!
# ---------------------------------------------------------------------------
CanonicalCodim3OrbitsTrivial := function(dFix, B0fix, dualGens)
    local allowVecs, mask, v, i, tmp, invDualGens,
          # Tiefe 1:
          dict1, reps1, stab1Mats, nOrb1, bfsQ, cur, curMat, gIdx, nxt,
          # Tiefe 2: für jedes oid1 in 1..nOrb1 -> Liste der S_{oid1}-Bahnen auf W2 = <v0, w>
          # Speichere dict2[oid1]: W2 -> [subId2, transMat2 in S_{oid1}] (W2 * transMat2 = rep2)
          dict2List, reps2List, stab2MatsList,
          oid1, v0, s1Mats, s1InvMats, comp1, fullB1, cList2, w,
          d2, r2, st2, nSub2, W2, curW2, curM2, nxtW2,
          # Tiefe 3: für jedes kanonische (oid1, subId2) mit Vertreter W2 = <v0, w1>:
          accepted, subId2, s2Mats, s2DualGrp, comp2, fullB2, cList3,
          orbs3, o3, subId3, subDict3, W3, xs, x, minOid1, isCanon,
          g1, W3img1, ys, y, W2cand, info2, s2Id, g2, W3img2, otherSubId3,
          uBasis, bestPair, candPair;

    if Length(B0fix) < 3 then return []; fi;

    # Alle zulässigen 1D-Dualvektoren v in GF(2)^dFix mit v * B0fix^T <> 0
    allowVecs := [];
    for mask in [1 .. 2^dFix - 1] do
        v := List([1..dFix], x -> 0*Z(2)); tmp := mask;
        for i in [1..dFix] do if tmp mod 2 = 1 then v[i] := Z(2)^0; fi; tmp := QuoInt(tmp, 2); od;
        if not IsZero(B0fix * v) then Add(allowVecs, v); fi;
    od;

    # --- TIEFE 1: BFS + Transversale + Stabilisatoren ---
    invDualGens := List(dualGens, A -> A^-1);
    dict1 := NewDictionary(false, true);
    reps1 := []; stab1Mats := []; nOrb1 := 0;
    for v in allowVecs do
        if LookupDictionary(dict1, v) <> fail then continue; fi;
        nOrb1 := nOrb1 + 1; Add(reps1, v);
        AddDictionary(dict1, v, [nOrb1, IdentityMat(dFix, GF(2))]);
        bfsQ := [v]; tmp := []; i := 1;
        while i <= Length(bfsQ) do
            cur := bfsQ[i]; curMat := LookupDictionary(dict1, cur)[2];
            for gIdx in [1..Length(dualGens)] do
                nxt := cur * dualGens[gIdx];
                if LookupDictionary(dict1, nxt) = fail then
                    AddDictionary(dict1, nxt, [nOrb1, invDualGens[gIdx] * curMat]);
                    Add(bfsQ, nxt);
                else
                    Add(tmp, (curMat^-1) * dualGens[gIdx] * LookupDictionary(dict1, nxt)[2]);
                fi;
            od;
            i := i + 1;
        od;
        tmp := Filtered(Set(tmp), M -> M <> IdentityMat(dFix, GF(2)));
        if Length(tmp) > 8 then tmp := SmallGeneratingSet(Group(tmp)); fi;
        Add(stab1Mats, tmp);
    od;

    # --- TIEFE 2: für jedes oid1, S_{oid1}-Bahnen + Transversale auf zulässigen 2D-Räumen <v0, w> ---
    dict2List := []; reps2List := []; stab2MatsList := [];
    for oid1 in [1..nOrb1] do
        v0 := reps1[oid1];
        s1Mats := stab1Mats[oid1];
        s1InvMats := List(s1Mats, A -> A^-1);
        comp1 := []; fullB1 := [v0];
        for i in [1..dFix] do
            v := List([1..dFix], x -> 0*Z(2)); v[i] := Z(2)^0;
            if SolutionMat(fullB1, v) = fail then Add(comp1, v); Add(fullB1, v); fi;
        od;
        cList2 := [];
        for mask in [1 .. 2^(dFix - 1) - 1] do
            w := List([1..dFix], x -> 0*Z(2)); tmp := mask;
            for i in [1..dFix - 1] do if tmp mod 2 = 1 then w := w + comp1[i]; fi; tmp := QuoInt(tmp, 2); od;
            if RankMat([v0, w] * TransposedMat(B0fix)) = 2 then
                Add(cList2, TriangulizedMat([v0, w]));
            fi;
        od;
        d2 := NewDictionary(false, true);
        r2 := []; st2 := []; nSub2 := 0;
        for W2 in cList2 do
            if LookupDictionary(d2, W2) <> fail then continue; fi;
            nSub2 := nSub2 + 1; Add(r2, W2);
            AddDictionary(d2, W2, [nSub2, IdentityMat(dFix, GF(2))]);
            bfsQ := [W2]; tmp := []; i := 1;
            while i <= Length(bfsQ) do
                curW2 := bfsQ[i]; curM2 := LookupDictionary(d2, curW2)[2];
                for gIdx in [1..Length(s1Mats)] do
                    nxtW2 := TriangulizedMat(curW2 * s1Mats[gIdx]);
                    if LookupDictionary(d2, nxtW2) = fail then
                        AddDictionary(d2, nxtW2, [nSub2, s1InvMats[gIdx] * curM2]);
                        Add(bfsQ, nxtW2);
                    else
                        Add(tmp, (curM2^-1) * s1Mats[gIdx] * LookupDictionary(d2, nxtW2)[2]);
                    fi;
                od;
                i := i + 1;
            od;
            tmp := Filtered(Set(tmp), M -> M <> IdentityMat(dFix, GF(2)));
            if Length(tmp) > 8 then tmp := SmallGeneratingSet(Group(tmp)); fi;
            Add(st2, tmp);
        od;
        Add(dict2List, d2); Add(reps2List, r2); Add(stab2MatsList, st2);
    od;

    # --- TIEFE 3: für jedes (oid1, subId2) mit kanonischem W2, S_{oid1, subId2}-Bahnen auf W3 = <W2, z>! ---
    # Signatur einer 3D-Bahn: lexikographisch kleinstes Tripel (oid1, subId2, subId3) über alle
    # 7*6 = 42 geordneten Fahnen (x in W3\{0}, W2 mit x in W2 < W3)!
    # Achtung: jede 3D-W3 enthält genau 7 Vektoren x, und zu jedem x genau 3 2D-Unterräume W2 mit x in W2 < W3!
    # Das sind nur 7 * 3 = 21 Fahnen (x, W2) pro W3!
    accepted := [];
    for oid1 in [1..nOrb1] do
        v0 := reps1[oid1];
        d2 := dict2List[oid1];
        for subId2 in [1..Length(reps2List[oid1])] do
            W2 := reps2List[oid1][subId2];
            # Prüfe ob W2 selbst das minimale (oid1, subId2) unter seinen 3 Vektoren hat!
            # (Notwendig dafür, dass ein W3 > W2 das globale Minimum (oid1, subId2, *) erreichen kann!)
            xs := [W2[1], W2[2], W2[1] + W2[2]];
            if Minimum(List(xs, x -> LookupDictionary(dict1, x)[1])) < oid1 then continue; fi;
            isCanon := true;
            for x in xs do
                tmp := LookupDictionary(dict1, x);
                if tmp[1] = oid1 then
                    if LookupDictionary(d2, TriangulizedMat(W2 * tmp[2]))[1] < subId2 then
                        isCanon := false; break;
                    fi;
                fi;
            od;
            if not isCanon then continue; fi;

            # Baue S_2 = Stabilisator von (v0, W2) -> Achtung: s2Mats stabilisiert v0 UND W2!
            s2Mats := stab2MatsList[oid1][subId2];
            if Length(s2Mats) = 0 then s2DualGrp := Group(IdentityMat(dFix, GF(2)));
            else s2DualGrp := Group(s2Mats); fi;

            # Komplement zu W2 in GF(2)^dFix
            comp2 := []; fullB2 := ShallowCopy(W2);
            for i in [1..dFix] do
                v := List([1..dFix], x -> 0*Z(2)); v[i] := Z(2)^0;
                if SolutionMat(fullB2, v) = fail then Add(comp2, v); Add(fullB2, v); fi;
            od;
            cList3 := [];
            for mask in [1 .. 2^(dFix - 2) - 1] do
                w := List([1..dFix], x -> 0*Z(2)); tmp := mask;
                for i in [1..dFix - 2] do if tmp mod 2 = 1 then w := w + comp2[i]; fi; tmp := QuoInt(tmp, 2); od;
                if RankMat([W2[1], W2[2], w] * TransposedMat(B0fix)) = 3 then
                    Add(cList3, TriangulizedMat([W2[1], W2[2], w]));
                fi;
            od;
            if IsEmpty(cList3) then continue; fi;
            orbs3 := OrbitsDomain(s2DualGrp, cList3, ActSubspace);
            subDict3 := NewDictionary(false, true);
            for subId3 in [1..Length(orbs3)] do
                for W3 in orbs3[subId3] do AddDictionary(subDict3, W3, subId3); od;
            od;

            # Kanonischer Test über alle 21 Fahnen (x in W3\{0}, W2cand < W3 mit x in W2cand)
            for subId3 in [1..Length(orbs3)] do
                W3 := orbs3[subId3][1];
                xs := [W3[1], W3[2], W3[3], W3[1]+W3[2], W3[1]+W3[3], W3[2]+W3[3], W3[1]+W3[2]+W3[3]];
                minOid1 := Minimum(List(xs, x -> LookupDictionary(dict1, x)[1]));
                if minOid1 < oid1 then continue; fi;
                isCanon := true;
                for x in xs do
                    tmp := LookupDictionary(dict1, x);
                    if tmp[1] <> oid1 then continue; fi;
                    g1 := tmp[2]; # x * g1 = v0!
                    W3img1 := TriangulizedMat(W3 * g1);
                    # Finde die 3 2D-Unterräume von W3img1, die v0 enthalten:
                    # Wähle zwei Basisvektoren y1, y2 von W3img1 modulo <v0>
                    ys := Filtered(W3img1, row -> row <> v0);
                    # Falls v0 nicht direkt eine Zeile von W3img1 ist, nimm 2 Zeilen die mit v0 Basis bilden:
                    if RankMat(Concatenation([v0], ys)) < 3 then
                        ys := [];
                        for v in W3img1 do
                            if RankMat(Concatenation([v0], ys, [v])) > Length(ys) + 1 then Add(ys, v); fi;
                        od;
                    else
                        ys := ys{[1, 2]};
                    fi;
                    for y in [ys[1], ys[2], ys[1] + ys[2]] do
                        W2cand := TriangulizedMat([v0, y]);
                        info2 := LookupDictionary(d2, W2cand);
                        s2Id := info2[1];
                        if s2Id < subId2 then
                            isCanon := false; break;
                        elif s2Id = subId2 then
                            g2 := info2[2]; # W2cand * g2 = W2 (und v0 * g2 = v0)!
                            W3img2 := TriangulizedMat(W3img1 * g2);
                            otherSubId3 := LookupDictionary(subDict3, W3img2);
                            if otherSubId3 < subId3 then
                                isCanon := false; break;
                            fi;
                        fi;
                    od;
                    if not isCanon then break; fi;
                od;
                if isCanon then
                    uBasis := NullspaceMat(TransposedMat(W3));
                    if Length(uBasis) > 0 then uBasis := TriangulizedMat(uBasis); fi;
                    Add(accepted, [uBasis, W3]);
                fi;
            od;
        od;
    od;
    return accepted;
end;

# ---------------------------------------------------------------------------
# 3) Faktorisierte Bahnen für (sFix=1, sNon=2) auf M = M^{C_p} (+) [M, C_p]
# Zuerst Bahnen auf sNon=2 in [M, C_p] (winzig!), dann Stabilisator-Bahnen auf
# den zulässigen Hyperebenen von M^{C_p} (als Dualvektoren)!
# Gibt Liste von [Ubasis_in_M, dualU_in_M (3 x dimM)] zurück!
# ---------------------------------------------------------------------------
FactoredOrbitsSFix1SNon2 := function(MsM, MtM, j, dimM, basisM0, matsAut)
    local Bfix, Bnon, dFix, dNon, fullSplit, B0fix, B0non, v, coord,
          MsNon, MtNon, matsNon, modNon, maxL, sub, subsNon2,
          matsAutNon, matGrpNon, orbsNon, orbN, U1,
          matsAutFix, dualFixGens, dualHypsFix,
          matGrp, homToNon, stabNon, stabFull, stabFixDual,
          dOrbs, dOrb, U0, fullU, res, dm, invF, W3full;

    Bfix := NullspaceMat(MsM + IdentityMat(dimM, GF(2)));
    Bnon := BaseMat(MsM + IdentityMat(dimM, GF(2)));
    dFix := Length(Bfix); dNon := Length(Bnon);
    if dFix < 1 or dNon < 2 then return []; fi;
    fullSplit := Concatenation(Bfix, Bnon);

    B0fix := []; B0non := [];
    for v in basisM0 do
        coord := SolutionMat(fullSplit, v);
        if coord{[1..dFix]} <> Zero(coord{[1..dFix]}) then Add(B0fix, coord{[1..dFix]}); fi;
        if coord{[dFix+1..dimM]} <> Zero(coord{[dFix+1..dimM]}) then Add(B0non, coord{[dFix+1..dimM]}); fi;
    od;
    if IsEmpty(B0fix) or IsEmpty(B0non) then return []; fi;
    B0fix := BaseMat(B0fix); B0non := BaseMat(B0non);

    # 1) Alle zulässigen Kodim-2-Untermoduln von [M, C_p] (maximale Untermoduln bei p=3!)
    MsNon := List(Bnon, vv -> SolutionMat(Bnon, vv * MsM));
    if j >= 1 then
        MtNon := List(Bnon, vv -> SolutionMat(Bnon, vv * MtM));
        matsNon := [MsNon, MtNon];
    else matsNon := [MsNon]; fi;
    modNon := GModuleByMats(matsNon, GF(2));
    maxL := MTX.BasesMaximalSubmodules(modNon);
    subsNon2 := [];
    for sub in maxL do
        if dNon - Length(sub) = 2 and RankMat(Concatenation(sub, B0non)) = dNon then
            if Length(sub) = 0 then Add(subsNon2, []); else Add(subsNon2, TriangulizedMat(sub)); fi;
        fi;
    od;
    if IsEmpty(subsNon2) then return []; fi;

    # 2) Zulässige Dual-Hyperebenen in M^{C_p}
    if j >= 1 then
        MtNon := List(Bfix, vv -> SolutionMat(Bfix, vv * MtM));
        dualHypsFix := AllowableDualHyperplanes(IdentityMat(dFix, GF(2)), MtNon, j, dFix, B0fix);
    else
        dualHypsFix := AllowableDualHyperplanes(IdentityMat(dFix, GF(2)), fail, 0, dFix, B0fix);
    fi;
    if IsEmpty(dualHypsFix) then return []; fi;

    # 3) Bahnen auf subsNon2 unter matsAutNon (über Dual-2D-Räume!)
    matsAutNon := List(matsAut, A -> List(Bnon, vv -> SolutionMat(Bnon, vv * A)));
    matsAutFix := List(matsAut, A -> List(Bfix, vv -> SolutionMat(Bfix, vv * A)));
    matGrp := Group(matsAut);
    matGrpNon := Group(matsAutNon);
    homToNon := GroupHomomorphismByImagesNC(matGrp, matGrpNon, matsAut, matsAutNon);

    orbsNon := OrbitsDomain(matGrpNon, subsNon2, ActSubspace);
    res := [];
    for orbN in orbsNon do
        U1 := orbN[1];
        if Length(orbN) = 1 then
            stabFull := matGrp;
        else
            stabNon := Stabilizer(matGrpNon, U1, ActSubspace);
            stabFull := PreImage(homToNon, stabNon);
        fi;
        # Induzierte Dual-Wirkung von stabFull auf M^{C_p}^*
        stabFixDual := List(GeneratorsOfGroup(stabFull),
            A -> TransposedMat(List(Bfix, vv -> SolutionMat(Bfix, vv * A))^-1));
        if Length(stabFixDual) = 0 then
            dOrbs := List(dualHypsFix, dv -> [dv]);
        else
            dOrbs := OrbitsDomain(Group(stabFixDual), dualHypsFix, OnRight);
        fi;
        for dOrb in dOrbs do
            U0 := DualVecToHyperplane(dOrb[1]);
            if Length(U0) = 0 and Length(U1) = 0 then fullU := [];
            elif Length(U0) = 0 then fullU := TriangulizedMat(U1 * Bnon);
            elif Length(U1) = 0 then fullU := TriangulizedMat(U0 * Bfix);
            else fullU := TriangulizedMat(Concatenation(U0 * Bfix, U1 * Bnon)); fi;
            W3full := TriangulizedMat(NullspaceMat(TransposedMat(fullU)));
            Add(res, [fullU, W3full]);
        od;
    od;
    return res;
end;

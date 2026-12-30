# hgen.g — Schicht-für-Schicht-Konstruktion der Gruppen der Ordnung 2^n * p
# für Teil H_j (G/O_2(G) ≅ H_j = C_p ⋊ C_{2^j}, S = Syl_p(G) nicht normal).
# Autor: Agent „gegen“ (Auftrag H2). Allgemein für jede ungerade Primzahl p,
# jedes 0 <= j <= v_2(p-1) und beliebiges n.

LoadPackage("autpgrp");

# ---------------------------------------------------------------------------
# Hilfsfunktionen: Element der Ordnung 2^j in (Z/pZ)^*
# ---------------------------------------------------------------------------
ElementOfOrder2jModP := function(p, j)
    local g, e;
    if j = 0 then return 1; fi;
    if (p - 1) mod (2^j) <> 0 then
        Error("2^j teilt p-1 nicht!");
    fi;
    g := PrimitiveRootMod(p);
    e := (p - 1) / (2^j);
    return PowerModInt(g, e, p);
end;

# Partitionen von n mit Teilen <= maxPart (als Liste von Vielfachheiten [a_1..a_maxPart])
PartitionsBounded := function(n, maxPart)
    local res, recFn;
    res := [];
    recFn := function(rem, part, mults)
        local k, m;
        if part = 1 then
            m := ShallowCopy(mults);
            m[1] := rem;
            Add(res, m);
            return;
        fi;
        for k in [0 .. QuoInt(rem, part)] do
            m := ShallowCopy(mults);
            m[part] := k;
            recFn(rem - k * part, part - 1, m);
        od;
    end;
    recFn(n, maxPart, List([1..maxPart], i -> 0));
    return res;
end;

# Kompositionen von k in t nichtnegative Summanden
CompositionsNonNeg := function(k, t)
    local res, recFn;
    res := [];
    recFn := function(rem, idx, cur)
        local c, x;
        if idx = t then
            c := ShallowCopy(cur);
            c[t] := rem;
            Add(res, c);
            return;
        fi;
        for x in [0..rem] do
            c := ShallowCopy(cur);
            c[idx] := x;
            recFn(rem - x, idx + 1, c);
        od;
    end;
    recFn(k, 1, List([1..t], i -> 0));
    return res;
end;

# Blockdiagonalmatrix aus Liste von Matrizen über GF(2)
BlockDiagGF2 := function(mats)
    local tot, M, off, A, d, i, j;
    tot := Sum(mats, Length);
    M := NullMat(tot, tot, GF(2));
    off := 0;
    for A in mats do
        d := Length(A);
        for i in [1..d] do
            for j in [1..d] do
                M[off + i][off + j] := A[i][j];
            od;
        od;
        off := off + d;
    od;
    return M;
end;

# Jordanblock J_k der Größe k x k über GF(2) für Aktion von t (t - 1 nilpotent)
# Rechtsaktion: v_1^t = v_1 + v_2, ..., v_{k-1}^t = v_{k-1} + v_k, v_k^t = v_k.
# Sockel (Fixpunkt von t) ist v_k!
JordanBlockGF2 := function(k)
    local M, i;
    M := IdentityMat(k, GF(2));
    for i in [1..k-1] do
        M[i][i+1] := Z(2)^0;
    od;
    return M;
end;

# ---------------------------------------------------------------------------
# Einfache nichttriviale F_2[H_j]-Moduln S_1, ..., S_t und Aut(H_j)-Permutation
# ---------------------------------------------------------------------------
SimpleNonTrivModulesHj := function(p, j)
    local u, MsPerm, MtPerm, i, idx, B, Ms, Mt, modW, facts, simples,
          gPrim, perm, S, MsPow, MtCur, k, found, fMod;
    u := ElementOfOrder2jModP(p, j);
    # Permutationswirkung auf Z/pZ = {0..p-1}:
    # s: x -> x + 1 mod p, t: x -> u * x mod p
    # Augmentationsunterraum W = {v : sum v_i = 0}, Basis e_i = b_i + b_0 (i=1..p-1)
    # Rechtsaktion: b_x^s = b_{x+1}, b_x^t = b_{u*x}.
    MsPerm := NullMat(p, p, GF(2));
    MtPerm := NullMat(p, p, GF(2));
    for i in [0..p-1] do
        MsPerm[i+1][((i + 1) mod p) + 1] := Z(2)^0;
        MtPerm[i+1][((u * i) mod p) + 1] := Z(2)^0;
    od;
    B := [];
    for i in [1..p-1] do
        idx := List([1..p], x -> 0 * Z(2));
        idx[1] := Z(2)^0;
        idx[i+1] := Z(2)^0;
        Add(B, idx);
    od;
    # Matrix auf W in Basis B:
    Ms := List(B, v -> SolutionMat(B, v * MsPerm));
    Mt := List(B, v -> SolutionMat(B, v * MtPerm));
    if j = 0 then
        modW := GModuleByMats([Ms], GF(2));
    else
        modW := GModuleByMats([Ms, Mt], GF(2));
    fi;
    facts := MTX.CollectedFactors(modW);
    # Jeder einfache Faktor tritt mit Vielfachheit 1 auf (Abschnitt 1.6)
    simples := [];
    for fMod in facts do
        if fMod[2] <> 1 then
            Error("Unerwartete Vielfachheit in Augmentationsmodul!");
        fi;
        Add(simples, fMod[1]);
    od;
    # Wirkung eines Erzeugers gPrim von (Z/pZ)^* auf H_j: s -> s^gPrim, t -> t
    gPrim := PrimitiveRootMod(p);
    perm := [];
    for i in [1..Length(simples)] do
        S := simples[i];
        MsPow := S.generators[1]^gPrim;
        if j = 0 then
            fMod := GModuleByMats([MsPow], GF(2));
        else
            fMod := GModuleByMats([MsPow, S.generators[2]], GF(2));
        fi;
        found := fail;
        for k in [1..Length(simples)] do
            if MTX.Isomorphism(fMod, simples[k]) <> fail then
                found := k;
                break;
            fi;
        od;
        if found = fail then Error("Aut(H_j)-Permutation nicht gefunden!"); fi;
        Add(perm, found);
    od;
    return rec(
        p := p, j := j, u := u,
        simples := simples,
        dimSimple := simples[1].dimension,
        autPerm := PermList(perm)
    );
end;

# ---------------------------------------------------------------------------
# Schritt 1: Basis-Schicht (c = 1, N = V elementar-abelsch der Dimension d)
# Liefert alle Isomorphietypen von Erweiterungen 1 -> V -> G -> H_j -> 1
# mit nichttrivialer C_p-Wirkung auf V.
# ---------------------------------------------------------------------------
BaseLayerGroups := function(p, j, d)
    local info, D, t, u, results, kMax, k, f0, comps, autG, orbitsV1, orb, multV1,
          partsV0, multV0, blocksS, blocksT, socIdx, r, a, off, mIdx, S,
          Ms, Mt, extList, w0Vec, F, gens, relOrds, col, i, ii, pow, MtPow,
          row, w, G, pcG, N, sElem, tElem, fixedDim, Mtemp;
    info := SimpleNonTrivModulesHj(p, j);
    D := info.dimSimple;
    t := Length(info.simples);
    u := info.u;
    results := [];
    if d < D then return results; fi;
    autG := Group(info.autPerm);

    # k = Anzahl der einfachen Summanden in V_1 = [V, C_p], k >= 1
    kMax := QuoInt(d, D);
    for k in [1..kMax] do
        f0 := d - k * D;
        # Aut(H_j)-Bahnen auf Vielfachheitstupeln von V_1
        comps := CompositionsNonNeg(k, t);
        orbitsV1 := Orbits(autG, comps, Permuted);
        # Partitionen von f0 für V_0 = V^{C_p} (Teile <= 2^j)
        if f0 = 0 then
            partsV0 := [List([1..2^j], x -> 0)];
        else
            partsV0 := PartitionsBounded(f0, 2^j);
        fi;
        for orb in orbitsV1 do
            multV1 := orb[1];
            for multV0 in partsV0 do
                # Baue Matrizen Ms, Mt für V = V_0 + V_1
                blocksS := [];
                blocksT := [];
                socIdx := []; # [r, basisIndexOfSocOfFirstCopyOfJr] für r < 2^j mit a_r > 0
                off := 0;
                for r in [1..2^j] do
                    for a in [1..multV0[r]] do
                        Add(blocksS, IdentityMat(r, GF(2)));
                        if j > 0 then
                            Add(blocksT, JordanBlockGF2(r));
                        fi;
                        if a = 1 and r < 2^j then
                            Add(socIdx, off + r); # letzter Basisvektor von J_r ist Sockel!
                        fi;
                        off := off + r;
                    od;
                od;
                for mIdx in [1..t] do
                    S := info.simples[mIdx];
                    for a in [1..multV1[mIdx]] do
                        Add(blocksS, S.generators[1]);
                        if j > 0 then
                            Add(blocksT, S.generators[2]);
                        fi;
                    od;
                od;
                Ms := BlockDiagGF2(blocksS);
                if j > 0 then
                    Mt := BlockDiagGF2(blocksT);
                fi;

                # Erweiterungen: w0 = 0 (spaltend) + je ein Vertreter pro r < 2^j mit a_r > 0
                extList := [0];
                Append(extList, socIdx);

                for w0Vec in extList do
                    # Baue PcGroup via SingleCollector
                    # Erzeuger: [t_1..t_j, s, v_1..v_d]
                    F := FreeGroup(j + 1 + d);
                    gens := GeneratorsOfGroup(F);
                    relOrds := Concatenation(List([1..j], x -> 2), [p], List([1..d], x -> 2));
                    col := SingleCollector(F, relOrds);
                    # Potenzen von t_1..t_j
                    for i in [1..j-1] do
                        SetPower(col, i, gens[i+1]);
                    od;
                    if j >= 1 then
                        if w0Vec = 0 then
                            SetPower(col, j, One(F));
                        else
                            SetPower(col, j, gens[j + 1 + w0Vec]);
                        fi;
                    fi;
                    # s^p = 1
                    SetPower(col, j + 1, One(F));
                    # Konjugation s^{t_i} = s^{u^{2^{i-1}} mod p}
                    for i in [1..j] do
                        pow := PowerModInt(u, 2^(i-1), p);
                        SetConjugate(col, j + 1, i, gens[j + 1]^pow);
                    od;
                    # v_r^2 = 1, [v_r, v_l] = 1 (Standard = trivial)
                    # Konjugation v_r^s
                    for r in [1..d] do
                        row := Ms[r];
                        w := One(F);
                        for ii in [1..d] do
                            if row[ii] <> 0 * Z(2) then
                                w := w * gens[j + 1 + ii];
                            fi;
                        od;
                        SetConjugate(col, j + 1 + r, j + 1, w);
                    od;
                    # Konjugation v_r^{t_i}
                    if j >= 1 then
                        MtPow := Mt;
                        for i in [1..j] do
                            for r in [1..d] do
                                row := MtPow[r];
                                w := One(F);
                                for ii in [1..d] do
                                    if row[ii] <> 0 * Z(2) then
                                        w := w * gens[j + 1 + ii];
                                    fi;
                                od;
                                SetConjugate(col, j + 1 + r, i, w);
                            od;
                            MtPow := MtPow * MtPow;
                        od;
                    fi;
                    G := GroupByRws(col);
                    pcG := Pcgs(G);
                    N := Subgroup(G, pcG{[j+2 .. j+1+d]});
                    sElem := pcG[j+1];
                    if j >= 1 then
                        tElem := pcG[1];
                    else
                        tElem := fail;
                    fi;
                    Add(results, rec(
                        G := G, N := N, s := sElem, t := tElem,
                        p := p, j := j, u := u,
                        profile := [d],
                        fix := [f0]
                    ));
                od;
            od;
        od;
    od;
    return results;
end;

# ---------------------------------------------------------------------------
# Hilfsfunktion: PcGroup aus (N_U, sigmaT, [thetaT, w0T]) bauen
# ---------------------------------------------------------------------------
BuildDescendantGroup := function(NU, sigmaT, p, j, u, thetaT, w0T)
    local pcN, m, F, gens, relOrds, col, i, r, l, exp, w, pow, thPow, img, G, pcG, N, sElem, tElem;
    pcN := Pcgs(NU);
    m := Length(pcN);
    F := FreeGroup(j + 1 + m);
    gens := GeneratorsOfGroup(F);
    relOrds := Concatenation(List([1..j], x -> 2), [p], List([1..m], x -> 2));
    col := SingleCollector(F, relOrds);

    # Hilfsfunktion: Wort in gens[j+2..j+1+m] für Element von NU
    w := function(el)
        local ex, res, idx;
        ex := ExponentsOfPcElement(pcN, el);
        res := One(F);
        for idx in [1..m] do
            if ex[idx] <> 0 then
                res := res * gens[j + 1 + idx]^ex[idx];
            fi;
        od;
        return res;
    end;

    # t_1..t_j Potenzen
    for i in [1..j-1] do
        SetPower(col, i, gens[i+1]);
    od;
    if j >= 1 then
        SetPower(col, j, w(w0T));
    fi;
    # s^p = 1
    SetPower(col, j + 1, One(F));
    # s^{t_i}
    for i in [1..j] do
        pow := PowerModInt(u, 2^(i-1), p);
        SetConjugate(col, j + 1, i, gens[j + 1]^pow);
    od;
    # N_U Relationen: Potenzen & Konjugierte
    for r in [1..m] do
        SetPower(col, j + 1 + r, w(pcN[r]^2));
        for l in [1..r-1] do
            SetConjugate(col, j + 1 + r, j + 1 + l, w(pcN[r]^pcN[l]));
        od;
    od;
    # Konjugation durch s
    for r in [1..m] do
        SetConjugate(col, j + 1 + r, j + 1, w(Image(sigmaT, pcN[r])));
    od;
    # Konjugation durch t_i
    if j >= 1 then
        thPow := thetaT;
        for i in [1..j] do
            for r in [1..m] do
                SetConjugate(col, j + 1 + r, i, w(Image(thPow, pcN[r])));
            od;
            thPow := thPow * thPow;
        od;
    fi;

    G := GroupByRws(col);
    pcG := Pcgs(G);
    N := Subgroup(G, pcG{[j+2 .. j+1+m]});
    sElem := pcG[j+1];
    if j >= 1 then tElem := pcG[1]; else tElem := fail; fi;
    return rec(G := G, N := N, s := sElem, t := tElem);
end;

# ---------------------------------------------------------------------------
# Hilfsfunktion: Schur-Zassenhaus in einem Schlag
# 1) Findet tau in K_U (Order 2, central on L_U) sodass
#    (aut * tau)^-1 * sigmaT * (aut * tau) = sigmaT^a
# ---------------------------------------------------------------------------
AdjustAutForSigma := function(NU, pcN, sigmaT, a, aut, p)
    local g1, g2, kappa, tau, cur, k, res, i;
    g1 := sigmaT^a;
    g2 := aut^-1 * sigmaT * aut;
    kappa := g1^-1 * g2;
    # tau = prod_{k odd in 1..p-1} g1^-k * kappa * g1^k
    tau := IdentityMapping(NU);
    cur := kappa;
    for k in [1..p-1] do
        cur := g1^-1 * cur * g1;
        if k mod 2 = 1 then
            tau := tau * cur;
        fi;
    od;
    res := aut * tau;
    # Verifikation auf pcN
    for i in [1..Length(pcN)] do
        if Image(res^-1 * sigmaT * res, pcN[i]) <> Image(g1, pcN[i]) then
            Error("AdjustAutForSigma fehlgeschlagen!");
        fi;
    od;
    return res;
end;

# 2) Liftet w in N_Q (centralized by s) zu w* in C_{N_U}(sigmaT)
LiftCentralUnderSigma := function(NU, sigmaT, wLift, p)
    local lam, mu, cur, k, res;
    # wLift^sigmaT = wLift * lam, lam in L_U
    lam := wLift^-1 * Image(sigmaT, wLift);
    mu := One(NU);
    cur := lam;
    for k in [1..p-1] do
        cur := Image(sigmaT, cur);
        if k mod 2 = 1 then
            mu := mu * cur;
        fi;
    od;
    res := wLift * mu;
    if Image(sigmaT, res) <> res then
        Error("LiftCentralUnderSigma fehlgeschlagen!");
    fi;
    return res;
end;

# ---------------------------------------------------------------------------
# Zulässige H_j-Untermoduln U < M mit U + M0 = M und 1 <= codim(U) <= maxStep
# Rekursiv von oben nach unten über MTX.BasesMaximalSubmodules (aufwärts-abgeschlossen!)
# ---------------------------------------------------------------------------
AllowableSubmodulesUpToCodim := function(matsH, dimM, basisM0, maxStep)
    local modM, dimM0, resByCodim, visited, recWalk, checkSup, subMod, maxSubs,
          subB, newB, cod, key, i;
    # Check if subspace B (triangulized basis rows) satisfies B + M0 = M
    checkSup := function(B)
        if Length(B) + Length(basisM0) < dimM then return false; fi;
        return RankMat(Concatenation(B, basisM0)) = dimM;
    end;

    resByCodim := List([1..maxStep], i -> []);
    visited := List([1..maxStep], i -> NewDictionary(false, true));

    # Starte bei M (Basis = IdentityMat(dimM))
    recWalk := function(B, codim)
        local dB, matsB, modB, maxL, sub, fullB, newCod;
        if codim >= maxStep then return; fi;
        dB := Length(B);
        if dB = 0 then return; fi;
        # Induzierte Matrizen auf B
        matsB := List(matsH, A -> List(B, v -> SolutionMat(B, v * A)));
        modB := GModuleByMats(matsB, GF(2));
        maxL := MTX.BasesMaximalSubmodules(modB);
        for sub in maxL do
            if Length(sub) = 0 then
                fullB := [];
            else
                fullB := TriangulizedMat(sub * B);
            fi;
            newCod := dimM - Length(fullB);
            if newCod <= maxStep and checkSup(fullB) then
                if LookupDictionary(visited[newCod], fullB) = fail then
                    AddDictionary(visited[newCod], fullB, true);
                    Add(resByCodim[newCod], fullB);
                    if newCod < maxStep then
                        recWalk(fullB, newCod);
                    fi;
                fi;
            fi;
        od;
    end;

    recWalk(IdentityMat(dimM, GF(2)), 0);
    return resByCodim;
end;

# ---------------------------------------------------------------------------
# Aktion einer Matrix A (dimM x dimM) auf einem triangulisierten Unterraum B
# ---------------------------------------------------------------------------
ActSubspace := function(B, A)
    if Length(B) = 0 then return []; fi;
    return TriangulizedMat(B * A);
end;

# ---------------------------------------------------------------------------
# Zyklische Erweiterung für j >= 1 über festem zulässigen U (N_U = N^*/U)
# Liefert Liste der (theta, w0) Vertreter (oder nur Anzahl falls onlyCount=true)
# ---------------------------------------------------------------------------
CyclicExtensionsForU := function(Q, Nbar, Nstar, pcBar, pcStar, m, k, d,
                                 Ubasis, stabAutQ, isoToBar, LiftToStar,
                                 onlyCount)
    local p, j, u, dimM, s, Mgens, Ugens, Usub, nat, NU, pcNU, pcLU,
          Lbasis, UsubFull, piBarToNU, LiftElemToNU,
          sigmaBar, thetaBar, sigmaStar, thetaStar,
          LiftAutBarToNU, sigmaU, sigmaT, thetaU, theta0,
          w0Bar, w0Lift, w0Star,
          # Räume für lineares Gleichungssystem
          Vgens, dV, MsV, MtV, MsL, MtL,
          HomBasis, dHom, FixLBasis, dFixL,
          # Hilfsfunktionen für Hom(V, L)
          ApplyDeltaPhi, PhiToVec, VecToPhi,
          # Gleichungssystem
          matEq, rhsEq, solBase, thetaBase, w0Base,
          Zbasis, dZ, Bvecs, Bbasis, dB,
          Hproj, Hlift, dH,
          # Affine Wirkung von stabAutQ auf H
          affGens, aut, qConj, sImg, aPow, y, bPow, cPow, inv1mu, xAlphaBar,
          autNorm, autBar, autU, autT, xAlphaNU,
          EvalPushforward, img0, imgBasis, linMat, affTrans, affMat,
          # Orbits
          affGrp, vecsH, orbs, orb, repVec, repZ, repPhi, repL,
          BuildThetaFromPhi, res, i, r, c, v, vec, row, tmp, thP, th, w0,
          vIdx, lIdx, M_Hom, eqs, vec1, vec2, phiMat, deltaImg, diffEl,
          CheckThetaW0, Mtemp;

    p := Q.p; j := Q.j; u := Q.u;
    dimM := k - m;
    s := dimM - Length(Ubasis); # dim L_U

    # Erzeuge U <= M <= Nstar und Quotient NU = Nstar / U
    Ugens := [];
    for v in Ubasis do
        Add(Ugens, PcElementByExponents(pcStar, Concatenation(List([1..m], x->0), List(v, IntFFE))));
    od;
    Usub := Subgroup(Nstar, Ugens);
    nat := NaturalHomomorphismByNormalSubgroup(Nstar, Usub);
    NU := Image(nat);
    # Standard-Pcgs von NU: wir behalten die Bilder von pcStar[1..m] und eine Basis von L_U
    # Achtung: pcNU von NU selbst kann anders geordnet sein, aber Image(nat, pcStar[i]) definiert alles sauber!
    pcNU := Pcgs(NU);
    # L_U = Image(nat, M)
    Mgens := List([m+1..k], i -> Image(nat, pcStar[i]));
    # Finde Basis von L_U (s Elemente)
    Lbasis := Pcgs(Subgroup(NU, Mgens));
    if Length(Lbasis) <> s then
        Error("Dimension von L_U stimmt nicht!");
    fi;

    # Hilfsfunktion: Lift Element aus Nbar nach NU (via pcStar[1..m])
    LiftElemToNU := function(elBar)
        local ex;
        ex := ExponentsOfPcElement(pcBar, elBar);
        return Image(nat, PcElementByExponents(pcStar, Concatenation(ex, List([m+1..k], x->0))));
    end;

    # Hilfsfunktion: Lift autBar in Aut(Nbar) (das U stabilisiert!) zu Aut(NU)
    LiftAutBarToNU := function(autBar)
        local autStar, gensStar, imgsNU, hom;
        autStar := LiftToStar(autBar).autStar;
        # Da autStar(U) = U, induziert es Aut(NU):
        # Bilder der Erzeuger Image(nat, pcStar[1..d]) genügen!
        imgsNU := List([1..d], i -> Image(nat, Image(autStar, pcStar[i])));
        hom := GroupHomomorphismByImagesNC(NU, NU, List([1..d], i -> Image(nat, pcStar[i])), imgsNU);
        return hom;
    end;

    # sigma und theta auf Nbar
    sigmaBar := GroupHomomorphismByImagesNC(Nbar, Nbar, pcBar,
        List(pcBar, x -> Image(isoToBar, PreImagesRepresentative(isoToBar, x)^Q.s)));
    thetaBar := GroupHomomorphismByImagesNC(Nbar, Nbar, pcBar,
        List(pcBar, x -> Image(isoToBar, PreImagesRepresentative(isoToBar, x)^Q.t)));

    # Exakter Ordnung-p-Lift sigmaT auf NU
    sigmaU := LiftAutBarToNU(sigmaBar);
    sigmaT := sigmaU^(p + 1);
    # Verifiziere Ordnung p
    if not ForAll(pcNU, x -> Image(sigmaT^p, x) = x) then
        Error("sigmaT hat nicht Ordnung p!");
    fi;

    # Lift theta0 auf NU mit theta0^-1 * sigmaT * theta0 = sigmaT^u
    thetaU := LiftAutBarToNU(thetaBar);
    theta0 := AdjustAutForSigma(NU, pcNU, sigmaT, u, thetaU, p);

    # Lift w0 = t^{2^j} in C_{N_Q}(s) zu w0Star in C_{NU}(sigmaT)
    w0Bar := Image(isoToBar, Q.t^(2^j));
    w0Lift := LiftElemToNU(w0Bar);
    w0Star := LiftCentralUnderSigma(NU, sigmaT, w0Lift, p);

    # -----------------------------------------------------------------------
    # Lineare Räume: V = Nbar/Phi(Nbar) (Basis pcBar[1..d]), L = L_U (Basis Lbasis[1..s])
    # -----------------------------------------------------------------------
    dV := d;
    # Wirkung von s und t auf V (Rechtsaktion, d x d Matrizen)
    MsV := List([1..dV], i -> ExponentsOfPcElement(pcBar, Image(sigmaBar, pcBar[i])){[1..dV]} * Z(2));
    MtV := List([1..dV], i -> ExponentsOfPcElement(pcBar, Image(thetaBar, pcBar[i])){[1..dV]} * Z(2));
    # Wirkung von s und t auf L (Rechtsaktion, s x s Matrizen)
    MsL := List([1..s], i -> ExponentsOfPcElement(Lbasis, Image(sigmaT, Lbasis[i])) * Z(2));
    MtL := List([1..s], i -> ExponentsOfPcElement(Lbasis, Image(theta0, Lbasis[i])) * Z(2));

    # Basis von Hom_{F_2 C_p}(V, L): Matrizen X (dV x s) mit MsV * X = X * MsL
    # Vektorisierung von X: Zeile i, Spalte r -> Index (i-1)*s + r
    eqs := [];
    for i in [1..dV] do
        for r in [1..s] do
            # (MsV * X - X * MsL)[i, r] = 0
            vec := List([1..dV*s], x -> 0 * Z(2));
            for c in [1..dV] do
                if MsV[i][c] <> 0 * Z(2) then
                    vec[(c-1)*s + r] := vec[(c-1)*s + r] + MsV[i][c];
                fi;
            od;
            for c in [1..s] do
                if MsL[c][r] <> 0 * Z(2) then
                    vec[(i-1)*s + c] := vec[(i-1)*s + c] + MsL[c][r];
                fi;
            od;
            Add(eqs, vec);
        od;
    od;
    if Length(eqs) = 0 then
        HomBasis := [];
    else
        HomBasis := NullspaceMat(TransposedMat(eqs));
    fi;
    dHom := Length(HomBasis);

    # Basis von L^{C_p}: Zeilenvektoren v (Länge s) mit v * (MsL - I) = 0
    FixLBasis := NullspaceMat(MsL + IdentityMat(s, GF(2)));
    dFixL := Length(FixLBasis);

    # Hilfsfunktionen für X (dV x s) <-> Vektor in HomBasis
    VecToPhi := function(coeff)
        local flat, mat, ii, rr;
        if dHom = 0 then return NullMat(dV, s, GF(2)); fi;
        flat := coeff * HomBasis;
        mat := [];
        for ii in [1..dV] do
            Add(mat, flat{[(ii-1)*s + 1 .. ii*s]});
        od;
        return mat;
    end;

    # Konjugation t auf Hom: phi -> MtV * phi * MtL^-1
    # Norm N_t(phi) = sum_{r=0}^{2^j - 1} MtV^r * phi * MtL^{-r}
    # Achtung: MtV^r * phi * MtL^{-r} entspricht (v^{theta^r})^phi^{theta^{-r}}!
    # Verifikation: Zeile i von (MtV^r * phi * MtL^{-r}) ist
    #   phi(e_i^{theta^r})^{theta^{-r}}.
    # Gleichung 1: N_t(phi) = psi0, wobei
    #   (x^{theta0^{2^j}})^{-1} * x^{w0Star} = psi0(xBar) für x = Image(nat, pcStar[i])!
    # Gleichung 2: l * (MtL + I) + w0BarVec * phi = c0, wobei
    #   c0 = (w0Star^-1 * Image(theta0, w0Star)) in L!

    # Berechne psi0 (dV x s) und c0 (Länge s)
    BuildThetaFromPhi := function(baseTh, phiMat)
        local imgs, ii, el, lEl;
        imgs := [];
        for ii in [1..dV] do
            el := Image(nat, pcStar[ii]);
            lEl := PcElementByExponents(Lbasis, List(phiMat[ii], IntFFE));
            # x^{baseTh * delta_phi} = x^{baseTh} * phi(xBar^theta)!!
            # HALT! VORSICHT!!
            # Schauen wir genau: delta_phi(y) = y * phi(yBar)!
            # Dann x^{baseTh * delta_phi} = (x^{baseTh})^{delta_phi} = x^{baseTh} * phi((x^{baseTh})Bar)
            # = x^{baseTh} * phi(xBar^theta)!
            # Alternativ: delta_phi * baseTh: x^{delta_phi * baseTh} = x^{baseTh} * phi(xBar)^{theta}!
            # Noch direkter: wir setzen einfach (x^{baseTh} * lEl) mit lEl = phi(xBar^theta)!
            lEl := PcElementByExponents(Lbasis, List(MtV[ii] * phiMat, IntFFE));
            Add(imgs, Image(baseTh, el) * lEl);
        od;
        return GroupHomomorphismByImagesNC(NU, NU, List([1..dV], ii -> Image(nat, pcStar[ii])), imgs);
    end;

    # Funktion: Extrahiere phiMat (dV x s) für zwei Lifts th1, th2 mit th2 = th1 * delta_phi
    # d.h. th1(x)^-1 * th2(x) = phi(xBar^theta) => phi(e_i) = (MtV^-1 * diffMat)[i]
    # Noch einfacher: setze psi(xBar) := th1(x)^-1 * th2(x), also x^{th2} = x^{th1} * psi(xBar)!
    # Achtung: prüfen wir ob psi := MtV * phi dasselbe liefert!
    # In x^{(th1 * delta_phi)^k}: mit delta_phi(y) = y * phi(yBar) galt:
    #   x^{(th1 * delta_phi)^{2^j}} = x^{th1^{2^j}} * sum_{r=1}^{2^j} phi(xBar^{theta^r})^{theta^{2^j - r}}
    #   = x^{th1^{2^j}} * sum_{r=0}^{2^j-1} phi(xBar^{theta^r})^{theta^{-r}}!
    # Und für w0Star^{th1 * delta_phi} = w0Star^{th1} * phi(w0Bar^theta) = w0Star^{th1} * phi(w0Bar)!
    # DAS PASST 100% ZU BuildThetaFromPhi MIT MtV[ii] * phiMat!!

    # Baue lineares System über (coeffPhi in GF(2)^dHom, coeffL in GF(2)^dFixL)
    # Gleichungen: (1) N_t(phi) = psi0 (dV*s Gleichungen), (2) l*(MtL+I) + w0BarVec*phi = c0 (s Gleichungen)
    M_Hom := [];
    # Vorberechne MtV^r und MtL^{-r} für r = 0..2^j-1
    tmp := rec(MtVp := [IdentityMat(dV, GF(2))], MtLpinv := [IdentityMat(s, GF(2))]);
    for r in [1..2^j - 1] do
        Add(tmp.MtVp, tmp.MtVp[r] * MtV);
        Add(tmp.MtLpinv, tmp.MtLpinv[r] * (MtL^-1));
    od;

    w0Bar := ExponentsOfPcElement(pcBar, w0Bar){[1..dV]} * Z(2);

    # Baue Matrix matEq (Zeilen = Variablen: dHom + dFixL; Spalten = Gleichungen: dV*s + s)
    # GAP löst x * matEq = rhsEq!
    matEq := [];
    for i in [1..dHom] do
        phiMat := VecToPhi(IdentityMat(dHom, GF(2))[i]);
        # N_t(phi)
        Mtemp := NullMat(dV, s, GF(2));
        for r in [1..2^j] do
            Mtemp := Mtemp + tmp.MtVp[r] * phiMat * tmp.MtLpinv[r];
        od;
        row := Concatenation(Concatenation(Mtemp), w0Bar * phiMat);
        Add(matEq, row);
    od;
    for i in [1..dFixL] do
        v := FixLBasis[i];
        row := Concatenation(List([1..dV*s], x -> 0 * Z(2)), v * (MtL + IdentityMat(s, GF(2))));
        Add(matEq, row);
    od;

    # Berechne RHS: psi0 und c0
    thP := theta0^(2^j);
    vec1 := [];
    for i in [1..dV] do
        v := Image(nat, pcStar[i]);
        diffEl := Image(thP, v)^-1 * (v^w0Star);
        Append(vec1, ExponentsOfPcElement(Lbasis, diffEl) * Z(2));
    od;
    diffEl := w0Star^-1 * Image(theta0, w0Star);
    vec2 := ExponentsOfPcElement(Lbasis, diffEl) * Z(2);
    rhsEq := Concatenation(vec1, vec2);

    # Prüfe Lösbarkeit!
    if dHom + dFixL = 0 then
        if rhsEq <> Zero(rhsEq) then
            return []; # Obstruiert!
        fi;
        solBase := [];
    else
        solBase := SolutionMat(matEq, rhsEq);
        if solBase = fail then
            return []; # Obstruiert!
        fi;
    fi;

    # Konstruiere Basislösung (thetaBase, w0Base)
    if dHom > 0 then
        thetaBase := BuildThetaFromPhi(theta0, VecToPhi(solBase{[1..dHom]}));
    else
        thetaBase := theta0;
    fi;
    if dFixL > 0 then
        w0Base := w0Star * PcElementByExponents(Lbasis, List(solBase{[dHom+1 .. dHom+dFixL]} * FixLBasis, IntFFE));
    else
        w0Base := w0Star;
    fi;

    # Verifikation von (thetaBase, w0Base)
    CheckThetaW0 := function(thCheck, w0Check)
        local ii, el, thPP;
        thPP := thCheck^(2^j);
        for ii in [1..dV] do
            el := Image(nat, pcStar[ii]);
            if Image(thPP, el) <> el^w0Check then
                Error("Zyklische Gleichung 1 verletzt!");
            fi;
        od;
        if Image(thCheck, w0Check) <> w0Check then
            Error("Zyklische Gleichung 2 verletzt!");
        fi;
        if Image(sigmaT, w0Check) <> w0Check then
            Error("w0 nicht s-invariant!");
        fi;
    end;
    CheckThetaW0(thetaBase, w0Base);

    # Homogener Lösungsraum Z_U = NullspaceMat(matEq) (in Koordinaten GF(2)^{dHom + dFixL})
    if dHom + dFixL = 0 then
        Zbasis := [];
    else
        Zbasis := NullspaceMat(matEq);
    fi;
    dZ := Length(Zbasis);

    # Koränder B_U <= Z_U:
    # 1) für tau in HomBasis: phi_tau = tau + MtV^-1 * tau * MtL, l_tau = w0Bar * tau
    # 2) für z in FixLBasis: phi_z = 0, l_z = sum_{r=0}^{2^j-1} z * MtL^r
    Bvecs := [];
    for i in [1..dHom] do
        phiMat := VecToPhi(IdentityMat(dHom, GF(2))[i]);
        Mtemp := phiMat + (MtV^-1) * phiMat * MtL;
        vec1 := SolutionMat(HomBasis, Concatenation(Mtemp));
        if vec1 = fail then Error("Korand tau nicht in HomBasis!"); fi;
        v := w0Bar * phiMat;
        if dFixL > 0 then
            vec2 := SolutionMat(FixLBasis, v);
            if vec2 = fail then Error("Korand w0*tau nicht in FixLBasis!"); fi;
        else
            vec2 := [];
        fi;
        Add(Bvecs, Concatenation(vec1, vec2));
    od;
    for i in [1..dFixL] do
        v := FixLBasis[i];
        # N_t(z) = sum_{r=0}^{2^j-1} v * MtL^r
        vec2 := 0 * v;
        tmp := v;
        for r in [1..2^j] do
            vec2 := vec2 + tmp;
            tmp := tmp * MtL;
        od;
        vec2 := SolutionMat(FixLBasis, vec2);
        if vec2 = fail then Error("Korand N_t(z) nicht in FixLBasis!"); fi;
        Add(Bvecs, Concatenation(List([1..dHom], x -> 0*Z(2)), vec2));
    od;

    if Length(Bvecs) = 0 then
        Bbasis := [];
    else
        Bbasis := BaseMat(Bvecs);
    fi;
    dB := Length(Bbasis);

    # Verifikation B_U <= Z_U
    for v in Bbasis do
        if dZ = 0 or SolutionMat(Zbasis, v) = fail then
            Error("Korand liegt nicht in Z_U!");
        fi;
    od;

    dH := dZ - dB;
    # Falls dH = 0: genau 1 Erweiterung (thetaBase, w0Base)!
    if dH = 0 then
        if onlyCount then return 1; fi;
        return [rec(theta := thetaBase, w0 := w0Base, NU := NU, sigmaT := sigmaT)];
    fi;

    # Wähle Komplementbasis Hlift (dH Vektoren aus Zbasis) zu Bbasis in Zbasis
    Hlift := [];
    tmp := ShallowCopy(Bbasis);
    for v in Zbasis do
        if Length(tmp) = 0 or SolutionMat(tmp, v) = fail then
            Add(Hlift, v);
            Add(tmp, v);
        fi;
    od;
    # Projektion Z_U -> GF(2)^dH in Basis (Bbasis, Hlift)
    tmp := Concatenation(Bbasis, Hlift);
    Hproj := function(zVec)
        local cVec;
        cVec := SolutionMat(tmp, zVec);
        if cVec = fail then Error("Vektor nicht in Z_U!"); fi;
        return cVec{[dB + 1 .. dZ]};
    end;

    # -----------------------------------------------------------------------
    # Affine Wirkung von stabAutQ auf H_U = Z_U / B_U (dH-dimensionaler GF(2)-Raum)
    # -----------------------------------------------------------------------
    # Hilfsfunktion: Berechne Pushforward von (thetaBase, w0Base) + zVec entlang aut in stabAutQ
    inv1mu := (1 - u) mod p;
    if inv1mu < 0 then inv1mu := inv1mu + p; fi;
    inv1mu := (1 / inv1mu) mod p;

    affGens := [];
    for aut in GeneratorsOfGroup(stabAutQ) do
        # 1) Normalisiere aut durch innere Aut von Q_0: s^aut = s^a, t^aut = t * xAlpha (xAlpha in C_{N_Q}(s))
        qConj := RepresentativeAction(Q.N, Subgroup(Q.G, [Image(aut, Q.s)]), Subgroup(Q.G, [Q.s]));
        autNorm := aut * InnerAutomorphism(Q.G, qConj);
        sImg := Image(autNorm, Q.s);
        aPow := First([1..p-1], e -> Q.s^e = sImg);
        y := Q.t^-1 * Image(autNorm, Q.t);
        # Finde bPow sodass s^{-bPow} * y in Q.N
        bPow := First([0..p-1], b -> (Q.s^(-b) * y) in Q.N);
        cPow := (-bPow * inv1mu) mod p;
        if cPow <> 0 then
            autNorm := autNorm * InnerAutomorphism(Q.G, Q.s^cPow);
        fi;
        xAlphaBar := Q.t^-1 * Image(autNorm, Q.t);
        if not (xAlphaBar in Q.N) or (xAlphaBar^Q.s <> xAlphaBar) then
            Error("Normalisierung von aut fehlgeschlagen!");
        fi;
        xAlphaBar := Image(isoToBar, xAlphaBar);

        # 2) Lifte autNorm|_{N_Q} zu autT in Aut(NU) mit autT^-1 * sigmaT * autT = sigmaT^aPow
        autBar := GroupHomomorphismByImagesNC(Nbar, Nbar, pcBar,
            List(pcBar, x -> Image(isoToBar, Image(autNorm, PreImagesRepresentative(isoToBar, x)))));
        autU := LiftAutBarToNU(autBar);
        autT := AdjustAutForSigma(NU, pcNU, sigmaT, aPow, autU, p);

        # 3) Lifte xAlphaBar zu xAlphaNU in C_{NU}(sigmaT)
        xAlphaNU := LiftCentralUnderSigma(NU, sigmaT, LiftElemToNU(xAlphaBar), p);

        # 4) Funktion: Pushforward von zVec in Z_U -> Bild in Z_U
        EvalPushforward := function(zVec)
            local thIn, w0In, thOut, prodP, curX, rr, w0Out, diffMat, ii, el,
                  dEl, phiOut, lOut, zOut;
            if dHom > 0 then
                thIn := BuildThetaFromPhi(thetaBase, VecToPhi(zVec{[1..dHom]}));
            else
                thIn := thetaBase;
            fi;
            if dFixL > 0 then
                w0In := w0Base * PcElementByExponents(Lbasis, List(zVec{[dHom+1..dHom+dFixL]} * FixLBasis, IntFFE));
            else
                w0In := w0Base;
            fi;
            # theta' = autT^-1 * thIn * autT * inn(xAlphaNU)^-1
            thOut := autT^-1 * thIn * autT * InnerAutomorphism(NU, xAlphaNU^-1);
            # prodP = xAlphaNU^{thOut^{2^j-1}} * ... * xAlphaNU^{thOut} * xAlphaNU
            prodP := xAlphaNU;
            curX := xAlphaNU;
            for rr in [1..2^j - 1] do
                curX := Image(thOut, curX);
                prodP := curX * prodP;
            od;
            w0Out := Image(autT, w0In) * prodP^-1;

            # Extrahiere Differenz (thOut, w0Out) - (thetaBase, w0Base) als zOut in Z_U!
            # Achtung: thOut(x) = thetaBase(x) * phiOut(xBar^theta)
            # => diffMat[i] = phiOut(e_i^theta) => phiOut = MtV^-1 * diffMat!
            diffMat := [];
            for ii in [1..dV] do
                el := Image(nat, pcStar[ii]);
                dEl := Image(thetaBase, el)^-1 * Image(thOut, el);
                Add(diffMat, ExponentsOfPcElement(Lbasis, dEl) * Z(2));
            od;
            phiOut := (MtV^-1) * diffMat;
            if dHom > 0 then
                vec1 := SolutionMat(HomBasis, Concatenation(phiOut));
                if vec1 = fail then Error("Pushforward phiOut nicht in HomBasis!"); fi;
            else
                vec1 := [];
            fi;
            dEl := w0Base^-1 * w0Out;
            if dFixL > 0 then
                vec2 := SolutionMat(FixLBasis, ExponentsOfPcElement(Lbasis, dEl) * Z(2));
                if vec2 = fail then Error("Pushforward lOut nicht in FixLBasis!"); fi;
            else
                vec2 := [];
            fi;
            return Concatenation(vec1, vec2);
        end;

        # Werte Pushforward auf 0 und Hlift aus -> (dH+1) x (dH+1) affine Matrix!
        img0 := Hproj(EvalPushforward(List([1..dHom+dFixL], x -> 0*Z(2))));
        linMat := [];
        for v in Hlift do
            Add(linMat, Hproj(EvalPushforward(v)) + img0);
        od;
        # Selbsttest: Prüfe dass Bbasis modulo Bbasis auf img0 abgebildet wird (Stichprobe erstes Element)
        if dB > 0 then
            if Hproj(EvalPushforward(Bbasis[1])) <> img0 then
                Error("Pushforward respektiert B_U nicht!");
            fi;
        fi;
        # Baue (dH+1) x (dH+1) affine Matrix: [v, 1] * M = [v * linMat + img0, 1]
        affMat := NullMat(dH + 1, dH + 1, GF(2));
        for i in [1..dH] do
            for r in [1..dH] do
                affMat[i][r] := linMat[i][r];
            od;
        od;
        for r in [1..dH] do
            affMat[dH + 1][r] := img0[r];
        od;
        affMat[dH + 1][dH + 1] := Z(2)^0;
        Add(affGens, affMat);
    od;

    # Bahnen der affinen Gruppe auf {[v, 1] : v in GF(2)^dH}
    if Length(affGens) = 0 then
        affGrp := Group(IdentityMat(dH + 1, GF(2)));
    else
        affGrp := Group(affGens);
    fi;
    vecsH := List(Elements(GF(2)^dH), v -> Concatenation(v, [Z(2)^0]));
    orbs := Orbits(affGrp, vecsH, OnRight);

    if onlyCount then
        return Length(orbs);
    fi;

    res := [];
    for orb in orbs do
        repVec := orb[1]{[1..dH]};
        repZ := repVec * Hlift;
        if dHom > 0 then
            th := BuildThetaFromPhi(thetaBase, VecToPhi(repZ{[1..dHom]}));
        else
            th := thetaBase;
        fi;
        if dFixL > 0 then
            w0 := w0Base * PcElementByExponents(Lbasis, List(repZ{[dHom+1..dHom+dFixL]} * FixLBasis, IntFFE));
        else
            w0 := w0Base;
        fi;
        Add(res, rec(theta := th, w0 := w0, NU := NU, sigmaT := sigmaT));
    od;
    return res;
end;

# ---------------------------------------------------------------------------
# Schritt 2: Unmittelbare Nachfolger eines Elters Q bis Zielordnung |N| <= 2^mMax
# Rückgabe: rec(
#   groups := Liste konstruierter Nachfolger (mit |N| < 2^mMax, oder alle falls buildFinal=true),
#   counts := Liste von [profile, fix, count] für alle unmittelbaren Nachfolger mit |N| <= 2^mMax
# )
# ---------------------------------------------------------------------------
ImmediateDescendants := function(Q, mMax, buildFinal)
    local p, j, u, c, m, rem, isoN, pq, epiQ, Nbar, isoToBar, Nstar,
          pcBar, pcStar, k, dimM, d, M0, basisM0, LiftToStar,
          sigmaBar, thetaBar, MsM, MtM, matsH,
          AutQ, autGens, matsAut, aut, autBar, Maut,
          subsByCodim, cod, subs, matGrp, orbs, orb, Ubasis,
          # Fixpunktdimension von C_p auf M/U
          projFixDim, fLayer, newProf, newFix,
          # Für j=0 Konstruktion und j>=1 Zyklische Erweiterung
          Ugens, Usub, nat, NU, pcNU, sigmaU, sigmaT,
          homAutToMat, stabMat, stabAutQ, cycRes, cyc, built,
          descGroups, countsMap, addCount, key, countsList,
          v, i, ii, subMats, modL, fixL;

    p := Q.p; j := Q.j; u := Q.u;
    c := Length(Q.profile);
    m := Sum(Q.profile);
    rem := mMax - m;
    if rem <= 0 then
        return rec(groups := [], counts := []);
    fi;

    # 1) Gewöhnliche 2-Überdeckung N_Q^* von N_Q
    isoN := IsomorphismFpGroup(Q.N);
    pq := PQuotient(Range(isoN), 2, c);
    epiQ := EpimorphismQuotientSystem(pq);
    Nbar := Range(epiQ);
    isoToBar := isoN * epiQ;
    Nstar := PCover(pq);
    pcBar := PcgsByPcSequence(FamilyObj(One(Nbar)), GeneratorsOfGroup(Nbar));
    pcStar := PcgsByPcSequence(FamilyObj(One(Nstar)), GeneratorsOfGroup(Nstar));
    k := Length(pcStar);
    dimM := k - m;
    if dimM = 0 then
        return rec(groups := [], counts := []);
    fi;
    d := RankPGroup(Nbar);

    # Nukleus M_0 = P_c(Nstar) <= M
    M0 := PCentralSeries(Nstar, 2)[c + 1];
    if Size(M0) = 1 then
        return rec(groups := [], counts := []);
    fi;
    basisM0 := List(Pcgs(M0), x -> ExponentsOfPcElement(pcStar, x){[m+1..k]} * Z(2));
    basisM0 := TriangulizedMat(basisM0);

    # Hilfsfunktion: Lift autBar in Aut(Nbar) zu Aut(Nstar) + Matrix auf M
    LiftToStar := function(autBar)
        local zeros, imgs, autStar, mat;
        zeros := List([m+1..k], x -> 0);
        imgs := List([1..d], i -> PcElementByExponents(pcStar,
            Concatenation(ExponentsOfPcElement(pcBar, Image(autBar, pcBar[i])), zeros)));
        autStar := GroupHomomorphismByImagesNC(Nstar, Nstar, pcStar{[1..d]}, imgs);
        mat := List([m+1..k], i -> ExponentsOfPcElement(pcStar, Image(autStar, pcStar[i])){[m+1..k]} * Z(2));
        return rec(autStar := autStar, mat := mat);
    end;

    # 2) H_j-Wirkung auf M
    sigmaBar := GroupHomomorphismByImagesNC(Nbar, Nbar, pcBar,
        List(pcBar, x -> Image(isoToBar, PreImagesRepresentative(isoToBar, x)^Q.s)));
    MsM := LiftToStar(sigmaBar).mat;
    if j >= 1 then
        thetaBar := GroupHomomorphismByImagesNC(Nbar, Nbar, pcBar,
            List(pcBar, x -> Image(isoToBar, PreImagesRepresentative(isoToBar, x)^Q.t)));
        MtM := LiftToStar(thetaBar).mat;
        matsH := [MsM, MtM];
    else
        matsH := [MsM];
    fi;

    # 3) Zulässige H_j-Untermoduln U < M mit U + M0 = M und codim <= rem
    subsByCodim := AllowableSubmodulesUpToCodim(matsH, dimM, basisM0, rem);
    if ForAll(subsByCodim, IsEmpty) then
        return rec(groups := [], counts := []);
    fi;

    # 4) Aut(Q) und Matrixwirkung auf M
    AutQ := AutomorphismGroup(Q.G);
    autGens := GeneratorsOfGroup(AutQ);
    matsAut := [];
    for aut in autGens do
        autBar := GroupHomomorphismByImagesNC(Nbar, Nbar, pcBar,
            List(pcBar, x -> Image(isoToBar, Image(aut, PreImagesRepresentative(isoToBar, x)))));
        Add(matsAut, LiftToStar(autBar).mat);
    od;
    if Length(matsAut) = 0 then
        matGrp := Group(IdentityMat(dimM, GF(2)));
        homAutToMat := fail;
    else
        matGrp := Group(matsAut);
        if j >= 1 then
            homAutToMat := GroupHomomorphismByImagesNC(AutQ, matGrp, autGens, matsAut);
        fi;
    fi;

    # Hilfsfunktion: Fixpunktdimension von C_p auf M/U
    projFixDim := function(Ubasis)
        local comp, fullB, MsQ, tmpB;
        # Finde Komplementbasis zu Ubasis in GF(2)^dimM
        comp := [];
        tmpB := ShallowCopy(Ubasis);
        for v in IdentityMat(dimM, GF(2)) do
            if Length(tmpB) = 0 or SolutionMat(tmpB, v) = fail then
                Add(comp, v);
                Add(tmpB, v);
            fi;
        od;
        fullB := Concatenation(Ubasis, comp);
        MsQ := List(comp, v -> SolutionMat(fullB, v * MsM){[Length(Ubasis)+1 .. dimM]});
        return Length(NullspaceMat(MsQ + IdentityMat(Length(comp), GF(2))));
    end;

    descGroups := [];
    countsList := [];
    addCount := function(prof, fix, cnt)
        local found, entry;
        if cnt = 0 then return; fi;
        for entry in countsList do
            if entry[1] = prof and entry[2] = fix then
                entry[3] := entry[3] + cnt;
                return;
            fi;
        od;
        Add(countsList, [prof, fix, cnt]);
    end;

    # 5) Bahnen von Aut(Q) auf zulässigen U je Kodimension cod = 1..rem
    for cod in [1..rem] do
        subs := subsByCodim[cod];
        if IsEmpty(subs) then continue; fi;
        orbs := Orbits(matGrp, subs, ActSubspace);
        newProf := Concatenation(Q.profile, [cod]);
        for orb in orbs do
            Ubasis := orb[1];
            fLayer := projFixDim(Ubasis);
            newFix := Concatenation(Q.fix, [fLayer]);
            if j = 0 then
                addCount(newProf, newFix, 1);
                if cod < rem or buildFinal then
                    # Baue G = (Nstar / U) : C_p
                    Ugens := List(Ubasis, v -> PcElementByExponents(pcStar,
                        Concatenation(List([1..m], x->0), List(v, IntFFE))));
                    Usub := Subgroup(Nstar, Ugens);
                    nat := NaturalHomomorphismByNormalSubgroup(Nstar, Usub);
                    NU := Image(nat);
                    # Lift sigmaBar -> NU
                    sigmaU := GroupHomomorphismByImagesNC(NU, NU,
                        List([1..d], i -> Image(nat, pcStar[i])),
                        List([1..d], i -> Image(nat, Image(LiftToStar(sigmaBar).autStar, pcStar[i]))));
                    sigmaT := sigmaU^(p + 1);
                    built := BuildDescendantGroup(NU, sigmaT, p, 0, u, fail, fail);
                    Add(descGroups, rec(
                        G := built.G, N := built.N, s := built.s, t := fail,
                        p := p, j := 0, u := 1,
                        profile := newProf, fix := newFix
                    ));
                fi;
            else
                # j >= 1: Stabilisator von Ubasis in Aut(Q)
                if homAutToMat = fail then
                    stabAutQ := AutQ;
                else
                    stabMat := Stabilizer(matGrp, Ubasis, ActSubspace);
                    stabAutQ := PreImage(homAutToMat, stabMat);
                fi;
                if cod = rem and not buildFinal then
                    cycRes := CyclicExtensionsForU(Q, Nbar, Nstar, pcBar, pcStar, m, k, d,
                                                   Ubasis, stabAutQ, isoToBar, LiftToStar, true);
                    if IsInt(cycRes) then
                        addCount(newProf, newFix, cycRes);
                    fi;
                else
                    cycRes := CyclicExtensionsForU(Q, Nbar, Nstar, pcBar, pcStar, m, k, d,
                                                   Ubasis, stabAutQ, isoToBar, LiftToStar, false);
                    addCount(newProf, newFix, Length(cycRes));
                    for cyc in cycRes do
                        built := BuildDescendantGroup(cyc.NU, cyc.sigmaT, p, j, u, cyc.theta, cyc.w0);
                        Add(descGroups, rec(
                            G := built.G, N := built.N, s := built.s, t := built.t,
                            p := p, j := j, u := u,
                            profile := newProf, fix := newFix
                        ));
                    od;
                fi;
            fi;
        od;
    od;

    return rec(groups := descGroups, counts := countsList);
end;

# ---------------------------------------------------------------------------
# Gesamtzählung für festes (p, j, n) — Schicht für Schicht ab c = 1
# ---------------------------------------------------------------------------
EnumerateHj := function(p, j, n)
    local mMax, d, base, queue, nextQueue, Q, res, countsAll, addAll,
          entry, ord, typStr, profStr, fixStr;
    mMax := n - j;
    countsAll := [];
    addAll := function(prof, fix, cnt)
        local e;
        if Sum(prof) <> mMax or cnt = 0 then return; fi;
        for e in countsAll do
            if e[1] = prof and e[2] = fix then
                e[3] := e[3] + cnt;
                return;
            fi;
        od;
        Add(countsAll, [prof, fix, cnt]);
    end;

    # Basis-Schicht c = 1 für alle d <= mMax
    queue := [];
    for d in [1..mMax] do
        base := BaseLayerGroups(p, j, d);
        if d = mMax then
            for Q in base do
                addAll(Q.profile, Q.fix, 1);
            od;
        else
            Append(queue, base);
        fi;
    od;

    # BFS über die Schichten
    while not IsEmpty(queue) do
        nextQueue := [];
        for Q in queue do
            res := ImmediateDescendants(Q, mMax, false);
            for entry in res.counts do
                addAll(entry[1], entry[2], entry[3]);
            od;
            Append(nextQueue, res.groups);
        od;
        queue := nextQueue;
    od;

    Sort(countsAll);
    return countsAll;
end;

FormatSollLines := function(p, j, n, counts)
    local ord, typ, lines, e, pStr, fStr;
    ord := 2^n * p;
    typ := Concatenation("H", String(2^j));
    lines := [];
    for e in counts do
        pStr := JoinStringsWithSeparator(List(e[1], String), ",");
        fStr := JoinStringsWithSeparator(List(e[2], String), ",");
        Add(lines, Concatenation(String(ord), ";", typ, ";", pStr, ";", fStr, ";", String(e[3])));
    od;
    return lines;
end;

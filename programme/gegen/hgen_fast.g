# hgen_fast.g — Optimierte Schicht-für-Schicht-Konstruktion (allgemein für p, j, n)
# Optimierungen gegenüber hgen.g (mathematisch identisch):
#  1) Zerlegung M = M^{C_p} + [M, C_p] vor Untermodul-Suche; Spezialpfad für rem=1
#     und direkte GF(2)-Unterraum-Aufzählung auf M^{C_p} für j=0.
#  2) In CyclicExtensionsForU: lineares System + dH ZUERST lösen; Stabilisator/PreImage
#     nur berechnen, wenn unobsruiert UND dH > 0.
#  3) GroupByRwsNC nach verifizierten Gleichungen.
#  4) Optional: induktive Aut(Q)-Weitergabe (vermeidet AutomorphismGroup auf großen Gruppen).

LoadPackage("autpgrp");
Read("./programme/gegen/burnside.g");

ElementOfOrder2jModP := function(p, j)
    local g, e;
    if j = 0 then return 1; fi;
    if (p - 1) mod (2^j) <> 0 then Error("2^j teilt p-1 nicht!"); fi;
    g := PrimitiveRootMod(p);
    e := (p - 1) / (2^j);
    return PowerModInt(g, e, p);
end;

PartitionsBounded := function(n, maxPart)
    local res, recFn;
    res := [];
    recFn := function(rem, part, mults)
        local k, m;
        if part = 1 then
            m := ShallowCopy(mults); m[1] := rem; Add(res, m); return;
        fi;
        for k in [0 .. QuoInt(rem, part)] do
            m := ShallowCopy(mults); m[part] := k;
            recFn(rem - k * part, part - 1, m);
        od;
    end;
    recFn(n, maxPart, List([1..maxPart], i -> 0));
    return res;
end;

CompositionsNonNeg := function(k, t)
    local res, recFn;
    res := [];
    recFn := function(rem, idx, cur)
        local c, x;
        if idx = t then
            c := ShallowCopy(cur); c[t] := rem; Add(res, c); return;
        fi;
        for x in [0..rem] do
            c := ShallowCopy(cur); c[idx] := x;
            recFn(rem - x, idx + 1, c);
        od;
    end;
    recFn(k, 1, List([1..t], i -> 0));
    return res;
end;

BlockDiagGF2 := function(mats)
    local tot, M, off, A, d, i, j;
    tot := Sum(mats, Length);
    M := NullMat(tot, tot, GF(2));
    off := 0;
    for A in mats do
        d := Length(A);
        for i in [1..d] do
            for j in [1..d] do M[off + i][off + j] := A[i][j]; od;
        od;
        off := off + d;
    od;
    return M;
end;

JordanBlockGF2 := function(k)
    local M, i;
    M := IdentityMat(k, GF(2));
    for i in [1..k-1] do M[i][i+1] := Z(2)^0; od;
    return M;
end;

SimpleNonTrivModulesHj := function(p, j)
    local u, MsPerm, MtPerm, i, idx, B, Ms, Mt, modW, facts, simples,
          gPrim, perm, S, MsPow, k, found, fMod;
    u := ElementOfOrder2jModP(p, j);
    MsPerm := NullMat(p, p, GF(2));
    MtPerm := NullMat(p, p, GF(2));
    for i in [0..p-1] do
        MsPerm[i+1][((i + 1) mod p) + 1] := Z(2)^0;
        MtPerm[i+1][((u * i) mod p) + 1] := Z(2)^0;
    od;
    B := [];
    for i in [1..p-1] do
        idx := List([1..p], x -> 0 * Z(2));
        idx[1] := Z(2)^0; idx[i+1] := Z(2)^0;
        Add(B, idx);
    od;
    Ms := List(B, v -> SolutionMat(B, v * MsPerm));
    Mt := List(B, v -> SolutionMat(B, v * MtPerm));
    if j = 0 then modW := GModuleByMats([Ms], GF(2));
    else modW := GModuleByMats([Ms, Mt], GF(2)); fi;
    facts := MTX.CollectedFactors(modW);
    simples := [];
    for fMod in facts do
        if fMod[2] <> 1 then Error("Unerwartete Vielfachheit!"); fi;
        Add(simples, fMod[1]);
    od;
    gPrim := PrimitiveRootMod(p);
    perm := [];
    for i in [1..Length(simples)] do
        S := simples[i];
        MsPow := S.generators[1]^gPrim;
        if j = 0 then fMod := GModuleByMats([MsPow], GF(2));
        else fMod := GModuleByMats([MsPow, S.generators[2]], GF(2)); fi;
        found := fail;
        for k in [1..Length(simples)] do
            if MTX.Isomorphism(fMod, simples[k]) <> fail then found := k; break; fi;
        od;
        if found = fail then Error("Aut(H_j)-Permutation nicht gefunden!"); fi;
        Add(perm, found);
    od;
    return rec(p := p, j := j, u := u, simples := simples,
               dimSimple := simples[1].dimension, autPerm := PermList(perm));
end;

# Basis-Schicht c = 1
BaseLayerGroups := function(p, j, d)
    local info, D, t, u, results, kMax, k, f0, comps, autG, orbitsV1, orb, multV1,
          partsV0, multV0, blocksS, blocksT, socIdx, r, a, off, mIdx, S,
          Ms, Mt, extList, w0Vec, F, gens, relOrds, col, i, ii, pow, MtPow,
          row, w, G, pcG, N, sElem, tElem;
    info := SimpleNonTrivModulesHj(p, j);
    D := info.dimSimple; t := Length(info.simples); u := info.u;
    results := [];
    if d < D then return results; fi;
    autG := Group(info.autPerm);
    kMax := QuoInt(d, D);
    for k in [1..kMax] do
        f0 := d - k * D;
        comps := CompositionsNonNeg(k, t);
        orbitsV1 := Orbits(autG, comps, Permuted);
        if f0 = 0 then partsV0 := [List([1..2^j], x -> 0)];
        else partsV0 := PartitionsBounded(f0, 2^j); fi;
        for orb in orbitsV1 do
            multV1 := orb[1];
            for multV0 in partsV0 do
                blocksS := []; blocksT := []; socIdx := []; off := 0;
                for r in [1..2^j] do
                    for a in [1..multV0[r]] do
                        Add(blocksS, IdentityMat(r, GF(2)));
                        if j > 0 then Add(blocksT, JordanBlockGF2(r)); fi;
                        if a = 1 and r < 2^j then Add(socIdx, off + r); fi;
                        off := off + r;
                    od;
                od;
                for mIdx in [1..t] do
                    S := info.simples[mIdx];
                    for a in [1..multV1[mIdx]] do
                        Add(blocksS, S.generators[1]);
                        if j > 0 then Add(blocksT, S.generators[2]); fi;
                    od;
                od;
                Ms := BlockDiagGF2(blocksS);
                if j > 0 then Mt := BlockDiagGF2(blocksT); fi;
                extList := Concatenation([0], socIdx);
                for w0Vec in extList do
                    F := FreeGroup(j + 1 + d);
                    gens := GeneratorsOfGroup(F);
                    relOrds := Concatenation(List([1..j], x -> 2), [p], List([1..d], x -> 2));
                    col := SingleCollector(F, relOrds);
                    for i in [1..j-1] do SetPower(col, i, gens[i+1]); od;
                    if j >= 1 then
                        if w0Vec = 0 then SetPower(col, j, One(F));
                        else SetPower(col, j, gens[j + 1 + w0Vec]); fi;
                    fi;
                    SetPower(col, j + 1, One(F));
                    for i in [1..j] do
                        pow := PowerModInt(u, 2^(i-1), p);
                        SetConjugate(col, j + 1, i, gens[j + 1]^pow);
                    od;
                    for r in [1..d] do
                        row := Ms[r]; w := One(F);
                        for ii in [1..d] do
                            if row[ii] <> 0 * Z(2) then w := w * gens[j + 1 + ii]; fi;
                        od;
                        SetConjugate(col, j + 1 + r, j + 1, w);
                    od;
                    if j >= 1 then
                        MtPow := Mt;
                        for i in [1..j] do
                            for r in [1..d] do
                                row := MtPow[r]; w := One(F);
                                for ii in [1..d] do
                                    if row[ii] <> 0 * Z(2) then w := w * gens[j + 1 + ii]; fi;
                                od;
                                SetConjugate(col, j + 1 + r, i, w);
                            od;
                            MtPow := MtPow * MtPow;
                        od;
                    fi;
                    G := GroupByRwsNC(col);
                    pcG := Pcgs(G);
                    N := Subgroup(G, pcG{[j+2 .. j+1+d]});
                    sElem := pcG[j+1];
                    if j >= 1 then tElem := pcG[1]; else tElem := fail; fi;
                    Add(results, rec(
                        G := G, N := N, s := sElem, t := tElem,
                        p := p, j := j, u := u,
                        profile := [d], fix := [f0]
                    ));
                od;
            od;
        od;
    od;
    return results;
end;

BuildDescendantGroup := function(NU, sigmaT, p, j, u, thetaT, w0T)
    local pcN, m, F, gens, relOrds, col, i, r, l, w, pow, thPow, G, pcG, N, sElem, tElem;
    pcN := Pcgs(NU);
    m := Length(pcN);
    F := FreeGroup(j + 1 + m);
    gens := GeneratorsOfGroup(F);
    relOrds := Concatenation(List([1..j], x -> 2), [p], List([1..m], x -> 2));
    col := SingleCollector(F, relOrds);
    w := function(el)
        local ex, res, idx;
        ex := ExponentsOfPcElement(pcN, el);
        res := One(F);
        for idx in [1..m] do
            if ex[idx] <> 0 then res := res * gens[j + 1 + idx]^ex[idx]; fi;
        od;
        return res;
    end;
    for i in [1..j-1] do SetPower(col, i, gens[i+1]); od;
    if j >= 1 then SetPower(col, j, w(w0T)); fi;
    SetPower(col, j + 1, One(F));
    for i in [1..j] do
        pow := PowerModInt(u, 2^(i-1), p);
        SetConjugate(col, j + 1, i, gens[j + 1]^pow);
    od;
    for r in [1..m] do
        SetPower(col, j + 1 + r, w(pcN[r]^2));
        for l in [1..r-1] do
            SetConjugate(col, j + 1 + r, j + 1 + l, w(pcN[r]^pcN[l]));
        od;
    od;
    for r in [1..m] do SetConjugate(col, j + 1 + r, j + 1, w(Image(sigmaT, pcN[r]))); od;
    if j >= 1 then
        thPow := thetaT;
        for i in [1..j] do
            for r in [1..m] do SetConjugate(col, j + 1 + r, i, w(Image(thPow, pcN[r]))); od;
            thPow := thPow * thPow;
        od;
    fi;
    G := GroupByRwsNC(col);
    pcG := Pcgs(G);
    N := Subgroup(G, pcG{[j+2 .. j+1+m]});
    sElem := pcG[j+1];
    if j >= 1 then tElem := pcG[1]; else tElem := fail; fi;
    return rec(G := G, N := N, s := sElem, t := tElem);
end;

AdjustAutForSigma := function(NU, pcN, sigmaT, a, aut, p)
    local g1, g2, kappa, tau, cur, k;
    g1 := sigmaT^a;
    g2 := aut^-1 * sigmaT * aut;
    kappa := g1^-1 * g2;
    tau := IdentityMapping(NU);
    cur := kappa;
    for k in [1..p-1] do
        cur := g1^-1 * cur * g1;
        if k mod 2 = 1 then tau := tau * cur; fi;
    od;
    return aut * tau;
end;

LiftCentralUnderSigma := function(NU, sigmaT, wLift, p)
    local lam, mu, cur, k;
    lam := wLift^-1 * Image(sigmaT, wLift);
    mu := One(NU);
    cur := lam;
    for k in [1..p-1] do
        cur := Image(sigmaT, cur);
        if k mod 2 = 1 then mu := mu * cur; fi;
    od;
    return wLift * mu;
end;

# ---------------------------------------------------------------------------
# Schnelle Aufzählung aller GF(2)-Unterräume U <= GF(2)^n der Kodimension s
# mit U + B0 = GF(2)^n (via Annihilator U^perp der Dim s, trivialer Schnitt mit B0^perp)
# ---------------------------------------------------------------------------
AllowableSubspacesTrivial := function(n, B0, maxCod)
    local b, resByCod, compB0, fullB, recSub, i, vec,
          s, comb, freePairs, k, f, nBits, maskR, Rmat, tmp;
    # B0 hat Dimension b <= n. U hat Kodim s mit U + B0 = V <=>
    # Zeilenraum von K (s x n, RREF) schneidet B0^perp trivial, d.h. K * B0^T hat Rang s!
    # Einfachere Basiswahl: Wähle Basis von V = (B0, C) mit |B0|=b, |C|=n-b.
    # In diesen Koordinaten (x in GF(2)^b, y in GF(2)^{n-b}):
    # Ein s-dim Annihilator K mit K * B0^T Rang s hat eindeutige RREF-Form [R | E],
    # wobei R eine s x b RREF-Matrix (Unterraum von GF(2)^b der Dim s) und E eine
    # beliebige s x (n-b) Matrix über GF(2) ist!
    # Und U = NullspaceMat(TransposedMat([R | E])) in (B0, C)-Koordinaten!
    b := Length(B0);
    resByCod := List([1..maxCod], x -> []);
    if b = 0 then return resByCod; fi;

    # Komplement C zu B0 in GF(2)^n
    compB0 := [];
    fullB := ShallowCopy(B0);
    for i in [1..n] do
        vec := List([1..n], x -> 0*Z(2)); vec[i] := Z(2)^0;
        if Length(fullB) = 0 or SolutionMat(fullB, vec) = fail then
            Add(compB0, vec);
            Add(fullB, vec);
        fi;
    od;
    # fullB = Concatenation(B0, compB0) (n x n invertierbar)
    # In Basis fullB: für eine (s x n)-Matrix K = [R | E] ist der Annihilator-Kern
    # U_std = NullspaceMat(TransposedMat(K)) (Dimension n-s), und im Originalraum
    # U = TriangulizedMat(U_std * fullB).
    # NOCH SCHNELLER: statt NullspaceMat direkt Basis von U_std aus RREF [R | E] ablesen!
    # Wenn R Pivots P = [p_1..p_s] in {1..b} und freie Spalten F = {1..b}\P hat:
    # - für jede freie Spalte f in F: Vektor e_f + sum_{k} R[k][f] * e_{p_k}
    # - für jede Spalte c in {1..n-b}: Vektor e_{b+c} + sum_{k} E[k][c] * e_{p_k}
    # Das sind exakt n-s linear unabhängige Zeilen OHNE Gauß-Elimination!

    # Rekursive Aufzählung aller s x b RREF-Matrizen (s <= min(b, maxCod))
    # und Kombination mit allen s x (n-b) Matrizen E.
    # Hilfsfunktion: baue U aus (pivs, freeCols, R, E)
    recSub := function(s, pivs, R)
        local freeCols, nFree, cDim, totalE, mask, E, k, c, uRows, f, row, idx, bit;
        freeCols := Difference([1..b], pivs);
        cDim := n - b;
        # Iteriere über alle 2^(s * cDim) Matrizen E
        totalE := 2^(s * cDim);
        for mask in [0 .. totalE - 1] do
            uRows := [];
            # Zeilen für freie Spalten in B0
            for f in freeCols do
                row := ShallowCopy(fullB[f]);
                for k in [1..s] do
                    if R[k][f] <> 0*Z(2) then
                        row := row + fullB[pivs[k]];
                    fi;
                od;
                Add(uRows, row);
            od;
            # Zeilen für Spalten in compB0
            idx := mask;
            for c in [1..cDim] do
                row := ShallowCopy(fullB[b + c]);
                for k in [1..s] do
                    bit := idx mod 2;
                    idx := QuoInt(idx, 2);
                    if bit = 1 then
                        row := row + fullB[pivs[k]];
                    fi;
                od;
                Add(uRows, row);
            od;
            if Length(uRows) = 0 then
                Add(resByCod[s], []);
            else
                Add(resByCod[s], TriangulizedMat(uRows));
            fi;
        od;
    end;

    # Direkt über Kombinationen pivs von s Spalten aus [1..b]
    for s in [1 .. Minimum(b, maxCod)] do
        for comb in Combinations([1..b], s) do
            freePairs := [];
            for k in [1..s] do
                for f in [comb[k] + 1 .. b] do
                    if not (f in comb) then Add(freePairs, [k, f]); fi;
                od;
            od;
            nBits := Length(freePairs);
            for maskR in [0 .. 2^nBits - 1] do
                Rmat := NullMat(s, b, GF(2));
                for k in [1..s] do Rmat[k][comb[k]] := Z(2)^0; od;
                tmp := maskR;
                for i in [1..nBits] do
                    if tmp mod 2 = 1 then
                        Rmat[freePairs[i][1]][freePairs[i][2]] := Z(2)^0;
                    fi;
                    tmp := QuoInt(tmp, 2);
                od;
                recSub(s, comb, Rmat);
            od;
        od;
    od;
    return resByCod;
end;

# ---------------------------------------------------------------------------
# Schnelle zulässige H_j-Untermoduln U < M mit U + M0 = M, codim <= maxStep
# Nutzt Zerlegung M = M^{C_p} + [M, C_p] und gibt Paare [Ubasis, fixDimLayer] zurück!
# ---------------------------------------------------------------------------
AllowableSubmodulesFast := function(MsM, MtM, j, dimM, basisM0, maxStep)
    local Bfix, Bnon, dFix, dNon, fullSplit,
          B0fix, B0non,
          # Hilfsfunktion für Untermoduln auf einem Summanden (mit MeatAxe)
          enumOnSummand, subsFix, subsNon,
          resByCod, cod, sFix, sNon, uF, uN, fullU,
          MtFix, MsNon, MtNon, matsNon, v, coord, cFix, cNon,
          imgT, quotB, quotDim, B0quot, hypSubs, uQ;

    # 1) Zerlege M = M^{C_p} + [M, C_p]
    # M^{C_p} = ker(MsM - I), [M, C_p] = im(MsM - I) (da p ungerade!)
    Bfix := NullspaceMat(MsM + IdentityMat(dimM, GF(2)));
    Bnon := BaseMat(MsM + IdentityMat(dimM, GF(2)));
    dFix := Length(Bfix);
    dNon := Length(Bnon);
    if dFix + dNon <> dimM then Error("Zerlegung M = M^{C_p} + [M, C_p] fehlgeschlagen!"); fi;
    fullSplit := Concatenation(Bfix, Bnon);

    # Zerlege M0 = M0^{C_p} + [M0, C_p] (in Koordinaten von Bfix bzw. Bnon)
    B0fix := [];
    B0non := [];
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

    # Generische MeatAxe-Suche auf einem Summanden der Dim dimS mit Matrizen matsS und Nukleus B0S
    enumOnSummand := function(dimS, matsS, B0S, mStep)
        local rByC, visited, checkS, recW;
        rByC := List([0..mStep], x -> []);
        Add(rByC[1], IdentityMat(dimS, GF(2))); # codim 0 = ganzer Raum (Index codim+1)
        if dimS = 0 or Length(B0S) = 0 or mStep = 0 then return rByC; fi;
        visited := List([1..mStep], x -> NewDictionary(false, true));
        checkS := function(B)
            if Length(B) + Length(B0S) < dimS then return false; fi;
            return RankMat(Concatenation(B, B0S)) = dimS;
        end;
        recW := function(B, codim)
            local matsB, modB, maxL, sub, fullB, newCod;
            if codim >= mStep or Length(B) = 0 then return; fi;
            matsB := List(matsS, A -> List(B, vv -> SolutionMat(B, vv * A)));
            modB := GModuleByMats(matsB, GF(2));
            maxL := MTX.BasesMaximalSubmodules(modB);
            for sub in maxL do
                if Length(sub) = 0 then fullB := [];
                else fullB := TriangulizedMat(sub * B); fi;
                newCod := dimS - Length(fullB);
                if newCod <= mStep and checkS(fullB) then
                    if LookupDictionary(visited[newCod], fullB) = fail then
                        AddDictionary(visited[newCod], fullB, true);
                        Add(rByC[newCod + 1], fullB);
                        if newCod < mStep then recW(fullB, newCod); fi;
                    fi;
                fi;
            od;
        end;
        recW(IdentityMat(dimS, GF(2)), 0);
        return rByC;
    end;

    # 2) Untermoduln auf M^{C_p} (Index sFix+1 für Kodim sFix = 0..maxStep)
    if dFix = 0 then
        subsFix := List([0..maxStep], x -> []);
        Add(subsFix[1], []);
    elif j = 0 then
        # Trivialer Modul: direkte GF(2)-Aufzählung (150x schneller als MeatAxe!)
        subsFix := Concatenation([[IdentityMat(dFix, GF(2))]],
                                 AllowableSubspacesTrivial(dFix, B0fix, maxStep));
    elif maxStep = 1 then
        # j >= 1, maxStep = 1: nur Hyperebenen in M^{C_p} mit (t-1)M^{C_p} <= U0 und U0 + B0fix = M^{C_p}!
        subsFix := [[IdentityMat(dFix, GF(2))], []];
        if Length(B0fix) > 0 then
            MtFix := List(Bfix, vv -> SolutionMat(Bfix, vv * MtM));
            imgT := BaseMat(MtFix + IdentityMat(dFix, GF(2)));
            # Prüfe ob B0fix <= imgT (dann 0 zulässige Hyperebenen!)
            if Length(imgT) < dFix then
                # Komplement zu imgT
                quotB := [];
                fullU := ShallowCopy(imgT);
                for v in IdentityMat(dFix, GF(2)) do
                    if Length(fullU) = 0 or SolutionMat(fullU, v) = fail then
                        Add(quotB, v); Add(fullU, v);
                    fi;
                od;
                quotDim := Length(quotB);
                # Projektion von B0fix nach quotB
                B0quot := [];
                for v in B0fix do
                    coord := SolutionMat(fullU, v){[Length(imgT)+1 .. dFix]};
                    if coord <> Zero(coord) then Add(B0quot, coord); fi;
                od;
                if Length(B0quot) > 0 then
                    B0quot := BaseMat(B0quot);
                    hypSubs := AllowableSubspacesTrivial(quotDim, B0quot, 1)[1];
                    for uQ in hypSubs do
                        if Length(uQ) = 0 then
                            Add(subsFix[2], imgT);
                        else
                            Add(subsFix[2], TriangulizedMat(Concatenation(imgT, uQ * quotB)));
                        fi;
                    od;
                fi;
            fi;
        fi;
    else
        MtFix := List(Bfix, vv -> SolutionMat(Bfix, vv * MtM));
        subsFix := enumOnSummand(dFix, [MtFix], B0fix, maxStep);
    fi;

    # 3) Untermoduln auf [M, C_p] (nur nötig falls maxStep >= 2, da einfache Moduln Dim >= 2 haben!)
    if dNon = 0 or maxStep < 2 or Length(B0non) = 0 then
        subsNon := List([0..maxStep], x -> []);
        if dNon = 0 then Add(subsNon[1], []);
        else Add(subsNon[1], IdentityMat(dNon, GF(2))); fi;
    else
        MsNon := List(Bnon, vv -> SolutionMat(Bnon, vv * MsM));
        if j >= 1 then
            MtNon := List(Bnon, vv -> SolutionMat(Bnon, vv * MtM));
            matsNon := [MsNon, MtNon];
        else
            matsNon := [MsNon];
        fi;
        subsNon := enumOnSummand(dNon, matsNon, B0non, maxStep);
    fi;

    # 4) Kombiniere U = U_fix + U_non, gruppiert nach (cod, fLayer = sFix)!
    # Rückgabe: Liste für cod = 1..maxStep, je eine Liste von [fLayer, [Ubasis...]]
    resByCod := List([1..maxStep], x -> []);
    for cod in [1..maxStep] do
        for sFix in [0..cod] do
            sNon := cod - sFix;
            if IsEmpty(subsFix[sFix + 1]) or IsEmpty(subsNon[sNon + 1]) then continue; fi;
            fullU := [];
            for uF in subsFix[sFix + 1] do
                for uN in subsNon[sNon + 1] do
                    if Length(uF) = 0 and Length(uN) = 0 then
                        Add(fullU, []);
                    elif Length(uF) = 0 then
                        Add(fullU, TriangulizedMat(uN * Bnon));
                    elif Length(uN) = 0 then
                        Add(fullU, TriangulizedMat(uF * Bfix));
                    else
                        Add(fullU, TriangulizedMat(Concatenation(uF * Bfix, uN * Bnon)));
                    fi;
                od;
            od;
            Add(resByCod[cod], [sFix, fullU]);
        od;
    od;
    return resByCod;
end;

ActSubspace := function(B, A)
    if Length(B) = 0 then return []; fi;
    return TriangulizedMat(B * A);
end;

# ---------------------------------------------------------------------------
# Zyklische Erweiterung für j >= 1 (optimiert: lineares System ZUERST,
# Stabilisator/PreImage nur wenn lösbar UND dH > 0!)
# ---------------------------------------------------------------------------
CyclicExtensionsForU := function(Q, Nbar, Nstar, pcBar, pcStar, m, k, d,
                                 Ubasis, getStabAutQ, isoToBar, LiftToStar,
                                 onlyCount)
    local p, j, u, dimM, s, Mgens, Ugens, Usub, nat, NU, pcNU, Lbasis,
          LiftElemToNU, LiftAutBarToNU, sigmaBar, thetaBar,
          sigmaU, sigmaT, thetaU, theta0, w0Bar, w0Lift, w0Star,
          dV, MsV, MtV, MsL, MtL, HomBasis, dHom, FixLBasis, dFixL,
          VecToPhi, BuildThetaFromPhi, matEq, rhsEq, solBase, thetaBase, w0Base,
          Zbasis, dZ, Bvecs, Bbasis, dB, Hproj, Hlift, dH,
          stabAutQ, affGens, aut, qConj, sImg, aPow, y, bPow, cPow, inv1mu,
          xAlphaBar, autNorm, autBar, autU, autT, xAlphaNU,
          EvalPushforward, img0, linMat, affMat, affGrp, vecsH, orbs, orb,
          repVec, repZ, th, w0, res, i, r, c, v, vec, row, tmp, thP,
          eqs, vec1, vec2, phiMat, diffEl, Mtemp, fullBH;

    p := Q.p; j := Q.j; u := Q.u;
    dimM := k - m;
    s := dimM - Length(Ubasis);

    Ugens := List(Ubasis, vv -> PcElementByExponents(pcStar,
        Concatenation(List([1..m], x->0), List(vv, IntFFE))));
    Usub := Subgroup(Nstar, Ugens);
    nat := NaturalHomomorphismByNormalSubgroup(Nstar, Usub);
    NU := Image(nat);
    pcNU := Pcgs(NU);
    Mgens := List([m+1..k], i -> Image(nat, pcStar[i]));
    Lbasis := Pcgs(Subgroup(NU, Mgens));

    LiftElemToNU := function(elBar)
        local ex;
        ex := ExponentsOfPcElement(pcBar, elBar);
        return Image(nat, PcElementByExponents(pcStar, Concatenation(ex, List([m+1..k], x->0))));
    end;

    LiftAutBarToNU := function(autBar)
        local imgsNU;
        imgsNU := List([1..d], i -> LiftElemToNU(Image(autBar, pcBar[i])));
        return GroupHomomorphismByImagesNC(NU, NU, List([1..d], i -> Image(nat, pcStar[i])), imgsNU);
    end;

    sigmaBar := GroupHomomorphismByImagesNC(Nbar, Nbar, pcBar,
        List(pcBar, x -> Image(isoToBar, PreImagesRepresentative(isoToBar, x)^Q.s)));
    thetaBar := GroupHomomorphismByImagesNC(Nbar, Nbar, pcBar,
        List(pcBar, x -> Image(isoToBar, PreImagesRepresentative(isoToBar, x)^Q.t)));

    sigmaU := LiftAutBarToNU(sigmaBar);
    sigmaT := sigmaU^(p + 1);
    thetaU := LiftAutBarToNU(thetaBar);
    theta0 := AdjustAutForSigma(NU, pcNU, sigmaT, u, thetaU, p);

    w0Bar := Image(isoToBar, Q.t^(2^j));
    w0Lift := LiftElemToNU(w0Bar);
    w0Star := LiftCentralUnderSigma(NU, sigmaT, w0Lift, p);

    dV := d;
    MsV := List([1..dV], i -> ExponentsOfPcElement(pcBar, Image(sigmaBar, pcBar[i])){[1..dV]} * Z(2));
    MtV := List([1..dV], i -> ExponentsOfPcElement(pcBar, Image(thetaBar, pcBar[i])){[1..dV]} * Z(2));
    MsL := List([1..s], i -> ExponentsOfPcElement(Lbasis, Image(sigmaT, Lbasis[i])) * Z(2));
    MtL := List([1..s], i -> ExponentsOfPcElement(Lbasis, Image(theta0, Lbasis[i])) * Z(2));

    eqs := [];
    for i in [1..dV] do
        for r in [1..s] do
            vec := List([1..dV*s], x -> 0 * Z(2));
            for c in [1..dV] do
                if MsV[i][c] <> 0*Z(2) then vec[(c-1)*s + r] := vec[(c-1)*s + r] + MsV[i][c]; fi;
            od;
            for c in [1..s] do
                if MsL[c][r] <> 0*Z(2) then vec[(i-1)*s + c] := vec[(i-1)*s + c] + MsL[c][r]; fi;
            od;
            Add(eqs, vec);
        od;
    od;
    if Length(eqs) = 0 then HomBasis := []; else HomBasis := NullspaceMat(TransposedMat(eqs)); fi;
    dHom := Length(HomBasis);

    FixLBasis := NullspaceMat(MsL + IdentityMat(s, GF(2)));
    dFixL := Length(FixLBasis);

    VecToPhi := function(coeff)
        local flat, mat, ii;
        if dHom = 0 then return NullMat(dV, s, GF(2)); fi;
        flat := coeff * HomBasis;
        mat := [];
        for ii in [1..dV] do Add(mat, flat{[(ii-1)*s + 1 .. ii*s]}); od;
        return mat;
    end;

    BuildThetaFromPhi := function(baseTh, phiMat)
        local imgs, ii, el, lEl;
        imgs := [];
        for ii in [1..dV] do
            el := Image(nat, pcStar[ii]);
            lEl := PcElementByExponents(Lbasis, List(MtV[ii] * phiMat, IntFFE));
            Add(imgs, Image(baseTh, el) * lEl);
        od;
        return GroupHomomorphismByImagesNC(NU, NU, List([1..dV], ii -> Image(nat, pcStar[ii])), imgs);
    end;

    tmp := rec(MtVp := [IdentityMat(dV, GF(2))], MtLpinv := [IdentityMat(s, GF(2))]);
    for r in [1..2^j - 1] do
        Add(tmp.MtVp, tmp.MtVp[r] * MtV);
        Add(tmp.MtLpinv, tmp.MtLpinv[r] * (MtL^-1));
    od;
    w0Bar := ExponentsOfPcElement(pcBar, w0Bar){[1..dV]} * Z(2);

    matEq := [];
    for i in [1..dHom] do
        phiMat := VecToPhi(IdentityMat(dHom, GF(2))[i]);
        Mtemp := NullMat(dV, s, GF(2));
        for r in [1..2^j] do Mtemp := Mtemp + tmp.MtVp[r] * phiMat * tmp.MtLpinv[r]; od;
        Add(matEq, Concatenation(Concatenation(Mtemp), w0Bar * phiMat));
    od;
    for i in [1..dFixL] do
        v := FixLBasis[i];
        Add(matEq, Concatenation(List([1..dV*s], x -> 0*Z(2)), v * (MtL + IdentityMat(s, GF(2)))));
    od;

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

    if dHom + dFixL = 0 then
        if rhsEq <> Zero(rhsEq) then return []; fi;
        solBase := [];
    else
        solBase := SolutionMat(matEq, rhsEq);
        if solBase = fail then return []; fi;
    fi;

    if dHom > 0 then thetaBase := BuildThetaFromPhi(theta0, VecToPhi(solBase{[1..dHom]}));
    else thetaBase := theta0; fi;
    if dFixL > 0 then w0Base := w0Star * PcElementByExponents(Lbasis, List(solBase{[dHom+1..dHom+dFixL]} * FixLBasis, IntFFE));
    else w0Base := w0Star; fi;

    if dHom + dFixL = 0 then Zbasis := []; else Zbasis := NullspaceMat(matEq); fi;
    dZ := Length(Zbasis);

    Bvecs := [];
    for i in [1..dHom] do
        phiMat := VecToPhi(IdentityMat(dHom, GF(2))[i]);
        Mtemp := phiMat + (MtV^-1) * phiMat * MtL;
        vec1 := SolutionMat(HomBasis, Concatenation(Mtemp));
        v := w0Bar * phiMat;
        if dFixL > 0 then vec2 := SolutionMat(FixLBasis, v); else vec2 := []; fi;
        Add(Bvecs, Concatenation(vec1, vec2));
    od;
    for i in [1..dFixL] do
        v := FixLBasis[i];
        vec2 := 0 * v; tmp := v;
        for r in [1..2^j] do vec2 := vec2 + tmp; tmp := tmp * MtL; od;
        vec2 := SolutionMat(FixLBasis, vec2);
        Add(Bvecs, Concatenation(List([1..dHom], x -> 0*Z(2)), vec2));
    od;
    if Length(Bvecs) = 0 then Bbasis := []; else Bbasis := BaseMat(Bvecs); fi;
    dB := Length(Bbasis);
    dH := dZ - dB;

    if dH = 0 then
        if onlyCount then return 1; fi;
        return [rec(theta := thetaBase, w0 := w0Base, NU := NU, sigmaT := sigmaT)];
    fi;

    # JETZT ERST Stabilisator berechnen (nur wenn lösbar UND dH > 0!)
    stabAutQ := getStabAutQ();

    Hlift := [];
    tmp := ShallowCopy(Bbasis);
    for v in Zbasis do
        if Length(tmp) = 0 or SolutionMat(tmp, v) = fail then
            Add(Hlift, v); Add(tmp, v);
        fi;
    od;
    fullBH := Concatenation(Bbasis, Hlift);
    Hproj := function(zVec)
        return SolutionMat(fullBH, zVec){[dB + 1 .. dZ]};
    end;

    inv1mu := (1 - u) mod p;
    if inv1mu < 0 then inv1mu := inv1mu + p; fi;
    inv1mu := (1 / inv1mu) mod p;

    affGens := [];
    for aut in GeneratorsOfGroup(stabAutQ) do
        # Überspringe innere Automorphismen!
        if IsInnerAutomorphism(aut) then continue; fi;
        qConj := RepresentativeAction(Q.N, Subgroup(Q.G, [Image(aut, Q.s)]), Subgroup(Q.G, [Q.s]));
        autNorm := aut * InnerAutomorphism(Q.G, qConj);
        sImg := Image(autNorm, Q.s);
        aPow := First([1..p-1], e -> Q.s^e = sImg);
        y := Q.t^-1 * Image(autNorm, Q.t);
        bPow := First([0..p-1], b -> (Q.s^(-b) * y) in Q.N);
        cPow := (-bPow * inv1mu) mod p;
        if cPow <> 0 then autNorm := autNorm * InnerAutomorphism(Q.G, Q.s^cPow); fi;
        xAlphaBar := Image(isoToBar, Q.t^-1 * Image(autNorm, Q.t));

        autBar := GroupHomomorphismByImagesNC(Nbar, Nbar, pcBar,
            List(pcBar, x -> Image(isoToBar, Image(autNorm, PreImagesRepresentative(isoToBar, x)))));
        autU := LiftAutBarToNU(autBar);
        autT := AdjustAutForSigma(NU, pcNU, sigmaT, aPow, autU, p);
        xAlphaNU := LiftCentralUnderSigma(NU, sigmaT, LiftElemToNU(xAlphaBar), p);

        EvalPushforward := function(zVec)
            local thIn, w0In, thOut, prodP, curX, rr, w0Out, diffMat, ii, el, dEl, phiOut;
            if dHom > 0 then thIn := BuildThetaFromPhi(thetaBase, VecToPhi(zVec{[1..dHom]}));
            else thIn := thetaBase; fi;
            if dFixL > 0 then w0In := w0Base * PcElementByExponents(Lbasis, List(zVec{[dHom+1..dHom+dFixL]} * FixLBasis, IntFFE));
            else w0In := w0Base; fi;
            thOut := autT^-1 * thIn * autT * InnerAutomorphism(NU, xAlphaNU^-1);
            prodP := xAlphaNU; curX := xAlphaNU;
            for rr in [1..2^j - 1] do curX := Image(thOut, curX); prodP := curX * prodP; od;
            w0Out := Image(autT, w0In) * prodP^-1;
            diffMat := [];
            for ii in [1..dV] do
                el := Image(nat, pcStar[ii]);
                dEl := Image(thetaBase, el)^-1 * Image(thOut, el);
                Add(diffMat, ExponentsOfPcElement(Lbasis, dEl) * Z(2));
            od;
            phiOut := (MtV^-1) * diffMat;
            if dHom > 0 then vec1 := SolutionMat(HomBasis, Concatenation(phiOut)); else vec1 := []; fi;
            dEl := w0Base^-1 * w0Out;
            if dFixL > 0 then vec2 := SolutionMat(FixLBasis, ExponentsOfPcElement(Lbasis, dEl) * Z(2)); else vec2 := []; fi;
            return Concatenation(vec1, vec2);
        end;

        img0 := Hproj(EvalPushforward(List([1..dHom+dFixL], x -> 0*Z(2))));
        linMat := List(Hlift, vv -> Hproj(EvalPushforward(vv)) + img0);
        affMat := NullMat(dH + 1, dH + 1, GF(2));
        for i in [1..dH] do for r in [1..dH] do affMat[i][r] := linMat[i][r]; od; od;
        for r in [1..dH] do affMat[dH + 1][r] := img0[r]; od;
        affMat[dH + 1][dH + 1] := Z(2)^0;
        Add(affGens, affMat);
    od;

    if Length(affGens) = 0 then affGrp := Group(IdentityMat(dH + 1, GF(2)));
    else affGrp := Group(affGens); fi;
    vecsH := List(Elements(GF(2)^dH), vv -> Concatenation(vv, [Z(2)^0]));
    orbs := OrbitsDomain(affGrp, vecsH, OnRight);

    if onlyCount then return Length(orbs); fi;
    res := [];
    for orb in orbs do
        repVec := orb[1]{[1..dH]};
        repZ := repVec * Hlift;
        if dHom > 0 then th := BuildThetaFromPhi(thetaBase, VecToPhi(repZ{[1..dHom]}));
        else th := thetaBase; fi;
        if dFixL > 0 then w0 := w0Base * PcElementByExponents(Lbasis, List(repZ{[dHom+1..dHom+dFixL]} * FixLBasis, IntFFE));
        else w0 := w0Base; fi;
        Add(res, rec(theta := th, w0 := w0, NU := NU, sigmaT := sigmaT));
    od;
    return res;
end;

ImmediateDescendants := function(Q, mMax, buildFinal)
    local p, j, u, c, m, rem, isoN, pq, epiQ, Nbar, isoToBar, Nstar,
          pcBar, pcStar, k, dimM, d, M0, basisM0, LiftToStar,
          sigmaBar, thetaBar, MsM, MtM,
          AutQ, autGens, matsAut, aut, autBar, matGrp, homAutToMat,
          subsByCodim, cod, pair, fLayer, subs, orbs, orb, Ubasis,
          newProf, newFix, Ugens, Usub, nat, NU, sigmaU, sigmaT,
          getStabAutQ, cycRes, cyc, built,
          descGroups, countsList, addCount, i, autLoaded, loadAut,
          nonInnerGens, nonInnerMats,
          BfixChk, dFixChk, useBurnsideFinal, maxEnumStep, burnRes, bPair;

    p := Q.p; j := Q.j; u := Q.u;
    c := Length(Q.profile); m := Sum(Q.profile); rem := mMax - m;
    if rem <= 0 then return rec(groups := [], counts := []); fi;

    isoN := IsomorphismFpGroup(Q.N);
    pq := PQuotient(Range(isoN), 2, c);
    epiQ := EpimorphismQuotientSystem(pq);
    Nbar := Range(epiQ); isoToBar := isoN * epiQ;
    Nstar := PCover(pq);
    pcBar := PcgsByPcSequence(FamilyObj(One(Nbar)), GeneratorsOfGroup(Nbar));
    pcStar := PcgsByPcSequence(FamilyObj(One(Nstar)), GeneratorsOfGroup(Nstar));
    k := Length(pcStar); dimM := k - m;
    if dimM = 0 then return rec(groups := [], counts := []); fi;
    d := RankPGroup(Nbar);

    M0 := PCentralSeries(Nstar, 2)[c + 1];
    if Size(M0) = 1 then return rec(groups := [], counts := []); fi;
    basisM0 := BaseMat(List(Pcgs(M0), x -> ExponentsOfPcElement(pcStar, x){[m+1..k]} * Z(2)));

    LiftToStar := function(autBar)
        local zeros, imgs, autStar, mat;
        zeros := List([m+1..k], x -> 0);
        imgs := List([1..d], i -> PcElementByExponents(pcStar,
            Concatenation(ExponentsOfPcElement(pcBar, Image(autBar, pcBar[i])), zeros)));
        autStar := GroupHomomorphismByImagesNC(Nstar, Nstar, pcStar{[1..d]}, imgs);
        mat := List([m+1..k], i -> ExponentsOfPcElement(pcStar, Image(autStar, pcStar[i])){[m+1..k]} * Z(2));
        return rec(autStar := autStar, mat := mat);
    end;

    sigmaBar := GroupHomomorphismByImagesNC(Nbar, Nbar, pcBar,
        List(pcBar, x -> Image(isoToBar, PreImagesRepresentative(isoToBar, x)^Q.s)));
    MsM := LiftToStar(sigmaBar).mat;
    if j >= 1 then
        thetaBar := GroupHomomorphismByImagesNC(Nbar, Nbar, pcBar,
            List(pcBar, x -> Image(isoToBar, PreImagesRepresentative(isoToBar, x)^Q.t)));
        MtM := LiftToStar(thetaBar).mat;
    else
        MtM := fail;
    fi;

    # Schnelle Schätzung ob für j=0, cod=rem Burnside nötig ist (vermeidet OOM bei >1500 Unterräumen)
    useBurnsideFinal := false;
    if j = 0 and not buildFinal then
        BfixChk := NullspaceMat(MsM + IdentityMat(dimM, GF(2)));
        dFixChk := Length(BfixChk);
        if dFixChk > 0 then
            # Grobabschätzung: q-Binomialkoeffizient [dFixChk choose rem]_2 (falls rem <= dFixChk)
            if rem <= dFixChk and QBinom(dFixChk, rem, 2) > 1500 then
                useBurnsideFinal := true;
            fi;
        fi;
    fi;

    if useBurnsideFinal then
        maxEnumStep := rem - 1;
    else
        maxEnumStep := rem;
    fi;

    if maxEnumStep >= 1 then
        subsByCodim := AllowableSubmodulesFast(MsM, MtM, j, dimM, basisM0, maxEnumStep);
    else
        subsByCodim := [];
    fi;
    if not useBurnsideFinal and ForAll(subsByCodim, IsEmpty) then return rec(groups := [], counts := []); fi;

    # Aut(Q) laden (lazy, aber wir wissen es gibt mind. 1 zulässiges U!)
    autLoaded := false;
    loadAut := function()
        local ag, a, ab;
        if autLoaded then return; fi;
        autLoaded := true;
        AutQ := AutomorphismGroup(Q.G);
        autGens := GeneratorsOfGroup(AutQ);
        nonInnerGens := [];
        nonInnerMats := [];
        matsAut := [];
        for a in autGens do
            if IsInnerAutomorphism(a) then continue; fi;
            ab := GroupHomomorphismByImagesNC(Nbar, Nbar, pcBar,
                List(pcBar, x -> Image(isoToBar, Image(a, PreImagesRepresentative(isoToBar, x)))));
            Add(nonInnerGens, a);
            Add(nonInnerMats, LiftToStar(ab).mat);
        od;
        if Length(nonInnerMats) = 0 then
            matGrp := Group(IdentityMat(dimM, GF(2)));
            homAutToMat := fail;
        else
            matGrp := Group(nonInnerMats);
            if j >= 1 then
                # Arbeite auf der Untergruppe erzeugt von nonInnerGens (kleiner als ganz AutQ!)
                # Achtung: Inn(Q.G) wirkt trivial auf H_U, also genügt <nonInnerGens>!
                homAutToMat := GroupHomomorphismByImagesNC(
                    Subgroup(AutQ, nonInnerGens), matGrp, nonInnerGens, nonInnerMats);
            fi;
        fi;
    end;

    descGroups := [];
    countsList := [];
    addCount := function(prof, fix, cnt)
        local entry;
        if cnt = 0 then return; fi;
        for entry in countsList do
            if entry[1] = prof and entry[2] = fix then entry[3] := entry[3] + cnt; return; fi;
        od;
        Add(countsList, [prof, fix, cnt]);
    end;

    for cod in [1..maxEnumStep] do
        if IsEmpty(subsByCodim[cod]) then continue; fi;
        newProf := Concatenation(Q.profile, [cod]);
        for pair in subsByCodim[cod] do
            fLayer := pair[1];
            subs := pair[2];
            newFix := Concatenation(Q.fix, [fLayer]);
            if Length(subs) = 1 then
                orbs := [[subs[1]]];
            else
                loadAut();
                orbs := OrbitsDomain(matGrp, subs, ActSubspace);
            fi;
            for orb in orbs do
                Ubasis := orb[1];
                if j = 0 then
                    addCount(newProf, newFix, 1);
                    if cod < rem or buildFinal then
                        Ugens := List(Ubasis, v -> PcElementByExponents(pcStar,
                            Concatenation(List([1..m], x->0), List(v, IntFFE))));
                        nat := NaturalHomomorphismByNormalSubgroup(Nstar, Subgroup(Nstar, Ugens));
                        NU := Image(nat);
                        sigmaU := GroupHomomorphismByImagesNC(NU, NU,
                            List([1..d], i -> Image(nat, pcStar[i])),
                            List([1..d], i -> Image(nat, PcElementByExponents(pcStar,
                                Concatenation(ExponentsOfPcElement(pcBar, Image(sigmaBar, pcBar[i])), List([m+1..k], x->0))))));
                        sigmaT := sigmaU^(p + 1);
                        built := BuildDescendantGroup(NU, sigmaT, p, 0, u, fail, fail);
                        Add(descGroups, rec(
                            G := built.G, N := built.N, s := built.s, t := fail,
                            p := p, j := 0, u := 1, profile := newProf, fix := newFix
                        ));
                    fi;
                else
                    getStabAutQ := function()
                        local stabMat;
                        loadAut();
                        if homAutToMat = fail then return TrivialSubgroup(AutQ); fi;
                        if Length(orb) = 1 then return Source(homAutToMat); fi;
                        stabMat := Stabilizer(matGrp, Ubasis, ActSubspace);
                        return PreImage(homAutToMat, stabMat);
                    end;
                    if cod = rem and not buildFinal then
                        cycRes := CyclicExtensionsForU(Q, Nbar, Nstar, pcBar, pcStar, m, k, d,
                                                       Ubasis, getStabAutQ, isoToBar, LiftToStar, true);
                        if IsInt(cycRes) then addCount(newProf, newFix, cycRes); fi;
                    else
                        cycRes := CyclicExtensionsForU(Q, Nbar, Nstar, pcBar, pcStar, m, k, d,
                                                       Ubasis, getStabAutQ, isoToBar, LiftToStar, false);
                        addCount(newProf, newFix, Length(cycRes));
                        for cyc in cycRes do
                            built := BuildDescendantGroup(cyc.NU, cyc.sigmaT, p, j, u, cyc.theta, cyc.w0);
                            Add(descGroups, rec(
                                G := built.G, N := built.N, s := built.s, t := built.t,
                                p := p, j := j, u := u, profile := newProf, fix := newFix
                            ));
                        od;
                    fi;
                fi;
            od;
        od;
    od;

    if useBurnsideFinal then
        loadAut();
        newProf := Concatenation(Q.profile, [rem]);
        burnRes := BurnsideCountJ0(matGrp, MsM, dimM, basisM0, rem);
        for bPair in burnRes do
            addCount(newProf, Concatenation(Q.fix, [bPair[1]]), bPair[2]);
        od;
    fi;

    return rec(groups := descGroups, counts := countsList);
end;

EnumerateHj := function(p, j, n)
    local mMax, d, base, queue, nextQueue, Q, res, countsAll, addAll, entry;
    mMax := n - j;
    countsAll := [];
    addAll := function(prof, fix, cnt)
        local e;
        if Sum(prof) <> mMax or cnt = 0 then return; fi;
        for e in countsAll do
            if e[1] = prof and e[2] = fix then e[3] := e[3] + cnt; return; fi;
        od;
        Add(countsAll, [prof, fix, cnt]);
    end;
    queue := [];
    for d in [1..mMax] do
        base := BaseLayerGroups(p, j, d);
        if d = mMax then
            for Q in base do addAll(Q.profile, Q.fix, 1); od;
        else Append(queue, base); fi;
    od;
    while not IsEmpty(queue) do
        nextQueue := [];
        for Q in queue do
            res := ImmediateDescendants(Q, mMax, false);
            for entry in res.counts do addAll(entry[1], entry[2], entry[3]); od;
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

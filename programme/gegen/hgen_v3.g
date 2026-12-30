# hgen_v3.g — Hochoptimierte Schicht-für-Schicht-Konstruktion (allgemein für p, j, n)
# Gegenüber hgen_ind.g zusätzlich:
#  1) Dualvektor-Aktion für Kodim 1 (ein GF(2)-Vektor statt (n-1)x n Matrix)
#  2) Kombinierter Permutations-Stabilisator (kein PreImage, kein SmallGeneratingSet bei rem=1)
#  3) Exakte lineare Formel für linMat in CyclicExtensionsInd (nur 1 Gruppen-Pushforward statt dH+1)
#  4) Kanonischer Eltern-Bahnenabstieg (McKay) für große Räume bei cod >= 2 (z.B. [6,2], [7,2], [6,3])
#  5) BurnsideCountJ0 für große Endschichten bei j = 0.

LoadPackage("autpgrp");
Read("./programme/gegen/burnside.g");

ElementOfOrder2jModP := function(p, j)
    local g;
    if j = 0 then return 1; fi;
    if (p - 1) mod (2^j) <> 0 then Error("2^j teilt p-1 nicht!"); fi;
    g := PrimitiveRootMod(p);
    return PowerModInt(g, (p - 1) / (2^j), p);
end;

PartitionsBounded := function(n, maxPart)
    local res, recFn;
    res := [];
    recFn := function(rem, part, mults)
        local k, m;
        if part = 1 then m := ShallowCopy(mults); m[1] := rem; Add(res, m); return; fi;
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
        if idx = t then c := ShallowCopy(cur); c[t] := rem; Add(res, c); return; fi;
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
        for i in [1..d] do for j in [1..d] do M[off + i][off + j] := A[i][j]; od; od;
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
        idx := List([1..p], x -> 0 * Z(2)); idx[1] := Z(2)^0; idx[i+1] := Z(2)^0;
        Add(B, idx);
    od;
    Ms := List(B, v -> SolutionMat(B, v * MsPerm));
    Mt := List(B, v -> SolutionMat(B, v * MtPerm));
    if j = 0 then modW := GModuleByMats([Ms], GF(2));
    else modW := GModuleByMats([Ms, Mt], GF(2)); fi;
    facts := MTX.CollectedFactors(modW);
    simples := List(facts, fMod -> fMod[1]);
    gPrim := PrimitiveRootMod(p);
    perm := [];
    for i in [1..Length(simples)] do
        S := simples[i];
        MsPow := S.generators[1]^gPrim;
        if j = 0 then fMod := GModuleByMats([MsPow], GF(2));
        else fMod := GModuleByMats([MsPow, S.generators[2]], GF(2)); fi;
        found := First([1..Length(simples)], k -> MTX.Isomorphism(fMod, simples[k]) <> fail);
        Add(perm, found);
    od;
    return rec(p := p, j := j, u := u, simples := simples,
               dimSimple := simples[1].dimension, autPerm := PermList(perm));
end;

NormalizeAutToRec := function(Q, aut)
    local p, j, u, pcN, qConj, autNorm, sImg, aPow, y, bPow, cPow, inv1mu, xAlpha, imgsN;
    p := Q.p; j := Q.j; u := Q.u;
    pcN := Q.pcN;
    qConj := RepresentativeAction(Q.N, Subgroup(Q.G, [Image(aut, Q.s)]), Subgroup(Q.G, [Q.s]));
    autNorm := aut * InnerAutomorphism(Q.G, qConj);
    sImg := Image(autNorm, Q.s);
    aPow := First([1..p-1], e -> Q.s^e = sImg);
    if j >= 1 then
        inv1mu := (1 - u) mod p;
        if inv1mu < 0 then inv1mu := inv1mu + p; fi;
        inv1mu := (1 / inv1mu) mod p;
        y := Q.t^-1 * Image(autNorm, Q.t);
        bPow := First([0..p-1], b -> (Q.s^(-b) * y) in Q.N);
        cPow := (-bPow * inv1mu) mod p;
        if cPow <> 0 then autNorm := autNorm * InnerAutomorphism(Q.G, Q.s^cPow); fi;
        xAlpha := Q.t^-1 * Image(autNorm, Q.t);
    else
        xAlpha := fail;
    fi;
    imgsN := List(pcN, x -> Image(autNorm, x));
    return rec(imgsN := imgsN, aPow := aPow, xAlpha := xAlpha);
end;

BaseLayerGroups := function(p, j, d, needAut)
    local info, D, t, u, results, kMax, k, f0, comps, autG, orbitsV1, orb, multV1,
          partsV0, multV0, blocksS, blocksT, socIdx, r, a, off, mIdx, S,
          Ms, Mt, extList, w0Vec, F, gens, relOrds, col, i, ii, pow, MtPow,
          row, w, G, pcG, N, pcN, sElem, tElem, Qrec, AutQ;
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
                    pcN := InducedPcgsByPcSequenceNC(pcG, pcG{[j+2 .. j+1+d]});
                    sElem := pcG[j+1];
                    if j >= 1 then tElem := pcG[1]; else tElem := fail; fi;
                    Qrec := rec(
                        G := G, N := N, pcN := pcN, s := sElem, t := tElem,
                        p := p, j := j, u := u,
                        profile := [d], fix := [f0], autGens := fail
                    );
                    if needAut then
                        AutQ := AutomorphismGroup(G);
                        Qrec.autGens := List(GeneratorsOfGroup(AutQ), aa -> NormalizeAutToRec(Qrec, aa));
                    fi;
                    Add(results, Qrec);
                od;
            od;
        od;
    od;
    return results;
end;

BuildPermRepOfAutNorm := function(Q)
    local pcN, m, Nsz, pow2, elIdx, idxToEl, half, i, k,
          autRecToPerm, permToAutRec, perms, P, j, p, deg;
    pcN := Q.pcN; m := Length(pcN); Nsz := 2^m;
    j := Q.j; p := Q.p;
    if j = 0 then deg := Nsz; else deg := 2 * Nsz; fi;
    pow2 := List([0..m-1], kk -> 2^kk);

    elIdx := function(x)
        local ex, res, kk;
        ex := ExponentsOfPcElement(pcN, x);
        res := 1;
        for kk in [1..m] do if ex[kk] = 1 then res := res + pow2[kk]; fi; od;
        return res;
    end;

    idxToEl := List([1..Nsz], x -> One(Q.N));
    for k in [1..m] do
        half := pow2[k];
        for i in [1..half] do idxToEl[i + half] := idxToEl[i] * pcN[k]; od;
    od;

    autRecToPerm := function(aRec)
        local imgEl, plist, kk, h, ii, xA;
        imgEl := List([1..Nsz], x -> One(Q.N));
        for kk in [1..m] do
            h := pow2[kk];
            for ii in [1..h] do imgEl[ii + h] := imgEl[ii] * aRec.imgsN[kk]; od;
        od;
        if j = 0 then
            plist := List(imgEl, elIdx);
        else
            xA := aRec.xAlpha;
            plist := List([1..2*Nsz], x -> 0);
            for ii in [1..Nsz] do
                plist[ii] := elIdx(imgEl[ii]);
                plist[Nsz + ii] := Nsz + elIdx(xA * imgEl[ii]);
            od;
        fi;
        return PermList(plist);
    end;

    permToAutRec := function(perm)
        local imgsN, kk, xA, aPow, e, ok, lhs, rhs, sPow;
        imgsN := List([1..m], kk -> idxToEl[(1 + pow2[kk])^perm]);
        if j >= 1 then xA := idxToEl[((Nsz + 1)^perm) - Nsz]; else xA := fail; fi;
        aPow := fail;
        for e in [1..p-1] do
            sPow := Q.s^e; ok := true;
            for kk in [1..m] do
                if idxToEl[elIdx(pcN[kk]^Q.s)^perm] <> imgsN[kk]^sPow then ok := false; break; fi;
            od;
            if ok then aPow := e; break; fi;
        od;
        if aPow = fail then Error("permToAutRec: aPow nicht gefunden!"); fi;
        return rec(imgsN := imgsN, aPow := aPow, xAlpha := xA);
    end;

    perms := List(Q.autGens, autRecToPerm);
    if Length(perms) = 0 then P := Group(()); else P := Group(perms); fi;
    return rec(P := P, perms := perms, deg := deg, autRecToPerm := autRecToPerm, permToAutRec := permToAutRec);
end;

CompactAutGens := function(Q, rawAutGens)
    local pr, sg;
    if Length(rawAutGens) <= 4 then return rawAutGens; fi;
    Q.autGens := rawAutGens;
    pr := BuildPermRepOfAutNorm(Q);
    if Size(pr.P) = 1 then return []; fi;
    sg := SmallGeneratingSet(pr.P);
    return List(sg, pr.permToAutRec);
end;

# Schneller Stabilisator eines Bahnvertreters orb[1] in prQ.P über kombinierte Permutation!
# Vermeidet Stabilizer(matGrp) und PreImage(homPtoMat, stabMat) komplett!
FastStabOnOrbit := function(prQ, matsAut, orb, actFn, compact)
    local L, D, dict, i, ng, combPerms, gIdx, plist, pt, img, combGrp, stabComb,
          rawPerms, pRestr, Psub, gens, g;
    L := Length(orb);
    if L = 1 then return prQ.perms; fi;
    D := prQ.deg;
    ng := Length(matsAut);
    dict := NewDictionary(false, true);
    for i in [1..L] do AddDictionary(dict, orb[i], i); od;
    combPerms := [];
    for gIdx in [1..ng] do
        plist := [1 .. D + L];
        # Kopiere Wirkung von prQ.perms[gIdx] auf 1..D
        for i in [1..D] do plist[i] := i ^ prQ.perms[gIdx]; od;
        # Füge Wirkung von matsAut[gIdx] auf orb (verschoben um D) an
        for i in [1..L] do
            img := actFn(orb[i], matsAut[gIdx]);
            plist[D + i] := D + LookupDictionary(dict, img);
        od;
        Add(combPerms, PermList(plist));
    od;
    combGrp := Group(combPerms);
    stabComb := Stabilizer(combGrp, D + 1);
    # Schneide auf 1..D zurück
    rawPerms := [];
    for g in GeneratorsOfGroup(stabComb) do
        pRestr := PermList(List([1..D], i -> i^g));
        if pRestr <> () then Add(rawPerms, pRestr); fi;
    od;
    if Length(rawPerms) = 0 then return []; fi;
    if compact and Length(rawPerms) > 6 then
        Psub := Group(rawPerms);
        return SmallGeneratingSet(Psub);
    fi;
    return rawPerms;
end;

BuildDescendantGroup := function(NU, pcN_NU, sigmaT, p, j, u, thetaT, w0T)
    local m, F, gens, relOrds, col, i, r, l, w, pow, thPow, G, pcG, N, pcN, sElem, tElem;
    m := Length(pcN_NU);
    F := FreeGroup(j + 1 + m);
    gens := GeneratorsOfGroup(F);
    relOrds := Concatenation(List([1..j], x -> 2), [p], List([1..m], x -> 2));
    col := SingleCollector(F, relOrds);
    w := function(el)
        local ex, res, idx;
        ex := ExponentsOfPcElement(pcN_NU, el);
        res := One(F);
        for idx in [1..m] do if ex[idx] <> 0 then res := res * gens[j + 1 + idx]^ex[idx]; fi; od;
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
        SetPower(col, j + 1 + r, w(pcN_NU[r]^2));
        for l in [1..r-1] do SetConjugate(col, j + 1 + r, j + 1 + l, w(pcN_NU[r]^pcN_NU[l])); od;
    od;
    for r in [1..m] do SetConjugate(col, j + 1 + r, j + 1, w(Image(sigmaT, pcN_NU[r]))); od;
    if j >= 1 then
        thPow := thetaT;
        for i in [1..j] do
            for r in [1..m] do SetConjugate(col, j + 1 + r, i, w(Image(thPow, pcN_NU[r]))); od;
            thPow := thPow * thPow;
        od;
    fi;
    G := GroupByRwsNC(col);
    pcG := Pcgs(G);
    N := Subgroup(G, pcG{[j+2 .. j+1+m]});
    pcN := InducedPcgsByPcSequenceNC(pcG, pcG{[j+2 .. j+1+m]});
    sElem := pcG[j+1];
    if j >= 1 then tElem := pcG[1]; else tElem := fail; fi;
    return rec(G := G, N := N, pcN := pcN, s := sElem, t := tElem);
end;

TransportNUtoG := function(pcN_NU, pcN_G, el)
    return PcElementByExponents(pcN_G, ExponentsOfPcElement(pcN_NU, el));
end;

AdjustAutForSigma := function(NU, sigmaT, a, aut, p)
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

AllowableSubspacesTrivial := function(n, B0, maxCod)
    local b, resByCod, compB0, fullB, recSub, i, vec,
          s, comb, freePairs, k, f, nBits, maskR, Rmat, tmp;
    b := Length(B0);
    resByCod := List([1..maxCod], x -> []);
    if b = 0 then return resByCod; fi;
    compB0 := [];
    fullB := ShallowCopy(B0);
    for i in [1..n] do
        vec := List([1..n], x -> 0*Z(2)); vec[i] := Z(2)^0;
        if Length(fullB) = 0 or SolutionMat(fullB, vec) = fail then
            Add(compB0, vec); Add(fullB, vec);
        fi;
    od;
    recSub := function(s, pivs, R)
        local freeCols, cDim, totalE, mask, k, c, uRows, f, row, idx, bit;
        freeCols := Difference([1..b], pivs);
        cDim := n - b;
        totalE := 2^(s * cDim);
        for mask in [0 .. totalE - 1] do
            uRows := [];
            for f in freeCols do
                row := ShallowCopy(fullB[f]);
                for k in [1..s] do if R[k][f] <> 0*Z(2) then row := row + fullB[pivs[k]]; fi; od;
                Add(uRows, row);
            od;
            idx := mask;
            for c in [1..cDim] do
                row := ShallowCopy(fullB[b + c]);
                for k in [1..s] do
                    bit := idx mod 2; idx := QuoInt(idx, 2);
                    if bit = 1 then row := row + fullB[pivs[k]]; fi;
                od;
                Add(uRows, row);
            od;
            if Length(uRows) = 0 then Add(resByCod[s], []);
            else Add(resByCod[s], TriangulizedMat(uRows)); fi;
        od;
    end;
    for s in [1 .. Minimum(b, maxCod)] do
        for comb in Combinations([1..b], s) do
            freePairs := [];
            for k in [1..s] do
                for f in [comb[k] + 1 .. b] do if not (f in comb) then Add(freePairs, [k, f]); fi; od;
            od;
            nBits := Length(freePairs);
            for maskR in [0 .. 2^nBits - 1] do
                Rmat := NullMat(s, b, GF(2));
                for k in [1..s] do Rmat[k][comb[k]] := Z(2)^0; od;
                tmp := maskR;
                for i in [1..nBits] do
                    if tmp mod 2 = 1 then Rmat[freePairs[i][1]][freePairs[i][2]] := Z(2)^0; fi;
                    tmp := QuoInt(tmp, 2);
                od;
                recSub(s, comb, Rmat);
            od;
        od;
    od;
    return resByCod;
end;

# Schnelle Aufzählung zulässiger Hyperebenen als DUALVEKTOREN v in GF(2)^dimM
# (U = ker(v^T), d.h. u * v^T = 0) für rem = 1!
# Bedingung: v * MsM^T = v (U enthält [M, C_p]), für j>=1: v * MtM^T = v (U enthält (t-1)M^{C_p}),
# und v * basisM0^T <> 0 (U + M0 = M)!
AllowableDualHyperplanes := function(MsM, MtM, j, dimM, basisM0)
    local eqs, Vdual, dDual, nonVanish, i, v, res, mask, vec, tmp, b;
    eqs := TransposedMat(MsM) + IdentityMat(dimM, GF(2));
    if j >= 1 then
        # Zeilenvektor v in (M)^* mit v * (MsM^T + I) = 0 UND v * (MtM^T + I) = 0!
        # Achtung: GAP NullspaceMat löst v * A = 0, also horizontale Konkatenation!
        Vdual := NullspaceMat(TransposedMat(Concatenation(
            MsM + IdentityMat(dimM, GF(2)),
            MtM + IdentityMat(dimM, GF(2)))));
    else
        Vdual := NullspaceMat(TransposedMat(MsM + IdentityMat(dimM, GF(2))));
    fi;
    dDual := Length(Vdual);
    if dDual = 0 then return []; fi;
    # Prüfe welche Basisvektoren auf basisM0 nicht verschwinden:
    # Vdual * basisM0^T = 0 <=> ALLE zulässigen Funktionale verschwinden auf M0 -> 0 Treffer!
    if Vdual * TransposedMat(basisM0) = NullMat(dDual, Length(basisM0), GF(2)) then
        return [];
    fi;
    # Zerlege Vdual in K = {v in Vdual : v * basisM0^T = 0} und Komplement C (dim >= 1)!
    # Ein Vektor v = c + k (c in C, k in K) erfüllt v * basisM0^T <> 0 <=> c <> 0!
    nonVanish := Vdual * TransposedMat(basisM0);
    # Alle nicht-verschwindenden Linearkombinationen in Vdual:
    res := [];
    for mask in [1 .. 2^dDual - 1] do
        vec := List([1..dimM], x -> 0*Z(2));
        tmp := mask;
        for i in [1..dDual] do
            if tmp mod 2 = 1 then vec := vec + Vdual[i]; fi;
            tmp := QuoInt(tmp, 2);
        od;
        # Prüfe ob vec * basisM0^T <> 0
        if not IsZero(basisM0 * vec) then
            Add(res, vec);
        fi;
    od;
    return res;
end;

# Wandle Dualvektor v in GF(2)^dimM in triangulisierte Basis von ker(v^T) um
DualVecToHyperplane := function(v)
    local N;
    N := NullspaceMat(TransposedMat([v]));
    if Length(N) = 0 then return []; fi;
    return TriangulizedMat(N);
end;

ActSubspace := function(B, A)
    if Length(B) = 0 then return []; fi;
    return TriangulizedMat(B * A);
end;

# ---------------------------------------------------------------------------
# Kanonischer Eltern-Bahnenabstieg (McKay) für Kodim 2 auf einem trivialen/C_{2^j}-Modul
# (vermeidet Volllistung von [d choose 2]_2 = 698027 Unterräumen bei [6,2]!)
# Eingabe: dualMats (Wirkung von matGrp auf Dualraum V^*, d.h. (A^-1)^T),
#          B0 (Basis von M0^{C_p} in V), Vsub (Basis der H_j-invarianten Funktionale in V^*,
#          für j=0: IdentityMat(dFix), für j>=1: ker(MtFix^T - I) — Achtung: für j>=1 und cod=2
#          kann ein Kodim-2-Untermodul auch J_2-Quotienten haben, nicht nur J_1^2!).
# Daher speziell für j = 0 ODER für den Fall MtFix = I (alle Unterräume sind H_j-invariant!),
# wo jeder Kodim-2-Unterraum 2-dim Annihilator W <= V^* mit W \cap B0^perp = 0 hat!
# Gibt Liste von [Ubasis, stabPerms_in_prQ] (oder nur Ubasis falls prQ = fail) zurück!
# ---------------------------------------------------------------------------
CanonicalCodim2OrbitsTrivial := function(dFix, B0fix, matGrpFix, dualGens)
    local Kbasis, dualGrp, allowVecs, mask, v, i, tmp,
          # Tiefe 1: Bahnen + Transversale auf allowVecs
          dict1, orbId1, trans1, reps1, stab1Mats, orbs1,
          bfsQ, cur, curMat, gIdx, nxt, nOrb, invDualGens,
          # Tiefe 2: für jeden Vertreter rep1[oid] -> S_oid-Bahnen auf zulässigen 2D-Räumen
          accepted, oid, v0, sMats, sDualGrp, cosetReps, cosetDict,
          # Komplement zu <v0> in GF(2)^dFix
          comp, fullB, w, cIdx, wVec, cosetOrbs, cOrb, subId, subDict,
          subRep, W2, v1, v2, v3, xs, x, minOid, isCanon, gX, Wimg,
          wImgProj, cid, otherSubId, uBasis, cList, uRows, kDim;

    if Length(B0fix) < 2 then return []; fi;
    if Length(B0fix) = dFix then Kbasis := [];
    else Kbasis := NullspaceMat(TransposedMat(B0fix)); fi;
    kDim := Length(Kbasis);

    # Zulässige 1D-Dualvektoren: v in GF(2)^dFix \ Kbasis
    allowVecs := [];
    for mask in [1 .. 2^dFix - 1] do
        v := List([1..dFix], x -> 0*Z(2)); tmp := mask;
        for i in [1..dFix] do if tmp mod 2 = 1 then v[i] := Z(2)^0; fi; tmp := QuoInt(tmp, 2); od;
        if not IsZero(B0fix * v) then Add(allowVecs, v); fi;
    od;

    # Tiefe 1: BFS-Bahnen + Transversale (v * trans1[v] = reps1[orbId1[v]])
    invDualGens := List(dualGens, A -> A^-1);
    dict1 := NewDictionary(false, true); # v -> [oid, transMat]
    reps1 := [];
    stab1Mats := [];
    nOrb := 0;
    for v in allowVecs do
        if LookupDictionary(dict1, v) <> fail then continue; fi;
        nOrb := nOrb + 1;
        Add(reps1, v);
        AddDictionary(dict1, v, [nOrb, IdentityMat(dFix, GF(2))]);
        bfsQ := [v];
        tmp := []; # Schreier-Erzeuger für Stabilisator von v!
        i := 1;
        while i <= Length(bfsQ) do
            cur := bfsQ[i];
            curMat := LookupDictionary(dict1, cur)[2]; # cur * curMat = v => v * curMat^-1 = cur!
            for gIdx in [1..Length(dualGens)] do
                nxt := cur * dualGens[gIdx];
                if LookupDictionary(dict1, nxt) = fail then
                    # nxt * (invDualGens[gIdx] * curMat) = cur * curMat = v!
                    AddDictionary(dict1, nxt, [nOrb, invDualGens[gIdx] * curMat]);
                    Add(bfsQ, nxt);
                else
                    # curMat^-1 * dualGens[gIdx] * trans[nxt] stabilisiert v!
                    Add(tmp, (curMat^-1) * dualGens[gIdx] * LookupDictionary(dict1, nxt)[2]);
                fi;
            od;
            i := i + 1;
        od;
        # Reduziere Stabilisator-Erzeuger über dualGrp (falls groß, sonst direkt)
        tmp := Filtered(Set(tmp), M -> M <> IdentityMat(dFix, GF(2)));
        Add(stab1Mats, tmp);
    od;

    # Tiefe 2: für jeden Tiefe-1-Vertreter v0 = reps1[oid]:
    accepted := [];
    for oid in [1..nOrb] do
        v0 := reps1[oid];
        if Length(stab1Mats[oid]) = 0 then
            sDualGrp := Group(IdentityMat(dFix, GF(2)));
        else
            sDualGrp := Group(stab1Mats[oid]);
        fi;
        # Komplementbasis comp zu <v0> in GF(2)^dFix
        comp := []; fullB := [v0];
        for i in [1..dFix] do
            v := List([1..dFix], x -> 0*Z(2)); v[i] := Z(2)^0;
            if SolutionMat(fullB, v) = fail then Add(comp, v); Add(fullB, v); fi;
        od;
        # Alle zulässigen 2D-Unterräume W = <v0, w> (w in span(comp)\{0}) mit W \cap K = 0!
        # Repräsentiere W eindeutig durch TriangulizedMat([v0, w])!
        cList := [];
        for mask in [1 .. 2^(dFix - 1) - 1] do
            w := List([1..dFix], x -> 0*Z(2)); tmp := mask;
            for i in [1..dFix - 1] do if tmp mod 2 = 1 then w := w + comp[i]; fi; tmp := QuoInt(tmp, 2); od;
            # Prüfe <v0, w> \cap K = 0 <=> Rang([v0, w] * B0fix^T) = 2!
            if RankMat([v0, w] * TransposedMat(B0fix)) = 2 then
                Add(cList, TriangulizedMat([v0, w]));
            fi;
        od;
        if IsEmpty(cList) then continue; fi;
        cosetOrbs := OrbitsDomain(sDualGrp, cList, ActSubspace);
        subDict := NewDictionary(false, true);
        for subId in [1..Length(cosetOrbs)] do
            for W2 in cosetOrbs[subId] do
                AddDictionary(subDict, W2, subId);
            od;
        od;
        # Kanonischer Eltern-Test für jeden S_oid-Bahnvertreter W2 = cosetOrbs[subId][1]!
        for subId in [1..Length(cosetOrbs)] do
            W2 := cosetOrbs[subId][1];
            xs := [W2[1], W2[2], W2[1] + W2[2]];
            minOid := Minimum(List(xs, x -> LookupDictionary(dict1, x)[1]));
            if minOid <> oid then continue; fi;
            isCanon := true;
            for x in xs do
                tmp := LookupDictionary(dict1, x);
                if tmp[1] = oid then
                    gX := tmp[2]; # x * gX = v0!
                    Wimg := TriangulizedMat(W2 * gX);
                    otherSubId := LookupDictionary(subDict, Wimg);
                    if otherSubId < subId then
                        isCanon := false; break;
                    fi;
                fi;
            od;
            if isCanon then
                # Wandle 2D-Annihilator W2 zurück in Kodim-2-Unterraum U = TriangulizedMat(NullspaceMat(TransposedMat(W2)))!
                uBasis := NullspaceMat(TransposedMat(W2));
                if Length(uBasis) > 0 then uBasis := TriangulizedMat(uBasis); fi;
                Add(accepted, [uBasis, W2]);
            fi;
        od;
    od;
    return accepted;
end;

AllowableSubmodulesFast := function(MsM, MtM, j, dimM, basisM0, maxStep)
    local Bfix, Bnon, dFix, dNon, fullSplit, B0fix, B0non,
          enumOnSummand, subsFix, subsNon, resByCod, cod, sFix, sNon,
          uF, uN, fullU, MtFix, MsNon, MtNon, matsNon, v, coord, cFix, cNon,
          imgT, quotB, quotDim, B0quot, hypSubs, uQ;
    Bfix := NullspaceMat(MsM + IdentityMat(dimM, GF(2)));
    Bnon := BaseMat(MsM + IdentityMat(dimM, GF(2)));
    dFix := Length(Bfix); dNon := Length(Bnon);
    fullSplit := Concatenation(Bfix, Bnon);
    B0fix := []; B0non := [];
    for v in basisM0 do
        coord := SolutionMat(fullSplit, v);
        if dFix > 0 then cFix := coord{[1..dFix]}; if cFix <> Zero(cFix) then Add(B0fix, cFix); fi; fi;
        if dNon > 0 then cNon := coord{[dFix+1..dimM]}; if cNon <> Zero(cNon) then Add(B0non, cNon); fi; fi;
    od;
    if Length(B0fix) > 0 then B0fix := BaseMat(B0fix); fi;
    if Length(B0non) > 0 then B0non := BaseMat(B0non); fi;

    enumOnSummand := function(dimS, matsS, B0S, mStep)
        local rByC, visited, checkS, recW;
        rByC := List([0..mStep], x -> []);
        Add(rByC[1], IdentityMat(dimS, GF(2)));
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
                if Length(sub) = 0 then fullB := []; else fullB := TriangulizedMat(sub * B); fi;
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

    if dFix = 0 then
        subsFix := List([0..maxStep], x -> []); Add(subsFix[1], []);
    elif j = 0 then
        subsFix := Concatenation([[IdentityMat(dFix, GF(2))]],
                                 AllowableSubspacesTrivial(dFix, B0fix, maxStep));
    elif maxStep = 1 then
        subsFix := [[IdentityMat(dFix, GF(2))], []];
        if Length(B0fix) > 0 then
            MtFix := List(Bfix, vv -> SolutionMat(Bfix, vv * MtM));
            imgT := BaseMat(MtFix + IdentityMat(dFix, GF(2)));
            if Length(imgT) < dFix then
                quotB := []; fullU := ShallowCopy(imgT);
                for v in IdentityMat(dFix, GF(2)) do
                    if Length(fullU) = 0 or SolutionMat(fullU, v) = fail then
                        Add(quotB, v); Add(fullU, v);
                    fi;
                od;
                quotDim := Length(quotB);
                B0quot := [];
                for v in B0fix do
                    coord := SolutionMat(fullU, v){[Length(imgT)+1 .. dFix]};
                    if coord <> Zero(coord) then Add(B0quot, coord); fi;
                od;
                if Length(B0quot) > 0 then
                    B0quot := BaseMat(B0quot);
                    hypSubs := AllowableSubspacesTrivial(quotDim, B0quot, 1)[1];
                    for uQ in hypSubs do
                        if Length(uQ) = 0 then Add(subsFix[2], imgT);
                        else Add(subsFix[2], TriangulizedMat(Concatenation(imgT, uQ * quotB))); fi;
                    od;
                fi;
            fi;
        fi;
    else
        MtFix := List(Bfix, vv -> SolutionMat(Bfix, vv * MtM));
        subsFix := enumOnSummand(dFix, [MtFix], B0fix, maxStep);
    fi;

    if dNon = 0 or maxStep < 2 or Length(B0non) = 0 then
        subsNon := List([0..maxStep], x -> []);
        if dNon = 0 then Add(subsNon[1], []); else Add(subsNon[1], IdentityMat(dNon, GF(2))); fi;
    else
        MsNon := List(Bnon, vv -> SolutionMat(Bnon, vv * MsM));
        if j >= 1 then
            MtNon := List(Bnon, vv -> SolutionMat(Bnon, vv * MtM));
            matsNon := [MsNon, MtNon];
        else matsNon := [MsNon]; fi;
        subsNon := enumOnSummand(dNon, matsNon, B0non, maxStep);
    fi;

    resByCod := List([1..maxStep], x -> []);
    for cod in [1..maxStep] do
        for sFix in [0..cod] do
            sNon := cod - sFix;
            if IsEmpty(subsFix[sFix + 1]) or IsEmpty(subsNon[sNon + 1]) then continue; fi;
            fullU := [];
            for uF in subsFix[sFix + 1] do
                for uN in subsNon[sNon + 1] do
                    if Length(uF) = 0 and Length(uN) = 0 then Add(fullU, []);
                    elif Length(uF) = 0 then Add(fullU, TriangulizedMat(uN * Bnon));
                    elif Length(uN) = 0 then Add(fullU, TriangulizedMat(uF * Bfix));
                    else Add(fullU, TriangulizedMat(Concatenation(uF * Bfix, uN * Bnon))); fi;
                od;
            od;
            Add(resByCod[cod], [sFix, fullU]);
        od;
    od;
    return resByCod;
end;

HomVtoLCpBasis := function(Nbar, pcBar, dV, sigmaBar, NU, Lbasis, sigmaT)
    local s, MsV, MsL, eqs, i, r, c, vec;
    s := Length(Lbasis);
    MsV := List([1..dV], i -> ExponentsOfPcElement(pcBar, Image(sigmaBar, pcBar[i])){[1..dV]} * Z(2));
    MsL := List([1..s], i -> ExponentsOfPcElement(Lbasis, Image(sigmaT, Lbasis[i])) * Z(2));
    eqs := [];
    for i in [1..dV] do
        for r in [1..s] do
            vec := List([1..dV*s], x -> 0 * Z(2));
            for c in [1..dV] do if MsV[i][c] <> 0*Z(2) then vec[(c-1)*s + r] := vec[(c-1)*s + r] + MsV[i][c]; fi; od;
            for c in [1..s] do if MsL[c][r] <> 0*Z(2) then vec[(i-1)*s + c] := vec[(i-1)*s + c] + MsL[c][r]; fi; od;
            Add(eqs, vec);
        od;
    od;
    if Length(eqs) = 0 then return []; fi;
    return NullspaceMat(TransposedMat(eqs));
end;

# ---------------------------------------------------------------------------
# Zyklische Erweiterung für j >= 1 mit:
#  - EXAKTER linearer Formel für linMat (nur 1 Gruppen-Pushforward bei z=0 statt dH+1!)
#  - Induktiver Aut_norm(G)-Weitergabe
# ---------------------------------------------------------------------------
CyclicExtensionsV3 := function(Q, Nbar, Nstar, pcBar, pcStar, m, k, d,
                               Ubasis, getStabAutRecs, isoToBar,
                               needChildAut, buildGroup)
    local p, j, u, dimM, s, Ugens, Usub, nat, NU, Mgens, Lbasis,
          LiftElemToNU, LiftAutBarToNU, sigmaBar, thetaBar,
          sigmaU, sigmaT, thetaU, theta0, w0Bar, w0Lift, w0Star,
          dV, MsV, MtV, MtVinv, MsL, MtL, HomBasis, dHom, FixLBasis, dFixL,
          VecToPhi, BuildThetaFromPhi, ApplyDeltaTau,
          matEq, rhsEq, solBase, thetaBase, w0Base,
          Zbasis, dZ, Brows, Bbasis, dB, Hproj, Hlift, dH, fullBH,
          stabRecs, affGens, affData, aRec,
          img0, linMat, affMat, affGrp, vecsH, orbs, orb,
          repVec, repZ, res, i, r, c, v, vec, tmp, thP,
          eqs, vec1, vec2, phiMat, diffEl, Mtemp,
          kerB, PrepareAutPush, BuildChildFromRep,
          pcN_NU, gensNU_d, vRep,
          bfsQ, visitedV, curV, gIdx, nxtV,
          prQ, permListStab, curPerm, nxtPerm, schPerm, Psch, schAutList,
          MtVp, MtLp, zLin, phiIn, phiPrime, lIn, lPrime, xAbarVec, kk, rr, termX,
          QpcN_bar;

    p := Q.p; j := Q.j; u := Q.u;
    dimM := k - m;
    s := dimM - Length(Ubasis);

    Ugens := List(Ubasis, vv -> PcElementByExponents(pcStar,
        Concatenation(List([1..m], x->0), List(vv, IntFFE))));
    Usub := Subgroup(Nstar, Ugens);
    nat := NaturalHomomorphismByNormalSubgroup(Nstar, Usub);
    NU := Image(nat);
    pcN_NU := Pcgs(NU);
    Mgens := List([m+1..k], i -> Image(nat, pcStar[i]));
    Lbasis := Pcgs(Subgroup(NU, Mgens));
    gensNU_d := List([1..d], i -> Image(nat, pcStar[i]));
    QpcN_bar := List(Q.pcN, x -> Image(isoToBar, x));

    LiftElemToNU := function(elBar)
        return Image(nat, PcElementByExponents(pcStar,
            Concatenation(ExponentsOfPcElement(pcBar, elBar), List([m+1..k], x->0))));
    end;

    LiftAutBarToNU := function(autBar)
        local imgsNU;
        imgsNU := List([1..d], i -> LiftElemToNU(Image(autBar, pcBar[i])));
        return GroupHomomorphismByImagesNC(NU, NU, gensNU_d, imgsNU);
    end;

    sigmaBar := GroupHomomorphismByImagesNC(Nbar, Nbar, pcBar,
        List(pcBar, x -> Image(isoToBar, PreImagesRepresentative(isoToBar, x)^Q.s)));
    thetaBar := GroupHomomorphismByImagesNC(Nbar, Nbar, pcBar,
        List(pcBar, x -> Image(isoToBar, PreImagesRepresentative(isoToBar, x)^Q.t)));

    sigmaU := LiftAutBarToNU(sigmaBar);
    sigmaT := sigmaU^(p + 1);
    thetaU := LiftAutBarToNU(thetaBar);
    theta0 := AdjustAutForSigma(NU, sigmaT, u, thetaU, p);

    w0Bar := Image(isoToBar, Q.t^(2^j));
    w0Lift := LiftElemToNU(w0Bar);
    w0Star := LiftCentralUnderSigma(NU, sigmaT, w0Lift, p);

    dV := d;
    MsV := List([1..dV], i -> ExponentsOfPcElement(pcBar, Image(sigmaBar, pcBar[i])){[1..dV]} * Z(2));
    MtV := List([1..dV], i -> ExponentsOfPcElement(pcBar, Image(thetaBar, pcBar[i])){[1..dV]} * Z(2));
    MtVinv := MtV^-1;
    MsL := List([1..s], i -> ExponentsOfPcElement(Lbasis, Image(sigmaT, Lbasis[i])) * Z(2));
    MtL := List([1..s], i -> ExponentsOfPcElement(Lbasis, Image(theta0, Lbasis[i])) * Z(2));

    eqs := [];
    for i in [1..dV] do
        for r in [1..s] do
            vec := List([1..dV*s], x -> 0 * Z(2));
            for c in [1..dV] do if MsV[i][c] <> 0*Z(2) then vec[(c-1)*s + r] := vec[(c-1)*s + r] + MsV[i][c]; fi; od;
            for c in [1..s] do if MsL[c][r] <> 0*Z(2) then vec[(i-1)*s + c] := vec[(i-1)*s + c] + MsL[c][r]; fi; od;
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
        local imgs, ii, lEl;
        imgs := [];
        for ii in [1..dV] do
            lEl := PcElementByExponents(Lbasis, List(MtV[ii] * phiMat, IntFFE));
            Add(imgs, Image(baseTh, gensNU_d[ii]) * lEl);
        od;
        return GroupHomomorphismByImagesNC(NU, NU, gensNU_d, imgs);
    end;

    ApplyDeltaTau := function(tauMat)
        local imgs, ii, lEl;
        imgs := [];
        for ii in [1..dV] do
            lEl := PcElementByExponents(Lbasis, List(tauMat[ii], IntFFE));
            Add(imgs, gensNU_d[ii] * lEl);
        od;
        return GroupHomomorphismByImagesNC(NU, NU, gensNU_d, imgs);
    end;

    MtVp := [IdentityMat(dV, GF(2))];
    MtLp := [IdentityMat(s, GF(2))];
    tmp := [IdentityMat(s, GF(2))]; # MtL^{-r}
    for r in [1..2^j - 1] do
        Add(MtVp, MtVp[r] * MtV);
        Add(MtLp, MtLp[r] * MtL);
        Add(tmp, tmp[r] * (MtL^-1));
    od;
    w0Bar := ExponentsOfPcElement(pcBar, w0Bar){[1..dV]} * Z(2);

    matEq := [];
    for i in [1..dHom] do
        phiMat := VecToPhi(IdentityMat(dHom, GF(2))[i]);
        Mtemp := NullMat(dV, s, GF(2));
        for r in [1..2^j] do Mtemp := Mtemp + MtVp[r] * phiMat * tmp[r]; od;
        Add(matEq, Concatenation(Concatenation(Mtemp), w0Bar * phiMat));
    od;
    for i in [1..dFixL] do
        v := FixLBasis[i];
        Add(matEq, Concatenation(List([1..dV*s], x -> 0*Z(2)), v * (MtL + IdentityMat(s, GF(2)))));
    od;

    thP := theta0^(2^j);
    vec1 := [];
    for i in [1..dV] do
        diffEl := Image(thP, gensNU_d[i])^-1 * (gensNU_d[i]^w0Star);
        Append(vec1, ExponentsOfPcElement(Lbasis, diffEl) * Z(2));
    od;
    diffEl := w0Star^-1 * Image(theta0, w0Star);
    vec2 := ExponentsOfPcElement(Lbasis, diffEl) * Z(2);
    rhsEq := Concatenation(vec1, vec2);

    if dHom + dFixL = 0 then
        if rhsEq <> Zero(rhsEq) then return rec(count := 0, groups := []); fi;
        solBase := [];
    else
        solBase := SolutionMat(matEq, rhsEq);
        if solBase = fail then return rec(count := 0, groups := []); fi;
    fi;

    if dHom > 0 then thetaBase := BuildThetaFromPhi(theta0, VecToPhi(solBase{[1..dHom]}));
    else thetaBase := theta0; fi;
    if dFixL > 0 then w0Base := w0Star * PcElementByExponents(Lbasis, List(solBase{[dHom+1..dHom+dFixL]} * FixLBasis, IntFFE));
    else w0Base := w0Star; fi;

    if dHom + dFixL = 0 then Zbasis := []; else Zbasis := NullspaceMat(matEq); fi;
    dZ := Length(Zbasis);

    Brows := [];
    for i in [1..dHom] do
        phiMat := VecToPhi(IdentityMat(dHom, GF(2))[i]);
        Mtemp := phiMat + MtVinv * phiMat * MtL;
        vec1 := SolutionMat(HomBasis, Concatenation(Mtemp));
        v := w0Bar * phiMat;
        if dFixL > 0 then vec2 := SolutionMat(FixLBasis, v); else vec2 := []; fi;
        Add(Brows, Concatenation(vec1, vec2));
    od;
    for i in [1..dFixL] do
        v := FixLBasis[i];
        vec2 := 0 * v;
        for r in [1..2^j] do vec2 := vec2 + v * MtLp[r]; od;
        vec2 := SolutionMat(FixLBasis, vec2);
        Add(Brows, Concatenation(List([1..dHom], x -> 0*Z(2)), vec2));
    od;
    if Length(Brows) = 0 then Bbasis := []; else Bbasis := BaseMat(Brows); fi;
    dB := Length(Bbasis);
    dH := dZ - dB;

    if dH = 0 and not needChildAut and not buildGroup then
        return rec(count := 1, groups := []);
    fi;

    # Berechne (autT, xANU, img0_Z, linFn) für aRec in stabRecs:
    # NUR EIN Gruppen-Pushforward (bei z=0) + exakte GF(2)-Matrixformel für den linearen Anteil!
    PrepareAutPush := function(aRec)
        local autBar, autU, autT, xAbar, xANU,
              thOut0, prodP, curX, rr, w0Out0, diffMat, ii, dEl, phiOut0, v1, v2, z0,
              MaV, MaVinv, MaL, xAbarV, linApply;
        autBar := GroupHomomorphismByImagesNC(Nbar, Nbar, QpcN_bar,
            List(aRec.imgsN, y -> Image(isoToBar, y)));
        autU := LiftAutBarToNU(autBar);
        autT := AdjustAutForSigma(NU, sigmaT, aRec.aPow, autU, p);
        xAbar := Image(isoToBar, aRec.xAlpha);
        xANU := LiftCentralUnderSigma(NU, sigmaT, LiftElemToNU(xAbar), p);

        # 1) Einziger Gruppen-Pushforward für (thetaBase, w0Base) -> z0 in Z_U:
        thOut0 := autT^-1 * thetaBase * autT * InnerAutomorphism(NU, xANU^-1);
        prodP := xANU; curX := xANU;
        for rr in [1..2^j - 1] do curX := Image(thOut0, curX); prodP := curX * prodP; od;
        w0Out0 := Image(autT, w0Base) * prodP^-1;
        diffMat := [];
        for ii in [1..dV] do
            dEl := Image(thetaBase, gensNU_d[ii])^-1 * Image(thOut0, gensNU_d[ii]);
            Add(diffMat, ExponentsOfPcElement(Lbasis, dEl) * Z(2));
        od;
        phiOut0 := MtVinv * diffMat;
        if dHom > 0 then v1 := SolutionMat(HomBasis, Concatenation(phiOut0)); else v1 := []; fi;
        dEl := w0Base^-1 * w0Out0;
        if dFixL > 0 then v2 := SolutionMat(FixLBasis, ExponentsOfPcElement(Lbasis, dEl) * Z(2)); else v2 := []; fi;
        z0 := Concatenation(v1, v2);

        # 2) Matrizen MaV (dV x dV) und MaL (s x s) für exakten linearen Anteil:
        MaV := List([1..dV], ii -> ExponentsOfPcElement(pcBar, Image(autBar, pcBar[ii])){[1..dV]} * Z(2));
        MaVinv := MaV^-1;
        MaL := List([1..s], ii -> ExponentsOfPcElement(Lbasis, Image(autT, Lbasis[ii])) * Z(2));
        xAbarV := ExponentsOfPcElement(pcBar, xAbar){[1..dV]} * Z(2);

        # Linearer Anteil von EvalPushforward(zVec) - EvalPushforward(0):
        #   phi' = MaV^-1 * phi * MaL
        #   l'   = l * MaL + sum_{r=1}^{2^j - 1} sum_{k=1}^{r} (xAbarV * MtV^k) * phi' * MtL^{r-k}
        linApply := function(zVec)
            local pIn, pPr, lInV, lPrV, r2, k2, vv1, vv2;
            if dHom > 0 then
                pIn := VecToPhi(zVec{[1..dHom]});
                pPr := MaVinv * pIn * MaL;
                vv1 := SolutionMat(HomBasis, Concatenation(pPr));
            else
                pPr := NullMat(dV, s, GF(2));
                vv1 := [];
            fi;
            if dFixL > 0 then
                lInV := zVec{[dHom+1..dHom+dFixL]} * FixLBasis;
                lPrV := lInV * MaL;
                if dHom > 0 then
                    for r2 in [1..2^j - 1] do
                        for k2 in [1..r2] do
                            lPrV := lPrV + (xAbarV * MtVp[k2 + 1]) * pPr * MtLp[r2 - k2 + 1];
                        od;
                    od;
                fi;
                vv2 := SolutionMat(FixLBasis, lPrV);
            else
                vv2 := [];
            fi;
            return Concatenation(vv1, vv2);
        end;

        return rec(aRec := aRec, autT := autT, xAbar := xAbar, xANU := xANU,
                   z0 := z0, linApply := linApply);
    end;

    BuildChildFromRep := function(repZ, stabPushList)
        local th, w0, built, Grec, rawAuts, pd, zOut, diffZ, solB, tauM, zEl,
              liftedN, xBarV, xNew, kz, tauK, zK, autK, imgsNG, xG;
        if dHom > 0 then th := BuildThetaFromPhi(thetaBase, VecToPhi(repZ{[1..dHom]}));
        else th := thetaBase; fi;
        if dFixL > 0 then w0 := w0Base * PcElementByExponents(Lbasis, List(repZ{[dHom+1..dHom+dFixL]} * FixLBasis, IntFFE));
        else w0 := w0Base; fi;
        built := BuildDescendantGroup(NU, pcN_NU, sigmaT, p, j, u, th, w0);
        Grec := rec(G := built.G, N := built.N, pcN := built.pcN, s := built.s, t := built.t,
                    p := p, j := j, u := u, autGens := fail);
        if needChildAut then
            rawAuts := [];
            for pd in stabPushList do
                zOut := pd.z0 + pd.linApply(repZ);
                diffZ := zOut + repZ;
                if dHom + dFixL = 0 then solB := [];
                else
                    solB := SolutionMat(Brows, diffZ);
                    if solB = fail then Error("Stabilisator-Pushforward nicht in B_U!"); fi;
                fi;
                if dHom > 0 then
                    tauM := VecToPhi(solB{[1..dHom]});
                    liftedN := pd.autT * ApplyDeltaTau(tauM);
                    xBarV := ExponentsOfPcElement(pcBar, pd.xAbar){[1..dV]} * Z(2);
                    xNew := pd.xANU * PcElementByExponents(Lbasis, List(xBarV * tauM, IntFFE));
                else
                    liftedN := pd.autT; xNew := pd.xANU;
                fi;
                if dFixL > 0 then
                    zEl := PcElementByExponents(Lbasis, List(solB{[dHom+1..dHom+dFixL]} * FixLBasis, IntFFE));
                    xNew := xNew * zEl;
                fi;
                imgsNG := List(pcN_NU, el -> TransportNUtoG(pcN_NU, Grec.pcN, Image(liftedN, el)));
                xG := TransportNUtoG(pcN_NU, Grec.pcN, xNew);
                Add(rawAuts, rec(imgsN := imgsNG, aPow := pd.aRec.aPow, xAlpha := xG));
            od;
            if dHom + dFixL > 0 then
                kerB := NullspaceMat(Brows);
                for kz in kerB do
                    if dHom > 0 then
                        tauK := VecToPhi(kz{[1..dHom]});
                        autK := ApplyDeltaTau(tauK);
                        imgsNG := List(pcN_NU, el -> TransportNUtoG(pcN_NU, Grec.pcN, Image(autK, el)));
                    else imgsNG := ShallowCopy(Grec.pcN); fi;
                    if dFixL > 0 then
                        zK := PcElementByExponents(Lbasis, List(kz{[dHom+1..dHom+dFixL]} * FixLBasis, IntFFE));
                        xG := TransportNUtoG(pcN_NU, Grec.pcN, zK);
                    else xG := One(Grec.N); fi;
                    Add(rawAuts, rec(imgsN := imgsNG, aPow := 1, xAlpha := xG));
                od;
            fi;
            Grec.autGens := CompactAutGens(Grec, rawAuts);
        fi;
        return Grec;
    end;

    if dH = 0 then
        if needChildAut then
            stabRecs := getStabAutRecs();
            affData := List(stabRecs, PrepareAutPush);
        else affData := []; fi;
        return rec(count := 1, groups := [BuildChildFromRep(List([1..dHom+dFixL], x -> 0*Z(2)), affData)]);
    fi;

    stabRecs := getStabAutRecs();
    Hlift := [];
    tmp := ShallowCopy(Bbasis);
    for v in Zbasis do
        if Length(tmp) = 0 or SolutionMat(tmp, v) = fail then Add(Hlift, v); Add(tmp, v); fi;
    od;
    fullBH := Concatenation(Bbasis, Hlift);
    Hproj := function(zVec) return SolutionMat(fullBH, zVec){[dB + 1 .. dZ]}; end;

    affData := [];
    affGens := [];
    for aRec in stabRecs do
        tmp := PrepareAutPush(aRec);
        Add(affData, tmp);
        img0 := Hproj(tmp.z0);
        linMat := List(Hlift, vv -> Hproj(tmp.linApply(vv)));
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

    if not needChildAut and not buildGroup then
        return rec(count := Length(orbs), groups := []);
    fi;

    res := [];
    for orb in orbs do
        vRep := orb[1];
        repVec := vRep{[1..dH]};
        repZ := repVec * Hlift;
        if not needChildAut then
            Add(res, BuildChildFromRep(repZ, []));
        else
            if Length(orb) = 1 then
                schAutList := affData;
            else
                prQ := BuildPermRepOfAutNorm(Q);
                permListStab := List(stabRecs, prQ.autRecToPerm);
                visitedV := NewDictionary(false, true);
                AddDictionary(visitedV, vRep, ());
                bfsQ := [vRep];
                schPerm := [];
                i := 1;
                while i <= Length(bfsQ) do
                    curV := bfsQ[i];
                    curPerm := LookupDictionary(visitedV, curV);
                    for gIdx in [1..Length(affGens)] do
                        nxtV := curV * affGens[gIdx];
                        nxtPerm := LookupDictionary(visitedV, nxtV);
                        if nxtPerm = fail then
                            AddDictionary(visitedV, nxtV, curPerm * permListStab[gIdx]);
                            Add(bfsQ, nxtV);
                        else
                            Add(schPerm, curPerm * permListStab[gIdx] * nxtPerm^-1);
                        fi;
                    od;
                    i := i + 1;
                od;
                if Length(schPerm) = 0 then schAutList := [];
                else
                    Psch := Group(schPerm);
                    if Size(Psch) = 1 then schAutList := [];
                    else schAutList := List(SmallGeneratingSet(Psch), pm -> PrepareAutPush(prQ.permToAutRec(pm))); fi;
                fi;
            fi;
            Add(res, BuildChildFromRep(repZ, schAutList));
        fi;
    od;
    return rec(count := Length(orbs), groups := res);
end;

# ---------------------------------------------------------------------------
# Unmittelbare Nachfolger eines Elters Q (v3: Dualvektor-Schnellpfad + FastStabOnOrbit
# + CanonicalCodim2OrbitsTrivial + BurnsideCountJ0)
# ---------------------------------------------------------------------------
# Optional: falls SKIP_BURNSIDE_FINAL = true, wird bei j=0, cod=rem kein Burnside gerechnet
# (nützlich wenn Klasse 2 bereits über large_c1.g berechnet wurde!).
SKIP_BURNSIDE_FINAL := false;

ImmediateDescendantsV3 := function(Q, mMax, buildFinal)
    local p, j, u, c, m, rem, isoN, pq, epiQ, Nbar, isoToBar, Nstar,
          pcBar, pcStar, k, dimM, d, M0, basisM0, LiftToStar,
          sigmaBar, thetaBar, MsM, MtM, QpcN_bar,
          BfixChk, BnonChk, dFixChk, dNonChk, fullSplitChk, B0fixChk,
          useBurnsideFinal, useCanonCod2, maxEnumStep, subsByCodim,
          matsAut, matsDual, aRec, autBar, matGrp, matGrpDual,
          prQ, prBuilt, getStabRecs, getStabDual,
          cod, pair, fLayer, subs, orbs, orb, Ubasis, newProf, newFix,
          Ugens, Usub, nat, NU, pcN_NU, gensNU_d, sigmaU, sigmaT,
          built, Grec, stabRecs, rawAuts, autU, autT, Lbasis, Mgens,
          HomB, hVec, imgsTau, autK, imgsNG,
          cycRes, cycG, descGroups, countsList, addCount, burnRes, bPair,
          ii, v, lEl, needChildAut, buildGroup,
          dualHyps, dOrbs, dOrb, dRep,
          # Für CanonicalCodim2:
          MtFixChk, canonReps, matsFix, dualFixGens, cRep, fullU,
          stabPerms, homPtoMat, stabMat, stabP, ProcessOrbitRep,
          B0nonChk, MsNonC, MtNonC, matsNonC, modNon, maxL, sub, subsN2, orbsN2;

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

    # =======================================================================
    # ULTRA-SCHNELLPFAD FÜR rem = 1 (90% ALLER ELTERN BEI n = 9, 10!):
    # Nur Dualvektoren von Hyperebenen (U = ker(v^T)), OnRight-Aktion!
    # =======================================================================
    if rem = 1 then
        # Zuerst Dimension des zulässigen Dualraums prüfen (ohne 2^dDual aufzuzählen!)
        if j >= 1 then
            BfixChk := NullspaceMat(TransposedMat(Concatenation(
                MsM + IdentityMat(dimM, GF(2)),
                MtM + IdentityMat(dimM, GF(2)))));
        else
            BfixChk := NullspaceMat(TransposedMat(MsM + IdentityMat(dimM, GF(2))));
        fi;
        dFixChk := Length(BfixChk);
        if dFixChk = 0 or BfixChk * TransposedMat(basisM0) = NullMat(dFixChk, Length(basisM0), GF(2)) then
            return rec(groups := [], counts := []);
        fi;

        QpcN_bar := List(Q.pcN, x -> Image(isoToBar, x));
        matsAut := [];
        for aRec in Q.autGens do
            autBar := GroupHomomorphismByImagesNC(Nbar, Nbar, QpcN_bar,
                List(aRec.imgsN, y -> Image(isoToBar, y)));
            Add(matsAut, LiftToStar(autBar).mat);
        od;

        # Bei j = 0 und großem Dualraum (>12 -> >4095 Vektoren): sofort BurnsideCountJ0!
        if j = 0 and not buildFinal and dFixChk > 12 then
            if Length(matsAut) = 0 then matGrp := Group(IdentityMat(dimM, GF(2)));
            else matGrp := Group(matsAut); fi;
            newProf := Concatenation(Q.profile, [1]);
            burnRes := BurnsideCountJ0(matGrp, MsM, dimM, basisM0, 1);
            for bPair in burnRes do
                addCount(newProf, Concatenation(Q.fix, [bPair[1]]), bPair[2]);
            od;
            return rec(groups := [], counts := countsList);
        fi;

        dualHyps := AllowableDualHyperplanes(MsM, MtM, j, dimM, basisM0);
        if IsEmpty(dualHyps) then return rec(groups := [], counts := []); fi;

        matsDual := List(matsAut, A -> TransposedMat(A^-1));
        if Length(matsDual) = 0 then matGrpDual := Group(IdentityMat(dimM, GF(2)));
        else matGrpDual := Group(matsDual); fi;

        if Length(dualHyps) = 1 then dOrbs := [[dualHyps[1]]];
        else dOrbs := OrbitsDomain(matGrpDual, dualHyps, OnRight); fi;

        newProf := Concatenation(Q.profile, [1]);
        newFix := Concatenation(Q.fix, [1]); # rem=1 => L_U hat Dim 1, also C_p-trivial (fLayer = 1)!

        if j = 0 and not buildFinal then
            addCount(newProf, newFix, Length(dOrbs));
            return rec(groups := [], counts := countsList);
        fi;

        prBuilt := false;
        for dOrb in dOrbs do
            dRep := dOrb[1];
            Ubasis := DualVecToHyperplane(dRep);
            if j = 0 then
                addCount(newProf, newFix, 1);
                if buildFinal then
                    Ugens := List(Ubasis, v -> PcElementByExponents(pcStar,
                        Concatenation(List([1..m], x->0), List(v, IntFFE))));
                    nat := NaturalHomomorphismByNormalSubgroup(Nstar, Subgroup(Nstar, Ugens));
                    NU := Image(nat); pcN_NU := Pcgs(NU);
                    gensNU_d := List([1..d], ii -> Image(nat, pcStar[ii]));
                    sigmaU := GroupHomomorphismByImagesNC(NU, NU, gensNU_d,
                        List([1..d], ii -> Image(nat, PcElementByExponents(pcStar,
                            Concatenation(ExponentsOfPcElement(pcBar, Image(sigmaBar, pcBar[ii])), List([m+1..k], x->0))))));
                    built := BuildDescendantGroup(NU, pcN_NU, sigmaU^(p+1), p, 0, 1, fail, fail);
                    Add(descGroups, rec(G:=built.G, N:=built.N, pcN:=built.pcN, s:=built.s, t:=fail,
                                        p:=p, j:=0, u:=1, profile:=newProf, fix:=newFix, autGens:=fail));
                fi;
            else
                getStabDual := function()
                    local sp, stabMat, stabP;
                    if Length(Q.autGens) = 0 then return []; fi;
                    if Length(dOrb) = 1 then return Q.autGens; fi;
                    if not prBuilt then
                        prBuilt := true;
                        prQ := BuildPermRepOfAutNorm(Q);
                    fi;
                    if Length(dOrb) <= 300 then
                        sp := FastStabOnOrbit(prQ, matsDual, dOrb, OnRight, false);
                        return List(sp, prQ.permToAutRec);
                    fi;
                    homPtoMat := GroupHomomorphismByImagesNC(prQ.P, matGrpDual, prQ.perms, matsDual);
                    stabMat := Stabilizer(matGrpDual, dRep, OnRight);
                    stabP := PreImage(homPtoMat, stabMat);
                    if Size(stabP) = 1 then return []; fi;
                    return List(GeneratorsOfGroup(stabP), prQ.permToAutRec);
                end;
                cycRes := CyclicExtensionsV3(Q, Nbar, Nstar, pcBar, pcStar, m, k, d,
                    Ubasis, getStabDual, isoToBar, false, buildFinal);
                addCount(newProf, newFix, cycRes.count);
                for cycG in cycRes.groups do
                    cycG.profile := newProf; cycG.fix := newFix; Add(descGroups, cycG);
                od;
            fi;
        od;
        return rec(groups := descGroups, counts := countsList);
    fi;

    # =======================================================================
    # ALLGEMEINER PFAD FÜR rem >= 2
    # =======================================================================
    BfixChk := NullspaceMat(MsM + IdentityMat(dimM, GF(2)));
    BnonChk := BaseMat(MsM + IdentityMat(dimM, GF(2)));
    dFixChk := Length(BfixChk); dNonChk := Length(BnonChk);
    fullSplitChk := Concatenation(BfixChk, BnonChk);
    B0fixChk := [];
    for v in basisM0 do
        if dFixChk > 0 then
            ii := SolutionMat(fullSplitChk, v){[1..dFixChk]};
            if ii <> Zero(ii) then Add(B0fixChk, ii); fi;
        fi;
    od;
    if Length(B0fixChk) > 0 then B0fixChk := BaseMat(B0fixChk); fi;

    # WICHTIG: Kodimension kann niemals größer als dim(M0) = Length(basisM0) sein!
    # Verhindert sinnlose Burnside/CanonCod2-Aufrufe bei dimM0 = 1!
    useBurnsideFinal := false;
    if j = 0 and not buildFinal and rem <= Length(basisM0) and dFixChk > 0 and Length(B0fixChk) > 0 then
        # Schätze Anzahl zulässiger Unterräume der Kodim min(rem, |B0fix|):
        if rem <= Length(B0fixChk) and QBinom(Length(B0fixChk), rem, 2) * 2^(rem * (dFixChk - Length(B0fixChk))) > 2000 then
            useBurnsideFinal := true;
        fi;
    fi;
    if useBurnsideFinal or (SKIP_BURNSIDE_FINAL and c = 1 and j = 0) then
        maxEnumStep := Minimum(rem - 1, Length(basisM0));
    else
        maxEnumStep := Minimum(rem, Length(basisM0));
    fi;

    # Prüfe ob für cod = 2 auf M^{C_p} der kanonische Elternabstieg nötig ist (nur wenn |B0fix| >= 2!)
    useCanonCod2 := false;
    if maxEnumStep >= 2 and Length(B0fixChk) >= 2 and
       QBinom(Length(B0fixChk), 2, 2) * 2^(2 * (dFixChk - Length(B0fixChk))) > 3000 then
        if j = 0 then
            useCanonCod2 := true;
        else
            MtFixChk := List(BfixChk, vv -> SolutionMat(BfixChk, vv * MtM));
            if MtFixChk = IdentityMat(dFixChk, GF(2)) then
                useCanonCod2 := true;
            fi;
        fi;
    fi;

    # Berechne matGrp aus Q.autGens
    QpcN_bar := List(Q.pcN, x -> Image(isoToBar, x));
    matsAut := [];
    for aRec in Q.autGens do
        autBar := GroupHomomorphismByImagesNC(Nbar, Nbar, QpcN_bar,
            List(aRec.imgsN, y -> Image(isoToBar, y)));
        Add(matsAut, LiftToStar(autBar).mat);
    od;
    if Length(matsAut) = 0 then matGrp := Group(IdentityMat(dimM, GF(2)));
    else matGrp := Group(matsAut); fi;

    # Falls useCanonCod2 oder maxEnumStep = 1: subsByCodim nicht über AllowableSubmodulesFast!
    if maxEnumStep <= 1 or (useCanonCod2 and maxEnumStep = 2) then
        subsByCodim := [];
    else
        subsByCodim := AllowableSubmodulesFast(MsM, MtM, j, dimM, basisM0, maxEnumStep);
    fi;

    prBuilt := false;
    getStabRecs := function(Ubasis, orb, compact, dualHint)
        local sp, stabMat, stabP, dmGrp, dmGens;
        if Length(Q.autGens) = 0 then return []; fi;
        if orb <> fail and Length(orb) = 1 then return Q.autGens; fi;
        if not prBuilt then
            prBuilt := true;
            prQ := BuildPermRepOfAutNorm(Q);
        fi;
        if orb <> fail and Length(orb) <= 300 then
            sp := FastStabOnOrbit(prQ, matsAut, orb, ActSubspace, compact);
            return List(sp, prQ.permToAutRec);
        fi;
        # Falls dualHint gesetzt: stabilisiere Dualvektor (Vektor) oder 2D-Dualraum (2xdimM-Matrix) — 20-50x schneller!
        if dualHint <> fail then
            dmGens := List(matsAut, A -> TransposedMat(A^-1));
            dmGrp := Group(dmGens);
            homPtoMat := GroupHomomorphismByImagesNC(prQ.P, dmGrp, prQ.perms, dmGens);
            if IsList(dualHint[1]) then
                stabMat := Stabilizer(dmGrp, dualHint, ActSubspace);
            else
                stabMat := Stabilizer(dmGrp, dualHint, OnRight);
            fi;
        else
            homPtoMat := GroupHomomorphismByImagesNC(prQ.P, matGrp, prQ.perms, matsAut);
            stabMat := Stabilizer(matGrp, Ubasis, ActSubspace);
        fi;
        stabP := PreImage(homPtoMat, stabMat);
        if Size(stabP) = 1 then return []; fi;
        if compact then return List(SmallGeneratingSet(stabP), prQ.permToAutRec); fi;
        return List(GeneratorsOfGroup(stabP), prQ.permToAutRec);
    end;

    # Hilfsfunktion: verarbeite einen Bahnvertreter Ubasis (bei cod, fLayer)
    ProcessOrbitRep := function(cod, fLayer, Ubasis, orb, dualHint)
        local newProf, newFix, needChildAut, buildGroup,
              Ugens, nat, NU, pcN_NU, gensNU_d, sigmaU, sigmaT, built, Grec,
              stabRecs, rawAuts, aRec, autBar, autU, autT, imgsNG,
              Mgens, Lbasis, HomB, hVec, imgsTau, ii, lEl, autK, cycRes, cycG;
        newProf := Concatenation(Q.profile, [cod]);
        newFix := Concatenation(Q.fix, [fLayer]);
        needChildAut := (cod < rem);
        buildGroup := (cod < rem) or buildFinal;
        if j = 0 then
            addCount(newProf, newFix, 1);
            if buildGroup then
                Ugens := List(Ubasis, vv -> PcElementByExponents(pcStar,
                    Concatenation(List([1..m], x->0), List(vv, IntFFE))));
                nat := NaturalHomomorphismByNormalSubgroup(Nstar, Subgroup(Nstar, Ugens));
                NU := Image(nat); pcN_NU := Pcgs(NU);
                gensNU_d := List([1..d], ii -> Image(nat, pcStar[ii]));
                sigmaU := GroupHomomorphismByImagesNC(NU, NU, gensNU_d,
                    List([1..d], ii -> Image(nat, PcElementByExponents(pcStar,
                        Concatenation(ExponentsOfPcElement(pcBar, Image(sigmaBar, pcBar[ii])), List([m+1..k], x->0))))));
                sigmaT := sigmaU^(p + 1);
                built := BuildDescendantGroup(NU, pcN_NU, sigmaT, p, 0, 1, fail, fail);
                Grec := rec(G := built.G, N := built.N, pcN := built.pcN, s := built.s, t := fail,
                            p := p, j := 0, u := 1, profile := newProf, fix := newFix, autGens := fail);
                if needChildAut then
                    stabRecs := getStabRecs(Ubasis, orb, true, dualHint);
                    rawAuts := [];
                    for aRec in stabRecs do
                        autBar := GroupHomomorphismByImagesNC(Nbar, Nbar, QpcN_bar,
                            List(aRec.imgsN, y -> Image(isoToBar, y)));
                        autU := GroupHomomorphismByImagesNC(NU, NU, gensNU_d,
                            List([1..d], ii -> Image(nat, PcElementByExponents(pcStar,
                                Concatenation(ExponentsOfPcElement(pcBar, Image(autBar, pcBar[ii])), List([m+1..k], x->0))))));
                        autT := AdjustAutForSigma(NU, sigmaT, aRec.aPow, autU, p);
                        imgsNG := List(pcN_NU, el -> TransportNUtoG(pcN_NU, Grec.pcN, Image(autT, el)));
                        Add(rawAuts, rec(imgsN := imgsNG, aPow := aRec.aPow, xAlpha := fail));
                    od;
                    Mgens := List([m+1..k], ii -> Image(nat, pcStar[ii]));
                    Lbasis := Pcgs(Subgroup(NU, Mgens));
                    HomB := HomVtoLCpBasis(Nbar, pcBar, d, sigmaBar, NU, Lbasis, sigmaT);
                    for hVec in HomB do
                        imgsTau := [];
                        for ii in [1..d] do
                            lEl := PcElementByExponents(Lbasis, List(hVec{[(ii-1)*cod + 1 .. ii*cod]}, IntFFE));
                            Add(imgsTau, gensNU_d[ii] * lEl);
                        od;
                        autK := GroupHomomorphismByImagesNC(NU, NU, gensNU_d, imgsTau);
                        imgsNG := List(pcN_NU, el -> TransportNUtoG(pcN_NU, Grec.pcN, Image(autK, el)));
                        Add(rawAuts, rec(imgsN := imgsNG, aPow := 1, xAlpha := fail));
                    od;
                    Grec.autGens := CompactAutGens(Grec, rawAuts);
                fi;
                Add(descGroups, Grec);
            fi;
        else
            cycRes := CyclicExtensionsV3(Q, Nbar, Nstar, pcBar, pcStar, m, k, d,
                Ubasis, function() return getStabRecs(Ubasis, orb, needChildAut, dualHint); end,
                isoToBar, needChildAut, buildGroup);
            addCount(newProf, newFix, cycRes.count);
            for cycG in cycRes.groups do
                cycG.profile := newProf; cycG.fix := newFix; Add(descGroups, cycG);
            od;
        fi;
    end;

    # Falls maxEnumStep = 1: nutze Dualvektoren (vermeidet 65535 15x16-Matrizen bei d=7, f0=5!)
    if maxEnumStep = 1 then
        dualHyps := AllowableDualHyperplanes(MsM, MtM, j, dimM, basisM0);
        if not IsEmpty(dualHyps) then
            matsDual := List(matsAut, A -> TransposedMat(A^-1));
            if Length(matsDual) = 0 then matGrpDual := Group(IdentityMat(dimM, GF(2)));
            else matGrpDual := Group(matsDual); fi;
            if Length(dualHyps) = 1 then dOrbs := [[dualHyps[1]]];
            else dOrbs := OrbitsDomain(matGrpDual, dualHyps, OnRight); fi;
            for dOrb in dOrbs do
                ProcessOrbitRep(1, 1, DualVecToHyperplane(dOrb[1]), fail, dOrb[1]);
            od;
        fi;
    elif useCanonCod2 and maxEnumStep = 2 then
        # cod = 1 via Dualvektoren!
        dualHyps := AllowableDualHyperplanes(MsM, MtM, j, dimM, basisM0);
        if not IsEmpty(dualHyps) then
            matsDual := List(matsAut, A -> TransposedMat(A^-1));
            if Length(matsDual) = 0 then matGrpDual := Group(IdentityMat(dimM, GF(2)));
            else matGrpDual := Group(matsDual); fi;
            if Length(dualHyps) = 1 then dOrbs := [[dualHyps[1]]];
            else dOrbs := OrbitsDomain(matGrpDual, dualHyps, OnRight); fi;
            for dOrb in dOrbs do
                ProcessOrbitRep(1, 1, DualVecToHyperplane(dOrb[1]), fail, dOrb[1]);
            od;
        fi;
        # cod = 2, sFix = 2 via CanonicalCodim2OrbitsTrivial!
        fullSplitChk := Concatenation(BfixChk, BnonChk);
        B0fixChk := [];
        for v in basisM0 do
            ii := SolutionMat(fullSplitChk, v){[1..dFixChk]};
            if ii <> Zero(ii) then Add(B0fixChk, ii); fi;
        od;
        if Length(B0fixChk) > 0 then B0fixChk := BaseMat(B0fixChk); fi;
        matsFix := List(matsAut, A -> List(BfixChk, vv -> SolutionMat(BfixChk, vv * A)));
        dualFixGens := List(matsFix, A -> TransposedMat(A^-1));
        canonReps := CanonicalCodim2OrbitsTrivial(dFixChk, B0fixChk, Group(matsFix), dualFixGens);
        for cRep in canonReps do
            if dNonChk = 0 then fullU := TriangulizedMat(cRep[1] * BfixChk);
            elif Length(cRep[1]) = 0 then fullU := TriangulizedMat(BnonChk);
            else fullU := TriangulizedMat(Concatenation(cRep[1] * BfixChk, BnonChk)); fi;
            # Dualbasis W2 im Gesamtraum M^*: NullspaceMat(TransposedMat(fullU)) (2 x dimM Matrix!)
            ProcessOrbitRep(2, 2, fullU, fail, TriangulizedMat(NullspaceMat(TransposedMat(fullU))));
        od;
        # cod = 2, sFix = 0, sNon = 2 (nur auf BnonChk!)
        if dNonChk >= 2 then
            B0nonChk := [];
            for v in basisM0 do
                ii := SolutionMat(fullSplitChk, v){[dFixChk+1..dimM]};
                if ii <> Zero(ii) then Add(B0nonChk, ii); fi;
            od;
            if Length(B0nonChk) > 0 then
                B0nonChk := BaseMat(B0nonChk);
                MsNonC := List(BnonChk, vv -> SolutionMat(BnonChk, vv * MsM));
                if j >= 1 then
                    MtNonC := List(BnonChk, vv -> SolutionMat(BnonChk, vv * MtM));
                    matsNonC := [MsNonC, MtNonC];
                else matsNonC := [MsNonC]; fi;
                modNon := GModuleByMats(matsNonC, GF(2));
                maxL := MTX.BasesMaximalSubmodules(modNon);
                subsN2 := [];
                for sub in maxL do
                    if dNonChk - Length(sub) = 2 and RankMat(Concatenation(sub, B0nonChk)) = dNonChk then
                        if Length(sub) = 0 then Add(subsN2, TriangulizedMat(BfixChk));
                        else Add(subsN2, TriangulizedMat(Concatenation(BfixChk, sub * BnonChk))); fi;
                    fi;
                od;
                if not IsEmpty(subsN2) then
                    orbsN2 := OrbitsDomain(matGrp, subsN2, ActSubspace);
                    for orb in orbsN2 do ProcessOrbitRep(2, 0, orb[1], orb, fail); od;
                fi;
            fi;
        fi;
    else
        for cod in [1..maxEnumStep] do
            if IsEmpty(subsByCodim[cod]) then continue; fi;
            for pair in subsByCodim[cod] do
                if Length(pair[2]) = 1 then orbs := [[pair[2][1]]];
                else orbs := OrbitsDomain(matGrp, pair[2], ActSubspace); fi;
                for orb in orbs do ProcessOrbitRep(cod, pair[1], orb[1], orb, fail); od;
            od;
        od;
    fi;

    if useBurnsideFinal and not (SKIP_BURNSIDE_FINAL and c = 1 and j = 0) then
        newProf := Concatenation(Q.profile, [rem]);
        burnRes := BurnsideCountJ0(matGrp, MsM, dimM, basisM0, rem);
        for bPair in burnRes do
            addCount(newProf, Concatenation(Q.fix, [bPair[1]]), bPair[2]);
        od;
    fi;

    return rec(groups := descGroups, counts := countsList);
end;

# Zähle einen einzelnen Teilbaum ab einer Startliste von Eltern Qlist bis mMax
EnumerateFromListV3 := function(Qlist, mMax)
    local queue, nextQueue, Q, res, countsAll, addAll, entry;
    countsAll := [];
    addAll := function(prof, fix, cnt)
        local e;
        if Sum(prof) <> mMax or cnt = 0 then return; fi;
        for e in countsAll do
            if e[1] = prof and e[2] = fix then e[3] := e[3] + cnt; return; fi;
        od;
        Add(countsAll, [prof, fix, cnt]);
    end;
    queue := ShallowCopy(Qlist);
    while not IsEmpty(queue) do
        nextQueue := [];
        for Q in queue do
            if Sum(Q.profile) = mMax then
                addAll(Q.profile, Q.fix, 1);
            else
                res := ImmediateDescendantsV3(Q, mMax, false);
                for entry in res.counts do addAll(entry[1], entry[2], entry[3]); od;
                Append(nextQueue, res.groups);
            fi;
        od;
        queue := nextQueue;
    od;
    Sort(countsAll);
    return countsAll;
end;

EnumerateHjV3 := function(p, j, n)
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
        base := BaseLayerGroups(p, j, d, d < mMax);
        if d = mMax then
            for Q in base do addAll(Q.profile, Q.fix, 1); od;
        else Append(queue, base); fi;
    od;
    while not IsEmpty(queue) do
        nextQueue := [];
        for Q in queue do
            res := ImmediateDescendantsV3(Q, mMax, false);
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

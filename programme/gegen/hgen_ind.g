# hgen_ind.g — Schicht-für-Schicht-Konstruktion mit INDUKTIVER Aut_norm(Q)-Weitergabe
# und exakter Burnside-Zählung für große Endschichten.
# Autor: Agent „gegen“ (Auftrag H2). Allgemein für jedes ungerade p, 0 <= j <= v_2(p-1), n.
#
# Invariante für jeden Knoten Q:
#   Q.autGens: Liste von normalisierten Automorphismen aut in Aut_norm(Q) =
#     { alpha in Aut(Q) : alpha(<s>) = <s>, und für j>=1: t^-1 * alpha(t) in C_N(s) },
#     die Aut_norm(Q) (und damit Aut(Q)/Inn(Q)) erzeugen.
#   Jedes Element von Q.autGens ist ein Record:
#     rec(imgsN := [pcN[1]^a, ..., pcN[m]^a], aPow := a in 1..p-1, xAlpha := t^-1 * t^a in C_N(s) [oder fail für j=0])
#   Für c = 1 (Basisschicht) wird Q.autGens einmalig aus AutomorphismGroup(Q.G) normalisiert.
#   Für alle c >= 2 wird Q.autGens REIN INDUKTIV ohne jeden Aufruf von AutomorphismGroup(G) berechnet!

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

# Normalisiere einen GAP-Automorphismus von Q.G zu einem Aut_norm(Q)-Record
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

# Basis-Schicht c = 1 (mit einmaligem AutomorphismGroup für die ~10 kleinen Basisgruppen)
BaseLayerGroups := function(p, j, d, needAut)
    local info, D, t, u, results, kMax, k, f0, comps, autG, orbitsV1, orb, multV1,
          partsV0, multV0, blocksS, blocksT, socIdx, r, a, off, mIdx, S,
          Ms, Mt, extList, w0Vec, F, gens, relOrds, col, i, ii, pow, MtPow,
          row, w, G, pcG, N, pcN, sElem, tElem, Qrec, AutQ, autGens;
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

# ---------------------------------------------------------------------------
# Treue Permutationsdarstellung von Aut_norm(Q) auf N (j=0) bzw. N u t*N (j>=1)
# Indexierung via Binärzahl der Pcgs-Exponenten in [1..2^m]!
# ---------------------------------------------------------------------------
BuildPermRepOfAutNorm := function(Q)
    local pcN, m, Nsz, pow2, elIdx, idxToEl, bit, half, i, k,
          autRecToPerm, permToAutRec, perms, aRec, P, posGen, j, p;
    pcN := Q.pcN;
    m := Length(pcN);
    Nsz := 2^m;
    j := Q.j; p := Q.p;
    pow2 := List([0..m-1], k -> 2^k);

    # Element -> Index in [1..Nsz]
    elIdx := function(x)
        local ex, res, k;
        ex := ExponentsOfPcElement(pcN, x);
        res := 1;
        for k in [1..m] do
            if ex[k] = 1 then res := res + pow2[k]; fi;
        od;
        return res;
    end;

    # Alle 2^m Elemente in Indexordnung [1..Nsz] (nur 2^m Multiplikationen!)
    idxToEl := List([1..Nsz], x -> One(Q.N));
    for k in [1..m] do
        half := pow2[k];
        for i in [1..half] do
            idxToEl[i + half] := idxToEl[i] * pcN[k];
        od;
    od;

    # Aut_norm-Record -> Permutation auf [1..Nsz] (j=0) bzw. [1..2*Nsz] (j>=1)
    autRecToPerm := function(aRec)
        local imgEl, plist, k, half, i, xA, off;
        # Berechne alle 2^m Bilder von idxToEl unter aRec.imgsN in 2^m Multiplikationen!
        imgEl := List([1..Nsz], x -> One(Q.N));
        for k in [1..m] do
            half := pow2[k];
            for i in [1..half] do
                imgEl[i + half] := imgEl[i] * aRec.imgsN[k];
            od;
        od;
        if j = 0 then
            plist := List(imgEl, elIdx);
        else
            xA := aRec.xAlpha;
            plist := List([1..2*Nsz], x -> 0);
            for i in [1..Nsz] do
                plist[i] := elIdx(imgEl[i]);
                # (t * n)^a = t * xA * n^a
                plist[Nsz + i] := Nsz + elIdx(xA * imgEl[i]);
            od;
        fi;
        return PermList(plist);
    end;

    # Inverse: Permutation -> Aut_norm-Record (direkt per Array-Lookup!)
    # pcN[k] hat Index 1 + pow2[k]!
    # s^a = s^aPow aus (pcN[k]^s)^a = (pcN[k]^a)^(s^aPow) für alle k!
    permToAutRec := function(perm)
        local imgsN, k, xA, aPow, e, ok, lhs, rhs, sPow;
        imgsN := List([1..m], k -> idxToEl[(1 + pow2[k])^perm]);
        if j >= 1 then
            # t = t * 1 hat Index Nsz + 1!
            xA := idxToEl[((Nsz + 1)^perm) - Nsz];
        else
            xA := fail;
        fi;
        # Finde aPow in [1..p-1]
        aPow := fail;
        for e in [1..p-1] do
            sPow := Q.s^e;
            ok := true;
            for k in [1..m] do
                lhs := idxToEl[elIdx(pcN[k]^Q.s)^perm];
                rhs := imgsN[k]^sPow;
                if lhs <> rhs then ok := false; break; fi;
            od;
            if ok then aPow := e; break; fi;
        od;
        if aPow = fail then Error("permToAutRec: aPow nicht gefunden!"); fi;
        return rec(imgsN := imgsN, aPow := aPow, xAlpha := xA);
    end;

    perms := List(Q.autGens, autRecToPerm);
    if Length(perms) = 0 then
        P := Group(());
    else
        P := Group(perms);
    fi;
    return rec(P := P, perms := perms, autRecToPerm := autRecToPerm, permToAutRec := permToAutRec);
end;

# Kompaktisiere eine Liste von Aut_norm(Q)-Records via PermGroup -> SmallGeneratingSet!
CompactAutGens := function(Q, rawAutGens)
    local pr, sg;
    if Length(rawAutGens) <= 4 then return rawAutGens; fi;
    Q.autGens := rawAutGens;
    pr := BuildPermRepOfAutNorm(Q);
    if Size(pr.P) = 1 then return []; fi;
    sg := SmallGeneratingSet(pr.P);
    return List(sg, pr.permToAutRec);
end;

# Baue PcGroup G aus (NU, sigmaT, [thetaT, w0T]) und pcN-Reihenfolge von NU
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
        SetPower(col, j + 1 + r, w(pcN_NU[r]^2));
        for l in [1..r-1] do
            SetConjugate(col, j + 1 + r, j + 1 + l, w(pcN_NU[r]^pcN_NU[l]));
        od;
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

# Transportiere Element von NU nach G.N via identischer pcN-Exponenten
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
                for k in [1..s] do
                    if R[k][f] <> 0*Z(2) then row := row + fullB[pivs[k]]; fi;
                od;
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
                    if tmp mod 2 = 1 then Rmat[freePairs[i][1]][freePairs[i][2]] := Z(2)^0; fi;
                    tmp := QuoInt(tmp, 2);
                od;
                recSub(s, comb, Rmat);
            od;
        od;
    od;
    return resByCod;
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

ActSubspace := function(B, A)
    if Length(B) = 0 then return []; fi;
    return TriangulizedMat(B * A);
end;

# ---------------------------------------------------------------------------
# Berechne Basis von Hom_{F_2 C_p}(V_Q, L_U) für j = 0 (induktive Aut-Erweiterung)
# ---------------------------------------------------------------------------
HomVtoLCpBasis := function(Nbar, pcBar, dV, sigmaBar, NU, Lbasis, sigmaT)
    local s, MsV, MsL, eqs, i, r, c, vec, HomBasis;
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
# Zyklische Erweiterung für j >= 1 mit INDUKTIVER Aut_norm(G)-Konstruktion!
# getStabAutRecs() liefert Liste von Aut_norm(Q)-Records, die Stabilisator von U erzeugen!
# needChildAut: true wenn Zwischenschicht (dann bauen wir G + G.autGens!), false bei Endschicht!
# ---------------------------------------------------------------------------
CyclicExtensionsInd := function(Q, Nbar, Nstar, pcBar, pcStar, m, k, d,
                                Ubasis, getStabAutRecs, isoToBar,
                                needChildAut, buildGroup)
    local p, j, u, dimM, s, Ugens, Usub, nat, NU, pcNU, Mgens, Lbasis,
          LiftElemToNU, LiftAutBarToNU, sigmaBar, thetaBar,
          sigmaU, sigmaT, thetaU, theta0, w0Bar, w0Lift, w0Star,
          dV, MsV, MtV, MsL, MtL, HomBasis, dHom, FixLBasis, dFixL,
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
          prQ, permListStab, curPerm, nxtPerm, schPerm, Psch, schAutList;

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

    # Korandmatrix Brows: (dHom + dFixL) Zeilen, jede Zeile ist Bild in (dHom + dFixL)-Koordinaten!
    Brows := [];
    for i in [1..dHom] do
        phiMat := VecToPhi(IdentityMat(dHom, GF(2))[i]);
        Mtemp := phiMat + (MtV^-1) * phiMat * MtL;
        vec1 := SolutionMat(HomBasis, Concatenation(Mtemp));
        v := w0Bar * phiMat;
        if dFixL > 0 then vec2 := SolutionMat(FixLBasis, v); else vec2 := []; fi;
        Add(Brows, Concatenation(vec1, vec2));
    od;
    for i in [1..dFixL] do
        v := FixLBasis[i];
        vec2 := 0 * v; tmp := v;
        for r in [1..2^j] do vec2 := vec2 + tmp; tmp := tmp * MtL; od;
        vec2 := SolutionMat(FixLBasis, vec2);
        Add(Brows, Concatenation(List([1..dHom], x -> 0*Z(2)), vec2));
    od;
    if Length(Brows) = 0 then Bbasis := []; else Bbasis := BaseMat(Brows); fi;
    dB := Length(Bbasis);
    dH := dZ - dB;

    # Schneller Ausgang bei dH = 0 und !needChildAut und !buildGroup:
    if dH = 0 and not needChildAut and not buildGroup then
        return rec(count := 1, groups := []);
    fi;

    # Hilfsfunktion: konstruiere (autT, xAlphaNU, evalFn) für ein aRec in stabRecs
    PrepareAutPush := function(aRec)
        local autBar, autU, autT, xAbar, xANU, evFn;
        autBar := GroupHomomorphismByImagesNC(Nbar, Nbar, pcBar,
            List(pcBar, x -> Image(isoToBar, PcElementByExponents(Q.pcN,
                ExponentsOfPcElement(Q.pcN, PreImagesRepresentative(isoToBar, x))))));
        # Achtung: direkter! aRec.imgsN[r] ist das Bild von Q.pcN[r]!
        autBar := GroupHomomorphismByImagesNC(Nbar, Nbar,
            List(Q.pcN, x -> Image(isoToBar, x)),
            List(aRec.imgsN, y -> Image(isoToBar, y)));
        autU := LiftAutBarToNU(autBar);
        autT := AdjustAutForSigma(NU, sigmaT, aRec.aPow, autU, p);
        xAbar := Image(isoToBar, aRec.xAlpha);
        xANU := LiftCentralUnderSigma(NU, sigmaT, LiftElemToNU(xAbar), p);
        evFn := function(zVec)
            local thIn, w0In, thOut, prodP, curX, rr, w0Out, diffMat, ii, dEl, phiOut, v1, v2;
            if dHom > 0 then thIn := BuildThetaFromPhi(thetaBase, VecToPhi(zVec{[1..dHom]}));
            else thIn := thetaBase; fi;
            if dFixL > 0 then w0In := w0Base * PcElementByExponents(Lbasis, List(zVec{[dHom+1..dHom+dFixL]} * FixLBasis, IntFFE));
            else w0In := w0Base; fi;
            thOut := autT^-1 * thIn * autT * InnerAutomorphism(NU, xANU^-1);
            prodP := xANU; curX := xANU;
            for rr in [1..2^j - 1] do curX := Image(thOut, curX); prodP := curX * prodP; od;
            w0Out := Image(autT, w0In) * prodP^-1;
            diffMat := [];
            for ii in [1..dV] do
                dEl := Image(thetaBase, gensNU_d[ii])^-1 * Image(thOut, gensNU_d[ii]);
                Add(diffMat, ExponentsOfPcElement(Lbasis, dEl) * Z(2));
            od;
            phiOut := (MtV^-1) * diffMat;
            if dHom > 0 then v1 := SolutionMat(HomBasis, Concatenation(phiOut)); else v1 := []; fi;
            dEl := w0Base^-1 * w0Out;
            if dFixL > 0 then v2 := SolutionMat(FixLBasis, ExponentsOfPcElement(Lbasis, dEl) * Z(2)); else v2 := []; fi;
            return Concatenation(v1, v2);
        end;
        return rec(aRec := aRec, autT := autT, xAbar := xAbar, xANU := xANU, evalFn := evFn);
    end;

    # Hilfsfunktion: baue Kindgruppe G + (falls needChildAut) G.autGens aus (repZ, stabPushList)
    BuildChildFromRep := function(repZ, stabPushList)
        local th, w0, built, Grec, rawAuts, pd, zOut, diffZ, solB, tauM, zEl,
              liftedN, xBarV, xNew, kz, tauK, zK, autK, kk, imgsNG, xG;
        if dHom > 0 then th := BuildThetaFromPhi(thetaBase, VecToPhi(repZ{[1..dHom]}));
        else th := thetaBase; fi;
        if dFixL > 0 then w0 := w0Base * PcElementByExponents(Lbasis, List(repZ{[dHom+1..dHom+dFixL]} * FixLBasis, IntFFE));
        else w0 := w0Base; fi;
        built := BuildDescendantGroup(NU, pcN_NU, sigmaT, p, j, u, th, w0);
        Grec := rec(G := built.G, N := built.N, pcN := built.pcN, s := built.s, t := built.t,
                    p := p, j := j, u := u, autGens := fail);
        if needChildAut then
            rawAuts := [];
            # 1) Lifte jeden Stabilisator-Erzeuger pd in stabPushList zu Aut_norm(G)!
            for pd in stabPushList do
                zOut := pd.evalFn(repZ);
                diffZ := zOut + repZ;
                if dHom + dFixL = 0 then
                    solB := [];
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
                    liftedN := pd.autT;
                    xNew := pd.xANU;
                fi;
                if dFixL > 0 then
                    zEl := PcElementByExponents(Lbasis, List(solB{[dHom+1..dHom+dFixL]} * FixLBasis, IntFFE));
                    xNew := xNew * zEl;
                fi;
                imgsNG := List(pcN_NU, el -> TransportNUtoG(pcN_NU, Grec.pcN, Image(liftedN, el)));
                xG := TransportNUtoG(pcN_NU, Grec.pcN, xNew);
                Add(rawAuts, rec(imgsN := imgsNG, aPow := pd.aRec.aPow, xAlpha := xG));
            od;
            # 2) Füge Kern ker(Brows) = ker(Aut_norm(G) -> Aut_norm(Q)) hinzu!
            if dHom + dFixL > 0 then
                kerB := NullspaceMat(Brows);
                for kz in kerB do
                    if dHom > 0 then
                        tauK := VecToPhi(kz{[1..dHom]});
                        autK := ApplyDeltaTau(tauK);
                        imgsNG := List(pcN_NU, el -> TransportNUtoG(pcN_NU, Grec.pcN, Image(autK, el)));
                    else
                        imgsNG := ShallowCopy(Grec.pcN);
                    fi;
                    if dFixL > 0 then
                        zK := PcElementByExponents(Lbasis, List(kz{[dHom+1..dHom+dFixL]} * FixLBasis, IntFFE));
                        xG := TransportNUtoG(pcN_NU, Grec.pcN, zK);
                    else
                        xG := One(Grec.N);
                    fi;
                    Add(rawAuts, rec(imgsN := imgsNG, aPow := 1, xAlpha := xG));
                od;
            fi;
            Grec.autGens := CompactAutGens(Grec, rawAuts);
        fi;
        return Grec;
    end;

    # Fall dH = 0 (aber needChildAut oder buildGroup = true):
    if dH = 0 then
        if needChildAut then
            stabRecs := getStabAutRecs();
            affData := List(stabRecs, PrepareAutPush);
        else
            affData := [];
        fi;
        return rec(count := 1, groups := [BuildChildFromRep(List([1..dHom+dFixL], x -> 0*Z(2)), affData)]);
    fi;

    # Fall dH > 0:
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
        img0 := Hproj(tmp.evalFn(List([1..dHom+dFixL], x -> 0*Z(2))));
        linMat := List(Hlift, vv -> Hproj(tmp.evalFn(vv)) + img0);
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

    # Falls needChildAut: berechne Stabilisator jedes Bahnvertreters per Schreier-BFS in affGrp!
    # (vecsH hat Größe 2^dH, normalerweise <= 64, BFS ist winzig und liefert exakte Wortprodukte!)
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
                if Length(schPerm) = 0 then
                    schAutList := [];
                else
                    Psch := Group(schPerm);
                    if Size(Psch) = 1 then
                        schAutList := [];
                    else
                        schAutList := List(SmallGeneratingSet(Psch), pm -> PrepareAutPush(prQ.permToAutRec(pm)));
                    fi;
                fi;
            fi;
            Add(res, BuildChildFromRep(repZ, schAutList));
        fi;
    od;
    return rec(count := Length(orbs), groups := res);
end;

# ---------------------------------------------------------------------------
# Unmittelbare Nachfolger eines Elters Q mit induktiver Aut_norm-Weitergabe
# ---------------------------------------------------------------------------
ImmediateDescendantsInd := function(Q, mMax, buildFinal)
    local p, j, u, c, m, rem, isoN, pq, epiQ, Nbar, isoToBar, Nstar,
          pcBar, pcStar, k, dimM, d, M0, basisM0, LiftToStar,
          sigmaBar, thetaBar, MsM, MtM,
          BfixChk, dFixChk, useBurnsideFinal, maxEnumStep, subsByCodim,
          matsAut, aRec, autBar, matGrp,
          prQ, homPtoMat, getStabRecs,
          cod, pair, fLayer, subs, orbs, orb, Ubasis, newProf, newFix,
          Ugens, Usub, nat, NU, pcN_NU, gensNU_d, sigmaU, sigmaT,
          built, Grec, stabRecs, rawAuts, autU, autT, Lbasis, Mgens,
          HomB, hVec, tauM, imgsTau, autK, imgsNG,
          cycRes, cycG, descGroups, countsList, addCount, burnRes, bPair,
          ii, v, lEl, prBuilt, needChildAut, buildGroup;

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

    useBurnsideFinal := false;
    if j = 0 and not buildFinal then
        BfixChk := NullspaceMat(MsM + IdentityMat(dimM, GF(2)));
        dFixChk := Length(BfixChk);
        if dFixChk > 0 and rem <= dFixChk and QBinom(dFixChk, rem, 2) > 1500 then
            useBurnsideFinal := true;
        fi;
    fi;
    if useBurnsideFinal then maxEnumStep := rem - 1; else maxEnumStep := rem; fi;

    if maxEnumStep >= 1 then
        subsByCodim := AllowableSubmodulesFast(MsM, MtM, j, dimM, basisM0, maxEnumStep);
    else
        subsByCodim := [];
    fi;
    if not useBurnsideFinal and ForAll(subsByCodim, IsEmpty) then
        return rec(groups := [], counts := []);
    fi;

    # Berechne Matrixgruppe matGrp aus Q.autGens (KEIN AutomorphismGroup-Aufruf!)
    matsAut := [];
    for aRec in Q.autGens do
        autBar := GroupHomomorphismByImagesNC(Nbar, Nbar,
            List(Q.pcN, x -> Image(isoToBar, x)),
            List(aRec.imgsN, y -> Image(isoToBar, y)));
        Add(matsAut, LiftToStar(autBar).mat);
    od;
    if Length(matsAut) = 0 then
        matGrp := Group(IdentityMat(dimM, GF(2)));
    else
        matGrp := Group(matsAut);
    fi;

    # Lazy PermGroup-Darstellung von Aut_norm(Q) nur wenn Stabilisator gebraucht wird!
    prBuilt := false;
    getStabRecs := function(Ubasis, orbLen)
        local stabMat, stabP;
        if Length(Q.autGens) = 0 then return []; fi;
        if orbLen = 1 then return Q.autGens; fi;
        if not prBuilt then
            prBuilt := true;
            prQ := BuildPermRepOfAutNorm(Q);
            homPtoMat := GroupHomomorphismByImagesNC(prQ.P, matGrp, prQ.perms, matsAut);
        fi;
        stabMat := Stabilizer(matGrp, Ubasis, ActSubspace);
        stabP := PreImage(homPtoMat, stabMat);
        if Size(stabP) = 1 then return []; fi;
        return List(SmallGeneratingSet(stabP), prQ.permToAutRec);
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
        needChildAut := (cod < rem);
        buildGroup := (cod < rem) or buildFinal;
        for pair in subsByCodim[cod] do
            fLayer := pair[1];
            subs := pair[2];
            newFix := Concatenation(Q.fix, [fLayer]);
            if Length(subs) = 1 then
                orbs := [[subs[1]]];
            else
                orbs := OrbitsDomain(matGrp, subs, ActSubspace);
            fi;
            for orb in orbs do
                Ubasis := orb[1];
                if j = 0 then
                    addCount(newProf, newFix, 1);
                    if buildGroup then
                        Ugens := List(Ubasis, v -> PcElementByExponents(pcStar,
                            Concatenation(List([1..m], x->0), List(v, IntFFE))));
                        nat := NaturalHomomorphismByNormalSubgroup(Nstar, Subgroup(Nstar, Ugens));
                        NU := Image(nat);
                        pcN_NU := Pcgs(NU);
                        gensNU_d := List([1..d], ii -> Image(nat, pcStar[ii]));
                        sigmaU := GroupHomomorphismByImagesNC(NU, NU, gensNU_d,
                            List([1..d], ii -> Image(nat, PcElementByExponents(pcStar,
                                Concatenation(ExponentsOfPcElement(pcBar, Image(sigmaBar, pcBar[ii])), List([m+1..k], x->0))))));
                        sigmaT := sigmaU^(p + 1);
                        built := BuildDescendantGroup(NU, pcN_NU, sigmaT, p, 0, 1, fail, fail);
                        Grec := rec(G := built.G, N := built.N, pcN := built.pcN, s := built.s, t := fail,
                                    p := p, j := 0, u := 1, profile := newProf, fix := newFix, autGens := fail);
                        if needChildAut then
                            # Induktive Aut_norm(G) für j = 0:
                            # 1) Lifte jeden Erzeuger von Stab(U) in Aut_norm(Q)
                            stabRecs := getStabRecs(Ubasis, Length(orb));
                            rawAuts := [];
                            for aRec in stabRecs do
                                autBar := GroupHomomorphismByImagesNC(Nbar, Nbar,
                                    List(Q.pcN, x -> Image(isoToBar, x)),
                                    List(aRec.imgsN, y -> Image(isoToBar, y)));
                                autU := GroupHomomorphismByImagesNC(NU, NU, gensNU_d,
                                    List([1..d], ii -> Image(nat, PcElementByExponents(pcStar,
                                        Concatenation(ExponentsOfPcElement(pcBar, Image(autBar, pcBar[ii])), List([m+1..k], x->0))))));
                                autT := AdjustAutForSigma(NU, sigmaT, aRec.aPow, autU, p);
                                imgsNG := List(pcN_NU, el -> TransportNUtoG(pcN_NU, Grec.pcN, Image(autT, el)));
                                Add(rawAuts, rec(imgsN := imgsNG, aPow := aRec.aPow, xAlpha := fail));
                            od;
                            # 2) Füge Basis von Hom_{F_2 C_p}(V_Q, L_U) hinzu!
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
                    # j >= 1
                    cycRes := CyclicExtensionsInd(Q, Nbar, Nstar, pcBar, pcStar, m, k, d,
                        Ubasis, function() return getStabRecs(Ubasis, Length(orb)); end,
                        isoToBar, needChildAut, buildGroup);
                    addCount(newProf, newFix, cycRes.count);
                    for cycG in cycRes.groups do
                        cycG.profile := newProf;
                        cycG.fix := newFix;
                        Add(descGroups, cycG);
                    od;
                fi;
            od;
        od;
    od;

    if useBurnsideFinal then
        newProf := Concatenation(Q.profile, [rem]);
        burnRes := BurnsideCountJ0(matGrp, MsM, dimM, basisM0, rem);
        for bPair in burnRes do
            addCount(newProf, Concatenation(Q.fix, [bPair[1]]), bPair[2]);
        od;
    fi;

    return rec(groups := descGroups, counts := countsList);
end;

EnumerateHjInd := function(p, j, n)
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
            res := ImmediateDescendantsInd(Q, mMax, false);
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

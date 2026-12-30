# Alle Isomorphietypen der fraglichen Ordnungen, unabhängig von beiden Wegen.
LoadPackage("smallgrp");;
PruefeOrdnung := function(p,n)
    local ord,k,i,G,S,N,f,j,M,U,P,a,b,v,w,t,h;
    ord:=2^n*p; k:=NrSmallGroups(ord);
    h:=0;
    for i in [1..k] do
        G:=SmallGroup(ord,i);
        S:=SylowSubgroup(G,p);
        if IsNormal(G,S) then continue; fi;
        N:=PCore(G,2);
        j:=n-LogInt(Size(N),2);
        if j=0 then continue;fi;
        if j>2 or (p-1) mod 2^j<>0 then Error("Index");fi;
        M:=N; v:=[];w:=[];
        while Size(M)>1 do
            U:=ClosureGroup(FrattiniSubgroup(M),CommutatorSubgroup(M,N));
            a:=Index(M,U);
            b:=Size(Centralizer(M,S))/Size(Centralizer(U,S));
            if a<2 or a<>2^LogInt(a,2) or b<>2^LogInt(b,2) then Error("Schicht");fi;
            Add(v,LogInt(a,2)); Add(w,LogInt(b,2));
            M:=U;
        od;
        if v[1]=w[1] then Error("Wirkung");fi;
        Print("G ",ord," ",i," H",2^j," ",JoinStringsWithSeparator(List(v,String),",")," ",JoinStringsWithSeparator(List(w,String),","),"\n");
        h:=h+1;
    od;
    Print("E ",ord," ",k," ",h,"\n");
end;;
for p in [3,5] do
    for n in [Int(GAPInfo.SystemEnvironment.UNTEN)..Int(GAPInfo.SystemEnvironment.OBEN)] do
        PruefeOrdnung(p,n);
    od;
od;
QUIT;

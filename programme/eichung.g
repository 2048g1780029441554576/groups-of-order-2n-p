# eichung.g : zerlegt SmallGroup(ORD,i), i=VON..BIS (ORD=p*2^k), nach Typ, Profil von N=O_2(G) und festen Punkten von C_p je Schicht.
# Typ A: nilpotent; B: C_p normal, nicht nilpotent; sonst H<j> mit j=|G/N|/p (1: G=N:C_p, 2: G/N=Diedergruppe, 4: ...).
profil:=function(N) local r,U,W; r:=[N]; U:=N;
 while Size(U)>1 do W:=Subgroup(N,Concatenation(List(GeneratorsOfGroup(U),x->x^2),Concatenation(List(GeneratorsOfGroup(U),x->List(GeneratorsOfGroup(N),y->Comm(x,y)))))); W:=NormalClosure(N,W); Add(r,W); U:=W; od; return r; end;;
WB:=NewDictionary("",true);; ZL:=[];;
for i in [VON..BIS] do G:=SmallGroup(ORD,i); p:=Maximum(PrimeDivisors(ORD)); N:=PCore(G,2); S:=SylowSubgroup(G,p);
 if IsNormal(G,S) then P2:=SylowSubgroup(G,2); r:=profil(P2); if Size(N)=Size(P2) then t:="A"; else t:=Concatenation("B",String(Size(P2)/Size(N))); fi; f:="";
 else r:=profil(N); t:=Concatenation("H",String(Size(G)/Size(N)/p)); f:=List(r,U->Size(Centralizer(U,S))); f:=List([1..Length(f)-1],j->LogInt(f[j]/f[j+1],2)); f:=JoinStringsWithSeparator(f,","); fi;
 q:=JoinStringsWithSeparator(List([1..Length(r)-1],j->LogInt(Size(r[j])/Size(r[j+1]),2)),",");
 s:=Concatenation(t,";",q,";",f); w:=LookupDictionary(WB,s); if w=fail then AddDictionary(WB,s,Length(ZL)+1); Add(ZL,[s,1]); else ZL[w][2]:=ZL[w][2]+1; fi;
od; for x in ZL do Print(ORD,";",x[1],";",x[2],"\n"); od; QUIT;

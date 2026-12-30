if LoadPackage("autpgrp")<>true then Error("AutPGrp");fi;
Pruefe:=function(n,ids)
 local G,i,L,p,A,M,o,code,H;
 for i in ids do
  G:=SmallGroup(2^n,i);
  L:=PCentralSeries(G,2);
  if Length(L)<5 then continue; fi;
  p:=List([1..Length(L)-1], j->LogInt(Size(L[j])/Size(L[j+1]),2));
  A:=AutomorphismGroup(G);
  M:=MaximalSubgroups(G);
  o:=Orbits(A,M,function(U,a) return Image(a,U); end);
  if Length(M)<>2^p[1]-1 or Sum(o,Length)<>Length(M) then Error("Maximal"); fi;
  code:=Concatenation(List(p,String));
  Print(i," ",code," ",Length(o),"\n");
 od;
end;;
Pruefe(8,[1..100]);;
QUIT;

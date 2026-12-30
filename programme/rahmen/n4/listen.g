# Direkte Schnitte mit einer festen Koordinatenebene. Auch l > k' prüfen.
PruefeListenN4:=function(f,maxk)
local n,k,kp,l,F,V,B,H,zahl,soll,e,r,tab,A,D,x,y,z;
F:=GF(f); n:=0; tab:=[];
for k in [1..maxk] do
 V:=F^k; B:=BasisVectors(Basis(V));
 tab[k]:=[];
 for kp in [0..k] do
   H:=Subspace(V,B{[kp+1..k]});
   tab[k][kp+1]:=[];
   for l in [0..k] do
     zahl:=Number(AsList(Subspaces(V,l)),Y->Dimension(Intersection(Y,H))=0);
     soll:=f^(l*(k-kp));
     for e in [1..l] do soll:=soll*(f^kp-f^(e-1))/(f^l-f^(e-1)); od;
     if zahl<>soll then Error("Liste",f,k,kp,l,zahl,soll);fi;
     tab[k][kp+1][l+1]:=zahl;
     n:=n+1;
   od;
 od;
od;
Print(f," ",n," Vergleiche\n");
if f=8 then
 A:=tab[3][3]; D:=tab[2][2];
 for r in [0..5] do
  z:=0;
  for x in [0..3] do for y in [0..2] do if x+y=r then z:=z+A[x+1]*D[y+1];fi; od; od;
  Print(r, " ",z,"\n");
 od;
fi;
end;;
PruefeListenN4(2,5);
PruefeListenN4(4,4);
PruefeListenN4(8,3);
QUIT;

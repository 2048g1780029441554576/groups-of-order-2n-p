# C16: C4 mit y-Wirkung 5. Auf dem zusätzlichen C5 einmal 2 und einmal 3.
if LoadPackage("smallgrp")<>true then Error("SmallGrp");fi;
Pruefe:=function(r)
  local a,x,u,h,y,g,p,s,k,t,ids;
  a:=CyclicGroup(80); x:=First(GeneratorsOfGroup(a),v->Order(v)=80);
  u:=GroupHomomorphismByImages(a,a,[x],[x^r]);
  if Order(u)<>4 or r mod 16<>5 then Error("Wirkung");fi;
  h:=CyclicGroup(4); y:=First(GeneratorsOfGroup(h),v->Order(v)=4);
  g:=SemidirectProduct(h,GroupHomomorphismByImages(h,Group(u),[y],[u]),a);
  s:=SylowSubgroup(g,5); p:=SylowSubgroup(g,2); k:=Centralizer(p,s);
  if not IsNormal(g,s) or Size(k)<>16 or not IsCyclic(k) then Error("Kern");fi;
  ids:=[IdGroup(g),IdGroup(p),IdGroup(k)];
  Print(r," ",r mod 5," ",ids,"\n");
  return ids;
end;;
a1:=Pruefe(37);; a2:=Pruefe(53);;
if a1[1]=a2[1] or a1[2]<>a2[2] or a1[3]<>a2[3] then Error("Gegenbeispiel");fi;
Print("OK\n");
QUIT;

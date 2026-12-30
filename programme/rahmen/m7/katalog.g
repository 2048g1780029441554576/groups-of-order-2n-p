LoadPackage("smallgrp");;
for p in [7,11,31,73,127] do
 for n in [2..9] do
  o:=2^n*p;
  if SmallGroupsAvailable(o) then Print(n," ",p," ",o," ",NrSmallGroups(o),"\n");fi;
 od;
od;
QUIT;

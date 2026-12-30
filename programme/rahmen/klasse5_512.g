if LoadPackage("smallgrp")<>true then Error("SmallGrp");fi;
L:=[];;
for i in [56686..60615] do
 G:=SmallGroup(512,i);;
 L:=PCentralSeries(G,2);;
 p:=List([1..Length(L)-1], j->LogInt(Size(L[j])/Size(L[j+1]),2));;
 if Length(p)<>5 or p[1]<>3 then Error("Klasse");fi;
 Print(i," ",Concatenation(List(p,String)),"\n");
od;
QUIT;

# Kleine Gruppen L. Elemente von N ab 0, Gamma als Erzeuger auf N.
SizeScreen([4096,50]);;
ExportN4:=function(L,p)
local N,S,s,A,X,idx,T,P,g,I;
N:=PCore(L,2); S:=SylowSubgroup(L,p); s:=GeneratorsOfGroup(S)[1];
A:=Stabilizer(AutomorphismGroup(L),AsSet(S),OnSets);
X:=AsList(N);
idx:=x->Position(X,x)-1;
if X[1]<>One(L) or Size(N)*p<>Size(L) or IsNormal(L,S) then Error("Eingabe");fi;
T:=List(X,x->List(X,y->idx(x*y)));
P:=List(PCentralSeries(N,2),H->List(AsList(H),idx));
I:=IdGroup(L);
Print([I[1],I[2],p,Size(A)],"\n",T,"\n",P,"\n",List(X,x->idx(x^s)),"\n",
 List(GeneratorsOfGroup(A),g->List(X,x->idx(x^g))),"\n");
end;;
for i in [3,31,32,33,49,50] do ExportN4(SmallGroup(48,i),3); od;
for i in [8,16] do ExportN4(DirectProduct(AlternatingGroup(4),DihedralGroup(IsPermGroup,i)),3); od;
for i in [1012,1584,1585,1586,1637] do ExportN4(SmallGroup(320,i),5); od;
for i in [178,179,919,1362,1363,1364,1392,1393,1394] do ExportN4(SmallGroup(448,i),7); od;
QUIT;

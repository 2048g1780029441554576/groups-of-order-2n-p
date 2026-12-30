if LoadPackage("smallgrp")<>true then Error("SmallGrp");fi;
if LoadPackage("autpgrp")<>true then Error("AutPGrp");fi;
SizeScreen([4000,100]);;
Pruefe:=function(n,i)
local g,p,q,r,d,rel,comm,j,m,hom,aut,inv,basis,u,v,h,k,x,z,anz,s,rest,punkt,a,imgs,b,profil,f,lo,hi;
 g:=SmallGroup(2^n,i);
 inv:=AbelianInvariants(g);
 if Maximum(inv)<4 then return;fi;
 p:=Pcgs(g); r:=RelativeOrders(p);d:=Length(p);
 rel:=List([1..d],l->ExponentsOfPcElement(p,p[l]^r[l]));
 comm:=Concatenation(List([1..d],l->List([1..l-1],t->ExponentsOfPcElement(p,Comm(p[l],p[t])))));
 q:=PCentralSeries(g,2);
 profil:=JoinStringsWithSeparator(List([1..Length(q)-1],t->LogInt(Size(q[t])/Size(q[t+1]),2)),",");
 aut:=GeneratorsOfGroup(AutomorphismGroup(g));
 imgs:=List(aut,b->List(p,u->ExponentsOfPcElement(p,Image(b,u))));
 for j in [2..LogInt(Maximum(inv),2)] do
   m:=2^j;
   hom:=[List([1..d],l->0)];
   for k in Reversed([1..d]) do
     rest:=[];
     for v in hom do
       z:=(rel[k]*v) mod m;
       for x in [0..m-1] do
         if r[k]*x mod m=z then u:=ShallowCopy(v); u[k]:=x; Add(rest,u);fi;
       od;
     od;
     hom:=rest;
   od;
   hom:=Filtered(hom,v->ForAny(v,l->l mod 2=1) and ForAll(comm,u->(u*v) mod m=0));
   hi:=Product(inv,l->Gcd(l,m));lo:=Product(inv,l->Gcd(l,m/2));
   if Length(hom)<>hi-lo then Error("Hom");fi;
   rest:=Set(hom);anz:=0;
   while Length(rest)>0 do
     anz:=anz+1; punkt:=Remove(rest);s:=[punkt];f:=1;
     while f<=Length(s) do
       u:=s[f];f:=f+1;
       for a in imgs do
         v:=List(a,x->(x*u) mod m);
         if v in rest then RemoveSet(rest,v);Add(s,v);
         elif not v in s then Error("Wirkung");fi;
       od;
     od;
   od;
   Print(n," ",i," ",profil," ",j," ",anz,"\n");
 od;
end;;
for i in [1..NrSmallGroups(2^N)] do Pruefe(N,i); od;
Print("Ende ",N," ",NrSmallGroups(2^N),"\n");
QUIT;

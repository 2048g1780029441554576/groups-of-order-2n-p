# Überdeckung aus der freien Gruppe statt über Überlappungen.
TestN4:=function(typ)
local F,a,b,rr,z,x,r,D,G,u,v,h,Q,m,N,E,l,phi,psi,hyper;
F:=FreeGroup("a","b");a:=F.1;b:=F.2;
if typ=1 then rr:=[a^2,b^2,Comm(b,a)];
elif typ=2 then rr:=[a^4,b^2,a^b*a];
elif typ=3 then rr:=[a^2*b^-2,a^b*a];
else rr:=[a^8,b^4,Comm(b,a)];fi;
z:=[];
for r in rr do Append(z,[r^2,Comm(r,a),Comm(r,b)]);od;
D:=F/z; h:=IsomorphismPermGroup(D); G:=Image(h);
u:=Image(h,D.1);v:=Image(h,D.2);
m:=Subgroup(G,List(rr,r->MappedWord(r,[a,b],[u,v])));
N:=G/m; E:=PCentralSeries(G,2);
l:=Length(PCentralSeries(N,2));
Print(typ," ",IdGroup(N)," Deckung ",Size(G)," M ",Size(m)," L ",Size(E[l]),"\n");
if typ=1 then
 phi:=GroupHomomorphismByImages(G,G,[u,v],[v,u*v]);
 psi:=GroupHomomorphismByImages(G,G,[u,v],[v,u]);
 hyper:=Filtered(AllSubgroups(m),x->Size(x)=4);
 Print("Ebenen ",Length(hyper)," stabil unter beiden ",
 List(Filtered(hyper,x->Image(phi,x)=x and Image(psi,x)=x),x->IdGroup(G/x)),"\n");
fi;
end;;
for i in [1..4] do TestN4(i); od;
QUIT;

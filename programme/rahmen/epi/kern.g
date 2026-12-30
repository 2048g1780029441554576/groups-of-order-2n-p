# Zyklische Erweiterungen mit festem Bild des äußeren Erzeugers.
if LoadPackage("smallgrp")<>true then Error("SmallGrp");fi;
if LoadPackage("autpgrp")<>true then Error("AutPGrp");fi;
SizeScreen([4096,100]);;
KernelCount:=function(r,id,limit)
local K,E,A,I,pi,O,inn,e,G,mul,inv,indices,extend,T,C,a,b,c,x,y,u,v,l,g,j,
      z,t,s,k,cc,alpha,beta,twist,gen,adjust,w,orbs,vals,pos,eta,st,nn,ac,
      total,lo,hi,profile,orders,rep,images,possible,normal,j0,out,name,buf,clock;
 clock:=Runtime();
 K:=SmallGroup(2^r,id); E:=Elements(K); nn:=Length(E);
 e:=Position(E,One(K)); indices:=[1..nn];
 A:=Action(AutomorphismGroup(K),E,OnPoints);
 inn:=List(E,x->Permutation(x,E,OnPoints)); I:=Group(inn);
 if not IsSubgroup(A,I) then Error("Inn");fi;
 if Size(I)=1 then pi:=IdentityMapping(A);else pi:=NaturalHomomorphismByNormalSubgroup(A,I);fi;
 O:=Image(pi);
 if Size(O)*Size(I)<>Size(A) then Error("Out");fi;
 G:=List(GeneratorsOfGroup(K),x->Position(E,x));
 mul:=MultiplicationTable(E); inv:=List(E,x->Position(E,x^-1));
 extend:=function(L,extra)
   local H,S,X,Y,Y0,W,m,n,i;
   H:=ShallowCopy(L);
   S:=BlistList(indices,L);
   for X in extra do
     if not S[X] then
       W:=ShallowCopy(H); Add(W,X); n:=Length(H);m:=n;
       for Y in [1..n] do Y0:=mul[H[Y]][X]; Add(H,Y0);S[Y0]:=true;od;
       while m<Length(H) do
         m:=m+1;
         for Y in W do
           Y0:=mul[H[m]][Y];
           if not S[Y0] then S[Y0]:=true; Add(H,Y0); fi;
         od;
       od;
     fi;
   od;
   return H;
 end;
 # T(U)=U^2 [U,K] [U,x]. Für U normal genügen die Quadrate
 # aller u und die angegebenen Kommutatoren.
 normal:=List(indices,i->Concatenation([mul[i][i]],List(G,k->mul[inv[i]][i^inn[k]])));
 T:=function(H,a)
   local L,i;
   L:=[];
   for i in H do Append(L,normal[i]);Add(L,mul[inv[i]][i^a]);od;
   return extend([e],L);
 end;
 out:=List([1..limit],x->rec());
 for cc in ConjugacyClasses(O) do
   a:=Representative(cc); j0:=LogInt(Order(a),2);
   if Order(a)<>2^j0 or j0>limit then continue;fi;
   alpha:=PreImagesRepresentative(pi,a);
   # Wirkung des Zentralisators nach Korrektur des inneren Anteils
   gen:=List(GeneratorsOfGroup(Centralizer(O,a)),b->PreImagesRepresentative(pi,b));
   adjust:=[];
   for beta in gen do
     twist:=alpha^beta;
     x:=Position(inn,twist^-1*alpha);
     if x=fail then Error("innerer Anteil");fi;
     Add(adjust,[beta,twist,x]);
   od;
   # T^i(K) und relative Indizes vor Erreichen von K
   orders:=[indices];
   for j in [1..limit] do Add(orders,T(orders[j],alpha));od;
   for j in [Maximum(2,j0)..limit] do
     possible:=Filtered(indices,t->inn[t]=alpha^(2^j) and t^alpha=t);
     if IsEmpty(possible) then continue;fi;
     images:=[];
     # x -> x b mit b zentral, für die Norm genügen die Erzeuger.
     for z in GeneratorsOfGroup(Centre(K)) do
       w:=Position(E,z);u:=alpha;
       for k in [1..j] do w:=mul[w^u][w];u:=u^2;od;
       if w<>e then Add(images,[(),w]);fi;
     od;
     for c in adjust do
       w:=c[3];u:=c[2];
       for k in [1..j] do w:=mul[w^u][w];u:=u^2;od;
       Add(images,[c[1],w]);
     od;
     while not IsEmpty(possible) do
       t:=Remove(possible); orbs:=[t]; k:=1;
       while k<=Length(orbs) do
         for c in images do
           y:=mul[orbs[k]^c[1]][c[2]];
           if y in possible then RemoveSet(possible,y);Add(orbs,y);
           elif not y in orbs then Error("Fehler in der Potenzklasse");fi;
         od;
         k:=k+1;
       od;
       profile:=[];
       s:=indices;
       for k in [1..j] do
          u:=extend(orders[k+1],[t]);
          Add(profile,1+LogInt(Length(s)/Length(u),2));
          s:=u;
       od;
       while Length(s)>1 do
          u:=T(s,alpha);
          if Length(u)>=Length(s) then Error("unzulässige Schicht");fi;
          Add(profile,LogInt(Length(s)/Length(u),2));s:=u;
       od;
       if Sum(profile)<>r+j or Minimum(profile)<1 then Error("Profil");fi;
       name:=JoinStringsWithSeparator(List(profile,String),",");
       if not IsBound(out[j].(name)) then out[j].(name):=0;fi;
       out[j].(name):=out[j].(name)+1;
     od;
   od;
 od;
 for j in [2..limit] do
    for name in RecNames(out[j]) do Print("B ",r," ",id," ",j," ",name," ",out[j].(name),"\n");od;
 od;
 Print("OK ",r," ",id," ",Runtime()-clock,"\n");
end;;

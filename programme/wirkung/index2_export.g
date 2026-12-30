# index2_export.g : schreibt zu L=SmallGroup(ORD,id), id aus IDS (L=N:C_p, N=O_2(L)) die Daten für index2_zaehl.cpp.
# Zeile: L id p m |Gamma|; Quadrate; Konjugierte n_j^n_i (i<j); sigma; je Erzeuger von Gamma=N_{Aut(L)}(S): Exponent auf s, Bilder der Pcgs von N.
# Gamma wird erzeugt von den durch innere Automorphismen auf S-Stabilität korrigierten Erzeugern von Aut(L) und inn(N_L(S)) (Dedekind).
for id in IDS do
 L:=SmallGroup(ORD,id);; N:=PCore(L,2);; p:=Size(L)/Size(N);; S:=SylowSubgroup(L,p);; s:=First(GeneratorsOfGroup(S),x->Order(x)=p);;
 pn:=Pcgs(N);; m:=Length(pn);; c:=function(x) local e,i,r; e:=ExponentsOfPcElement(pn,x);r:=0;for i in [1..m] do if e[i]=1 then r:=r+2^(i-1);fi;od;return r;end;;
 lg:=function(x) return First([1..p-1],i->s^i=x);end;;
 A:=AutomorphismGroup(L);; gam:=Size(A)/(Size(N)/Size(Centralizer(N,S)));; out:=[];;
 for a in GeneratorsOfGroup(A) do T:=Image(a,S);; g:=RepresentativeAction(L,T,S);; Add(out,Concatenation([lg((s^a)^g)],List(pn,x->c((x^a)^g)))); od;
 for g in GeneratorsOfGroup(Normalizer(L,S)) do Add(out,Concatenation([lg(s^g)],List(pn,x->c(x^g)))); od;
  r:=[id,p,m,gam];; Append(r,List(pn,x->c(x^2)));; for j in [2..m] do for i in [1..j-1] do Add(r,c(pn[j]^pn[i]));od;od;
 Append(r,List(pn,x->c(x^s)));; Add(r,Length(out));; for x in out do Append(r,x);od;
 AppendTo(AUS,JoinStringsWithSeparator(List(r,String)," "),"\n");
od; AppendTo(AUS,"ENDE\n"); QUIT;

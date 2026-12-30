LoadPackage("smallgrp");;
# Matrizen sind Spalten, GAP operiert rechts. Die Konjugation s^t entspricht T S T^-1.
dir:="daten/marke/l4/";;
part:=GAPInfo.SystemEnvironment.TEIL;;
inp:=InputTextFile(Concatenation(dir,"ein.",part));;
out:=OutputTextFile(Concatenation(dir,"paar.",part),false);;
SetPrintFormattingStatus(out,false);
XorT:=[[0]];; for i in [0..7] do for v in XorT do Append(v,v+2^i);od; Append(XorT,List(XorT,v->Concatenation(v{[2^i+1..2^(i+1)]},v{[1..2^i]})));od;
PermSp:=function(g)
 local v,x;
 v:=[0];
 for x in g do Append(v,List(v,y->XorT[y+1][x+1]));od;
 return PermList(v{[2..Length(v)]});
end;;
Unsp:=function(x,d)
 return Concatenation(List([0..d-1],i->Concatenation(" ",String((2^i)^x))));
end;;
Paare:=function(q)
 local n,d,e,o,id,A,i,j,a,b,B,C,p,P,R,S,s,T,r,t,k,g,h,m,cc,vec,ges,l,sm,ca,x,sub,seen,y,ns,pg;
 n:=q[1]; id:=q[2]; d:=q[3]; o:=q[4]; e:=n-d;
 l:=5+e;
 A:=Group(List([0..q[l]-1],i->PermSp(q{[l+i*d+1..l+(i+1)*d]})));
 if Size(A)<>o then Error("Ordnung");fi;
 ca:=ConjugacyClasses(A);
 if Sum(ca,Size)<>o then Error("A");fi;
 for p in [5,7,17,31,127] do
  if o mod p<>0 then continue;fi;
  seen:=[];
  for x in ca do
   s:=Representative(x);
   if Order(s)<>p or x in seen then continue;fi;
   S:=Group(s); B:=Normalizer(A,S);
   for k in [1..p-1] do
    y:=First(ca,z->Size(z)=Size(x) and s^k in z);
    if not y in seen then Add(seen,y);fi;
   od;
   if Size(B)=o then cc:=ca;else cc:=ConjugacyClasses(B);fi;
   if Sum(cc,Size)<>Size(B) then Error("B");fi;
   for m in [1,2,4] do
    if (p-1) mod m<>0 or (m>1 and p in [31,127]) then continue;fi;
    r:=1;
    if m=2 then r:=p-1;elif m=4 then r:=First([1..p-1],v->v^2 mod p=p-1);fi;
    for T in cc do
     t:=Representative(T);
     if t^m<>() or s^t<>s^r then continue;fi;
     C:=Centralizer(B,t);
     if Size(C)=Size(B) then ges:=cc;else ges:=ConjugacyClasses(C);fi;
     if Sum(ges,Size)<>Size(C) or Size(C)*Size(T)<>Size(B) then Error("C");fi;
     PrintTo(out,"P ",n," ",id," ",d," ",p," ",m," ",Size(C)," ",Length(ges),Unsp(s,d),Unsp(t,d),"\n");
     for h in ges do
      g:=Representative(h);
      a:=First([1..p-1],i->s^g=s^i);
      PrintTo(out,"G ",a," ",Size(h),Unsp(g,d),"\n");
     od;
    od;
   od;
  od;
 od;
 PrintTo(out,"E ",n," ",id,"\n");
end;;
while not IsEndOfStream(inp) do
 line:=ReadLine(inp); if line=fail then break;fi;
 q:=List(SplitString(line," \n"),Int);
 Paare(q);
od;
CloseStream(out);;
QUIT;
